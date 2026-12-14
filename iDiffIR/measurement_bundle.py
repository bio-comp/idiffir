"""Independent offline reader and scientific consistency verifier for measurements."""

from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path
from typing import cast

import polars as pl

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery_catalog import TableReceipt, read_catalog
from iDiffIR.measurement_contract import (
    MEASUREMENT_KEYS,
    MEASUREMENT_SCHEMAS,
    MEASUREMENT_TABLES,
    MeasurementManifest,
    Row,
    Tables,
    logical_digest,
    measurement_identity,
)
from iDiffIR.measurement_scan import (
    BODY,
    COMPLETE_DELETE,
    CROSSING_OR_SPAN,
    DELETION,
    INFORMATIVE,
    LEFT,
    OVERLAP_DELETE,
    PASSING,
    RAW,
    RIGHT,
    SPAN,
)

_MEASURED = (
    "raw_skips",
    "passing_skips",
    "failed_anchor_skips",
    "left_crossings",
    "right_crossings",
    "either_crossing",
    "both_crossings",
    "complete_spans",
    "overlapping_deletions",
    "complete_deletions",
    "informative_records",
    "mixed_evidence",
    "channel_mask_counts",
    "aligned_read_bases",
    "assessed_bases",
    "effective_bases",
    "mean_depth",
)
_EXCLUSIONS = (
    "unmapped",
    "secondary",
    "supplementary",
    "duplicate",
    "qc_failed",
    "mapping_quality",
    "unverified_unique",
)


def _load(root: Path, name: str, receipt: TableReceipt) -> pl.DataFrame:
    path = root / f"{name}.parquet"
    if path.is_symlink() or not path.is_file() or compute_file_sha256(path) != receipt.sha256:
        raise ValueError(f"{name}: missing file or hash mismatch")
    frame = pl.read_parquet(path)
    if frame.schema != pl.Schema(MEASUREMENT_SCHEMAS[name]) or frame.height != receipt.rows:
        raise ValueError(f"{name}: schema or row count mismatch")
    if logical_digest(frame) != receipt.logical_sha256:
        raise ValueError(f"{name}: logical digest mismatch")
    keys = MEASUREMENT_KEYS[name]
    if frame.select(keys).is_duplicated().any() or not frame.equals(frame.sort(keys)):
        raise ValueError(f"{name}: duplicate keys or wrong order")
    return frame


def _json_map(value: object) -> dict[str, object]:
    if not isinstance(value, str):
        raise ValueError("Expected canonical JSON receipt")
    result = json.loads(value)
    if not isinstance(result, dict):
        raise ValueError("Expected JSON object receipt")
    return result


def _masks(value: object) -> list[tuple[int, int]]:
    if not isinstance(value, str):
        raise ValueError("Missing channel masks")
    raw = json.loads(value)
    if not isinstance(raw, list):
        raise ValueError("Invalid channel-mask population")
    result: list[tuple[int, int]] = []
    for item in raw:
        if (
            not isinstance(item, list)
            or len(item) != 2
            or type(item[0]) is not int
            or type(item[1]) is not int
            or not 0 < item[0] <= 255
            or item[1] <= 0
            or item[0] & PASSING
            and not item[0] & RAW
            or item[0] & COMPLETE_DELETE
            and not item[0] & OVERLAP_DELETE
            or item[0] & (LEFT | RIGHT | SPAN)
            and not item[0] & BODY
        ):
            raise ValueError("Impossible channel bitmask")
        result.append((item[0], item[1]))
    if result != sorted(result) or len({mask for mask, _ in result}) != len(result):
        raise ValueError("Noncanonical channel masks")
    return result


def _channel_count(masks: list[tuple[int, int]], channel: int) -> int:
    return sum(count for mask, count in masks if mask & channel)


def _verify_samples(manifest: MeasurementManifest, tables: Tables) -> None:
    expected = {sample.sample_id: sample for sample in manifest.inputs.samples}
    rows = {row["sample_id"]: row for row in tables["samples"].iter_rows(named=True)}
    if rows.keys() != expected.keys():
        raise ValueError("Incomplete or surplus measurement samples")
    for sample_id, sample in expected.items():
        row = rows[sample_id]
        wanted = {
            "sample_id": sample.sample_id,
            "specimen_id": sample.specimen_id,
            "library_id": sample.library_id,
            "role": sample.role,
            "aligner": sample.aligner,
            "alignment_provenance": sample.alignment_provenance,
            "alignment_recipe_json": sample.alignment_recipe.model_dump_json()
            if sample.alignment_recipe
            else None,
            "bam": sample.bam,
            "bam_sha256": sample.bam_sha256,
            "index": sample.index,
            "index_sha256": sample.index_sha256,
        }
        if any(row[key] != value for key, value in wanted.items()):
            raise ValueError("Sample identity or declared provenance mismatch")
        evidence = _json_map(row["contig_evidence_json"])
        names = _json_map(row["bam_contig_names_json"])
        aliases = manifest.inputs.reference.aliases()
        if set(evidence) != set(names) or any(
            level not in {"name_and_length", "verified_m5"} for level in evidence.values()
        ):
            raise ValueError("Invalid sample contig evidence")
        if any(
            canonical not in {contig.id for contig in manifest.inputs.reference.contigs}
            or source not in aliases
            or aliases[cast(str, source)].id != canonical
            for canonical, source in names.items()
        ):
            raise ValueError("Invalid native BAM contig names")


def _verify_audit(manifest: MeasurementManifest, tables: Tables) -> None:
    expected = {sample.sample_id for sample in manifest.inputs.samples}
    rows = {row["sample_id"]: row for row in tables["audit"].iter_rows(named=True)}
    if rows.keys() != expected:
        raise ValueError("Incomplete audit population")
    for row in rows.values():
        if row["total_records"] != row["eligible"] + sum(row[name] for name in _EXCLUSIONS):
            raise ValueError("Eligibility budget does not reconcile")
        if (
            row["sequential_records"] != row["total_records"]
            or row["indexed_records"] > row["total_records"]
        ):
            raise ValueError("Sequential/indexed record receipt mismatch")
        if row["whole_file_hashes"] != 4 or row["file_opens"] != 1:
            raise ValueError("Unexpected input operation receipt")
        records = json.loads(row["contig_record_counts"])
        eligible = json.loads(row["contig_eligible_counts"])
        if not isinstance(records, list) or not isinstance(eligible, list):
            raise ValueError("Invalid per-contig audit")
        record_map = dict(records)
        eligible_map = dict(eligible)
        if records != sorted(records) or eligible != sorted(eligible):
            raise ValueError("Noncanonical per-contig audit")
        if any(type(n) is not int or n < 0 for n in (*record_map.values(), *eligible_map.values())):
            raise ValueError("Invalid per-contig counts")
        if (
            sum(record_map.values()) != row["indexed_records"]
            or sum(eligible_map.values()) != row["eligible"]
        ):
            raise ValueError("Per-contig counts do not reconcile")
        if any(
            contig not in record_map or eligible_map[contig] > record_map[contig]
            for contig in eligible_map
        ):
            raise ValueError("Eligible contig count exceeds mapped records")


def _expected_families(manifest: MeasurementManifest, catalog_tables: Tables) -> dict[str, Row]:
    events = catalog_tables["events"].to_dicts()
    families: dict[str, Row] = {}
    for event in events:
        family = {
            "family_id": event["family_id"],
            "contig": event["contig"],
            "start0": event["start0"],
            "end0": event["end0"],
        }
        if families.setdefault(event["family_id"], family) != family:
            raise ValueError("Catalog family coordinate mismatch")
    return families


def _verify_mask_arithmetic(row: Row) -> None:
    masks = _masks(row["channel_mask_counts"])
    channel_map = {
        "raw_skips": RAW,
        "passing_skips": PASSING,
        "left_crossings": LEFT,
        "right_crossings": RIGHT,
        "complete_spans": SPAN,
        "overlapping_deletions": OVERLAP_DELETE,
        "complete_deletions": COMPLETE_DELETE,
    }
    if any(row[name] != _channel_count(masks, channel) for name, channel in channel_map.items()):
        raise ValueError("Channel totals disagree with exact masks")
    either = sum(n for mask, n in masks if mask & (LEFT | RIGHT))
    both = sum(n for mask, n in masks if mask & LEFT and mask & RIGHT)
    informative = sum(n for mask, n in masks if mask & INFORMATIVE)
    mixed = sum(n for mask, n in masks if mask & DELETION and mask & CROSSING_OR_SPAN)
    actual = (
        row["either_crossing"],
        row["both_crossings"],
        row["informative_records"],
        row["mixed_evidence"],
    )
    if actual != (either, both, informative, mixed):
        raise ValueError("Joint channel count mismatch")
    if row["failed_anchor_skips"] != cast(int, row["raw_skips"]) - cast(int, row["passing_skips"]):
        raise ValueError("Skip-anchor reconciliation failed")


def _verify_coverage(row: Row, family: Row, runs: list[Row]) -> None:
    position = cast(int, family["start0"])
    aligned = effective = 0
    previous_depth: int | None = None
    for run in runs:
        start = cast(int, run["start0"])
        end = cast(int, run["end0"])
        depth = cast(int, run["depth"])
        if start != position or end <= start or depth < 0:
            raise ValueError("Coverage gap, overlap, or invalid run")
        if previous_depth == depth:
            raise ValueError("Noncanonical adjacent coverage runs")
        width = end - start
        aligned += depth * width
        effective += width if depth else 0
        position = end
        previous_depth = depth
    if position != family["end0"]:
        raise ValueError("Coverage does not tile complete body")
    if (row["aligned_read_bases"], row["effective_bases"], row["assessed_bases"]) != (
        aligned,
        effective,
        row["body_length"],
    ):
        raise ValueError("Coverage integral or assessed length mismatch")
    if row["mean_depth"] != aligned / cast(int, row["body_length"]):
        raise ValueError("Mean-depth mismatch")


def _verify_support(manifest: MeasurementManifest, row: Row) -> None:
    zero = not any(
        row[name]
        for name in (
            "raw_skips",
            "left_crossings",
            "right_crossings",
            "complete_spans",
            "overlapping_deletions",
            "complete_deletions",
            "aligned_read_bases",
        )
    )
    expected = (
        ("observed_zero", "observed_zero")
        if zero
        else ("insufficient", "below_min_informative_records")
        if cast(int, row["informative_records"]) < manifest.inputs.policy.min_informative_records
        else ("sufficient", "adequate")
    )
    if (row["support"], row["reason"]) != expected:
        raise ValueError("Technical support state mismatch")


def _verify_evidence(
    manifest: MeasurementManifest, tables: Tables, families: dict[str, Row]
) -> None:
    sample_ids = {sample.sample_id for sample in manifest.inputs.samples}
    expected = {(family_id, sample_id) for family_id in families for sample_id in sample_ids}
    rows = {
        (row["family_id"], row["sample_id"]): row
        for row in tables["evidence"].iter_rows(named=True)
    }
    if rows.keys() != expected:
        raise ValueError("Missing, extra, or duplicate family measurement cells")
    coverage_groups: dict[tuple[str, str], list[Row]] = defaultdict(list)
    for run in tables["coverage"].iter_rows(named=True):
        coverage_groups[(run["family_id"], run["sample_id"])].append(run)
    if coverage_groups.keys() != {
        key for key, row in rows.items() if row["availability"] == "present"
    }:
        raise ValueError("Coverage population differs from present family cells")
    for key, row in rows.items():
        family = families[key[0]]
        if any(row[name] != family[name] for name in ("contig", "start0", "end0")):
            raise ValueError("Family coordinates disagree with frozen catalog")
        if row["body_length"] != cast(int, family["end0"]) - cast(int, family["start0"]):
            raise ValueError("Incorrect geometric body length")
        if row["availability"] == "missing_contig":
            if (
                row["support"] != "missing"
                or row["reason"] != "missing_contig"
                or any(row[name] is not None for name in _MEASURED)
            ):
                raise ValueError("Invalid missing-contig null contract")
            continue
        if row["availability"] != "present" or any(row[name] is None for name in _MEASURED):
            raise ValueError("Invalid present-cell availability or nulls")
        _verify_mask_arithmetic(row)
        _verify_coverage(row, family, coverage_groups[key])
        _verify_support(manifest, row)


def _verify_assessments(
    catalog_tables: Tables, evidence: list[Row], assessments: list[Row]
) -> None:
    states = {(row["family_id"], row["sample_id"]): row for row in evidence}
    strands: dict[str, set[str]] = defaultdict(set)
    for event in catalog_tables["events"].iter_rows(named=True):
        strands[cast(str, event["family_id"])].add(cast(str, event["strand"]))
    expected = {
        (event["event_id"], sample_id)
        for event in catalog_tables["events"].iter_rows(named=True)
        for family_id, sample_id in states
        if event["family_id"] == family_id
    }
    rows = {(row["event_id"], row["sample_id"]): row for row in assessments}
    if rows.keys() != expected:
        raise ValueError("Incomplete or surplus event assessment cells")
    for row in rows.values():
        state = states[(row["family_id"], row["sample_id"])]
        family_strands = strands[cast(str, row["family_id"])]
        wanted = {
            "availability": state["availability"],
            "support": state["support"],
            "reason": state["reason"],
            "attribution_status": "pooled_unstranded_null_strand_channels",
            "strand_specific_channels": None,
            "transcript_donor": None,
            "transcript_acceptor": None,
            "annotation_context": "exon_overlap_antisense_and_alternative_ends_unassessed",
            "opposite_strand_ambiguity": len(family_strands - {"."}) > 1
            or ("." in family_strands and len(family_strands) > 1),
            "shared_endpoints": len(family_strands) > 1,
        }
        if any(row[key] != value for key, value in wanted.items()):
            raise ValueError("Assessment state or unassessed-attribution mismatch")


def read_measurements(
    directory: Path, *, expected_id: str | None = None
) -> tuple[MeasurementManifest, Tables]:
    """Verify a measurement bundle using only its frozen inputs and typed tables."""
    names = {"manifest.json", "catalog", *(f"{name}.parquet" for name in MEASUREMENT_TABLES)}
    if (
        directory.is_symlink()
        or not directory.is_dir()
        or {path.name for path in directory.iterdir()} != names
    ):
        raise ValueError("Unexpected measurement bundle contents")
    manifest_path = directory / "manifest.json"
    if manifest_path.is_symlink() or not manifest_path.is_file():
        raise ValueError("Invalid measurement manifest")
    manifest = MeasurementManifest.model_validate_json(manifest_path.read_bytes())
    if measurement_identity(manifest) != manifest.measurement_id:
        raise ValueError("Measurement identity mismatch")
    catalog_dir = directory / "catalog"
    if set(manifest.catalog_files) != {
        "manifest.json",
        "events.parquet",
        "associations.parquet",
        "support.parquet",
        "audit.parquet",
    }:
        raise ValueError("Unexpected frozen catalog receipts")
    for name, sha256 in manifest.catalog_files.items():
        path = catalog_dir / name
        if path.is_symlink() or not path.is_file() or compute_file_sha256(path) != sha256:
            raise ValueError("Frozen catalog snapshot hash mismatch")
    catalog_manifest, catalog_tables = read_catalog(catalog_dir)
    if catalog_manifest.catalog_id != manifest.expected_catalog_id:
        raise ValueError("Frozen catalog snapshot does not match measurement pin")
    manifest.inputs.validate_against_catalog(catalog_manifest.inputs)
    tables = {name: _load(directory, name, manifest.tables[name]) for name in MEASUREMENT_TABLES}
    _verify_samples(manifest, tables)
    _verify_audit(manifest, tables)
    families = _expected_families(manifest, catalog_tables)
    _verify_evidence(manifest, tables, families)
    _verify_assessments(
        catalog_tables,
        tables["evidence"].to_dicts(),
        tables["assessments"].to_dicts(),
    )
    if expected_id is not None and manifest.measurement_id != expected_id:
        raise ValueError("Measurement ID does not match caller's trusted identity")
    return manifest, tables
