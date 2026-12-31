"""Independent offline reader and scientific consistency verifier for measurements."""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from itertools import combinations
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
    validate_source_inventory,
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
    "covered_bases",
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


def _unique_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, item in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = item
    return result


def _json_map(value: object, label: str) -> dict[str, str]:
    if not isinstance(value, str):
        raise ValueError(f"{label}: expected canonical JSON object")
    parsed = json.loads(value, object_pairs_hook=_unique_pairs)
    if not isinstance(parsed, dict):
        raise ValueError(f"{label}: expected JSON object")
    result: dict[str, str] = {}
    for key, item in parsed.items():
        if not isinstance(key, str) or not key:
            raise ValueError(f"{label}: invalid key")
        if not isinstance(item, str):
            raise ValueError(f"{label}: nonscalar metadata value")
        result[key] = item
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
            or item[0] & (RAW | PASSING)
            and item[0] & (BODY | LEFT | RIGHT | SPAN | DELETION)
            or item[0] & COMPLETE_DELETE
            and item[0] & (RAW | PASSING | BODY | LEFT | RIGHT | SPAN)
            or item[0] & SPAN
            and item[0] & DELETION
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
        evidence = _json_map(row["contig_evidence_json"], "contig evidence")
        names = _json_map(row["bam_contig_names_json"], "native BAM contig names")
        aliases = manifest.inputs.reference.aliases()
        if set(evidence) != set(names) or any(
            level not in {"name_and_length", "verified_m5"} for level in evidence.values()
        ):
            raise ValueError("Invalid sample contig evidence")
        if any(
            canonical not in {contig.id for contig in manifest.inputs.reference.contigs}
            or source not in aliases
            or aliases[source].id != canonical
            for canonical, source in names.items()
        ):
            raise ValueError("Invalid native BAM contig names")


def _audit_map(value: object, label: str) -> dict[str, int]:
    if not isinstance(value, str):
        raise ValueError("Invalid per-contig audit")
    pairs = json.loads(value)
    if not isinstance(pairs, list):
        raise ValueError("Invalid per-contig audit")
    result: dict[str, int] = {}
    for pair in pairs:
        if not isinstance(pair, list) or len(pair) != 2 or not isinstance(pair[0], str):
            raise ValueError("Invalid per-contig audit entry")
        contig, count = pair
        if contig in result:
            raise ValueError(f"Duplicate per-contig key in {label}")
        if type(count) is not int or count < 0:
            raise ValueError("Invalid per-contig counts")
        result[contig] = count
    if pairs != sorted(pairs):
        raise ValueError("Noncanonical per-contig audit")
    return result


def _verify_audit(
    manifest: MeasurementManifest, tables: Tables
) -> dict[str, dict[str, dict[str, int]]]:
    expected = {sample.sample_id for sample in manifest.inputs.samples}
    rows = {row["sample_id"]: row for row in tables["audit"].iter_rows(named=True)}
    if rows.keys() != expected:
        raise ValueError("Incomplete audit population")
    sample_rows = {row["sample_id"]: row for row in tables["samples"].iter_rows(named=True)}
    result: dict[str, dict[str, dict[str, int]]] = {}
    for row in rows.values():
        count_fields = (
            "total_records",
            "eligible",
            *_EXCLUSIONS,
            "sequential_records",
            "indexed_records",
            "whole_file_hashes",
            "file_opens",
        )
        if any(type(row[name]) is not int or row[name] < 0 for name in count_fields):
            raise ValueError("Negative or noninteger audit count")
        if row["total_records"] != row["eligible"] + sum(row[name] for name in _EXCLUSIONS):
            raise ValueError("Eligibility budget does not reconcile")
        if row["sequential_records"] != row["total_records"] or row["indexed_records"] != (
            row["total_records"] - row["unmapped"]
        ):
            raise ValueError("Sequential/indexed record receipt mismatch")
        record_map = _audit_map(row["contig_record_counts"], "mapped records")
        eligible_map = _audit_map(row["contig_eligible_counts"], "eligible records")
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
        sample_id = cast(str, row["sample_id"])
        metadata = _json_map(sample_rows[sample_id]["contig_evidence_json"], "contig evidence")
        if set(record_map) - metadata.keys() or set(eligible_map) - metadata.keys():
            raise ValueError("Audit contig absent from sample metadata")
        result[sample_id] = {"records": record_map, "eligible": eligible_map}
    return result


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


def _verify_mask_arithmetic(row: Row) -> list[tuple[int, int]]:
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
    return masks


def _verify_coverage(row: Row, family: Row, runs: list[Row], body_records: int) -> None:
    position = cast(int, family["start0"])
    aligned = effective = 0
    previous_depth: int | None = None
    for run in runs:
        if (
            type(run["start0"]) is not int
            or type(run["end0"]) is not int
            or type(run["depth"]) is not int
        ):
            raise ValueError("Coverage run has noninteger endpoint or depth")
        start = run["start0"]
        end = run["end0"]
        depth = run["depth"]
        if start != position or end <= start or depth < 0:
            raise ValueError("Coverage gap, overlap, or invalid run")
        if depth > body_records or depth < cast(int, row["complete_spans"]):
            raise ValueError("Coverage depth exceeds BODY record support")
        if previous_depth == depth:
            raise ValueError("Noncanonical adjacent coverage runs")
        width = end - start
        aligned += depth * width
        effective += width if depth else 0
        position = end
        previous_depth = depth
    if position != family["end0"]:
        raise ValueError("Coverage does not tile complete body")
    if (
        row["aligned_read_bases"],
        row["covered_bases"],
        row["assessed_bases"],
        row["effective_bases"],
    ) != (aligned, effective, row["body_length"], row["body_length"]):
        raise ValueError("Coverage integral or assessed/effective length mismatch")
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
        ("observed_zero", "observed_zero", "insufficient")
        if zero
        else ("insufficient", "below_min_informative_records", "insufficient")
        if cast(int, row["informative_records"]) < manifest.inputs.policy.min_informative_records
        else ("sufficient", "adequate", "sufficient")
    )
    if (row["support"], row["reason"], row["adequacy"]) != expected:
        raise ValueError("Technical support or adequacy state mismatch")


def _verify_evidence(
    manifest: MeasurementManifest,
    tables: Tables,
    families: dict[str, Row],
    audit: dict[str, dict[str, dict[str, int]]],
) -> None:
    sample_ids = {sample.sample_id for sample in manifest.inputs.samples}
    sample_contigs = {
        cast(str, row["sample_id"]): set(_json_map(row["contig_evidence_json"], "contig evidence"))
        for row in tables["samples"].iter_rows(named=True)
    }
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
        contig_present = family["contig"] in sample_contigs[key[1]]
        if (row["availability"] == "present") != contig_present:
            raise ValueError("Evidence availability contradicts sample contig metadata")
        if row["availability"] == "missing_contig":
            if (
                row["support"] != "missing"
                or row["adequacy"] is not None
                or row["reason"] != "missing_contig"
                or any(row[name] is not None for name in _MEASURED)
            ):
                raise ValueError("Invalid missing-contig null contract")
            continue
        if row["availability"] != "present" or any(row[name] is None for name in _MEASURED):
            raise ValueError("Invalid present-cell availability or nulls")
        _verify_present_cell(manifest, row, family, audit[key[1]], coverage_groups[key])


def _verify_crossing_claims(
    masks: list[tuple[int, int]],
    *,
    start: int,
    end: int,
    anchor: int,
    length: int,
    contig_length: int,
) -> None:
    has_left = any(mask & LEFT for mask, _ in masks)
    has_right = any(mask & RIGHT for mask, _ in masks)
    if has_left and (start - anchor < 0 or start + anchor > contig_length):
        raise ValueError("LEFT crossing exceeds reference flank")
    if has_right and (end - anchor < 0 or end + anchor > contig_length):
        raise ValueError("RIGHT crossing exceeds reference flank")
    if anchor >= length:
        if any(mask & LEFT and not mask & SPAN for mask, _ in masks):
            raise ValueError("Whole-body left crossing lacks span bit")
        if any(mask & RIGHT and not mask & SPAN for mask, _ in masks):
            raise ValueError("Whole-body right crossing lacks span bit")
    if 2 * anchor > length and any(
        mask & LEFT and mask & RIGHT and not mask & SPAN for mask, _ in masks
    ):
        raise ValueError("Overlapping crossing anchors lack span bit")


def _verify_crossing_bounds(
    manifest: MeasurementManifest,
    row: Row,
    family: Row,
    runs: list[Row],
    masks: list[tuple[int, int]],
) -> None:
    policy = manifest.inputs.policy
    length = cast(int, row["body_length"])
    anchor = policy.min_boundary_anchor
    body_anchor = min(anchor, length)
    start = cast(int, family["start0"])
    end = cast(int, family["end0"])
    contig_id = cast(str, family["contig"])
    contig_length = next(
        (contig.length for contig in manifest.inputs.reference.contigs if contig.id == contig_id),
        None,
    )
    if contig_length is None:
        raise ValueError("Family contig absent from reference")
    _verify_crossing_claims(
        masks,
        start=start,
        end=end,
        anchor=anchor,
        length=length,
        contig_length=contig_length,
    )
    breakpoints = sorted(
        {
            start,
            end,
            min(max(start + body_anchor, start), end),
            min(max(end - body_anchor, start), end),
        }
    )
    for segment_start, segment_end in zip(breakpoints, breakpoints[1:], strict=False):
        if segment_start >= segment_end:
            continue
        left_applies = segment_start < start + body_anchor
        right_applies = segment_end > end - body_anchor
        floor = sum(
            count
            for mask, count in masks
            if mask & SPAN or (left_applies and mask & LEFT) or (right_applies and mask & RIGHT)
        )
        for run in runs:
            run_start = cast(int, run["start0"])
            run_end = cast(int, run["end0"])
            if min(segment_end, run_end) <= max(segment_start, run_start):
                continue
            if cast(int, run["depth"]) < floor:
                raise ValueError("Crossing anchor lacks required body depth")
    if row["passing_skips"] and (
        start < policy.min_skip_anchor or end + policy.min_skip_anchor > contig_length
    ):
        raise ValueError("Passing skip lacks reference flank for declared anchors")


def _mandatory_intervals(
    mask: int, start: int, end: int, anchor: int
) -> tuple[tuple[int, int], ...]:
    if mask & SPAN:
        return ((start, end),)
    body_anchor = min(anchor, end - start)
    intervals: list[tuple[int, int]] = []
    if mask & LEFT:
        intervals.append((start, start + body_anchor))
    if mask & RIGHT:
        intervals.append((end - body_anchor, end))
    return tuple(intervals)


def _union_length(intervals: tuple[tuple[int, int], ...]) -> int:
    if not intervals:
        return 0
    total = 0
    ordered = sorted(intervals)
    left, right = ordered[0]
    for next_left, next_right in ordered[1:]:
        if next_left > right:
            total += right - left
            left, right = next_left, next_right
        else:
            right = max(right, next_right)
    return total + right - left


def _verify_mandatory_coverage(
    masks: list[tuple[int, int]], start: int, end: int, anchor: int, aligned: int
) -> None:
    required = sum(
        count * max(1, _union_length(_mandatory_intervals(mask, start, end, anchor)))
        for mask, count in masks
        if mask & BODY
    )
    if aligned < required:
        raise ValueError("Aligned read-bases do not cover mandatory mask intervals")


def _verify_deletion_capacity(
    masks: list[tuple[int, int]],
    runs: list[Row],
    *,
    start: int,
    end: int,
    anchor: int,
    body_records: int,
) -> None:
    groups: Counter[tuple[tuple[int, int], ...]] = Counter()
    for mask, count in masks:
        if mask & BODY and mask & OVERLAP_DELETE:
            groups[_mandatory_intervals(mask, start, end, anchor)] += count
    if not groups:
        return
    boundaries = sorted(
        {start, end, *(value for intervals in groups for pair in intervals for value in pair)}
    )
    entries = list(groups.items())
    for size in range(1, len(entries) + 1):
        for subset in combinations(entries, size):
            required = sum(count for _, count in subset)
            available = 0
            for run in runs:
                run_start = cast(int, run["start0"])
                run_end = cast(int, run["end0"])
                depth = cast(int, run["depth"])
                points = sorted(
                    {run_start, run_end, *(p for p in boundaries if run_start < p < run_end)}
                )
                for left, right in zip(points, points[1:], strict=False):
                    width = right - left
                    if width <= 0:
                        continue
                    eligible = sum(
                        count
                        for intervals, count in subset
                        if not any(a <= left and right <= b for a, b in intervals)
                    )
                    available += width * min(body_records - depth, eligible)
            if available < required:
                raise ValueError("Insufficient capacity for overlapping deletions")


def _verify_present_cell(
    manifest: MeasurementManifest,
    row: Row,
    family: Row,
    audit: dict[str, dict[str, int]],
    runs: list[Row],
) -> None:
    masks = _verify_mask_arithmetic(row)
    contig = cast(str, family["contig"])
    if sum(count for _, count in masks) > audit["eligible"].get(contig, 0):
        raise ValueError("Channel-mask multiplicity exceeds eligible contig records")
    body_records = _channel_count(masks, BODY)
    spans = _channel_count(masks, SPAN)
    deleted_bodies = sum(count for mask, count in masks if mask & BODY and mask & OVERLAP_DELETE)
    length = cast(int, row["body_length"])
    start = cast(int, family["start0"])
    end = cast(int, family["end0"])
    anchor = manifest.inputs.policy.min_boundary_anchor
    aligned = cast(int, row["aligned_read_bases"])
    covered = cast(int, row["covered_bases"])
    if length == 1:
        if any(mask & BODY and not mask & SPAN for mask, _ in masks):
            raise ValueError("One-base BODY requires SPAN")
        if any(mask & OVERLAP_DELETE and not mask & COMPLETE_DELETE for mask, _ in masks):
            raise ValueError("One-base overlapping deletion requires complete deletion")
    if (
        (body_records == 0) != (aligned == 0)
        or aligned < covered
        or aligned > body_records * length - deleted_bodies
        or aligned < spans * length + (body_records - spans)
    ):
        raise ValueError("BODY records and read-base totals do not reconcile")
    _verify_mandatory_coverage(masks, start, end, anchor, aligned)
    _verify_deletion_capacity(
        masks,
        runs,
        start=start,
        end=end,
        anchor=anchor,
        body_records=body_records,
    )
    _verify_coverage(row, family, runs, body_records)
    _verify_crossing_bounds(manifest, row, family, runs, masks)
    _verify_support(manifest, row)


def _verify_assessments(
    catalog_tables: Tables, evidence: list[Row], assessments: list[Row]
) -> None:
    states = {(row["family_id"], row["sample_id"]): row for row in evidence}
    strands: dict[str, set[str]] = defaultdict(set)
    starts: Counter[tuple[str, int]] = Counter()
    ends: Counter[tuple[str, int]] = Counter()
    for event in catalog_tables["events"].iter_rows(named=True):
        strands[cast(str, event["family_id"])].add(cast(str, event["strand"]))
        starts[(cast(str, event["contig"]), cast(int, event["start0"]))] += 1
        ends[(cast(str, event["contig"]), cast(int, event["end0"]))] += 1
    sample_ids = sorted({cast(str, sample_id) for _, sample_id in states})
    expected = {
        (event["event_id"], sample_id)
        for event in catalog_tables["events"].iter_rows(named=True)
        for sample_id in sample_ids
    }
    rows = {(row["event_id"], row["sample_id"]): row for row in assessments}
    if rows.keys() != expected:
        raise ValueError("Incomplete or surplus event assessment cells")
    event_by_id = {
        event["event_id"]: event for event in catalog_tables["events"].iter_rows(named=True)
    }
    for row in rows.values():
        event = event_by_id[row["event_id"]]
        if row["family_id"] != event["family_id"]:
            raise ValueError("Assessment event/family/sample triple mismatch")
        state = states[(row["family_id"], row["sample_id"])]
        family_strands = strands[cast(str, row["family_id"])]
        contig = cast(str, event["contig"])
        shared = (
            starts[(contig, cast(int, event["start0"]))] > 1
            or ends[(contig, cast(int, event["end0"]))] > 1
        )
        wanted = {
            "availability": state["availability"],
            "support": state["support"],
            "adequacy": state["adequacy"],
            "reason": state["reason"],
            "attribution_status": "pooled_unstranded_null_strand_channels",
            "strand_specific_channels": None,
            "transcript_donor": None,
            "transcript_acceptor": None,
            "annotation_context": "exon_overlap_antisense_and_alternative_ends_unassessed",
            "opposite_strand_ambiguity": {"+", "-"} <= family_strands,
            "shared_endpoints": shared,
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
    if validate_source_inventory(manifest.executable.sources) != manifest.executable.source_sha256:
        raise ValueError("Invalid executable source inventory")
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
    audit = _verify_audit(manifest, tables)
    families = _expected_families(manifest, catalog_tables)
    _verify_evidence(manifest, tables, families, audit)
    _verify_assessments(
        catalog_tables,
        tables["evidence"].to_dicts(),
        tables["assessments"].to_dicts(),
    )
    if expected_id is not None and manifest.measurement_id != expected_id:
        raise ValueError("Measurement ID does not match caller's trusted identity")
    return manifest, tables
