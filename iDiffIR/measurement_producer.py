"""Build a frozen-catalog, read-level cohort measurement bundle."""

from __future__ import annotations

import json
import shutil
import subprocess
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import cast

import polars as pl

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery import _publish
from iDiffIR.discovery_catalog import TableReceipt, read_catalog
from iDiffIR.discovery_contract import canonical_hash
from iDiffIR.discovery_scan import verify_fasta
from iDiffIR.measurement_contract import (
    MEASUREMENT_KEYS,
    MEASUREMENT_SCHEMAS,
    MeasurementExecutable,
    MeasurementManifest,
    MeasurementPlan,
    Row,
    SourceDigest,
    Tables,
    logical_digest,
    measurement_identity,
)
from iDiffIR.measurement_scan import Family, FamilyAccumulator, OperationReceipt, sweep_sample


def _measured_digest(path: Path, operations: OperationReceipt) -> str:
    value = compute_file_sha256(path)
    operations.digest()
    return value


def _copy_verified(
    root: Path,
    declared: str,
    expected: str,
    target: Path,
    operations: OperationReceipt | None = None,
) -> str:
    source = root / declared
    actual = (
        _measured_digest(source, operations)
        if operations is not None
        else compute_file_sha256(source)
    )
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {source}")
    shutil.copyfile(source, target)
    copied = (
        _measured_digest(target, operations)
        if operations is not None
        else compute_file_sha256(target)
    )
    if copied != expected:
        raise ValueError(f"Input changed during snapshot for {source}")
    return target.name


def _snapshot(
    plan: MeasurementPlan,
    request_root: Path,
    scratch: Path,
    operations: dict[str, OperationReceipt],
) -> MeasurementPlan:
    fasta = _copy_verified(
        request_root, plan.reference.fasta, plan.reference.fasta_sha256, scratch / "reference.fa"
    )
    samples = []
    for index, sample in enumerate(plan.samples):
        bam = _copy_verified(
            request_root,
            sample.bam,
            sample.bam_sha256,
            scratch / f"{index}.bam",
            operations[sample.sample_id],
        )
        index_name = _copy_verified(
            request_root,
            sample.index,
            sample.index_sha256,
            scratch / f"{index}.index",
            operations[sample.sample_id],
        )
        samples.append(sample.model_copy(update={"bam": bam, "index": index_name}))
    return plan.model_copy(
        update={
            "reference": plan.reference.model_copy(update={"fasta": fasta}),
            "samples": tuple(samples),
        }
    )


def _executable() -> MeasurementExecutable:
    package = Path(__file__).parent
    root = package.parent
    paths = sorted(
        {
            *package.glob("measurement*.py"),
            package / "annotation.py",
            package / "BamfileIO.py",
            package / "discovery.py",
            package / "discovery_catalog.py",
            package / "discovery_contract.py",
            package / "discovery_scan.py",
            root / "scripts" / "measure.py",
        }
    )
    sources = tuple(
        SourceDigest(path=str(path.relative_to(root)), sha256=compute_file_sha256(path))
        for path in paths
    )
    source_sha = canonical_hash([(source.path, source.sha256) for source in sources])
    packaged = package / "_build_provenance.json"
    if packaged.is_file():
        values = json.loads(packaged.read_bytes())
    else:
        values = {
            "lock_sha256": compute_file_sha256(root / "uv.lock"),
            "git_commit": None,
            "dirty": None,
        }
        if (root / ".git").exists():

            def git(*args: str) -> str:
                return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()

            values.update(
                git_commit=git("rev-parse", "HEAD"),
                dirty=bool(
                    git(
                        "status",
                        "--porcelain",
                        "--",
                        "iDiffIR",
                        "scripts",
                        "hatch_build.py",
                        "pyproject.toml",
                        "uv.lock",
                    )
                ),
            )
    return MeasurementExecutable(
        **values,
        package_version=version("iDiffIR"),
        sources=sources,
        source_sha256=source_sha,
    )


def _families(catalog_tables: Tables) -> tuple[Family, ...]:
    by_id: dict[str, Family] = {}
    for event in catalog_tables["events"].iter_rows(named=True):
        family = Family(event["family_id"], event["contig"], event["start0"], event["end0"])
        if by_id.setdefault(family.family_id, family) != family:
            raise ValueError("Catalog family coordinate disagreement")
    return tuple(
        sorted(
            by_id.values(), key=lambda item: (item.contig, item.start0, item.end0, item.family_id)
        )
    )


def _state(row: Row, minimum: int) -> tuple[str, str, str, str | None]:
    if row["channel_mask_counts"] is None:
        return "missing_contig", "missing", "missing_contig", None
    observed_zero = not any(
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
    if observed_zero:
        return "present", "observed_zero", "observed_zero", "insufficient"
    if cast(int, row["informative_records"]) < minimum:
        return "present", "insufficient", "below_min_informative_records", "insufficient"
    return "present", "sufficient", "adequate", "sufficient"


def _complete_cells(
    families: tuple[Family, ...],
    sample_id: str,
    contig_evidence: dict[str, str],
    rows: list[Row],
    runs: list[Row],
    minimum: int,
) -> tuple[list[Row], list[Row]]:
    measured = {row["family_id"]: row for row in rows}
    run_keys = {row["family_id"] for row in runs}
    completed: list[Row] = []
    completed_runs = list(runs)
    for family in families:
        row = measured.get(family.family_id)
        if family.contig not in contig_evidence:
            row = {
                "family_id": family.family_id,
                "contig": family.contig,
                "start0": family.start0,
                "end0": family.end0,
                **{
                    name: None
                    for name in (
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
                },
                "body_length": family.end0 - family.start0,
            }
        elif row is None:
            row, zero_runs = FamilyAccumulator(family).finish()
            for zero_run in zero_runs:
                zero_run["sample_id"] = sample_id
            completed_runs.extend(zero_runs)
        elif family.family_id not in run_keys:
            raise ValueError("Measured family lacks complete depth runs")
        availability, support, reason, adequacy = _state(row, minimum)
        row.update(
            sample_id=sample_id,
            availability=availability,
            support=support,
            adequacy=adequacy,
            reason=reason,
        )
        completed.append(row)
    return completed, completed_runs


def _assessments(catalog_tables: Tables, evidence: list[Row]) -> list[Row]:
    states = {(row["family_id"], row["sample_id"]): row for row in evidence}
    strands: dict[str, set[str]] = {}
    for event in catalog_tables["events"].iter_rows(named=True):
        event_family_id = cast(str, event["family_id"])
        strands.setdefault(event_family_id, set()).add(cast(str, event["strand"]))
    rows: list[Row] = []
    for event in catalog_tables["events"].iter_rows(named=True):
        for (family_id, sample_id), state in states.items():
            if family_id != cast(str, event["family_id"]):
                continue
            rows.append(
                {
                    "event_id": event["event_id"],
                    "family_id": family_id,
                    "sample_id": sample_id,
                    "availability": state["availability"],
                    "support": state["support"],
                    "adequacy": state["adequacy"],
                    "reason": state["reason"],
                    "attribution_status": "pooled_unstranded_null_strand_channels",
                    "strand_specific_channels": None,
                    "transcript_donor": None,
                    "transcript_acceptor": None,
                    "annotation_context": "exon_overlap_antisense_and_alternative_ends_unassessed",
                    "opposite_strand_ambiguity": {"+", "-"} <= strands[cast(str, family_id)],
                    "shared_endpoints": any(
                        other["event_id"] != event["event_id"]
                        and other["contig"] == event["contig"]
                        and (other["start0"] == event["start0"] or other["end0"] == event["end0"])
                        for other in catalog_tables["events"].iter_rows(named=True)
                    ),
                }
            )
    return rows


def _frames(rows: dict[str, list[Row]]) -> Tables:
    return {
        name: pl.DataFrame(rows[name], schema=MEASUREMENT_SCHEMAS[name]).sort(
            MEASUREMENT_KEYS[name]
        )
        for name in MEASUREMENT_SCHEMAS
    }


def _copy_catalog(source: Path, stage: Path, expected_id: str) -> dict[str, str]:
    destination = stage / "catalog"
    destination.mkdir()
    names = [
        "manifest.json",
        "events.parquet",
        "associations.parquet",
        "support.parquet",
        "audit.parquet",
    ]
    receipts: dict[str, str] = {}
    for name in names:
        shutil.copyfile(source / name, destination / name)
        receipts[name] = compute_file_sha256(destination / name)
    copied, _ = read_catalog(destination)
    if copied.catalog_id != expected_id:
        raise ValueError("Frozen catalog snapshot identity mismatch")
    return receipts


def build_measurements(request: Path, catalog: Path, target: Path) -> MeasurementManifest:
    """Measure all admitted families and atomically publish an independently readable bundle."""
    plan = MeasurementPlan.model_validate_json(request.read_bytes()).normalized()
    catalog_manifest, catalog_tables = read_catalog(catalog)
    if catalog_manifest.catalog_id != plan.expected_catalog_id:
        raise ValueError("Frozen catalog ID does not match caller pin")
    plan.validate_against_catalog(catalog_manifest.inputs)
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Output already exists: {target}")
    families = _families(catalog_tables)
    rows: dict[str, list[Row]] = {name: [] for name in MEASUREMENT_SCHEMAS}
    with TemporaryDirectory(prefix="idiffir-measurement-inputs-") as tmp:
        scratch = Path(tmp)
        operations = {sample.sample_id: OperationReceipt() for sample in plan.samples}
        snapshot = _snapshot(plan, request.parent, scratch, operations)
        md5s = verify_fasta(snapshot.reference, scratch)
        for declared, sample in zip(plan.samples, snapshot.samples, strict=True):
            sweep = sweep_sample(
                snapshot, sample, scratch, families, md5s, operations[sample.sample_id]
            )
            sweep.sample_row.update(bam=declared.bam, index=declared.index)
            evidence, coverage = _complete_cells(
                families,
                sample.sample_id,
                json.loads(cast(str, sweep.sample_row["contig_evidence_json"])),
                sweep.evidence,
                sweep.coverage,
                plan.policy.min_informative_records,
            )
            rows["samples"].append(sweep.sample_row)
            rows["audit"].append(sweep.audit_row)
            rows["evidence"].extend(evidence)
            rows["coverage"].extend(coverage)
    rows["assessments"] = _assessments(catalog_tables, rows["evidence"])
    tables = _frames(rows)
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".idiffir-measurement-", dir=target.parent) as temp:
        stage = Path(temp)
        catalog_files = _copy_catalog(catalog, stage, plan.expected_catalog_id)
        receipts = {}
        for name, frame in tables.items():
            path = stage / f"{name}.parquet"
            frame.write_parquet(path)
            receipts[name] = TableReceipt(
                sha256=compute_file_sha256(path),
                logical_sha256=logical_digest(frame),
                rows=frame.height,
            )
        manifest = MeasurementManifest(
            product="idiffir-measurement",
            schema_version="1.0.0",
            coordinate_system="0-based-half-open",
            count_unit="alignment_record",
            depth_unit="read_base",
            expected_catalog_id=plan.expected_catalog_id,
            inputs=plan,
            policy_id=plan.policy.identity(),
            executable=_executable(),
            catalog_files=catalog_files,
            tables=receipts,
            measurement_id="0" * 64,
        )
        manifest = manifest.model_copy(update={"measurement_id": measurement_identity(manifest)})
        (stage / "manifest.json").write_text(
            manifest.model_dump_json(indent=2) + "\n", encoding="utf-8"
        )
        from iDiffIR.measurement_bundle import read_measurements

        read_measurements(stage)
        _publish(stage, target)
    return manifest
