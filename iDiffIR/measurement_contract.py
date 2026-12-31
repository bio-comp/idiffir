"""Strict cohort-measurement inputs, product schemas, and stable identity."""

from __future__ import annotations

import re
from collections.abc import Sequence
from pathlib import PurePosixPath
from typing import Annotated, Literal, Self

import polars as pl
from pydantic import Field, model_validator

from iDiffIR.discovery_catalog import Row, TableReceipt, Tables
from iDiffIR.discovery_contract import (
    Contract,
    Digest,
    DiscoveryPlan,
    Library,
    Reference,
    canonical_hash,
)

Count = Annotated[int, Field(ge=0)]
NullableCount = Count | None
REQUIRED_SOURCE_PATHS: tuple[str, ...] = (
    "iDiffIR/BamfileIO.py",
    "iDiffIR/annotation.py",
    "iDiffIR/discovery.py",
    "iDiffIR/discovery_catalog.py",
    "iDiffIR/discovery_contract.py",
    "iDiffIR/discovery_scan.py",
    "iDiffIR/measurement.py",
    "iDiffIR/measurement_bundle.py",
    "iDiffIR/measurement_contract.py",
    "iDiffIR/measurement_producer.py",
    "iDiffIR/measurement_scan.py",
    "scripts/measure.py",
)

MEASUREMENT_TABLES = ("samples", "assessments", "evidence", "coverage", "audit")
MEASUREMENT_KEYS = {
    "samples": ["sample_id"],
    "assessments": ["event_id", "sample_id"],
    "evidence": ["family_id", "sample_id"],
    "coverage": ["family_id", "sample_id", "start0"],
    "audit": ["sample_id"],
}
MEASUREMENT_SCHEMAS: dict[str, dict[str, type[pl.DataType]]] = {
    "samples": {
        "sample_id": pl.String,
        "specimen_id": pl.String,
        "library_id": pl.String,
        "role": pl.String,
        "aligner": pl.String,
        "alignment_provenance": pl.String,
        "alignment_recipe_json": pl.String,
        "bam": pl.String,
        "bam_sha256": pl.String,
        "index": pl.String,
        "index_sha256": pl.String,
        "contig_evidence_json": pl.String,
        "bam_contig_names_json": pl.String,
    },
    "assessments": {
        "event_id": pl.String,
        "family_id": pl.String,
        "sample_id": pl.String,
        "availability": pl.String,
        "support": pl.String,
        "adequacy": pl.String,
        "reason": pl.String,
        "attribution_status": pl.String,
        "strand_specific_channels": pl.Int64,
        "transcript_donor": pl.Int64,
        "transcript_acceptor": pl.Int64,
        "annotation_context": pl.String,
        "opposite_strand_ambiguity": pl.Boolean,
        "shared_endpoints": pl.Boolean,
    },
    "evidence": {
        "family_id": pl.String,
        "sample_id": pl.String,
        "contig": pl.String,
        "start0": pl.Int64,
        "end0": pl.Int64,
        "availability": pl.String,
        "support": pl.String,
        "adequacy": pl.String,
        "reason": pl.String,
        "raw_skips": pl.Int64,
        "passing_skips": pl.Int64,
        "failed_anchor_skips": pl.Int64,
        "left_crossings": pl.Int64,
        "right_crossings": pl.Int64,
        "either_crossing": pl.Int64,
        "both_crossings": pl.Int64,
        "complete_spans": pl.Int64,
        "overlapping_deletions": pl.Int64,
        "complete_deletions": pl.Int64,
        "informative_records": pl.Int64,
        "mixed_evidence": pl.Int64,
        "channel_mask_counts": pl.String,
        "aligned_read_bases": pl.Int64,
        "body_length": pl.Int64,
        "assessed_bases": pl.Int64,
        "effective_bases": pl.Int64,
        "covered_bases": pl.Int64,
        "mean_depth": pl.Float64,
    },
    "coverage": {
        "family_id": pl.String,
        "sample_id": pl.String,
        "start0": pl.Int64,
        "end0": pl.Int64,
        "depth": pl.Int64,
    },
    "audit": {
        "sample_id": pl.String,
        "total_records": pl.Int64,
        "eligible": pl.Int64,
        "unmapped": pl.Int64,
        "secondary": pl.Int64,
        "supplementary": pl.Int64,
        "duplicate": pl.Int64,
        "qc_failed": pl.Int64,
        "mapping_quality": pl.Int64,
        "unverified_unique": pl.Int64,
        "contig_record_counts": pl.String,
        "contig_eligible_counts": pl.String,
        "sequential_records": pl.Int64,
        "indexed_records": pl.Int64,
        "whole_file_hashes": pl.Int64,
        "file_opens": pl.Int64,
    },
}


class MeasurementPolicy(Contract):
    strand: Literal["unstranded"]
    count_unit: Literal["alignment_record"]
    unique_mapping: Literal["nh1"]
    min_mapq: Annotated[int, Field(ge=0, le=254)]
    min_skip_anchor: Annotated[int, Field(gt=0)]
    min_boundary_anchor: Annotated[int, Field(gt=0)]
    min_informative_records: Annotated[int, Field(gt=0)]

    def identity(self) -> str:
        return canonical_hash(["idiffir-measurement-policy-v1", self.model_dump(mode="json")])


class MeasurementPlan(Contract):
    schema_version: Literal["1.0.0"]
    expected_catalog_id: Digest
    reference: Reference
    samples: tuple[Library, ...] = Field(min_length=1)
    policy: MeasurementPolicy

    @model_validator(mode="after")
    def _unique_population(self) -> Self:
        for attr in ("sample_id", "library_id", "bam_sha256"):
            values = [getattr(sample, attr) for sample in self.samples]
            if len(values) != len(set(values)):
                raise ValueError(f"Duplicate {attr} in measurement samples")
        return self

    def normalized(self) -> MeasurementPlan:
        contigs = tuple(
            contig.model_copy(update={"aliases": tuple(sorted(contig.aliases))})
            for contig in sorted(self.reference.contigs, key=lambda item: item.id)
        )
        return self.model_copy(
            update={
                "reference": self.reference.model_copy(update={"contigs": contigs}),
                "samples": tuple(sorted(self.samples, key=lambda sample: sample.sample_id)),
            }
        )

    def validate_against_catalog(self, discovery: DiscoveryPlan) -> None:
        if self.reference != discovery.reference:
            raise ValueError("Measurement reference differs from frozen catalog")
        frozen = {sample.sample_id: sample for sample in discovery.samples}
        discovery_ids = set(frozen)
        discovery_libraries = {sample.library_id for sample in discovery.samples}
        discovery_bams = {sample.bam_sha256 for sample in discovery.samples}
        discovery_specimens = {sample.specimen_id for sample in discovery.samples}
        for sample in self.samples:
            if sample.role == "discovery":
                if frozen.get(sample.sample_id) != sample:
                    raise ValueError("Remapped discovery identity or provenance")
                continue
            if (
                sample.sample_id in discovery_ids
                or sample.library_id in discovery_libraries
                or sample.bam_sha256 in discovery_bams
                or sample.specimen_id in discovery_specimens
            ):
                raise ValueError("Held-out measurement overlaps discovery population")
            recipe = sample.alignment_recipe
            if recipe is not None and not set(recipe.junction_specimens) <= discovery_specimens:
                raise ValueError("Unverified upstream junction contributors")


class SourceDigest(Contract):
    path: str
    sha256: Digest


def validate_source_inventory(sources: Sequence[SourceDigest]) -> str:
    """Require the complete canonical source set and return its aggregate."""
    if not sources:
        raise ValueError("Invalid executable source inventory")
    paths = [source.path for source in sources]
    if paths != sorted(paths) or len(set(paths)) != len(paths):
        raise ValueError("Invalid executable source inventory")
    for path in paths:
        pure = PurePosixPath(path)
        if (
            not path
            or path in {".", ".."}
            or "\x00" in path
            or pure.is_absolute()
            or pure.as_posix() != path
            or {"", ".", ".."} & set(pure.parts)
        ):
            raise ValueError("Invalid executable source inventory")
    if not set(REQUIRED_SOURCE_PATHS) <= set(paths):
        raise ValueError("Invalid executable source inventory")
    for source in sources:
        if re.fullmatch(r"[0-9a-f]{64}", source.sha256) is None:
            raise ValueError("Invalid executable source digest")
    return canonical_hash([(source.path, source.sha256) for source in sources])


class MeasurementExecutable(Contract):
    package_version: str
    git_commit: Annotated[str, Field(pattern="^[0-9a-f]{40}$")] | None
    dirty: bool | None
    lock_sha256: Digest
    sources: tuple[SourceDigest, ...]
    source_sha256: Digest


class MeasurementManifest(Contract):
    product: Literal["idiffir-measurement"]
    schema_version: Literal["1.0.0"]
    coordinate_system: Literal["0-based-half-open"]
    count_unit: Literal["alignment_record"]
    depth_unit: Literal["read_base"]
    expected_catalog_id: Digest
    inputs: MeasurementPlan
    policy_id: Digest
    executable: MeasurementExecutable
    catalog_files: dict[str, Digest]
    tables: dict[str, TableReceipt]
    measurement_id: Digest

    @model_validator(mode="after")
    def _receipts(self) -> Self:
        if self.expected_catalog_id != self.inputs.expected_catalog_id:
            raise ValueError("Catalog pin disagreement")
        if self.policy_id != self.inputs.policy.identity():
            raise ValueError("Measurement policy identity mismatch")
        if set(self.tables) != set(MEASUREMENT_TABLES):
            raise ValueError("Unexpected measurement table population")
        return self


def measurement_identity(manifest: MeasurementManifest) -> str:
    record = manifest.model_dump(mode="json", exclude={"measurement_id", "tables", "catalog_files"})
    record["tables"] = {name: receipt.logical_sha256 for name, receipt in manifest.tables.items()}
    return canonical_hash(record)


def logical_digest(frame: pl.DataFrame) -> str:
    # Work telemetry is physically hashed but deliberately outside logical identity.
    if "whole_file_hashes" in frame.columns and "file_opens" in frame.columns:
        frame = frame.drop(["whole_file_hashes", "file_opens"])
    return canonical_hash([frame.columns, frame.rows()])


def empty_measurement_tables() -> Tables:
    return {name: pl.DataFrame([], schema=MEASUREMENT_SCHEMAS[name]) for name in MEASUREMENT_TABLES}


__all__ = [
    "Count",
    "MEASUREMENT_KEYS",
    "MEASUREMENT_SCHEMAS",
    "MEASUREMENT_TABLES",
    "MeasurementExecutable",
    "MeasurementManifest",
    "MeasurementPlan",
    "MeasurementPolicy",
    "NullableCount",
    "Row",
    "SourceDigest",
    "TableReceipt",
    "Tables",
    "empty_measurement_tables",
    "logical_digest",
    "measurement_identity",
]
