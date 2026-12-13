"""Typed frozen-catalog tables, identities, and independent offline validation."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Annotated, Literal, Self, cast

import polars as pl
from pydantic import Field, model_validator

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery_contract import (
    Contract,
    Digest,
    DiscoveryPlan,
    Identifier,
    canonical_hash,
    event_keys,
)

type Row = dict[str, object]
type Tables = dict[str, pl.DataFrame]
LOCUS: dict[str, type[pl.DataType]] = {
    "event_id": pl.String,
    "family_id": pl.String,
    "contig": pl.String,
    "start0": pl.Int64,
    "end0": pl.Int64,
    "strand": pl.String,
}
SCHEMAS: dict[str, dict[str, type[pl.DataType]]] = {
    "events": {
        **LOCUS,
        "annotated": pl.Boolean,
        "alignment_discovered": pl.Boolean,
        "annotation_match": pl.String,
    },
    "associations": {
        "event_id": pl.String,
        "annotation_release": pl.String,
        "gene_id": pl.String,
        "transcript_id": pl.String,
        "relation": pl.String,
    },
    "support": {
        "event_id": pl.String,
        "sample_id": pl.String,
        "raw": pl.Int64,
        "passing": pl.Int64,
        "short_anchor": pl.Int64,
    },
    "audit": {
        **LOCUS,
        "raw": pl.Int64,
        "passing": pl.Int64,
        "supporting_specimens": pl.Int64,
        "selection": pl.String,
    },
}
ORDER = {
    "events": ["event_id"],
    "associations": ["event_id", "gene_id", "transcript_id"],
    "support": ["event_id", "sample_id"],
    "audit": ["event_id"],
}
type Count = Annotated[int, Field(ge=0)]


class TableReceipt(Contract):
    sha256: Digest
    logical_sha256: Digest
    rows: Count


class Executable(Contract):
    package_version: Identifier
    git_commit: Annotated[str, Field(pattern="^[0-9a-f]{40}$")] | None
    dirty: bool | None
    lock_sha256: Digest
    source_sha256: Digest


class CatalogManifest(Contract):
    product: Literal["idiffir-discovery"]
    schema_version: Literal["1.0.0"]
    coordinate_system: Literal["0-based-half-open"]
    policy_id: Digest
    count_unit: Literal["alignment_record"]
    inputs: DiscoveryPlan
    executable: Executable
    scanned_contigs: dict[str, dict[str, Literal["name_and_length", "verified_m5"]]]
    bam_contig_names: dict[str, dict[str, str]]
    annotation_contigs: dict[str, str]
    record_audit: dict[str, dict[str, Count]]
    annotation_audit: dict[str, Count]
    tables: dict[str, TableReceipt]
    catalog_id: Digest

    @model_validator(mode="after")
    def _populations(self) -> Self:
        samples = self.inputs.discovery_samples()
        ids = {s.sample_id for s in samples}
        if len(samples) != len(self.inputs.samples) or set(self.tables) != set(SCHEMAS):
            raise ValueError("Unexpected product population or tables")
        if ids != self.scanned_contigs.keys() or ids != self.record_audit.keys():
            raise ValueError("Incomplete scan receipts")
        if ids != self.bam_contig_names.keys():
            raise ValueError("Incomplete native BAM contig names")
        aliases = self.inputs.reference.aliases()
        for sid, names in self.bam_contig_names.items():
            if names.keys() != self.scanned_contigs[sid].keys() or any(
                source not in aliases or aliases[source].id != canonical
                for canonical, source in names.items()
            ):
                raise ValueError("Unresolved BAM contig spelling")
        if any(
            src not in aliases or aliases[src].id != canon
            for src, canon in self.annotation_contigs.items()
        ):
            raise ValueError("Unresolved annotation contig spelling")
        if self.policy_id != self.inputs.policy.identity():
            raise ValueError("Discovery policy identity mismatch")
        self._validate_audits()
        return self

    def _validate_audits(self) -> None:
        allowed = {
            "eligible",
            "unmapped",
            "secondary",
            "supplementary",
            "duplicate",
            "qc_failed",
            "mapping_quality",
            "unverified_unique",
        }
        if self.inputs.policy.strand == "xs":
            allowed.add("invalid_xs")
        if any(set(reasons) - allowed for reasons in self.record_audit.values()):
            raise ValueError("Invalid alignment rejection category")
        if set(self.annotation_audit) - {
            "eligible_transcript",
            "fewer_than_two_exons",
            "overlapping_exons",
            "exon_without_transcript",
            "unresolved_gene_parent",
        }:
            raise ValueError("Invalid annotation audit category")
        if self.inputs.annotation is None and (self.annotation_audit or self.annotation_contigs):
            raise ValueError("Annotation audit without annotation input")


def logical_digest(frame: pl.DataFrame) -> str:
    return canonical_hash([frame.columns, frame.rows()])


def catalog_identity(manifest: CatalogManifest) -> str:
    record = manifest.model_dump(mode="json", exclude={"catalog_id", "tables"})
    record["tables"] = {name: r.logical_sha256 for name, r in manifest.tables.items()}
    return canonical_hash(record)


def _load_table(root: Path, name: str, receipt: TableReceipt) -> pl.DataFrame:
    path = root / f"{name}.parquet"
    if path.is_symlink() or not path.is_file() or compute_file_sha256(path) != receipt.sha256:
        raise ValueError(f"{name}: missing file or hash mismatch")
    frame = pl.read_parquet(path)
    if frame.schema != pl.Schema(SCHEMAS[name]) or frame.height != receipt.rows:
        raise ValueError(f"{name}: schema or row count mismatch")
    required = frame.drop("gene_id") if name == "associations" else frame
    if frame.columns != list(SCHEMAS[name]) or any(required.null_count().row(0)):
        raise ValueError(f"{name}: invalid columns/nulls")
    if logical_digest(frame) != receipt.logical_sha256:
        raise ValueError(f"{name}: logical digest mismatch")
    keys = ORDER[name]
    if frame.select(keys).is_duplicated().any() or not frame.equals(frame.sort(keys)):
        raise ValueError(f"{name}: duplicate keys or wrong order")
    return frame


def _audit_loci(manifest: CatalogManifest, tables: Tables) -> dict[str, dict[str, object]]:
    ref = manifest.inputs.reference
    contigs = {c.id: c for c in ref.contigs}
    candidates = {}
    for row in tables["audit"].iter_rows(named=True):
        contig = contigs.get(row["contig"])
        start, end, strand = row["start0"], row["end0"], row["strand"]
        if not contig or not (0 <= start < end <= contig.length) or strand not in {"+", "-", "."}:
            raise ValueError("Invalid candidate coordinates")
        ids = event_keys(ref.assembly, contig, start, end, strand)
        if ids != (row["event_id"], row["family_id"]):
            raise ValueError("Invalid coordinate identity")
        candidates[row["event_id"]] = row
    return candidates


def _associations(
    manifest: CatalogManifest, tables: Tables, candidates: dict[str, dict[str, object]]
) -> set[str]:
    annotated: set[str] = set()
    annotation = manifest.inputs.annotation
    annotation_contigs = set(manifest.annotation_contigs.values())
    for row in tables["associations"].iter_rows(named=True):
        if (
            annotation is None
            or row["annotation_release"] != annotation.release
            or row["event_id"] not in candidates
            or candidates[row["event_id"]]["contig"] not in annotation_contigs
            or row["relation"] != "transcript_exon_gap"
            or row["gene_id"] is not None
            and not row["gene_id"].strip()
            or not row["transcript_id"].strip()
        ):
            raise ValueError("Invalid transcript association")
        annotated.add(row["event_id"])
    if tables["associations"]["transcript_id"].n_unique() > manifest.annotation_audit.get(
        "eligible_transcript", 0
    ):
        raise ValueError("Too few eligible transcripts for associations")
    return annotated


def _support(
    manifest: CatalogManifest, tables: Tables, candidates: dict[str, dict[str, object]]
) -> tuple[Counter[str], Counter[str], dict[str, set[str]]]:
    raw: Counter[str] = Counter()
    passing: Counter[str] = Counter()
    specimens: dict[str, set[str]] = defaultdict(set)
    # A single alignment has one contig and strand, and can support several
    # disjoint skips. It cannot supply two overlapping skips. Record the raw
    # skip multiplicity at reference boundaries to bound the eligible population.
    boundaries: dict[tuple[str, object, object], Counter[int]] = defaultdict(Counter)
    samples = {s.sample_id: s.specimen_id for s in manifest.inputs.samples}
    for row in tables["support"].iter_rows(named=True):
        key, sid = row["event_id"], row["sample_id"]
        if key not in candidates or sid not in samples:
            raise ValueError("Invalid support foreign key")
        if candidates[key]["contig"] not in manifest.scanned_contigs[sid]:
            raise ValueError("Support outside scanned contigs")
        n, p = row["raw"], row["passing"]
        allowed_strands = {"."} if manifest.inputs.policy.strand == "unstranded" else {"+", "-"}
        if candidates[key]["strand"] not in allowed_strands:
            raise ValueError("Supported candidate strand contradicts alignment policy")
        if n > manifest.record_audit[sid].get("eligible", 0):
            raise ValueError("Locus support exceeds eligible alignment count")
        if n <= 0 or not 0 <= p <= n or row["short_anchor"] != n - p:
            raise ValueError("Invalid support arithmetic")
        locus = candidates[key]
        delta = boundaries[(sid, locus["contig"], locus["strand"])]
        delta[cast(int, locus["start0"])] += n
        delta[cast(int, locus["end0"])] -= n
        raw[key] += n
        passing[key] += p
        if p:
            specimens[key].add(samples[sid])
    _check_record_budget(manifest, boundaries)
    return raw, passing, specimens


def _check_record_budget(
    manifest: CatalogManifest, boundaries: dict[tuple[str, object, object], Counter[int]]
) -> None:
    minimum: Counter[str] = Counter()
    for (sample_id, _, _), delta in boundaries.items():
        active = peak = 0
        for position in sorted(delta):
            active += delta[position]
            peak = max(peak, active)
        minimum[sample_id] += peak
    if any(n > manifest.record_audit[sid].get("eligible", 0) for sid, n in minimum.items()):
        raise ValueError("Joint locus support exceeds eligible alignment count")


def _verify_rows(manifest: CatalogManifest, tables: Tables) -> None:
    candidates = _audit_loci(manifest, tables)
    annotated = _associations(manifest, tables, candidates)
    annotated_families = {candidates[k]["family_id"] for k in annotated}
    raw, passing, specimens = _support(manifest, tables, candidates)
    policy = manifest.inputs.policy
    events = {r["event_id"]: r for r in tables["events"].iter_rows(named=True)}
    expected_ids = set()
    for key, row in candidates.items():
        n, p, ns = raw[key], passing[key], len(specimens.get(key, ()))
        if (row["raw"], row["passing"], row["supporting_specimens"]) != (n, p, ns):
            raise ValueError("Audit counts disagree with support")
        qualified = p >= policy.min_observations and ns >= policy.min_specimens
        ann = key in annotated
        if not ann and n == 0:
            raise ValueError("Candidate has no source")
        selection = (
            "admitted"
            if ann or qualified
            else (
                "insufficient_observations"
                if p < policy.min_observations
                else "insufficient_specimens"
            )
        )
        if row["selection"] != selection:
            raise ValueError("Invalid selection reason")
        if not (ann or qualified):
            continue
        expected_ids.add(key)
        match = (
            "not_assessed"
            if manifest.inputs.annotation is None
            else (
                "exact"
                if ann
                else "coordinate_only"
                if row["family_id"] in annotated_families
                else "absent_from_release"
            )
        )
        expected = {k: row[k] for k in LOCUS}
        expected.update(annotated=ann, alignment_discovered=qualified, annotation_match=match)
        if events.get(key) != expected:
            raise ValueError("Event disagrees with independent admission/provenance checks")
    if set(events) != expected_ids:
        raise ValueError("Incomplete or surplus admitted events")


def read_catalog(directory: Path) -> tuple[CatalogManifest, Tables]:
    """Read and verify a complete v1 bundle without consulting producer state."""
    names = {"manifest.json", *(f"{name}.parquet" for name in SCHEMAS)}
    if directory.is_symlink() or {p.name for p in directory.iterdir()} != names:
        raise ValueError("Unexpected catalog bundle contents")
    meta = directory / "manifest.json"
    if meta.is_symlink() or not meta.is_file():
        raise ValueError("Invalid manifest")
    manifest = CatalogManifest.model_validate_json(meta.read_bytes())
    if catalog_identity(manifest) != manifest.catalog_id:
        raise ValueError("Catalog identity mismatch")
    tables = {n: _load_table(directory, n, r) for n, r in manifest.tables.items()}
    _verify_rows(manifest, tables)
    return manifest, tables
