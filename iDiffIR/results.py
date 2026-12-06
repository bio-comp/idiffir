"""Scientific result summaries, legacy text writers, and versioned Parquet/Pydantic artifacts.

Separates all nonvisual result generation from legacy plotting (deleted under
IDIR-D-008). Produces both the historical text tables (``allIntrons.txt``,
``allSEs.txt``, ``allDIR*.txt``, ``dirTable*.tex``) and a versioned,
provenance-bound result-artifact seam (``manifest.json`` + Polars Parquet
tables) suitable for GenomeSpy and Evidiome consumption without duplicating
scientific measurement or inference.
"""

from __future__ import annotations

import platform
from collections.abc import Sequence
from datetime import UTC, datetime
from enum import StrEnum
from pathlib import Path
from typing import Literal

import numpy
import polars as pl
from pydantic import BaseModel, ConfigDict, Field

import iDiffIR
from iDiffIR.annotation import (
    AnnotationCatalog,
    CoordinateSystem,
    ReferenceIdentity,
    compute_file_sha256,
)
from iDiffIR.BamfileIO import BamPreflightSummary, getDepthsFromBamfiles
from iDiffIR.config import EventType, IDiffIRRunConfig
from iDiffIR.IntronModel import ExonModel, IntronModel

ARTIFACT_SCHEMA_VERSION: Literal["1.0.0"] = "1.0.0"
ESTIMATOR_VERSION: str = "historical_v0.4"

_UNASSESSABLE_REASONS: frozenset[str] = frozenset(
    {
        "chrom_not_in_valid_bams",
        "gene_no_introns",
        "gene_no_se_events",
        "zero_condition_expression",
        "invalid_flanking_span",
        "empty_se_span",
        "not_run",
    }
)


class EventStatus(StrEnum):
    """Explicit event assessment state preserving the complete candidate population."""

    TESTED = "tested"
    UNTESTED = "untested"
    UNASSESSABLE = "unassessable"


class TableArtifactRef(BaseModel):
    """Integrity-checked reference to one Parquet table within an artifact bundle."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    filename: str = Field(min_length=1)
    sha256: str = Field(min_length=64, max_length=64)
    row_count: int = Field(ge=0)


class SampleProvenance(BaseModel):
    """Validated metadata and checksum for one input alignment sample."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    sample_id: str = Field(min_length=1)
    factor: str = Field(min_length=1)
    replicate_index: int = Field(ge=1)
    bam_path: str = Field(min_length=1)
    bam_sha256: str = Field(min_length=64, max_length=64)
    mapped_reads: int = Field(ge=1)
    library_norm_factor: float = Field(gt=0.0)


class PopulationSummary(BaseModel):
    """Complete candidate-event population counts across all assessment states."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    total_events: int = Field(ge=0)
    tested: int = Field(ge=0)
    untested: int = Field(ge=0)
    unassessable: int = Field(ge=0)
    significant: int = Field(ge=0)


class RunParametersSnapshot(BaseModel):
    """Immutable snapshot of execution parameters recorded in the artifact manifest."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    factorlabels: tuple[str, str]
    krange: tuple[int, int]
    coverage: float
    dexp_thresh: float
    procs: int
    fdrlevel: float
    mult_test: str
    event: EventType


class ResultArtifactManifest(BaseModel):
    """Versioned root manifest for iDiffIR's scientific result-artifact seam."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["1.0.0"] = ARTIFACT_SCHEMA_VERSION
    estimator_version: str = ESTIMATOR_VERSION
    idiffir_version: str
    python_version: str
    created_at_utc: str
    event_type: EventType
    coordinate_system: CoordinateSystem = CoordinateSystem.ONE_BASED_CLOSED
    reference: ReferenceIdentity
    annotation_path: str = Field(min_length=1)
    annotation_sha256: str = Field(min_length=64, max_length=64)
    samples: tuple[SampleProvenance, ...]
    parameters: RunParametersSnapshot
    population: PopulationSummary
    events_table: TableArtifactRef
    exons_table: TableArtifactRef
    coverage_table: TableArtifactRef
    junctions_table: TableArtifactRef


IRSummaryBucket = dict[str, set[str]]
IRSummaryPerA = dict[str, IRSummaryBucket]
IRSummaryTable = dict[int | str, IRSummaryPerA | IRSummaryBucket]
SESummaryTable = dict[int | str, IRSummaryBucket]


def _union_len(collections: Sequence[set[str]]) -> int:
    return len(set.union(*collections)) if collections else 0


def _empty_bucket() -> IRSummaryBucket:
    return {"upirs": set(), "downirs": set(), "upgenes": set(), "downgenes": set()}


def summary(
    geneRecords: Sequence[IntronModel],
    aVals: Sequence[int],
    level: float = 0.05,
) -> IRSummaryTable:
    """Summarize significant differential IR events across pseudocount grid ``aVals``."""
    per_a: dict[int, IRSummaryPerA] = {}
    for aidx, a_val in enumerate(aVals):
        novel = _empty_bucket()
        known = _empty_bucket()
        for gene in geneRecords:
            if not gene.IRGTested:
                continue
            min_gene = 1.0
            for idx, qvals in enumerate(gene.IRQvals):
                p_val = gene.IRPvals[idx][aidx]
                if p_val < min_gene:
                    min_gene = p_val
                if qvals[aidx] < level:
                    int_id = f"{gene.gid}_{idx}"
                    fc_val = gene.IRfc[idx]
                    target = known if gene.retained[idx] else novel
                    if fc_val is not None and fc_val > 0:
                        target["upirs"].add(int_id)
                        target["upgenes"].add(gene.gid)
                    else:
                        target["downirs"].add(int_id)
                        target["downgenes"].add(gene.gid)
            gene.minGene = min_gene
        per_a[a_val] = {"novel": novel, "known": known}

    summary_table: IRSummaryTable = {k: v for k, v in per_a.items()}
    summary_table["novel"] = {
        key: set.union(*(per_a[a]["novel"][key] for a in aVals)) if aVals else set()
        for key in ("upgenes", "downgenes", "upirs", "downirs")
    }
    summary_table["known"] = {
        key: set.union(*(per_a[a]["known"][key] for a in aVals)) if aVals else set()
        for key in ("upgenes", "downgenes", "upirs", "downirs")
    }
    return summary_table


def summarySE(
    geneRecords: Sequence[ExonModel],
    aVals: Sequence[int],
    level: float = 0.05,
) -> SESummaryTable:
    """Summarize significant differential SE events across pseudocount grid ``aVals``."""
    summary_table: SESummaryTable = {}
    for aidx, a_val in enumerate(aVals):
        known = _empty_bucket()
        for gene in geneRecords:
            if not gene.SEGTested:
                continue
            min_gene = 1.0
            for idx, qvals in enumerate(gene.SEQvals):
                p_val = gene.SEPvals[idx][aidx]
                if p_val < min_gene:
                    min_gene = p_val
                if qvals[aidx] < level:
                    se_id = f"{gene.gid}_{idx}"
                    fc_val = gene.SEfc[idx]
                    if fc_val is not None and fc_val > 0:
                        known["upirs"].add(se_id)
                        known["upgenes"].add(gene.gid)
                    else:
                        known["downirs"].add(se_id)
                        known["downgenes"].add(gene.gid)
            gene.minGene = min_gene
        summary_table[a_val] = known

    summary_table["known"] = {
        key: set.union(*(summary_table[a][key] for a in aVals)) if aVals else set()
        for key in ("upgenes", "downgenes", "upirs", "downirs")
    }
    return summary_table


def writeAll(
    geneRecords: Sequence[IntronModel],
    aVals: Sequence[int],
    odir: str | Path,
) -> Path:
    """Write legacy ``allIntrons.txt`` table for tested IR events."""
    out_path = Path(odir) / "allIntrons.txt"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    header = "\t".join(
        [
            "geneID",
            "lowExonCoords",
            "intronCoords",
            "highExonCoords",
            "pValue",
            "adjPValue",
            "logFoldChange",
            "intronExp",
            "statistic",
            "bestA",
            "known",
            "IRAratio_1",
            "IRAratio_2",
            "IRRratio_1",
            "IRRratio_2",
            "IRR_ratio_diff",
        ]
    )
    with out_path.open("w", encoding="utf-8") as fout:
        fout.write(header + "\n")
        for gene in geneRecords:
            if not gene.IRGTested:
                continue
            for idx in range(len(gene.introns)):
                if not gene.IRTested[idx]:
                    continue
                stat_vec = gene.IRstat[idx]
                fc_val = gene.IRfc[idx]
                exp_val = gene.IRexp[idx]
                arat1 = gene.IRArat1[idx]
                arat2 = gene.IRArat2[idx]
                rrat1 = gene.IRRrat1[idx]
                rrat2 = gene.IRRrat2[idx]
                if (
                    stat_vec is None
                    or fc_val is None
                    or exp_val is None
                    or arat1 is None
                    or arat2 is None
                    or rrat1 is None
                    or rrat2 is None
                ):
                    continue
                best_idx = int(numpy.argmin(gene.IRPvals[idx]))
                fout.write(
                    f"{gene.gid}\t{gene.exonsR[idx]}\t{gene.intronsR[idx]}\t"
                    f"{gene.exonsR[idx + 1]}\t{min(1.0, min(gene.IRPvals[idx])):f}\t"
                    f"{min(1.0, min(gene.IRQvals[idx])):f}\t{fc_val:f}\t{exp_val:f}\t"
                    f"{stat_vec[best_idx]:f}\t{aVals[best_idx]:d}\t{gene.retained[idx]}\t"
                    f"{arat1:f}\t{arat2:f}\t{rrat1:f}\t{rrat2:f}\t{rrat1 - rrat2:f}\n"
                )
    return out_path


def writeAllSE(
    geneRecords: Sequence[ExonModel],
    aVals: Sequence[int],
    odir: str | Path,
) -> Path:
    """Write legacy ``allSEs.txt`` table for tested exon-skipping events."""
    out_path = Path(odir) / "allSEs.txt"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    header = "\t".join(
        [
            "geneID",
            "lowExonCoords",
            "SECoords",
            "highExonCoords",
            "pValue",
            "adjPValue",
            "logFoldChange",
            "SEExp",
            "statistic",
            "bestA",
        ]
    )
    with out_path.open("w", encoding="utf-8") as fout:
        fout.write(header + "\n")
        for gene in geneRecords:
            if not gene.SEGTested:
                continue
            for idx, event in enumerate(gene.flavorDict.get("SE", [])):
                if not gene.SETested[idx]:
                    continue
                stat_vec = gene.SEstat[idx]
                fc_val = gene.SEfc[idx]
                exp_val = gene.SEexp[idx]
                if stat_vec is None or fc_val is None or exp_val is None:
                    continue
                best_idx = int(numpy.argmin(gene.SEPvals[idx]))
                fout.write(
                    f"{gene.gid}\t{event[0]}\t{event[1]}\t{event[2]}\t"
                    f"{min(1.0, min(gene.SEPvals[idx])):f}\t"
                    f"{min(1.0, min(gene.SEQvals[idx])):f}\t{fc_val:f}\t{exp_val:f}\t"
                    f"{stat_vec[best_idx]:f}\t{aVals[best_idx]:d}\n"
                )
    return out_path


def writeLists(summaryDict: IRSummaryTable, odir: str | Path) -> None:
    """Write legacy gene and differential-IR identifier list files."""
    out_dir = Path(odir)
    out_dir.mkdir(parents=True, exist_ok=True)
    known_raw = summaryDict["known"]
    novel_raw = summaryDict["novel"]
    known: IRSummaryBucket = {k: v for k, v in known_raw.items() if isinstance(v, set)}
    novel: IRSummaryBucket = {k: v for k, v in novel_raw.items() if isinstance(v, set)}
    files = {
        "allDIRGenes.txt": sorted(
            known["upgenes"] | known["downgenes"] | novel["upgenes"] | novel["downgenes"]
        ),
        "upDIRGenes.txt": sorted(known["upgenes"] | novel["upgenes"]),
        "downDIRGenes.txt": sorted(known["downgenes"] | novel["downgenes"]),
        "allDIRs.txt": sorted(
            known["upirs"] | known["downirs"] | novel["upirs"] | novel["downirs"]
        ),
        "upDIRs.txt": sorted(known["upirs"] | novel["upirs"]),
        "downDIRs.txt": sorted(known["downirs"] | novel["downirs"]),
    }
    for filename, entries in files.items():
        (out_dir / filename).write_text(
            "".join(f"{entry}\n" for entry in entries),
            encoding="utf-8",
        )


def fullTexTable(summaryTable: IRSummaryTable, odir: str | Path) -> Path:
    """Write legacy LaTeX summary table ``dirTable.tex`` for IR results."""
    out_path = Path(odir) / "dirTable.tex"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ks = sorted(key for key in summaryTable if isinstance(key, int))

    def _row(prefix: str, field_names: tuple[str, ...]) -> str:
        parts = [prefix]
        k_sets: list[set[str]] = []
        n_sets: list[set[str]] = []
        for key in ks:
            entry = summaryTable[key]
            known_entry = entry["known"]
            novel_entry = entry["novel"]
            assert isinstance(known_entry, dict) and isinstance(novel_entry, dict)
            k_count = sum(len(known_entry[f]) for f in field_names)
            n_count = sum(len(novel_entry[f]) for f in field_names)
            parts.append(f" & {k_count}/{n_count}")
            for fname in field_names:
                k_sets.append(known_entry[fname])
                n_sets.append(novel_entry[fname])
        parts.append(f"& {_union_len(k_sets)}/{_union_len(n_sets)}\\\\\n")
        return "".join(parts)

    lines = [
        _row("& Up", ("upirs",)),
        _row("& Down", ("downirs",)),
        _row("& Tot", ("downirs", "upirs")),
        _row("& Up", ("upgenes",)),
        _row("& Down", ("downgenes",)),
        _row("% Tot", ("downgenes", "upgenes")),
    ]
    out_path.write_text("".join(lines), encoding="utf-8")
    return out_path


def fullTexTableSE(summaryTable: SESummaryTable, odir: str | Path) -> Path:
    """Write legacy LaTeX summary table ``dirTableSE.tex`` for SE results."""
    out_path = Path(odir) / "dirTableSE.tex"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ks = sorted(key for key in summaryTable if isinstance(key, int))

    def _row(prefix: str, field_names: tuple[str, ...]) -> str:
        parts = [prefix]
        sets: list[set[str]] = []
        for key in ks:
            count = sum(len(summaryTable[key][f]) for f in field_names)
            parts.append(f" & {count}")
            for fname in field_names:
                sets.append(summaryTable[key][fname])
        parts.append(f"& {_union_len(sets)}\\\\\n")
        return "".join(parts)

    lines = [
        _row("& Up", ("upirs",)),
        _row("& Down", ("downirs",)),
        _row("& Tot", ("downirs", "upirs")),
    ]
    out_path.write_text("".join(lines), encoding="utf-8")
    return out_path


def _classify_event_status(tested: bool, reason: str) -> EventStatus:
    if tested:
        return EventStatus.TESTED
    if reason in _UNASSESSABLE_REASONS:
        return EventStatus.UNASSESSABLE
    return EventStatus.UNTESTED


def _build_ir_event_rows(
    gene_records: Sequence[IntronModel],
    a_vals: Sequence[int],
    fdr_level: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in gene_records:
        for idx, intron_r in enumerate(gene.intronsR):
            # Historical IntronModel stores intronsR as (left_exon_end+1, right_exon_start).
            # Convert explicitly to exact 1-based closed intron interval [start, end].
            intron_start = intron_r[0]
            intron_end = intron_r[1] - 1
            up_exon = gene.exonsR[idx]
            dn_exon = gene.exonsR[idx + 1]
            is_tested = bool(gene.IRGTested and idx < len(gene.IRTested) and gene.IRTested[idx])
            reason = (
                gene.ir_event_status_reasons[idx]
                if idx < len(gene.ir_event_status_reasons)
                else gene.ir_gene_status_reason
            )
            status = _classify_event_status(is_tested, reason)

            p_val: float | None = None
            adj_p_val: float | None = None
            z_val: float | None = None
            stat_val: float | None = None
            best_a: int | None = None
            fc_val: float | None = None
            exp_val: float | None = None
            significant = False

            if is_tested and gene.IRPvals[idx]:
                best_idx = int(numpy.argmin(gene.IRPvals[idx]))
                p_val = min(1.0, float(min(gene.IRPvals[idx])))
                adj_p_val = min(1.0, float(min(gene.IRQvals[idx])))
                z_val = float(gene.IRZ[idx][best_idx])
                stat_vec = gene.IRstat[idx]
                stat_val = float(stat_vec[best_idx]) if stat_vec is not None else None
                best_a = int(a_vals[best_idx])
                fc_val = gene.IRfc[idx]
                exp_val = gene.IRexp[idx]
                significant = adj_p_val < fdr_level

            arat1 = gene.IRArat1[idx] if idx < len(gene.IRArat1) else None
            arat2 = gene.IRArat2[idx] if idx < len(gene.IRArat2) else None
            rrat1 = gene.IRRrat1[idx] if idx < len(gene.IRRrat1) else None
            rrat2 = gene.IRRrat2[idx] if idx < len(gene.IRRrat2) else None
            rrat_diff = (rrat1 - rrat2) if (rrat1 is not None and rrat2 is not None) else None

            rows.append(
                {
                    "event_id": f"{gene.gid}:IR:{intron_start}-{intron_end}",
                    "gene_id": gene.gid,
                    "chrom": gene.chrom,
                    "strand": gene.strand,
                    "event_type": EventType.IR.value,
                    "event_start": intron_start,
                    "event_end": intron_end,
                    "upstream_exon_start": up_exon[0],
                    "upstream_exon_end": up_exon[1],
                    "downstream_exon_start": dn_exon[0],
                    "downstream_exon_end": dn_exon[1],
                    "known_retained": bool(gene.retained[idx]),
                    "status": status.value,
                    "status_reason": reason,
                    "p_value": p_val,
                    "adj_p_value": adj_p_val,
                    "z_score": z_val,
                    "log2_fold_change": fc_val,
                    "mean_log2_expression": exp_val,
                    "statistic": stat_val,
                    "best_pseudocount_a": best_a,
                    "ira_ratio_f1": arat1,
                    "ira_ratio_f2": arat2,
                    "irr_ratio_f1": rrat1,
                    "irr_ratio_f2": rrat2,
                    "irr_ratio_diff": rrat_diff,
                    "gene_std_error": float(gene.serr) if gene.serr else None,
                    "gene_norm_f1": float(gene.f1Norm),
                    "gene_norm_f2": float(gene.f2Norm),
                    "significant": significant,
                }
            )
    return rows


def _build_se_event_rows(
    gene_records: Sequence[ExonModel],
    a_vals: Sequence[int],
    fdr_level: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in gene_records:
        offset = gene.minpos
        for idx, (left_rel, skipped_rel, right_rel) in enumerate(gene.flavorDict.get("SE", [])):
            event_start = skipped_rel[0] + offset
            event_end = skipped_rel[1] + offset
            is_tested = bool(gene.SEGTested and idx < len(gene.SETested) and gene.SETested[idx])
            reason = (
                gene.se_event_status_reasons[idx]
                if idx < len(gene.se_event_status_reasons)
                else gene.se_gene_status_reason
            )
            status = _classify_event_status(is_tested, reason)

            p_val: float | None = None
            adj_p_val: float | None = None
            z_val: float | None = None
            stat_val: float | None = None
            best_a: int | None = None
            fc_val: float | None = None
            exp_val: float | None = None
            significant = False

            if is_tested and gene.SEPvals[idx]:
                best_idx = int(numpy.argmin(gene.SEPvals[idx]))
                p_val = min(1.0, float(min(gene.SEPvals[idx])))
                adj_p_val = min(1.0, float(min(gene.SEQvals[idx])))
                z_val = float(gene.SEZ[idx][best_idx])
                stat_vec = gene.SEstat[idx]
                stat_val = float(stat_vec[best_idx]) if stat_vec is not None else None
                best_a = int(a_vals[best_idx])
                fc_val = gene.SEfc[idx]
                exp_val = gene.SEexp[idx]
                significant = adj_p_val < fdr_level

            rows.append(
                {
                    "event_id": f"{gene.gid}:SE:{event_start}-{event_end}",
                    "gene_id": gene.gid,
                    "chrom": gene.chrom,
                    "strand": gene.strand,
                    "event_type": EventType.SE.value,
                    "event_start": event_start,
                    "event_end": event_end,
                    "upstream_exon_start": left_rel[0] + offset,
                    "upstream_exon_end": left_rel[1] + offset,
                    "downstream_exon_start": right_rel[0] + offset,
                    "downstream_exon_end": right_rel[1] + offset,
                    "known_retained": False,
                    "status": status.value,
                    "status_reason": reason,
                    "p_value": p_val,
                    "adj_p_value": adj_p_val,
                    "z_score": z_val,
                    "log2_fold_change": fc_val,
                    "mean_log2_expression": exp_val,
                    "statistic": stat_val,
                    "best_pseudocount_a": best_a,
                    "ira_ratio_f1": None,
                    "ira_ratio_f2": None,
                    "irr_ratio_f1": None,
                    "irr_ratio_f2": None,
                    "irr_ratio_diff": None,
                    "gene_std_error": float(gene.serr) if gene.serr else None,
                    "gene_norm_f1": float(gene.f1Norm),
                    "gene_norm_f2": float(gene.f2Norm),
                    "significant": significant,
                }
            )
    return rows


def _run_length_encode_depths(
    gene: IntronModel,
    sample_id: str,
    factor: str,
    depths: Sequence[int],
) -> list[dict[str, object]]:
    if len(depths) == 0:
        return []
    rows: list[dict[str, object]] = []
    run_start = 0
    run_val = int(depths[0])
    for idx in range(1, len(depths)):
        val = int(depths[idx])
        if val != run_val:
            rows.append(
                {
                    "gene_id": gene.gid,
                    "chrom": gene.chrom,
                    "sample_id": sample_id,
                    "factor": factor,
                    "pos_start": gene.minpos + run_start,
                    "pos_end": gene.minpos + idx - 1,
                    "depth": run_val,
                }
            )
            run_start = idx
            run_val = val
    rows.append(
        {
            "gene_id": gene.gid,
            "chrom": gene.chrom,
            "sample_id": sample_id,
            "factor": factor,
            "pos_start": gene.minpos + run_start,
            "pos_end": gene.minpos + len(depths) - 1,
            "depth": run_val,
        }
    )
    return rows


def _collect_coverage_and_junction_rows(
    gene_records: Sequence[IntronModel],
    config: IDiffIRRunConfig,
    valid_chroms: frozenset[str],
    samples: Sequence[SampleProvenance],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    cov_rows: list[dict[str, object]] = []
    jct_rows: list[dict[str, object]] = []
    f1_count = len(config.factor1bamfiles)
    f1_samples = samples[:f1_count]
    f2_samples = samples[f1_count:]

    for gene in gene_records:
        if gene.chrom not in valid_chroms:
            continue
        f1_depths, f2_depths, f1_juncs, f2_juncs = getDepthsFromBamfiles(
            gene, config.factor1bamfiles, config.factor2bamfiles
        )
        for rep_idx, sample in enumerate(f1_samples):
            cov_rows.extend(
                _run_length_encode_depths(
                    gene, sample.sample_id, sample.factor, f1_depths[rep_idx].tolist()
                )
            )
            for (rel_s, rel_e), count in sorted(f1_juncs[rep_idx].items()):
                jct_rows.append(
                    {
                        "gene_id": gene.gid,
                        "chrom": gene.chrom,
                        "sample_id": sample.sample_id,
                        "factor": sample.factor,
                        "junction_start": gene.minpos + rel_s,
                        "junction_end": gene.minpos + rel_e - 1,
                        "count": int(count),
                    }
                )
        for rep_idx, sample in enumerate(f2_samples):
            cov_rows.extend(
                _run_length_encode_depths(
                    gene, sample.sample_id, sample.factor, f2_depths[rep_idx].tolist()
                )
            )
            for (rel_s, rel_e), count in sorted(f2_juncs[rep_idx].items()):
                jct_rows.append(
                    {
                        "gene_id": gene.gid,
                        "chrom": gene.chrom,
                        "sample_id": sample.sample_id,
                        "factor": sample.factor,
                        "junction_start": gene.minpos + rel_s,
                        "junction_end": gene.minpos + rel_e - 1,
                        "count": int(count),
                    }
                )
    return cov_rows, jct_rows


def _build_exon_rows(catalog: AnnotationCatalog) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in catalog.all_genes():
        for transcript_id, transcript in sorted(gene.transcripts.items()):
            use_cds = not transcript.exons and bool(transcript.cds)
            for exon_idx, exon in enumerate(transcript.sorted_exons(use_cds=use_cds), start=1):
                rows.append(
                    {
                        "gene_id": gene.gene_id,
                        "transcript_id": transcript_id,
                        "chrom": gene.chrom,
                        "strand": gene.strand.value,
                        "exon_start": exon.start,
                        "exon_end": exon.end,
                        "exon_index": exon_idx,
                    }
                )
    return rows


_EVENTS_SCHEMA: dict[str, pl.DataType] = {
    "event_id": pl.String(),
    "gene_id": pl.String(),
    "chrom": pl.String(),
    "strand": pl.String(),
    "event_type": pl.String(),
    "event_start": pl.Int64(),
    "event_end": pl.Int64(),
    "upstream_exon_start": pl.Int64(),
    "upstream_exon_end": pl.Int64(),
    "downstream_exon_start": pl.Int64(),
    "downstream_exon_end": pl.Int64(),
    "known_retained": pl.Boolean(),
    "status": pl.String(),
    "status_reason": pl.String(),
    "p_value": pl.Float64(),
    "adj_p_value": pl.Float64(),
    "z_score": pl.Float64(),
    "log2_fold_change": pl.Float64(),
    "mean_log2_expression": pl.Float64(),
    "statistic": pl.Float64(),
    "best_pseudocount_a": pl.Int64(),
    "ira_ratio_f1": pl.Float64(),
    "ira_ratio_f2": pl.Float64(),
    "irr_ratio_f1": pl.Float64(),
    "irr_ratio_f2": pl.Float64(),
    "irr_ratio_diff": pl.Float64(),
    "gene_std_error": pl.Float64(),
    "gene_norm_f1": pl.Float64(),
    "gene_norm_f2": pl.Float64(),
    "significant": pl.Boolean(),
}

_EXONS_SCHEMA: dict[str, pl.DataType] = {
    "gene_id": pl.String(),
    "transcript_id": pl.String(),
    "chrom": pl.String(),
    "strand": pl.String(),
    "exon_start": pl.Int64(),
    "exon_end": pl.Int64(),
    "exon_index": pl.Int64(),
}

_COVERAGE_SCHEMA: dict[str, pl.DataType] = {
    "gene_id": pl.String(),
    "chrom": pl.String(),
    "sample_id": pl.String(),
    "factor": pl.String(),
    "pos_start": pl.Int64(),
    "pos_end": pl.Int64(),
    "depth": pl.Int64(),
}

_JUNCTIONS_SCHEMA: dict[str, pl.DataType] = {
    "gene_id": pl.String(),
    "chrom": pl.String(),
    "sample_id": pl.String(),
    "factor": pl.String(),
    "junction_start": pl.Int64(),
    "junction_end": pl.Int64(),
    "count": pl.Int64(),
}


def _write_parquet_table(
    rows: list[dict[str, object]],
    schema: dict[str, pl.DataType],
    target_path: Path,
) -> TableArtifactRef:
    frame = pl.DataFrame(rows, schema=schema) if rows else pl.DataFrame(schema=schema)
    frame.write_parquet(target_path)
    return TableArtifactRef(
        filename=target_path.name,
        sha256=compute_file_sha256(target_path),
        row_count=frame.height,
    )


def write_result_artifacts(
    *,
    catalog: AnnotationCatalog,
    gene_records: Sequence[IntronModel],
    config: IDiffIRRunConfig,
    preflight: BamPreflightSummary,
    artifact_dir: Path,
) -> Path:
    """Persist versioned Parquet tables and validated ``manifest.json``."""
    artifact_dir.mkdir(parents=True, exist_ok=True)
    a_vals = list(range(config.krange[0], config.krange[1] + 1))

    samples: list[SampleProvenance] = []
    for rep_idx, (sample, norm) in enumerate(
        zip(preflight.factor1_samples, preflight.factor1_norm_factors, strict=True), start=1
    ):
        samples.append(
            SampleProvenance(
                sample_id=f"{config.factorlabels[0]}_rep{rep_idx}",
                factor=config.factorlabels[0],
                replicate_index=rep_idx,
                bam_path=str(sample.path),
                bam_sha256=sample.sha256,
                mapped_reads=sample.mapped_reads,
                library_norm_factor=norm,
            )
        )
    for rep_idx, (sample, norm) in enumerate(
        zip(preflight.factor2_samples, preflight.factor2_norm_factors, strict=True), start=1
    ):
        samples.append(
            SampleProvenance(
                sample_id=f"{config.factorlabels[1]}_rep{rep_idx}",
                factor=config.factorlabels[1],
                replicate_index=rep_idx,
                bam_path=str(sample.path),
                bam_sha256=sample.sha256,
                mapped_reads=sample.mapped_reads,
                library_norm_factor=norm,
            )
        )

    if config.event == EventType.SE:
        se_records = [rec for rec in gene_records if isinstance(rec, ExonModel)]
        event_rows = _build_se_event_rows(se_records, a_vals, config.fdrlevel)
    else:
        event_rows = _build_ir_event_rows(gene_records, a_vals, config.fdrlevel)

    exon_rows = _build_exon_rows(catalog)
    cov_rows, jct_rows = _collect_coverage_and_junction_rows(
        gene_records, config, preflight.valid_chroms, samples
    )

    events_ref = _write_parquet_table(event_rows, _EVENTS_SCHEMA, artifact_dir / "events.parquet")
    exons_ref = _write_parquet_table(exon_rows, _EXONS_SCHEMA, artifact_dir / "exons.parquet")
    cov_ref = _write_parquet_table(cov_rows, _COVERAGE_SCHEMA, artifact_dir / "coverage.parquet")
    jct_ref = _write_parquet_table(jct_rows, _JUNCTIONS_SCHEMA, artifact_dir / "junctions.parquet")

    tested_count = sum(1 for row in event_rows if row["status"] == EventStatus.TESTED.value)
    untested_count = sum(1 for row in event_rows if row["status"] == EventStatus.UNTESTED.value)
    unassessable_count = sum(
        1 for row in event_rows if row["status"] == EventStatus.UNASSESSABLE.value
    )
    sig_count = sum(1 for row in event_rows if bool(row["significant"]))

    merged_contigs = dict(catalog.contig_lengths)
    merged_contigs.update(preflight.contig_lengths)

    manifest = ResultArtifactManifest(
        idiffir_version=iDiffIR.__version__,
        python_version=platform.python_version(),
        created_at_utc=datetime.now(UTC).isoformat(),
        event_type=config.event,
        coordinate_system=CoordinateSystem.ONE_BASED_CLOSED,
        reference=ReferenceIdentity(
            assembly=config.reference_assembly,
            contigs=dict(sorted(merged_contigs.items())),
            source_path=str(config.genemodel),
            sha256=catalog.source_sha256,
        ),
        annotation_path=str(config.genemodel),
        annotation_sha256=catalog.source_sha256 or compute_file_sha256(config.genemodel),
        samples=tuple(samples),
        parameters=RunParametersSnapshot(
            factorlabels=config.factorlabels,
            krange=config.krange,
            coverage=config.coverage,
            dexp_thresh=config.dexp_thresh,
            procs=config.procs,
            fdrlevel=config.fdrlevel,
            mult_test=config.mult_test.value,
            event=config.event,
        ),
        population=PopulationSummary(
            total_events=len(event_rows),
            tested=tested_count,
            untested=untested_count,
            unassessable=unassessable_count,
            significant=sig_count,
        ),
        events_table=events_ref,
        exons_table=exons_ref,
        coverage_table=cov_ref,
        junctions_table=jct_ref,
    )
    manifest_path = artifact_dir / "manifest.json"
    manifest_path.write_text(manifest.model_dump_json(indent=2) + "\n", encoding="utf-8")
    return manifest_path


def load_result_manifest(
    manifest_path: Path | str,
    *,
    verify_hashes: bool = True,
) -> ResultArtifactManifest:
    """Load, validate, and optionally hash-verify a result artifact manifest."""
    path = Path(manifest_path)
    if not path.is_file():
        raise FileNotFoundError(f"Result artifact manifest not found: {path}")
    manifest = ResultArtifactManifest.model_validate_json(path.read_text(encoding="utf-8"))
    if verify_hashes:
        base_dir = path.parent
        for ref in (
            manifest.events_table,
            manifest.exons_table,
            manifest.coverage_table,
            manifest.junctions_table,
        ):
            table_path = base_dir / ref.filename
            if not table_path.is_file():
                raise FileNotFoundError(f"Missing Parquet artifact table: {table_path}")
            actual = compute_file_sha256(table_path)
            if actual != ref.sha256:
                raise ValueError(
                    f"Artifact table '{ref.filename}' SHA-256 mismatch: "
                    f"expected {ref.sha256}, observed {actual}."
                )
    return manifest
