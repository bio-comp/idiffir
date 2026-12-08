"""GenomeSpy 1.3.0 declarative specification builder over iDiffIR result artifacts.

Generates synchronized multi-track GenomeSpy JSON specifications directly from
versioned, semantically validated iDiffIR result artifacts (``manifest.json`` +
Parquet tables) without any legacy plotting backend (Matplotlib/Seaborn/Plotly)
or Evidiome runtime dependency.

Coordinate & identity contracts:
- iDiffIR artifacts store **1-based closed** genomic intervals ``[start, end]``.
- GenomeSpy ``locus`` tracks consume **0-based half-open** intervals
  ``[start - 1, end)``, converted explicitly by :func:`to_genomespy_interval`.
- Reference contig lengths are emitted verbatim from authoritative
  ``manifest.reference.contigs``; missing contigs, out-of-range loci, and
  unresolved assembly identities fail closed.
- Export metadata preserves ``identity_evidence``, ``assembly_source``, and
  explicit historical-estimator limitations.
- Generated specification writes refuse symlinks and path escapes atomically.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path

import polars as pl

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.results import (
    LoadedResultBundle,
    ResultArtifactManifest,
    load_result_bundle,
    resolve_safe_output_path,
    safe_write_text,
)

GENOMESPY_SCHEMA_VERSION = "1.3.0"


def to_genomespy_interval(start_1based: int, end_1based: int) -> tuple[int, int]:
    """Convert a 1-based closed genomic span ``[start, end]`` to 0-based half-open ``[s, e)``."""
    if start_1based < 1 or end_1based < start_1based:
        raise ValueError(
            f"Invalid 1-based closed interval [{start_1based}, {end_1based}] for GenomeSpy."
        )
    return start_1based - 1, end_1based


def _exon_track(
    exons_df: pl.DataFrame,
    *,
    gene_id: str,
    chrom: str,
    view_start: int,
    view_end: int,
) -> dict[str, object]:
    exon_records = [
        {
            "gene_id": str(row["gene_id"]),
            "transcript_id": str(row["transcript_id"]),
            "chrom": str(row["chrom"]),
            "strand": str(row["strand"]),
            "exon_index": int(row["exon_index"]),
            "start": to_genomespy_interval(int(row["exon_start"]), int(row["exon_end"]))[0],
            "end": to_genomespy_interval(int(row["exon_start"]), int(row["exon_end"]))[1],
        }
        for row in exons_df.to_dicts()
    ]

    transcript_spans: list[dict[str, object]] = []
    if exon_records:
        grouped = exons_df.group_by("transcript_id", maintain_order=True).agg(
            pl.col("exon_start").min().alias("min_s"),
            pl.col("exon_end").max().alias("max_e"),
            pl.col("chrom").first().alias("chrom"),
            pl.col("strand").first().alias("strand"),
        )
        for row in grouped.to_dicts():
            g_start, g_end = to_genomespy_interval(int(row["min_s"]), int(row["max_e"]))
            transcript_spans.append(
                {
                    "transcript_id": str(row["transcript_id"]),
                    "chrom": str(row["chrom"]),
                    "strand": str(row["strand"]),
                    "start": g_start,
                    "end": g_end,
                }
            )

    return {
        "name": f"{gene_id}_transcripts",
        "title": {"text": f"Transcripts & Exons ({gene_id})", "orient": "left"},
        "height": {"step": 18},
        "layer": [
            {
                "name": "transcript_backbones",
                "data": {"values": transcript_spans},
                "mark": {"type": "rule", "size": 1.5, "color": "#4b5563"},
                "encoding": {
                    "x": {
                        "chrom": "chrom",
                        "pos": "start",
                        "type": "locus",
                        "scale": {
                            "domain": [
                                {"chrom": chrom, "pos": view_start},
                                {"chrom": chrom, "pos": view_end},
                            ]
                        },
                    },
                    "x2": {"chrom": "chrom", "pos": "end"},
                    "y": {"field": "transcript_id", "type": "nominal"},
                },
            },
            {
                "name": "exon_blocks",
                "data": {"values": exon_records},
                "mark": {"type": "rect", "color": "#1d4ed8", "minWidth": 2},
                "encoding": {
                    "x": {"chrom": "chrom", "pos": "start", "type": "locus"},
                    "x2": {"chrom": "chrom", "pos": "end"},
                    "y": {"field": "transcript_id", "type": "nominal"},
                },
            },
        ],
    }


def _events_track(
    events_df: pl.DataFrame,
    *,
    gene_id: str,
    qualified_significance_available: bool,
) -> dict[str, object]:
    event_records: list[dict[str, object]] = []
    for row in events_df.to_dicts():
        g_start, g_end = to_genomespy_interval(int(row["event_start"]), int(row["event_end"]))
        status = str(row["status"])
        hist_crossed = bool(row["historical_threshold_crossed"])
        inf_qual = str(row["inference_qualification"])
        if hist_crossed:
            category = "historical_threshold_crossed_unqualified"
        elif status == "tested":
            category = "historical_below_threshold_unqualified"
        elif inf_qual == "undefined_degenerate_null":
            category = "undefined_degenerate_null"
        else:
            category = status
        event_records.append(
            {
                "event_id": str(row["event_id"]),
                "gene_id": str(row["gene_id"]),
                "chrom": str(row["chrom"]),
                "strand": str(row["strand"]),
                "event_type": str(row["event_type"]),
                "start": g_start,
                "end": g_end,
                "status": status,
                "status_reason": str(row["status_reason"]),
                "category": category,
                "historical_threshold_crossed": hist_crossed,
                "inference_qualification": str(row["inference_qualification"]),
                "scientifically_qualified_significant": row["scientifically_qualified_significant"],
                "qualified_significance_available": qualified_significance_available,
                "historical_statistic": row["statistic"],
                "historical_nominal_p_value": row["p_value"],
                "historical_adjusted_value": row["adj_p_value"],
                "p_value": row["p_value"],
                "adj_p_value": row["adj_p_value"],
                "log2_fold_change": row["log2_fold_change"],
                "irr_ratio_diff": row["irr_ratio_diff"],
            }
        )

    return {
        "name": f"{gene_id}_events",
        "title": {
            "text": "Candidate Events (Historical Exploratory — Unqualified)",
            "orient": "left",
        },
        "height": 36,
        "data": {"values": event_records},
        "mark": {"type": "rect", "minWidth": 3, "stroke": "#111827", "strokeWidth": 0.75},
        "encoding": {
            "x": {"chrom": "chrom", "pos": "start", "type": "locus"},
            "x2": {"chrom": "chrom", "pos": "end"},
            "color": {
                "field": "category",
                "type": "nominal",
                "scale": {
                    "domain": [
                        "historical_threshold_crossed_unqualified",
                        "historical_below_threshold_unqualified",
                        "untested",
                        "unassessable",
                        "undefined_degenerate_null",
                    ],
                    "range": ["#dc2626", "#2563eb", "#9ca3af", "#d97706", "#7c3aed"],
                },
            },
        },
    }


def _coverage_tracks(
    coverage_df: pl.DataFrame,
    manifest: ResultArtifactManifest,
) -> list[dict[str, object]]:
    tracks: list[dict[str, object]] = []
    for sample in manifest.samples:
        sample_df = coverage_df.filter(pl.col("sample_id") == sample.sample_id)
        records = [
            {
                "chrom": str(row["chrom"]),
                "sample_id": sample.sample_id,
                "condition_id": sample.condition_id,
                "condition_label": sample.condition_label,
                "start": to_genomespy_interval(int(row["pos_start"]), int(row["pos_end"]))[0],
                "end": to_genomespy_interval(int(row["pos_start"]), int(row["pos_end"]))[1],
                "depth": int(row["depth"]),
            }
            for row in sample_df.to_dicts()
        ]
        color = "#0f766e" if sample.condition_id == "factor1" else "#7c3aed"
        tracks.append(
            {
                "name": f"coverage_{sample.sample_id}",
                "title": {
                    "text": f"{sample.condition_label} [{sample.sample_id}]",
                    "orient": "left",
                },
                "height": 48,
                "data": {"values": records},
                "mark": {"type": "rect", "color": color, "minWidth": 1},
                "encoding": {
                    "x": {"chrom": "chrom", "pos": "start", "type": "locus"},
                    "x2": {"chrom": "chrom", "pos": "end"},
                    "y": {"field": "depth", "type": "quantitative", "title": "Depth"},
                    "y2": {"datum": 0},
                },
            }
        )
    return tracks


def _junctions_track(junctions_df: pl.DataFrame, *, gene_id: str) -> dict[str, object]:
    jct_records = [
        {
            "chrom": str(row["chrom"]),
            "sample_id": str(row["sample_id"]),
            "condition_id": str(row["condition_id"]),
            "condition_label": str(row["condition_label"]),
            "start": to_genomespy_interval(int(row["junction_start"]), int(row["junction_end"]))[0],
            "end": to_genomespy_interval(int(row["junction_start"]), int(row["junction_end"]))[1],
            "count": int(row["count"]),
        }
        for row in junctions_df.to_dicts()
    ]
    return {
        "name": f"{gene_id}_junctions",
        "title": {"text": "Splice Junction Support", "orient": "left"},
        "height": 64,
        "data": {"values": jct_records},
        "mark": {"type": "link", "linkShape": "arc", "orient": "vertical"},
        "encoding": {
            "x": {"chrom": "chrom", "pos": "start", "type": "locus"},
            "x2": {"chrom": "chrom", "pos": "end"},
            "size": {
                "field": "count",
                "type": "quantitative",
                "scale": {"range": [1.0, 5.0]},
            },
            "color": {"field": "condition_id", "type": "nominal"},
        },
    }


def build_locus_genomespy_spec_from_bundle(
    bundle: LoadedResultBundle,
    *,
    manifest_sha256: str,
    gene_id: str,
    expected_assembly: str | None = None,
) -> dict[str, object]:
    """Build a GenomeSpy 1.3.0 spec for ``gene_id`` from a pre-validated result bundle."""
    manifest = bundle.manifest

    if not manifest.reference.is_assembly_resolved:
        raise ValueError(
            f"Reference assembly identity is unresolved ('{manifest.reference.assembly}'). "
            "Provide an explicit --assembly before exporting GenomeSpy specifications."
        )
    if expected_assembly is not None and manifest.reference.assembly != expected_assembly:
        raise ValueError(
            f"Reference assembly mismatch: manifest declares '{manifest.reference.assembly}', "
            f"but caller requested '{expected_assembly}'."
        )

    exons_df = bundle.exons.filter(pl.col("gene_id") == gene_id)
    if exons_df.height == 0:
        raise ValueError(f"Gene '{gene_id}' not found in '{manifest.exons_table.filename}'.")

    events_df = bundle.events.filter(pl.col("gene_id") == gene_id)
    coverage_df = bundle.coverage.filter(pl.col("gene_id") == gene_id)
    junctions_df = bundle.junctions.filter(pl.col("gene_id") == gene_id)

    chrom = str(exons_df["chrom"][0])
    if chrom not in manifest.reference.contigs:
        raise ValueError(
            f"Gene '{gene_id}' is on contig '{chrom}', which is absent from authoritative "
            "manifest.reference.contigs; refusing to fabricate contig length."
        )
    contig_length = int(manifest.reference.contigs[chrom])

    min_pos_1b = int(exons_df["exon_start"].min())  # type: ignore[arg-type]
    max_pos_1b = int(exons_df["exon_end"].max())  # type: ignore[arg-type]
    view_start, view_end = to_genomespy_interval(min_pos_1b, max_pos_1b)
    if view_end > contig_length:
        raise ValueError(
            f"Locus '{gene_id}' span [{min_pos_1b}, {max_pos_1b}] on '{chrom}' "
            f"exceeds authoritative reference contig length {contig_length}."
        )

    contigs = [
        {"name": contig_name, "size": int(contig_len)}
        for contig_name, contig_len in sorted(manifest.reference.contigs.items())
    ]

    assembly_name = manifest.reference.assembly
    qual_status = "available" if manifest.qualified_significance_available else "unavailable"
    limitation_note = (
        f"inference_mode={manifest.inference_mode.value} | "
        f"execution_status={manifest.execution_status.value} | "
        f"qualification={manifest.inference_qualification.value} | "
        f"qualified_significance={qual_status} | "
        f"historical_limitations={len(manifest.estimator_limitations)}"
        f"(mult_test={manifest.parameters.mult_test.value};qv_unqualified)"
    )
    description = (
        f"iDiffIR {manifest.idiffir_version} ({manifest.estimator_version}) | "
        f"gene={gene_id} | assembly={assembly_name} "
        f"(source={manifest.reference.assembly_source};"
        f"evidence={manifest.reference.identity_evidence}) | "
        f"contig_lengths={manifest.reference.contig_length_source} | "
        f"coords=1-based-closed->0-based-half-open | "
        f"{limitation_note} | "
        f"manifest_sha256={manifest_sha256[:16]} | "
        f"annotation_sha256={manifest.annotation_sha256[:16]} | "
        f"artifact_schema={manifest.schema_version} | "
        f"genomespy_schema={GENOMESPY_SCHEMA_VERSION}"
    )

    tracks: list[dict[str, object]] = [
        _exon_track(
            exons_df,
            gene_id=gene_id,
            chrom=chrom,
            view_start=view_start,
            view_end=view_end,
        ),
        _events_track(
            events_df,
            gene_id=gene_id,
            qualified_significance_available=manifest.qualified_significance_available,
        ),
        *_coverage_tracks(coverage_df, manifest),
        _junctions_track(junctions_df, gene_id=gene_id),
    ]

    return {
        "description": description,
        "genomes": {
            assembly_name: {
                "contigs": contigs,
            }
        },
        "assembly": assembly_name,
        "resolve": {"scale": {"x": "shared"}},
        "vconcat": tracks,
    }


def build_locus_genomespy_spec(
    manifest_path: Path | str,
    *,
    gene_id: str,
    expected_assembly: str | None = None,
    verify_hashes: bool = True,
) -> dict[str, object]:
    """Load, validate, and build a GenomeSpy 1.3.0 spec for one gene locus."""
    resolved_manifest = Path(manifest_path)
    bundle = load_result_bundle(resolved_manifest, verify_hashes=verify_hashes)
    manifest_sha = compute_file_sha256(resolved_manifest)
    return build_locus_genomespy_spec_from_bundle(
        bundle,
        manifest_sha256=manifest_sha,
        gene_id=gene_id,
        expected_assembly=expected_assembly,
    )


def write_locus_genomespy_spec(
    manifest_path: Path | str,
    *,
    gene_id: str,
    output_path: Path | str,
    expected_assembly: str | None = None,
    verify_hashes: bool = True,
    base_dir: Path | None = None,
) -> Path:
    """Build and safely write a GenomeSpy 1.3.0 JSON specification file for ``gene_id``."""
    spec = build_locus_genomespy_spec(
        manifest_path,
        gene_id=gene_id,
        expected_assembly=expected_assembly,
        verify_hashes=verify_hashes,
    )
    target = Path(output_path)
    return safe_write_text(
        target,
        json.dumps(spec, indent=2, sort_keys=False) + "\n",
        base_dir=base_dir,
    )


def export_genomespy_specs_batch(
    manifest_path: Path | str,
    *,
    gene_ids: Sequence[str],
    output_dir: Path | str,
    expected_assembly: str | None = None,
    verify_hashes: bool = True,
) -> list[Path]:
    """Validate and load the artifact bundle ONCE, then safely export specs for all ``gene_ids``."""
    resolved_manifest = Path(manifest_path)
    bundle = load_result_bundle(resolved_manifest, verify_hashes=verify_hashes)
    manifest_sha = compute_file_sha256(resolved_manifest)

    target_dir = Path(output_dir)
    if target_dir.is_symlink():
        raise ValueError(f"Refusing to export specs into symlink directory: '{target_dir}'.")
    target_dir.mkdir(parents=True, exist_ok=True)

    lower_counts: dict[str, int] = {}
    for gid in gene_ids:
        key = gid.lower()
        lower_counts[key] = lower_counts.get(key, 0) + 1

    written: list[Path] = []
    for gid in gene_ids:
        out_path = resolve_safe_output_path(
            target_dir,
            gid,
            suffix=".genomespy.json",
            disambiguate=lower_counts[gid.lower()] > 1,
        )
        spec = build_locus_genomespy_spec_from_bundle(
            bundle,
            manifest_sha256=manifest_sha,
            gene_id=gid,
            expected_assembly=expected_assembly,
        )
        safe_write_text(
            out_path,
            json.dumps(spec, indent=2, sort_keys=False) + "\n",
            base_dir=target_dir,
        )
        written.append(out_path)
    return written
