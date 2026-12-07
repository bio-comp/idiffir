"""R6 scientific safeguards, measurement contracts, topology, and recovery tests (#63).

Tests are explicitly separated into three groups:
1. Historical behavior characterization (proving exact preservation of historical_v0.4 behavior).
2. Corrected topology, recovery, and measurement contracts (SCI-06..09, ENG-01).
3. Explicit historical-exploratory vs qualified-inference safeguards (SCI-01..05).
"""

from __future__ import annotations

import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl
import pysam
import pytest

from iDiffIR.annotation import Exon, Gene, Strand, Transcript, compute_file_sha256, load_annotations
from iDiffIR.config import IDiffIRRunConfig, MultipleTestMethod
from iDiffIR.genomespy import build_locus_genomespy_spec
from iDiffIR.IntronModel import makeModels
from iDiffIR.multi_test import bh, qvalues
from iDiffIR.results import load_result_bundle, write_result_artifacts
from iDiffIR.splice_core.graph import build_gene_splice_graph
from iDiffIR.Stat import computeIRStatistics
from iDiffIR.Stat import testIR as run_test_ir
from tests.test_r5_scientific_persistence_and_identity import (
    _build_valid_ir_bundle,
    _bundle_hashes,
    _rewrite_events_and_rehash,
)

ROOT = Path(__file__).resolve().parents[1]


def _write_indexed_bam(
    path: Path,
    sq_entries: list[dict[str, Any]],
    reads: list[dict[str, Any]],
) -> Path:
    header: dict[str, Any] = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq_entries}
    unsorted = path.with_suffix(".unsorted.bam")
    name_to_tid = {str(entry["SN"]): idx for idx, entry in enumerate(sq_entries)}
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for idx, spec in enumerate(reads):
            cigar = spec["cigar"]
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = str(spec.get("qname", f"r_{idx}"))
            seq_len = sum(length for op, length in cigar if op in {0, 1, 4, 7, 8})
            seg.query_sequence = "A" * max(1, seq_len)
            seg.flag = int(spec.get("flag", 0))
            seg.reference_id = name_to_tid[str(spec["chrom"])]
            seg.reference_start = int(spec["start0"])
            seg.mapping_quality = int(spec.get("mapq", 60))
            seg.cigartuples = cigar
            seg.query_qualities = pysam.qualitystring_to_array("I" * max(1, seq_len))
            if "xs" in spec and spec["xs"] is not None:
                seg.set_tag("XS", str(spec["xs"]))
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


# ============================================================================
# GROUP 1: Historical behavior characterization (SCI-01..SCI-07 preservation)
# ============================================================================


def test_historical_behavior_reproduces_director_sci_01_to_sci_07(tmp_path: Path) -> None:
    """Characterize preserved historical_v0.4 limitations without silently changing them."""
    # SCI-01: Historical QV yields 0.0 adjusted values from finite positive p-values (~0.31731)
    pvals_two = [0.31731050786291415, 0.31731050786291415]
    qv_adj, _, pi0 = qvalues(pvals_two)
    bh_adj = bh(pvals_two)
    assert pi0 == 0.0
    assert all(val == 0.0 for val in qv_adj)
    assert all(math.isclose(val, 0.31731050786291415, rel_tol=1e-9) for val in bh_adj)

    # SCI-02 & SCI-06 & SCI-07: Historical replicate averaging, [101:200] 99-bp slice,
    # and junction-set intersection behavior preserved in Stat.py.
    gff = tmp_path / "hist.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1;Name=G1",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
                "chr1\tsrc\tgene\t401\t700\t.\t+\t.\tID=G2;Name=G2",
                "chr1\tsrc\tmRNA\t401\t700\t.\t+\t.\tID=T2;Parent=G2",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3;Parent=T2",
                "chr1\tsrc\texon\t601\t700\t.\t+\t.\tID=E4;Parent=T2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sq = [{"SN": "chr1", "LN": 800}]

    def _make_bam(
        name: str,
        *,
        g1_intron_depth: int,
        g1_base101_extra: int = 0,
        g1_jct: int = 40,
    ) -> Path:
        reads: list[dict[str, Any]] = []
        # Equal total mapped reads across replicates via anchor reads on G2/exons
        for _ in range(20):
            reads.append({"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]})
            reads.append({"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]})
            reads.append({"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]})
            reads.append({"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]})
        for _ in range(g1_intron_depth):
            reads.append({"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]})
        for _ in range(g1_base101_extra):
            # Exclusive 1-bp coverage at 1-based genomic position 101 (0-based 100)
            reads.append({"chrom": "chr1", "start0": 100, "cigar": [(0, 1)]})
        for _ in range(g1_jct):
            reads.append({"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)]})
        for _ in range(40 - g1_jct):
            # Keep flanking exon depth identical when only excision junction count changes
            reads.append({"chrom": "chr1", "start0": 80, "cigar": [(0, 20)]})
            reads.append({"chrom": "chr1", "start0": 200, "cigar": [(0, 20)]})
        # G2 constant across all BAMs for non-zero variance
        for _ in range(5):
            reads.append({"chrom": "chr1", "start0": 500, "cigar": [(0, 100)]})
        return _write_indexed_bam(tmp_path / name, sq, reads)

    # SCI-06: Extra reads exclusively at genomic position 101 produce ZERO change in historical stat
    b_f1_base = _make_bam("f1_base.bam", g1_intron_depth=20, g1_base101_extra=0, g1_jct=40)
    b_f1_pos101 = _make_bam("f1_pos101.bam", g1_intron_depth=20, g1_base101_extra=50, g1_jct=40)
    b_f2_j40 = _make_bam("f2_j40.bam", g1_intron_depth=5, g1_jct=40)
    b_f2_j0 = _make_bam("f2_j0.bam", g1_intron_depth=5, g1_jct=0)

    def _run_hist(f1s: list[Path], f2s: list[Path]) -> tuple[float, float]:
        cfg = IDiffIRRunConfig(
            genemodel=gff,
            factor1bamfiles=tuple(f1s),
            factor2bamfiles=tuple(f2s),
            outdir=tmp_path / "hist_out",
            krange=(2, 2),
            coverage=0.5,
            dexp_thresh=10.0,
            mult_test=MultipleTestMethod.BH,
        )
        cat = load_annotations(gff)
        recs = makeModels(cat, None, exonic=False, procs=1)
        computeIRStatistics(recs, cfg.to_namespace(), {"chr1"}, [1.0] * len(f1s), [1.0] * len(f2s))
        g1 = next(r for r in recs if r.gid == "G1")
        assert g1.IRstat[0] is not None and g1.IRRrat1[0] is not None
        return float(g1.IRstat[0][0]), float(g1.IRRrat1[0])

    stat_base, rrat1_j40 = _run_hist([b_f1_base], [b_f2_j40])
    stat_pos101, _ = _run_hist([b_f1_pos101], [b_f2_j40])
    assert math.isclose(stat_base, stat_pos101, rel_tol=1e-12)

    # SCI-07: Removing junction in F2 changes F1 historical ratio from ~0.5 to ~1.0,
    # while leaving primary historical IR statistic unchanged.
    stat_j0, rrat1_j0 = _run_hist([b_f1_base], [b_f2_j0])
    assert math.isclose(stat_base, stat_j0, rel_tol=1e-12)
    assert math.isclose(rrat1_j40, 0.5, abs_tol=0.02)
    assert math.isclose(rrat1_j0, 1.0, abs_tol=0.02)

    # SCI-02: Replicate means [20, 20] vs [1, 39] against [5, 5] produce same historical IR stat
    b_rep_1 = _make_bam("f1_r1.bam", g1_intron_depth=1, g1_jct=40)
    b_rep_39 = _make_bam("f1_r39.bam", g1_intron_depth=39, g1_jct=40)
    stat_hom, _ = _run_hist([b_f1_base, b_f1_base], [b_f2_j40, b_f2_j40])
    stat_het, _ = _run_hist([b_rep_1, b_rep_39], [b_f2_j40, b_f2_j40])
    assert math.isclose(stat_hom, stat_het, rel_tol=1e-12)

    # SCI-03: Population statistics [-1,1], [1,2], and [100,200] yield identical Z-scores/p-values
    from scipy.stats import norm as s_norm

    for stats_vec in ([-1.0, 1.0], [1.0, 2.0], [100.0, 200.0]):
        arr = np.asarray(stats_vec, dtype=np.float64)
        zs = (arr - arr.mean()) / arr.std()
        ps = [float(2.0 * s_norm.cdf(-abs(z))) for z in zs]
        assert np.allclose(zs, [-1.0, 1.0], atol=1e-12)
        assert all(math.isclose(pval, 0.31731050786291415, rel_tol=1e-9) for pval in ps)


# ============================================================================
# GROUP 2: ENG-01 — Secondary rollback failure retains recovery material
# ============================================================================


def test_eng_01_secondary_rollback_failure_preserves_backups_and_raises_recovery_error(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """If publication fails AND rollback fails, backups must NOT be deleted."""
    import iDiffIR.results as results_mod

    manifest_path, config, catalog, preflight, gene_records = _build_valid_ir_bundle(tmp_path)
    artifact_dir = manifest_path.parent
    initial_hashes = _bundle_hashes(artifact_dir)

    real_replace = os.replace
    state = {"commit_calls": 0, "rollback_injected": False}

    def _double_fault_replace(src: str | os.PathLike[str], dst: str | os.PathLike[str]) -> None:
        src_p = Path(src)
        dst_p = Path(dst)
        # 1. Fail on 2nd live commit (after events.parquet has already been replaced)
        if ".bundle_stage_" in str(src_p) and dst_p.parent.resolve() == artifact_dir.resolve():
            state["commit_calls"] += 1
            if state["commit_calls"] == 2:
                raise OSError("Simulated commit failure on exons.parquet")
        # 2. Fail rollback restoration of events.parquet from backup dir
        if ".bundle_backup_" in str(src_p) and dst_p.name == "events.parquet":
            state["rollback_injected"] = True
            raise PermissionError("Simulated rollback failure on events.parquet")
        real_replace(src, dst)

    monkeypatch.setattr("iDiffIR.results.os.replace", _double_fault_replace)
    caught: BaseException | None = None
    try:
        write_result_artifacts(
            catalog=catalog,
            gene_records=gene_records,
            config=config,
            preflight=preflight,
            artifact_dir=artifact_dir,
        )
    except BaseException as exc:  # noqa: BLE001
        caught = exc
    finally:
        monkeypatch.undo()

    assert state["rollback_injected"] is True
    backup_dirs = [p for p in artifact_dir.iterdir() if p.name.startswith(".bundle_backup_")]
    assert backup_dirs, "Secondary rollback failure deleted backup directory!"
    assert hasattr(results_mod, "BundleRecoveryError")
    assert isinstance(caught, results_mod.BundleRecoveryError)
    assert "events.parquet" in caught.unrestored_files
    assert caught.retained_backup_dir.is_dir()
    for filename, expected_sha in initial_hashes.items():
        backup_file = caught.retained_backup_dir / filename
        assert backup_file.is_file(), f"Missing retained backup for {filename}"
        assert compute_file_sha256(backup_file) == expected_sha


# ============================================================================
# GROUP 3: SCI-09 — Skipped-exon topology requires coherent skipping edge
# ============================================================================


def test_sci_09_skipped_exon_topology_requires_coherent_supported_skipping_edge() -> None:
    """Returned SE triplets must correspond to actual supported skipping edges on both strands."""

    def _make_gene(
        gene_id: str, strand: Strand, tx_exons: dict[str, list[tuple[int, int]]]
    ) -> Gene:
        transcripts: dict[str, Transcript] = {}
        all_coords: list[int] = []
        for tid, spans in tx_exons.items():
            exons = tuple(Exon(start=s, end=e, chrom="chr1", strand=strand) for s, e in spans)
            transcripts[tid] = Transcript(
                transcript_id=tid,
                gene_id=gene_id,
                chrom="chr1",
                strand=strand,
                exons=exons,
            )
            for s, e in spans:
                all_coords.extend([s, e])
        return Gene(
            gene_id=gene_id,
            name=gene_id,
            chrom="chr1",
            strand=strand,
            start=min(all_coords),
            end=max(all_coords),
            transcripts=transcripts,
        )

    # 1. Exact director fixture (+ strand):
    # T1: (101,150), (201,250), (401,450)
    # T2: (101,150), (401,450)   <- skipping edge (101,150)->(401,450), interval 151-400
    # T3: (1,160), (201,250), (401,450)  <- longer unrelated left exon, NO skipping edge!
    director_gene_plus = _make_gene(
        "G_dir_plus",
        Strand.PLUS,
        {
            "T1": [(101, 150), (201, 250), (401, 450)],
            "T2": [(101, 150), (401, 450)],
            "T3": [(1, 160), (201, 250), (401, 450)],
        },
    )
    g_plus = build_gene_splice_graph(director_gene_plus)
    triplets_plus = g_plus.skipped_exon_triplets()
    assert triplets_plus == (((101, 150), (201, 250), (401, 450)),)
    # Skipping interval must be 151-400, NOT invalid 161-400
    left, _mid, right = triplets_plus[0]
    assert (left[1] + 1, right[0] - 1) == (151, 400)

    # 2. Same topology on MINUS strand (right-to-left transcription edges)
    director_gene_minus = _make_gene(
        "G_dir_minus",
        Strand.MINUS,
        {
            "T1": [(101, 150), (201, 250), (401, 450)],
            "T2": [(101, 150), (401, 450)],
            "T3": [(1, 160), (201, 250), (401, 450)],
        },
    )
    g_minus = build_gene_splice_graph(director_gene_minus)
    triplets_minus = g_minus.skipped_exon_triplets()
    assert triplets_minus == (((101, 150), (201, 250), (401, 450)),)

    # 3. Multiple valid contexts, excluding invalid cross-combinations
    # Valid pair A: (101,150) -> (401,450)
    # Valid pair B: (1,160) -> (401,480)
    # Invalid cross pairs: (101,150)->(401,480) and (1,160)->(401,450) have NO skipping edges
    multi_ctx_gene = _make_gene(
        "G_multi_ctx",
        Strand.PLUS,
        {
            "T1": [(101, 150), (201, 250), (401, 450)],
            "T2": [(101, 150), (401, 450)],
            "T3": [(1, 160), (201, 250), (401, 480)],
            "T4": [(1, 160), (401, 480)],
        },
    )
    g_multi = build_gene_splice_graph(multi_ctx_gene)
    triplets_multi = g_multi.skipped_exon_triplets()
    assert set(triplets_multi) == {
        ((101, 150), (201, 250), (401, 450)),
        ((1, 160), (201, 250), (401, 480)),
    }
    assert ((1, 160), (201, 250), (401, 450)) not in triplets_multi
    assert ((101, 150), (201, 250), (401, 480)) not in triplets_multi

    # 4. Explicit historical_flank_selection mode reproduces legacy heuristic for comparison
    legacy_triplets = g_plus.skipped_exon_triplets(historical_flank_selection=True)
    assert legacy_triplets == (((1, 160), (201, 250), (401, 450)),)


# ============================================================================
# GROUP 4: SCI-01..05 — Explicit Historical vs Qualified Inference Safeguards
# ============================================================================


def test_sci_01_to_05_qualification_contract_in_cli_manifest_tables_and_genomespy(
    tmp_path: Path,
) -> None:
    """Unqualified historical crossings must never be represented as qualified significance."""
    manifest_path, config, catalog, preflight, gene_records = _build_valid_ir_bundle(tmp_path)
    bundle = load_result_bundle(manifest_path, verify_hashes=True)

    # Manifest exposes explicit machine-readable qualification state
    assert bundle.manifest.inference_mode == "historical_exploratory"
    assert bundle.manifest.inference_qualification == "unqualified_historical_exploratory"
    assert bundle.manifest.qualified_significance_available is False
    assert bundle.manifest.population.scientifically_qualified_significant == 0
    assert (
        bundle.manifest.population.historical_threshold_crossed
        == bundle.manifest.population.significant
    )
    assert len(bundle.manifest.estimator_limitations) >= 5

    # Events Parquet distinguishes historical_threshold_crossed from qualified significance
    assert "historical_threshold_crossed" in bundle.events.columns
    assert "inference_qualification" in bundle.events.columns
    assert "scientifically_qualified_significant" in bundle.events.columns
    assert bundle.events["inference_qualification"].to_list() == [
        "unqualified_historical_exploratory",
        "unqualified_historical_exploratory",
    ]
    assert bundle.events["scientifically_qualified_significant"].to_list() == [None, None]

    # Tampered Parquet claiming scientifically_qualified_significant=True must be rejected
    _rewrite_events_and_rehash(
        manifest_path.parent,
        lambda df: df.with_columns(
            pl.lit(True, dtype=pl.Boolean).alias("scientifically_qualified_significant")
        ),
    )
    with pytest.raises(ValueError, match="scientifically_qualified_significant"):
        load_result_bundle(manifest_path, verify_hashes=True)

    # Fresh bundle -> GenomeSpy spec never labels unqualified crossing as qualified 'significant'
    m_gs, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "gs_run")
    spec = build_locus_genomespy_spec(m_gs, gene_id="gene1", expected_assembly="synth_r5")
    assert "qualification=unqualified_historical_exploratory" in str(spec["description"])
    assert "qualified_significance=unavailable" in str(spec["description"])
    vconcat_tracks: Any = spec["vconcat"]
    events_track: dict[str, Any] = vconcat_tracks[1]
    assert "significant" not in events_track["encoding"]["color"]["scale"]["domain"]
    assert (
        "historical_threshold_crossed_unqualified"
        in events_track["encoding"]["color"]["scale"]["domain"]
    )
    ev_record = events_track["data"]["values"][0]
    assert ev_record["inference_qualification"] == "unqualified_historical_exploratory"
    assert ev_record["scientifically_qualified_significant"] is None
    assert ev_record["qualified_significance_available"] is False

    # CLI run with default QV emits machine-readable qualification notice on stderr
    out_cli = tmp_path / "cli_qv"
    cp = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_cli),
            "-c",
            "0.5",
            "--assembly",
            "synth_r6",
            str(config.genemodel),
            str(config.factor1bamfiles[0]),
            str(config.factor2bamfiles[0]),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp.returncode == 0, cp.stderr
    assert "qualification=unqualified_historical_exploratory" in cp.stderr
    assert "qualified_significance_available=false" in cp.stderr
    cli_bundle = load_result_bundle(out_cli / "artifacts" / "manifest.json", verify_hashes=True)
    # Under default QV, historical threshold crosses (p~0.317 -> q=0.0), but qualified is None
    assert cli_bundle.events["historical_threshold_crossed"].to_list() == [True, True]
    assert cli_bundle.events["scientifically_qualified_significant"].to_list() == [None, None]
    assert cli_bundle.manifest.population.scientifically_qualified_significant == 0

    # SCI-04: Degenerate zero-variance null preserves failure reason & raw statistic without p-value
    deg_records = makeModels(catalog, None, exonic=False, procs=1)
    for rec in deg_records:
        rec.IRGTested = True
        rec.IRTested = [True]
        rec.IRstat = [[2.5]]
        rec.IRfc = [1.0]
        rec.IRexp = [4.0]
        rec.IRZ = [[]]
        rec.IRPvals = [[]]
        rec.IRQvals = [[]]
        rec.ir_event_status_reasons = ["tested"]
    from iDiffIR.Stat import DegenerateNullInferenceError

    with pytest.raises(DegenerateNullInferenceError) as deg_exc:
        run_test_ir(deg_records, [2], config.to_namespace())
    assert deg_exc.value.reason == "degenerate_zero_variance_null"
    assert deg_records[0].ir_event_status_reasons[0] == "degenerate_zero_variance_null"
    assert deg_records[0].IRPvals[0] == []
    # Preserved degenerate-null records serialize cleanly as undefined/unassessable
    deg_manifest = write_result_artifacts(
        catalog=catalog,
        gene_records=deg_records,
        config=config,
        preflight=preflight,
        artifact_dir=tmp_path / "deg_artifacts",
    )
    deg_bundle = load_result_bundle(deg_manifest, verify_hashes=True)
    assert deg_bundle.events["status"].to_list() == ["unassessable", "unassessable"]
    assert deg_bundle.events["status_reason"].to_list() == [
        "degenerate_zero_variance_null",
        "degenerate_zero_variance_null",
    ]
    assert deg_bundle.events["inference_qualification"].to_list() == [
        "undefined_degenerate_null",
        "undefined_degenerate_null",
    ]
    assert deg_bundle.events["p_value"].to_list() == [None, None]
    assert deg_bundle.events["statistic"].to_list() == [2.5, 2.5]
    assert deg_bundle.events["scientifically_qualified_significant"].to_list() == [None, None]


# ============================================================================
# GROUP 5: SCI-06..08 — Verified Measurement & Evidence-Class Interface
# ============================================================================


def test_sci_06_to_08_verified_measurement_coordinates_sample_excision_and_evidence_classes(
    tmp_path: Path,
) -> None:
    """Verified measurement uses exact 1-based lengths, sample-specific excision, and 4 classes."""
    from iDiffIR.measurement import (
        CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY,
        HISTORICAL_READ_ELIGIBILITY_POLICY,
        MeasurementEvidenceState,
        measure_cohort_intron_evidence,
        measure_sample_intron_evidence,
        to_zero_based_half_open,
    )

    # Exact 1-based closed -> 0-based half-open conversion & single-base interval
    assert to_zero_based_half_open(101, 200) == (100, 200)
    assert to_zero_based_half_open(101, 101) == (100, 101)

    sq = [{"SN": "chr1", "LN": 500}]
    # Sample 1: tests base 101 sensitivity, CIGAR I/D/S/N, 4 evidence classes, and SAM flags
    bam_s1 = _write_indexed_bam(
        tmp_path / "s1.bam",
        sq,
        [
            # 1) Single-base read exclusively at genomic position 101 (0-based 100)
            {"chrom": "chr1", "start0": 100, "cigar": [(0, 1)]},
            # 2) Left exon-intron boundary read spanning [95, 110] (covers 100 & 101)
            {"chrom": "chr1", "start0": 94, "cigar": [(0, 16)]},
            # 3) Right exon-intron boundary read spanning [190, 205] (covers 200 & 201)
            {"chrom": "chr1", "start0": 189, "cigar": [(0, 16)]},
            # 4) Complete intron-spanning read with NO exon linkage: exact [101, 200]
            {"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]},
            # 5) Two shorter non-spanning reads covering [101,150] and [151,200]
            {"chrom": "chr1", "start0": 100, "cigar": [(0, 50)]},
            {"chrom": "chr1", "start0": 150, "cigar": [(0, 50)]},
            # 6) Exact excision junction read spanning [101, 200] via 100N
            {"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)]},
            # 7) Read with soft-clip + insertion + deletion inside intron (D must NOT inflate depth)
            # Covers 0-based [119, 124) (5M), 3I, 4D at [124, 128), 5M at [128, 133)
            {"chrom": "chr1", "start0": 119, "cigar": [(4, 5), (0, 5), (1, 3), (2, 4), (0, 5)]},
            # 8) Flagged records: duplicate, secondary, supplementary, and MAPQ=0
            {"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)], "flag": 0x400},
            {"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)], "flag": 0x100},
            {"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)], "flag": 0x800},
            {"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)], "mapq": 0},
        ],
    )
    # Sample 2: chr1 present, ZERO excision junctions (measured_zero)
    bam_s2 = _write_indexed_bam(
        tmp_path / "s2.bam",
        sq,
        [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}],
    )
    # Sample 3: chr1 ABSENT (missing_evidence)
    bam_s3 = _write_indexed_bam(
        tmp_path / "s3.bam",
        [{"SN": "chr_other", "LN": 500}],
        [{"chrom": "chr_other", "start0": 10, "cigar": [(0, 50)]}],
    )

    ev_hist = measure_sample_intron_evidence(
        bam_s1,
        sample_id="s1",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        strand="+",
        policy=HISTORICAL_READ_ELIGIBILITY_POLICY,
    )
    assert ev_hist.intron_length == 100
    assert ev_hist.intronic_body_depths is not None
    assert len(ev_hist.intronic_body_depths) == 100
    # Base 101 (index 0) is hit by reads 1, 2, 4, 5a -> depth == 4 (NOT dropped!)
    assert ev_hist.intronic_body_depths[0] == 4
    # Deletion bases [125..128] (intron offsets 24..27) have only reads 4 & 5a -> depth 2
    assert ev_hist.intronic_body_depths[24:28] == (2, 2, 2, 2)
    # Complete-intron-spanning reads == 1 (read 4 ONLY; two shorter reads 5a+5b do NOT count!)
    assert ev_hist.complete_intron_spanning_reads == 1
    # Exon-intron boundary reads: read 2 (left) + read 3 (right); read 4 has NO exon linkage!
    assert ev_hist.left_boundary_reads == 1
    assert ev_hist.right_boundary_reads == 1
    assert ev_hist.exon_intron_boundary_reads == 2
    assert ev_hist.donor_boundary_reads == 1
    assert ev_hist.acceptor_boundary_reads == 1
    # Historical eligibility includes duplicate/secondary/supplementary/MAPQ=0 -> 5 junction reads
    assert ev_hist.excision_junction_reads == 5
    assert ev_hist.flag_summary.duplicate_records == 1
    assert ev_hist.flag_summary.secondary_records == 1
    assert ev_hist.flag_summary.supplementary_records == 1
    assert ev_hist.flag_summary.mapq_zero_records == 1

    # Candidate strict policy excludes duplicate/secondary/supplementary/MAPQ=0 -> 1 junction read
    ev_strict = measure_sample_intron_evidence(
        bam_s1,
        sample_id="s1",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        strand="-",
        policy=CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY,
    )
    assert ev_strict.excision_junction_reads == 1
    # On minus strand, donor is right genomic boundary and acceptor is left genomic boundary
    assert ev_strict.donor_boundary_reads == ev_strict.right_boundary_reads
    assert ev_strict.acceptor_boundary_reads == ev_strict.left_boundary_reads

    # Single-base intron control [101, 101] (1 bp)
    ev_1bp = measure_sample_intron_evidence(
        bam_s1,
        sample_id="s1",
        chrom="chr1",
        intron_start=101,
        intron_end=101,
        strand="+",
        policy=CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY,
    )
    assert ev_1bp.intron_length == 1
    assert ev_1bp.intronic_body_depths == (4,)

    # Cohort measurement preserves sample-specific excision without cross-sample intersection
    cohort = measure_cohort_intron_evidence(
        [("s1", bam_s1), ("s2", bam_s2), ("s3", bam_s3)],
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        strand="+",
        policy=CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY,
        min_informative_reads=2,
    )
    by_id = {sample.sample_id: sample for sample in cohort.samples}
    assert by_id["s1"].excision_junction_reads == 1
    assert by_id["s1"].evidence_state == MeasurementEvidenceState.MEASURED
    # s2 has 0 excision junctions and only 1 total informative read (< min_informative_reads=2)
    assert by_id["s2"].excision_junction_reads == 0
    assert by_id["s2"].excision_state == MeasurementEvidenceState.MEASURED_ZERO
    assert by_id["s2"].evidence_state == MeasurementEvidenceState.INSUFFICIENT_EVIDENCE
    # s3 lacks chr1 -> MISSING_EVIDENCE with None counts (never fabricated 0)
    assert by_id["s3"].excision_junction_reads is None
    assert by_id["s3"].intronic_body_depths is None
    assert by_id["s3"].evidence_state == MeasurementEvidenceState.MISSING_EVIDENCE


def test_sci_08_strandedness_paired_dedup_and_historical_reproduction_mode(tmp_path: Path) -> None:
    """Verify assay strandedness, paired-fragment deduplication, and explicit reproduction mode."""
    from iDiffIR.measurement import (
        AssayStrandedness,
        PairedFragmentPolicy,
        ReadEligibilityPolicy,
        measure_sample_intron_evidence,
    )

    sq = [{"SN": "chr1", "LN": 500}]
    # Paired mates with identical QNAME both crossing left boundary, plus strandedness tags
    bam_pe = _write_indexed_bam(
        tmp_path / "pe.bam",
        sq,
        [
            # Pair 1: R1 reverse (0x1|0x2|0x10|0x40=0x53), R2 forward (0x1|0x2|0x80=0x83) -> RF '+'
            {
                "chrom": "chr1",
                "start0": 94,
                "cigar": [(0, 16)],
                "qname": "fragA",
                "flag": 0x53,
                "xs": "+",
            },
            {
                "chrom": "chr1",
                "start0": 95,
                "cigar": [(0, 16)],
                "qname": "fragA",
                "flag": 0x83,
                "xs": "+",
            },
            # Pair 2: R1 forward (0x1|0x2|0x40=0x43) -> FR '+' (wrong strand for RF '+')
            {
                "chrom": "chr1",
                "start0": 94,
                "cigar": [(0, 16)],
                "qname": "fragB",
                "flag": 0x43,
                "xs": "-",
            },
        ],
    )

    pol_rf_dedup = ReadEligibilityPolicy(
        policy_name="rf_dedup",
        strandedness=AssayStrandedness.RF_FIRST_STRAND,
        paired_fragment_policy=PairedFragmentPolicy.FRAGMENT_DEDUPLICATED_BY_QNAME,
    )
    ev_rf = measure_sample_intron_evidence(
        bam_pe,
        sample_id="pe_rf",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        strand="+",
        policy=pol_rf_dedup,
    )
    # fragA has 2 matching mates deduplicated to 1 left-boundary fragment; fragB excluded by RF
    assert ev_rf.left_boundary_reads == 1
    assert ev_rf.flag_summary.paired_records == 3
    assert ev_rf.flag_summary.proper_pair_records == 3
    assert ev_rf.flag_summary.excluded_records == 1

    pol_fr = ReadEligibilityPolicy(
        policy_name="fr_read_level",
        strandedness=AssayStrandedness.FR_SECOND_STRAND,
        paired_fragment_policy=PairedFragmentPolicy.READ_LEVEL_HISTORICAL,
    )
    ev_fr = measure_sample_intron_evidence(
        bam_pe,
        sample_id="pe_fr",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        strand="+",
        policy=pol_fr,
    )
    assert ev_fr.left_boundary_reads == 1  # fragB only

    pol_xs = ReadEligibilityPolicy(
        policy_name="xs_required",
        strandedness=AssayStrandedness.XS_TAG_REQUIRED,
    )
    ev_xs = measure_sample_intron_evidence(
        bam_pe,
        sample_id="pe_xs",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        strand="+",
        policy=pol_xs,
    )
    assert ev_xs.left_boundary_reads == 2  # both fragA mates have XS='+'

    # Explicit --inference-mode historical_reproduction CLI run stays quiet on stderr
    m_base, cfg_base, _, _, _ = _build_valid_ir_bundle(tmp_path / "repro_src")
    repro_out = tmp_path / "repro_out"
    cp_repro = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(repro_out),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--inference-mode",
            "historical_reproduction",
            "--assembly",
            "synth_repro",
            str(cfg_base.genemodel),
            str(cfg_base.factor1bamfiles[0]),
            str(cfg_base.factor2bamfiles[0]),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_repro.returncode == 0, cp_repro.stderr
    assert "[iDiffIR:qualification]" not in cp_repro.stderr
    repro_bundle = load_result_bundle(repro_out / "artifacts" / "manifest.json", verify_hashes=True)
    assert repro_bundle.manifest.inference_mode == "historical_reproduction"
    assert repro_bundle.manifest.qualified_significance_available is False
