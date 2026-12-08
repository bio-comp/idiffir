"""R8 regression suite for R7-F01, R7-F02, and R7-F03 scientific integrity corrections.

Covers:
- R7-F01: Fail-closed single-run output-directory contract preserving prior evidence byte-for-byte.
- R7-F02: Explicit schema 2.0.0 manifest & event execution-state semantic invariants.
- R7-F03: Pairwise shared-contig cohort reference reconciliation and truthful scope reporting.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import polars as pl
import pysam
import pytest

from iDiffIR.annotation import load_annotations
from iDiffIR.BamfileIO import validate_bam_inputs
from iDiffIR.config import EventType, IDiffIRRunConfig, InferenceMode, MultipleTestMethod
from iDiffIR.IntronModel import makeModels
from iDiffIR.measurement import (
    MeasurementEvidenceState,
    measure_cohort_intron_evidence,
)
from iDiffIR.results import (
    ExecutionStatus,
    InferenceQualificationState,
    load_result_bundle,
    write_result_artifacts,
)
from iDiffIR.Stat import computeIRStatistics

ROOT = Path(__file__).resolve().parents[1]
IDIFFIR_SCRIPT = ROOT / "scripts" / "idiffir.py"

MD5_A = "a" * 32
MD5_X = "b" * 32
MD5_Y = "c" * 32


def _write_indexed_bam(
    bam_path: Path,
    sq_entries: list[dict[str, Any]],
    reads: list[dict[str, Any]],
) -> Path:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq_entries}
    unsorted = bam_path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out_f:
        for idx, spec in enumerate(reads):
            seg = pysam.AlignedSegment(out_f.header)
            seg.query_name = str(spec.get("qname", f"r{idx}"))
            seg.reference_id = out_f.get_tid(str(spec["chrom"]))
            seg.reference_start = int(spec["start0"])
            cigar: list[tuple[int, int]] = list(spec["cigar"])
            seg.cigartuples = cigar
            qlen = sum(length for op, length in cigar if op in {0, 1, 4, 7, 8})
            seg.query_sequence = "A" * max(1, qlen)
            seg.query_qualities = pysam.qualitystring_to_array("I" * max(1, qlen))
            seg.mapping_quality = int(spec.get("mapq", 60))
            seg.flag = int(spec.get("flag", 0))
            out_f.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    unsorted.unlink()
    pysam.index(str(bam_path))
    return bam_path


def _write_two_gene_fixture(base_dir: Path) -> tuple[Path, Path, Path]:
    base_dir.mkdir(parents=True, exist_ok=True)
    gff = base_dir / "two_genes.gff3"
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
    sq = [{"SN": "chr1", "LN": 1000}]
    f1_reads: list[dict[str, object]] = (
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 18
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 500, "cigar": [(0, 100)]}] * 2
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 20
    )
    f2_reads: list[dict[str, object]] = (
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 2
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 500, "cigar": [(0, 100)]}] * 12
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 20
    )
    b1 = _write_indexed_bam(base_dir / "f1.bam", sq, f1_reads)
    b2 = _write_indexed_bam(base_dir / "f2.bam", sq, f2_reads)
    return gff, b1, b2


def _write_single_event_fixture(base_dir: Path) -> tuple[Path, Path, Path]:
    base_dir.mkdir(parents=True, exist_ok=True)
    gff = base_dir / "single.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1;Name=G1",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sq = [{"SN": "chr1", "LN": 500}]
    f1 = [
        {"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]},
        {"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]},
        {"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]},
    ] * 10
    f2 = [
        {"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]},
        {"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]},
    ] * 10 + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 2
    b1 = _write_indexed_bam(base_dir / "s_f1.bam", sq, f1)
    b2 = _write_indexed_bam(base_dir / "s_f2.bam", sq, f2)
    return gff, b1, b2


def _write_mixed_degenerate_fixture(base_dir: Path) -> tuple[Path, Path, Path]:
    """Two genes: G1 hits degenerate zero-variance null; G2 is untested (below coverage)."""
    base_dir.mkdir(parents=True, exist_ok=True)
    gff = base_dir / "mixed_deg.gff3"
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
    sq = [{"SN": "chr1", "LN": 1000}]
    # G1 has full intron coverage; G2 has 0 intron coverage (below_coverage_threshold)
    f1 = (
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 10
    )
    f2 = (
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 2
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 10
    )
    b1 = _write_indexed_bam(base_dir / "m_f1.bam", sq, f1)
    b2 = _write_indexed_bam(base_dir / "m_f2.bam", sq, f2)
    return gff, b1, b2


def _tree_hashes(root: Path) -> dict[str, str]:
    """Return a deterministic relative-path -> SHA-256 map for every file under root."""
    result: dict[str, str] = {}
    if not root.exists():
        return result
    for p in sorted(root.rglob("*")):
        if p.is_file() and not p.is_symlink():
            rel = p.relative_to(root).as_posix()
            result[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    return result


def _run_cli(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(IDIFFIR_SCRIPT), *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


# ============================================================================
# R7-F01: Single-run output-directory contract
# ============================================================================


def test_r7_f01_rejects_outdir_reuse_with_and_without_no_artifacts_preserving_hashes(
    tmp_path: Path,
) -> None:
    """Reusing a populated output directory (with or without --no-artifacts) fails closed."""
    gff, b1, b2 = _write_two_gene_fixture(tmp_path / "inputs")
    outdir = tmp_path / "run_repro"

    cp_init = _run_cli(
        [
            "-o",
            str(outdir),
            "--inference-mode",
            "historical_reproduction",
            "-m",
            "QV",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            "--genomespy-spec",
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp_init.returncode == 0, cp_init.stderr
    assert (outdir / "artifacts" / "manifest.json").is_file()
    assert (outdir / "qualification_notice.json").is_file()
    assert list((outdir / "genomespy").glob("*.genomespy.json"))
    assert (outdir / "lists" / "allDIRs.txt").is_file()

    before_hashes = _tree_hashes(outdir)
    assert before_hashes

    # Attempt 1: exploratory BH with --no-artifacts into same outdir
    cp_reuse_no_art = _run_cli(
        [
            "-o",
            str(outdir),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--no-artifacts",
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp_reuse_no_art.returncode != 0
    assert "fresh" in cp_reuse_no_art.stderr.lower() or "reuse" in cp_reuse_no_art.stderr.lower()
    assert _tree_hashes(outdir) == before_hashes

    # Attempt 2: exploratory BH with artifacts enabled into same outdir
    cp_reuse_art = _run_cli(
        [
            "-o",
            str(outdir),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp_reuse_art.returncode != 0
    assert "fresh" in cp_reuse_art.stderr.lower() or "reuse" in cp_reuse_art.stderr.lower()
    assert _tree_hashes(outdir) == before_hashes


def test_r7_f01_managed_outputs_without_manifest_do_not_bypass_reuse_protection(
    tmp_path: Path,
) -> None:
    """Lists, GenomeSpy specs, notices, or undefined bundles cannot bypass reuse protection."""
    gff, b1, b2 = _write_two_gene_fixture(tmp_path / "inputs")

    # 2a. Historical lists without a manifest
    dir_lists = tmp_path / "only_lists"
    (dir_lists / "lists").mkdir(parents=True)
    (dir_lists / "lists" / "allDIRs.txt").write_text("G1:101-200\n", encoding="utf-8")
    hashes_lists = _tree_hashes(dir_lists)
    cp_lists = _run_cli(["-o", str(dir_lists), "-m", "BH", "-c", "0.5", str(gff), str(b1), str(b2)])
    assert cp_lists.returncode != 0
    assert _tree_hashes(dir_lists) == hashes_lists

    # 2b. GenomeSpy outputs only
    dir_gs = tmp_path / "only_genomespy"
    (dir_gs / "genomespy").mkdir(parents=True)
    (dir_gs / "genomespy" / "G1.genomespy.json").write_text('{"stub": true}\n', encoding="utf-8")
    hashes_gs = _tree_hashes(dir_gs)
    cp_gs = _run_cli(["-o", str(dir_gs), "-m", "BH", "-c", "0.5", str(gff), str(b1), str(b2)])
    assert cp_gs.returncode != 0
    assert _tree_hashes(dir_gs) == hashes_gs

    # 2c. Legacy undefined_inference_artifacts directory only
    dir_undef_legacy = tmp_path / "only_undef_legacy"
    (dir_undef_legacy / "undefined_inference_artifacts").mkdir(parents=True)
    (dir_undef_legacy / "undefined_inference_artifacts" / "manifest.json").write_text(
        '{"stub": true}\n', encoding="utf-8"
    )
    hashes_undef_legacy = _tree_hashes(dir_undef_legacy)
    cp_ul = _run_cli(
        ["-o", str(dir_undef_legacy), "-m", "BH", "-c", "0.5", str(gff), str(b1), str(b2)]
    )
    assert cp_ul.returncode != 0
    assert _tree_hashes(dir_undef_legacy) == hashes_undef_legacy

    # 2d. qualification_notice.json only
    dir_notice = tmp_path / "only_notice"
    dir_notice.mkdir(parents=True)
    (dir_notice / "qualification_notice.json").write_text('{"stub": true}\n', encoding="utf-8")
    hashes_notice = _tree_hashes(dir_notice)
    cp_n = _run_cli(["-o", str(dir_notice), "-m", "BH", "-c", "0.5", str(gff), str(b1), str(b2)])
    assert cp_n.returncode != 0
    assert _tree_hashes(dir_notice) == hashes_notice


def test_r7_f01_fresh_and_empty_dirs_succeed_and_undefined_inference_preserved_on_repeat(
    tmp_path: Path,
) -> None:
    """Fresh/empty dirs work; fresh undefined inference exits nonzero & resists repeat clobber."""
    gff2, b1_2, b2_2 = _write_two_gene_fixture(tmp_path / "inputs2")
    gff1, b1_1, b2_1 = _write_single_event_fixture(tmp_path / "inputs1")

    # Fresh non-existent directory (exploratory BH)
    fresh_exp = tmp_path / "fresh_exp"
    cp_exp = _run_cli(
        [
            "-o",
            str(fresh_exp),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ]
    )
    assert cp_exp.returncode == 0, cp_exp.stderr
    assert not (fresh_exp / "lists" / "allDIRs.txt").exists()
    bundle_exp = load_result_bundle(fresh_exp / "artifacts" / "manifest.json", verify_hashes=True)
    assert (
        bundle_exp.manifest.execution_status
        == ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY
    )

    # Genuinely empty preexisting directory (historical reproduction QV)
    empty_repro = tmp_path / "empty_repro"
    empty_repro.mkdir()
    cp_repro = _run_cli(
        [
            "-o",
            str(empty_repro),
            "--inference-mode",
            "historical_reproduction",
            "-m",
            "QV",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ]
    )
    assert cp_repro.returncode == 0, cp_repro.stderr
    assert (empty_repro / "lists" / "allDIRs.txt").is_file()
    bundle_repro = load_result_bundle(
        empty_repro / "artifacts" / "manifest.json", verify_hashes=True
    )
    assert (
        bundle_repro.manifest.execution_status == ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION
    )

    # Fresh undefined-inference run persists diagnostics + nonzero exit status
    fresh_undef = tmp_path / "fresh_undef"
    cp_undef = _run_cli(
        [
            "-o",
            str(fresh_undef),
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff1),
            str(b1_1),
            str(b2_1),
        ]
    )
    assert cp_undef.returncode != 0
    undef_bundle = load_result_bundle(
        fresh_undef / "artifacts" / "manifest.json", verify_hashes=True
    )
    assert undef_bundle.manifest.execution_status == ExecutionStatus.UNDEFINED_INFERENCE
    assert (
        undef_bundle.manifest.inference_qualification
        == InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
    )
    assert (fresh_undef / "qualification_notice.json").is_file()

    # Repeated invocation after undefined inference MUST fail closed without altering prior evidence
    undef_hashes = _tree_hashes(fresh_undef)
    cp_repeat = _run_cli(
        [
            "-o",
            str(fresh_undef),
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ]
    )
    assert cp_repeat.returncode != 0
    assert _tree_hashes(fresh_undef) == undef_hashes


# ============================================================================
# R7-F02: Artifact execution-state semantic invariants
# ============================================================================


def _clone_bundle_with_manifest_edit(
    src_artifact_dir: Path,
    dst_artifact_dir: Path,
    mutator: dict[str, object] | None = None,
    *,
    remove_keys: tuple[str, ...] = (),
) -> Path:
    dst_artifact_dir.mkdir(parents=True, exist_ok=True)
    for pq in src_artifact_dir.glob("*.parquet"):
        (dst_artifact_dir / pq.name).write_bytes(pq.read_bytes())
    raw = json.loads((src_artifact_dir / "manifest.json").read_text(encoding="utf-8"))
    if mutator:
        raw.update(mutator)
    for key in remove_keys:
        raw.pop(key, None)
    target = dst_artifact_dir / "manifest.json"
    target.write_text(json.dumps(raw, indent=2) + "\n", encoding="utf-8")
    return target


def test_r7_f02_rejects_four_director_invalid_manifest_cases(tmp_path: Path) -> None:
    """Reproduce and reject all four director-observed invalid schema 2.0.0 manifests."""
    gff, b1, b2 = _write_two_gene_fixture(tmp_path / "inputs")
    outdir = tmp_path / "valid_two_event"
    cp = _run_cli(
        [
            "-o",
            str(outdir),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp.returncode == 0, cp.stderr
    src_art = outdir / "artifacts"
    base_bundle = load_result_bundle(src_art / "manifest.json", verify_hashes=True)
    assert base_bundle.manifest.population.tested == 2

    # Case 1: undefined_inference combined with 2 tested exploratory events
    m1 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "case1_undef_with_tested",
        {
            "execution_status": "undefined_inference",
            "inference_qualification": "undefined_degenerate_null",
            "inference_failure_reason": "injected contradiction",
        },
    )
    with pytest.raises(ValueError):
        load_result_bundle(m1, verify_hashes=True)

    # Case 2: completed_historical_reproduction combined with historical_exploratory mode
    m2 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "case2_repro_status_exploratory_mode",
        {
            "execution_status": "completed_historical_reproduction",
            "inference_mode": "historical_exploratory",
        },
    )
    with pytest.raises(ValueError):
        load_result_bundle(m2, verify_hashes=True)

    # Case 3: omitted schema_version must NOT silently default to 2.0.0
    m3 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "case3_missing_schema_version",
        remove_keys=("schema_version",),
    )
    with pytest.raises(ValueError):
        load_result_bundle(m3, verify_hashes=True)

    # Case 4: omitted execution_status must NOT silently default
    m4 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "case4_missing_execution_status",
        remove_keys=("execution_status",),
    )
    with pytest.raises(ValueError):
        load_result_bundle(m4, verify_hashes=True)


def test_r7_f02_additional_invariants_mixed_populations_and_roundtrips(tmp_path: Path) -> None:
    """Verify cross-field invariants, schema 1.0.0 rejection, mixed populations, and round trips."""
    gff, b1, b2 = _write_two_gene_fixture(tmp_path / "inputs")
    out_exp = tmp_path / "valid_exp"
    cp = _run_cli(
        [
            "-o",
            str(out_exp),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp.returncode == 0, cp.stderr
    src_art = out_exp / "artifacts"

    # Explicit schema 1.0.0 continues to be rejected
    m_v1 = _clone_bundle_with_manifest_edit(src_art, tmp_path / "v1", {"schema_version": "1.0.0"})
    with pytest.raises(ValueError, match="1.0.0"):
        load_result_bundle(m_v1, verify_hashes=True)

    # Completed exploratory with non-null failure reason rejected
    m_fail_reason = _clone_bundle_with_manifest_edit(
        src_art, tmp_path / "completed_with_failure", {"inference_failure_reason": "unexpected"}
    )
    with pytest.raises(ValueError):
        load_result_bundle(m_fail_reason, verify_hashes=True)

    # Completed exploratory with historical_reproduction mode rejected
    m_mode_mismatch = _clone_bundle_with_manifest_edit(
        src_art, tmp_path / "exp_status_repro_mode", {"inference_mode": "historical_reproduction"}
    )
    with pytest.raises(ValueError):
        load_result_bundle(m_mode_mismatch, verify_hashes=True)

    # Ambiguous generic 'significant' column remains absent
    valid_bundle = load_result_bundle(src_art / "manifest.json", verify_hashes=True)
    assert "significant" not in valid_bundle.events.columns
    assert "historical_threshold_crossed" in valid_bundle.events.columns
    assert "scientifically_qualified_significant" in valid_bundle.events.columns

    # Valid mixed undefined_inference population: 1 degenerate_null + 1 untested
    gff_mix, b1_mix, b2_mix = _write_mixed_degenerate_fixture(tmp_path / "mixed_inputs")
    out_mix = tmp_path / "mixed_undef"
    cp_mix = _run_cli(
        [
            "-o",
            str(out_mix),
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff_mix),
            str(b1_mix),
            str(b2_mix),
        ]
    )
    assert cp_mix.returncode != 0
    mix_bundle = load_result_bundle(out_mix / "artifacts" / "manifest.json", verify_hashes=True)
    assert mix_bundle.manifest.execution_status == ExecutionStatus.UNDEFINED_INFERENCE
    assert (
        mix_bundle.manifest.inference_qualification
        == InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
    )
    assert mix_bundle.manifest.population.total_events == 2
    assert mix_bundle.manifest.population.tested == 0
    assert mix_bundle.manifest.population.untested == 1
    assert mix_bundle.manifest.population.unassessable == 1
    assert set(mix_bundle.events["inference_qualification"].to_list()) == {
        "undefined_degenerate_null",
        "unassessable",
    }

    # Mutate undefined-inference bundle: missing failure reason -> rejected
    m_undef_no_reason = _clone_bundle_with_manifest_edit(
        out_mix / "artifacts",
        tmp_path / "undef_no_reason",
        {"inference_failure_reason": None},
    )
    with pytest.raises(ValueError):
        load_result_bundle(m_undef_no_reason, verify_hashes=True)

    # Mutate undefined-inference bundle: non-null p_value on degenerate row (rehashed) -> rejected
    bad_pval_dir = tmp_path / "undef_nonnull_pval"
    bad_pval_dir.mkdir()
    for pq in (out_mix / "artifacts").glob("*.parquet"):
        (bad_pval_dir / pq.name).write_bytes(pq.read_bytes())
    mut_events = pl.read_parquet(bad_pval_dir / "events.parquet").with_columns(
        pl.when(pl.col("inference_qualification") == "undefined_degenerate_null")
        .then(pl.lit(0.5))
        .otherwise(pl.col("p_value"))
        .alias("p_value")
    )
    mut_events.write_parquet(bad_pval_dir / "events.parquet")
    raw_mix = json.loads((out_mix / "artifacts" / "manifest.json").read_text(encoding="utf-8"))
    raw_mix["events_table"]["sha256"] = hashlib.sha256(
        (bad_pval_dir / "events.parquet").read_bytes()
    ).hexdigest()
    (bad_pval_dir / "manifest.json").write_text(
        json.dumps(raw_mix, indent=2) + "\n", encoding="utf-8"
    )
    with pytest.raises(ValueError):
        load_result_bundle(bad_pval_dir / "manifest.json", verify_hashes=True)

    # Legitimate completed exploratory run with 0 tested events (all untested below coverage)
    # Using a fresh BAM where neither gene meets coverage so 0 events are eligible
    zero_in = tmp_path / "zero_eligible_in"
    zero_in.mkdir()
    sq = [{"SN": "chr1", "LN": 1000}]
    zb1 = _write_indexed_bam(
        zero_in / "zf1.bam",
        sq,
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10,
    )
    zb2 = _write_indexed_bam(
        zero_in / "zf2.bam",
        sq,
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10,
    )
    out_zero_ok = tmp_path / "completed_zero_tested_ok"
    cp_z = _run_cli(
        [
            "-o",
            str(out_zero_ok),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r8",
            str(gff_mix),
            str(zb1),
            str(zb2),
        ]
    )
    assert cp_z.returncode == 0, cp_z.stderr
    zero_bundle = load_result_bundle(
        out_zero_ok / "artifacts" / "manifest.json", verify_hashes=True
    )
    assert (
        zero_bundle.manifest.execution_status
        == ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY
    )
    assert zero_bundle.manifest.population.tested == 0

    # Producer-side parity: contradictory write_result_artifacts call raises identical ValueError
    cfg_exp = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(b1,),
        factor2bamfiles=(b2,),
        outdir=tmp_path / "producer_parity",
        coverage=0.5,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="synth_r8",
        inference_mode=InferenceMode.HISTORICAL_EXPLORATORY,
    )
    preflight = validate_bam_inputs(cfg_exp.factor1bamfiles, cfg_exp.factor2bamfiles)
    catalog = load_annotations(cfg_exp.genemodel, reference_assembly="synth_r8")
    genes = makeModels(catalog, cfg_exp.outdir, verbose=False)
    computeIRStatistics(
        genes,
        cfg_exp.to_namespace(),
        preflight.valid_chroms,
        preflight.factor1_norm_factors,
        preflight.factor2_norm_factors,
    )
    with pytest.raises(ValueError):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg_exp,
            preflight=preflight,
            artifact_dir=tmp_path / "producer_bad_status",
            execution_status=ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION,
        )
    with pytest.raises(ValueError):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg_exp,
            preflight=preflight,
            artifact_dir=tmp_path / "producer_bad_undef",
            execution_status=ExecutionStatus.UNDEFINED_INFERENCE,
            inference_failure_reason="contradictory tested population",
        )
    # Additional discriminating control: undefined_inference on zero-tested bundle with ZERO
    # undefined_degenerate_null rows MUST be rejected
    bad_undef_zero = tmp_path / "undef_zero_no_deg"
    bad_undef_zero.mkdir()
    for pq in (out_zero_ok / "artifacts").glob("*.parquet"):
        (bad_undef_zero / pq.name).write_bytes(pq.read_bytes())
    raw_zero = json.loads((out_zero_ok / "artifacts" / "manifest.json").read_text(encoding="utf-8"))
    raw_zero["execution_status"] = "undefined_inference"
    raw_zero["inference_qualification"] = "undefined_degenerate_null"
    raw_zero["inference_failure_reason"] = "fabricated without degenerate row"
    (bad_undef_zero / "manifest.json").write_text(
        json.dumps(raw_zero, indent=2) + "\n", encoding="utf-8"
    )
    with pytest.raises(ValueError):
        load_result_bundle(bad_undef_zero / "manifest.json", verify_hashes=True)

    # Additional discriminating control: completed_unqualified_historical_exploratory cannot
    # contain a degenerate_zero_variance_null row
    bad_comp_deg = _clone_bundle_with_manifest_edit(
        out_mix / "artifacts",
        tmp_path / "completed_with_deg_row",
        {
            "execution_status": "completed_unqualified_historical_exploratory",
            "inference_qualification": "unqualified_historical_exploratory",
            "inference_failure_reason": None,
        },
    )
    with pytest.raises(ValueError):
        load_result_bundle(bad_comp_deg, verify_hashes=True)


# ============================================================================
# R7-F03: Pairwise cohort reference reconciliation & truthful evidence scope
# ============================================================================


def test_r7_f03_three_sample_counterexample_and_pairwise_conflicts(tmp_path: Path) -> None:
    """Pairwise conflicts fail even when the universal contig intersection is empty."""
    # Exact R7-F03 director counterexample:
    # A: chr1 (M5=A), chr2 (M5=X)
    # B: chr2 (M5=Y)
    # C: chr3
    bam_a = _write_indexed_bam(
        tmp_path / "sample_a.bam",
        [
            {"SN": "chr1", "LN": 500, "M5": MD5_A},
            {"SN": "chr2", "LN": 500, "M5": MD5_X},
        ],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    bam_b = _write_indexed_bam(
        tmp_path / "sample_b.bam",
        [{"SN": "chr2", "LN": 500, "M5": MD5_Y}],
        [{"chrom": "chr2", "start0": 10, "cigar": [(0, 50)]}],
    )
    bam_c = _write_indexed_bam(
        tmp_path / "sample_c.bam",
        [{"SN": "chr3", "LN": 500}],
        [{"chrom": "chr3", "start0": 10, "cigar": [(0, 50)]}],
    )

    with pytest.raises(ValueError, match="M5"):
        measure_cohort_intron_evidence(
            [("A", bam_a), ("B", bam_b), ("C", bam_c)],
            chrom="chr1",
            intron_start=101,
            intron_end=200,
        )

    # Pairwise non-target LN conflict with empty universal intersection
    bam_b_len = _write_indexed_bam(
        tmp_path / "sample_b_len.bam",
        [{"SN": "chr2", "LN": 600}],
        [{"chrom": "chr2", "start0": 10, "cigar": [(0, 50)]}],
    )
    with pytest.raises(ValueError, match="length"):
        measure_cohort_intron_evidence(
            [("A", bam_a), ("B", bam_b_len), ("C", bam_c)],
            chrom="chr1",
            intron_start=101,
            intron_end=200,
        )

    # Target-contig pairwise length and M5 conflicts with partial 3rd sample
    bam_d_len = _write_indexed_bam(
        tmp_path / "sample_d_len.bam",
        [{"SN": "chr1", "LN": 600, "M5": MD5_A}],
        [{"chrom": "chr1", "start0": 10, "cigar": [(0, 50)]}],
    )
    with pytest.raises(ValueError, match="length"):
        measure_cohort_intron_evidence(
            [("A", bam_a), ("D", bam_d_len), ("C", bam_c)],
            chrom="chr1",
            intron_start=101,
            intron_end=200,
        )

    bam_d_m5 = _write_indexed_bam(
        tmp_path / "sample_d_m5.bam",
        [{"SN": "chr1", "LN": 500, "M5": MD5_Y}],
        [{"chrom": "chr1", "start0": 10, "cigar": [(0, 50)]}],
    )
    with pytest.raises(ValueError, match="M5"):
        measure_cohort_intron_evidence(
            [("A", bam_a), ("D", bam_d_m5), ("C", bam_c)],
            chrom="chr1",
            intron_start=101,
            intron_end=200,
        )


def test_r7_f03_compatible_partial_dictionaries_and_truthful_scope(tmp_path: Path) -> None:
    """Compatible partial dictionaries keep MISSING_EVIDENCE and never overclaim proof."""
    bam_a = _write_indexed_bam(
        tmp_path / "compat_a.bam",
        [
            {"SN": "chr1", "LN": 500, "M5": MD5_A, "AS": "asm_v1"},
            {"SN": "chr2", "LN": 500, "M5": MD5_X, "AS": "asm_v1"},
        ],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    bam_b_ok = _write_indexed_bam(
        tmp_path / "compat_b.bam",
        [{"SN": "chr2", "LN": 500, "M5": MD5_X, "AS": "asm_v1"}],
        [{"chrom": "chr2", "start0": 10, "cigar": [(0, 50)]}],
    )
    bam_c = _write_indexed_bam(
        tmp_path / "compat_c.bam",
        [{"SN": "chr3", "LN": 500}],
        [{"chrom": "chr3", "start0": 10, "cigar": [(0, 50)]}],
    )

    partial = measure_cohort_intron_evidence(
        [("A", bam_a), ("B", bam_b_ok), ("C", bam_c)],
        chrom="chr1",
        intron_start=101,
        intron_end=200,
    )
    # Missing contigs remain MISSING_EVIDENCE, NOT incompatible reference
    assert partial.samples[0].evidence_state == MeasurementEvidenceState.MEASURED
    assert partial.samples[1].evidence_state == MeasurementEvidenceState.MISSING_EVIDENCE
    assert partial.samples[2].evidence_state == MeasurementEvidenceState.MISSING_EVIDENCE

    # Whole-cohort identity MUST NOT claim sequence_verified when only subset declares chr1
    assert partial.reference_identity_evidence == "unresolved"
    assert partial.reference_identity_scope == "partial_subset_target_contig"
    assert partial.target_contig_present_samples == ("A",)
    assert partial.target_contig_missing_samples == ("B", "C")
    assert partial.target_contig_identity_evidence == "sequence_verified"
    assert partial.header_md5_verified_against_fasta is False
    assert partial.header_assembly == "asm_v1"

    # All-sample matching M5 + AS: whole-cohort concordant, still not FASTA-verified
    bam_a2 = _write_indexed_bam(
        tmp_path / "compat_a2.bam",
        [{"SN": "chr1", "LN": 500, "M5": MD5_A, "AS": "asm_v1"}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    full_ok = measure_cohort_intron_evidence(
        [("A", bam_a), ("A2", bam_a2)],
        chrom="chr1",
        intron_start=101,
        intron_end=200,
    )
    assert full_ok.reference_identity_evidence == "sequence_verified"
    assert full_ok.reference_identity_scope == "all_samples_target_contig"
    assert full_ok.target_contig_present_samples == ("A", "A2")
    assert full_ok.target_contig_missing_samples == ()
    assert full_ok.header_md5_verified_against_fasta is False
    assert full_ok.header_assembly == "asm_v1"

    # All-sample without optional M5/AS: name_length_compatible
    bam_nom5_1 = _write_indexed_bam(
        tmp_path / "nom5_1.bam",
        [{"SN": "chr1", "LN": 500}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    bam_nom5_2 = _write_indexed_bam(
        tmp_path / "nom5_2.bam",
        [{"SN": "chr1", "LN": 500}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    full_nl = measure_cohort_intron_evidence(
        [("S1", bam_nom5_1), ("S2", bam_nom5_2)],
        chrom="chr1",
        intron_start=101,
        intron_end=200,
    )
    assert full_nl.reference_identity_evidence == "name_length_compatible"
    assert full_nl.reference_identity_scope == "all_samples_target_contig"
    assert full_nl.header_md5_verified_against_fasta is False
    assert full_nl.header_assembly is None
