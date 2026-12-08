"""R10 regression suite for R9-F01, R9-F02, and R9-F03 scientific & indexed-input contracts.

Covers:
- R9-F01: Shared authoritative assessment-reason contract across Stat.py and results.py (IR & SE).
- R9-F02: Operational indexed alignment access for staged BAM symlinks + canonical identity binding.
- R9-F03: Exact mandatory estimator disclosures, pre-coercion boolean krange rejection, and
          parameters.factorlabels <-> samples[*].condition_label consistency.
"""

from __future__ import annotations

import ast
import json
import shutil
from pathlib import Path
from typing import Any

import polars as pl
import pysam
import pytest

from iDiffIR.annotation import load_annotations
from iDiffIR.BamfileIO import validate_bam_inputs
from iDiffIR.config import EventType, IDiffIRRunConfig, InferenceMode, MultipleTestMethod
from iDiffIR.IntronModel import ExonModel, makeModels
from iDiffIR.results import (
    ESTIMATOR_LIMITATIONS,
    ExecutionStatus,
    QualificationNotice,
    load_result_bundle,
    write_result_artifacts,
)
from iDiffIR.Stat import computeIRStatistics, computeSEStatistics
from tests.test_r5_scientific_persistence_and_identity import _build_valid_ir_bundle
from tests.test_r8_scientific_integrity_corrections import (
    _clone_bundle_with_manifest_edit,
    _run_cli,
    _tree_hashes,
    _write_indexed_bam,
    _write_two_gene_fixture,
)
from tests.test_r9_scientific_and_numerical_integrity import _clone_and_mutate_events_rehashed

ROOT = Path(__file__).resolve().parents[1]


# ============================================================================
# R9-F01: Complete shared scientific assessment-reason contract (IR & SE)
# ============================================================================


def test_r9_f01_director_dexp_exceeded_cli_counterexample(tmp_path: Path) -> None:
    """Exact R9-F01 director CLI run (-d 1.01) must succeed and preserve both untested events."""
    gff, b1, b2 = _write_two_gene_fixture(tmp_path / "inputs")
    outdir = tmp_path / "out_dexp"
    cp = _run_cli(
        [
            "-c",
            "0.5",
            "-d",
            "1.01",
            "-m",
            "BH",
            "--assembly",
            "synth_r8",
            "-o",
            str(outdir),
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp.returncode == 0, cp.stderr
    assert (outdir / "artifacts" / "manifest.json").is_file()
    assert (outdir / "qualification_notice.json").is_file()

    bundle = load_result_bundle(outdir / "artifacts" / "manifest.json", verify_hashes=True)
    assert (
        bundle.manifest.execution_status
        == ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY
    )
    assert bundle.manifest.population.total_events == 2
    assert bundle.manifest.population.tested == 0
    assert bundle.manifest.population.untested == 2
    assert bundle.manifest.population.unassessable == 0
    assert bundle.events["status"].to_list() == ["untested", "untested"]
    assert bundle.events["status_reason"].to_list() == [
        "differential_gene_expression_exceeded",
        "differential_gene_expression_exceeded",
    ]
    assert bundle.events["inference_qualification"].to_list() == ["unassessable", "unassessable"]

    notice = QualificationNotice.model_validate_json(
        (outdir / "qualification_notice.json").read_text(encoding="utf-8")
    )
    assert notice.execution_status == ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY
    assert notice.legacy_discovery_lists_written is False


def test_r9_f01_shared_reason_contract_mechanical_exhaustiveness_and_all_filters(
    tmp_path: Path,
) -> None:
    """Verify mechanical producer/reader reason alignment and every legitimate IR & SE filter."""
    from iDiffIR.config import (
        ASSESSMENT_REASON_TO_STATUS,
        TESTED_ASSESSMENT_REASONS,
        UNASSESSABLE_ASSESSMENT_REASONS,
        UNTESTED_ASSESSMENT_REASONS,
        AssessmentReason,
        EventStatus,
    )

    # 1. Mechanical exhaustiveness & pairwise disjointness of the shared contract
    all_members = set(AssessmentReason)
    assert set(ASSESSMENT_REASON_TO_STATUS.keys()) == all_members
    assert TESTED_ASSESSMENT_REASONS.isdisjoint(UNTESTED_ASSESSMENT_REASONS)
    assert TESTED_ASSESSMENT_REASONS.isdisjoint(UNASSESSABLE_ASSESSMENT_REASONS)
    assert UNTESTED_ASSESSMENT_REASONS.isdisjoint(UNASSESSABLE_ASSESSMENT_REASONS)
    assert (
        TESTED_ASSESSMENT_REASONS | UNTESTED_ASSESSMENT_REASONS | UNASSESSABLE_ASSESSMENT_REASONS
    ) == {member.value for member in all_members}

    # Mechanical AST check: Stat.py must not emit raw string literals for reason fields
    stat_tree = ast.parse((ROOT / "iDiffIR" / "Stat.py").read_text(encoding="utf-8"))
    raw_reason_literals: list[tuple[int, str]] = []
    for node in ast.walk(stat_tree):
        if isinstance(node, ast.keyword) and node.arg in {
            "reason",
            "gene_status_reason",
        }:
            if isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
                raw_reason_literals.append((node.lineno, node.value.value))
    assert raw_reason_literals == [], f"Stat.py emitted raw reason strings: {raw_reason_literals}"

    # 2. IR producer exercising tested + antisense_gene_overlap + asymmetric_de_coverage_filter
    #    + below_coverage_threshold + zero_condition_expression + chrom_not_in_valid_bams
    gff_ir = tmp_path / "ir_all_filters.gff3"
    gff_ir.write_text(
        "\n".join(
            [
                "##gff-version 3",
                # G_TEST1: normal tested gene (higher retention in f1)
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_TEST1;Name=G_TEST1",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T_TEST1;Parent=G_TEST1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E_T1a;Parent=T_TEST1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E_T1b;Parent=T_TEST1",
                # G_TEST2: normal tested gene (higher retention in f2 -> nondegenerate)
                "chr1\tsrc\tgene\t401\t700\t.\t+\t.\tID=G_TEST2;Name=G_TEST2",
                "chr1\tsrc\tmRNA\t401\t700\t.\t+\t.\tID=T_TEST2;Parent=G_TEST2",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E_T2a;Parent=T_TEST2",
                "chr1\tsrc\texon\t601\t700\t.\t+\t.\tID=E_T2b;Parent=T_TEST2",
                # G_OVERLAP + G_ANTI: opposite-strand overlapping gene -> antisense_gene_overlap
                "chr1\tsrc\tgene\t801\t1100\t.\t+\t.\tID=G_OVERLAP;Name=G_OVERLAP",
                "chr1\tsrc\tmRNA\t801\t1100\t.\t+\t.\tID=T_OV;Parent=G_OVERLAP",
                "chr1\tsrc\texon\t801\t900\t.\t+\t.\tID=E_OVa;Parent=T_OV",
                "chr1\tsrc\texon\t1001\t1100\t.\t+\t.\tID=E_OVb;Parent=T_OV",
                "chr1\tsrc\tgene\t850\t1050\t.\t-\t.\tID=G_ANTI;Name=G_ANTI",
                "chr1\tsrc\tmRNA\t850\t1050\t.\t-\t.\tID=T_ANTI;Parent=G_ANTI",
                "chr1\tsrc\texon\t850\t1050\t.\t-\t.\tID=E_ANTI;Parent=T_ANTI",
                # G_ASYM: f1 higher gene expression (so f1Norm < f2Norm) & f2_cov < f1_cov ->
                # asymmetric_de_coverage_filter!
                "chr1\tsrc\tgene\t1201\t1500\t.\t+\t.\tID=G_ASYM;Name=G_ASYM",
                "chr1\tsrc\tmRNA\t1201\t1500\t.\t+\t.\tID=T_ASYM;Parent=G_ASYM",
                "chr1\tsrc\texon\t1201\t1300\t.\t+\t.\tID=E_ASa;Parent=T_ASYM",
                "chr1\tsrc\texon\t1401\t1500\t.\t+\t.\tID=E_ASb;Parent=T_ASYM",
                # G_LOWCOV: expressed exons, 0 intron coverage -> below_coverage_threshold
                "chr1\tsrc\tgene\t1601\t1900\t.\t+\t.\tID=G_LOWCOV;Name=G_LOWCOV",
                "chr1\tsrc\tmRNA\t1601\t1900\t.\t+\t.\tID=T_LOW;Parent=G_LOWCOV",
                "chr1\tsrc\texon\t1601\t1700\t.\t+\t.\tID=E_LCa;Parent=T_LOW",
                "chr1\tsrc\texon\t1801\t1900\t.\t+\t.\tID=E_LCb;Parent=T_LOW",
                # G_ZERO: 0 reads in f2 -> zero_condition_expression
                "chr1\tsrc\tgene\t2001\t2300\t.\t+\t.\tID=G_ZERO;Name=G_ZERO",
                "chr1\tsrc\tmRNA\t2001\t2300\t.\t+\t.\tID=T_ZERO;Parent=G_ZERO",
                "chr1\tsrc\texon\t2001\t2100\t.\t+\t.\tID=E_Za;Parent=T_ZERO",
                "chr1\tsrc\texon\t2201\t2300\t.\t+\t.\tID=E_Zb;Parent=T_ZERO",
                # G_MISS: on chr_absent -> chrom_not_in_valid_bams
                "chr_absent\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_MISS;Name=G_MISS",
                "chr_absent\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T_MISS;Parent=G_MISS",
                "chr_absent\tsrc\texon\t1\t100\t.\t+\t.\tID=E_Ma;Parent=T_MISS",
                "chr_absent\tsrc\texon\t201\t300\t.\t+\t.\tID=E_Mb;Parent=T_MISS",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sq_ir = [{"SN": "chr1", "LN": 3000}]
    f1_ir: list[dict[str, Any]] = (
        # G_TEST1: equal gene depth in f1/f2, intron covered in both
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 16
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 20
        # G_TEST2
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 500, "cigar": [(0, 100)]}] * 4
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 20
        # G_OVERLAP
        + [{"chrom": "chr1", "start0": 800, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 900, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 1000, "cigar": [(0, 100)]}] * 10
        # G_ASYM: high exon depth in f1 (30 vs 10 in f2 => f1Norm < f2Norm) & full intron cov=1.0
        + [{"chrom": "chr1", "start0": 1200, "cigar": [(0, 100)]}] * 30
        + [{"chrom": "chr1", "start0": 1300, "cigar": [(0, 100)]}] * 8
        + [{"chrom": "chr1", "start0": 1400, "cigar": [(0, 100)]}] * 30
        # G_LOWCOV: exons covered, intron 0
        + [{"chrom": "chr1", "start0": 1600, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 1800, "cigar": [(0, 100)]}] * 10
        # G_ZERO: covered in f1 only
        + [{"chrom": "chr1", "start0": 2000, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 2200, "cigar": [(0, 100)]}] * 10
    )
    f2_ir: list[dict[str, Any]] = (
        # G_TEST1
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 100, "cigar": [(0, 100)]}] * 4
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 20
        # G_TEST2
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 20
        + [{"chrom": "chr1", "start0": 500, "cigar": [(0, 100)]}] * 14
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 20
        # G_OVERLAP
        + [{"chrom": "chr1", "start0": 800, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 900, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 1000, "cigar": [(0, 100)]}] * 10
        # G_ASYM: lower exon depth in f2 (10) & partial intron cov=0.5 (< f1_cov=1.0)
        + [{"chrom": "chr1", "start0": 1200, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 1300, "cigar": [(0, 50)]}] * 4
        + [{"chrom": "chr1", "start0": 1400, "cigar": [(0, 100)]}] * 10
        # G_LOWCOV
        + [{"chrom": "chr1", "start0": 1600, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 1800, "cigar": [(0, 100)]}] * 10
    )
    b1_ir = _write_indexed_bam(tmp_path / "ir_f1.bam", sq_ir, f1_ir)
    b2_ir = _write_indexed_bam(tmp_path / "ir_f2.bam", sq_ir, f2_ir)

    out_ir = tmp_path / "ir_mixed_out"
    cp_ir = _run_cli(
        [
            "-o",
            str(out_ir),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r10",
            str(gff_ir),
            str(b1_ir),
            str(b2_ir),
        ]
    )
    assert cp_ir.returncode == 0, cp_ir.stderr
    ir_bundle = load_result_bundle(out_ir / "artifacts" / "manifest.json", verify_hashes=True)
    by_gene = {
        str(row["gene_id"]): (str(row["status"]), str(row["status_reason"]))
        for row in ir_bundle.events.to_dicts()
    }
    assert by_gene["G_TEST1"] == ("tested", "tested")
    assert by_gene["G_TEST2"] == ("tested", "tested")
    assert by_gene["G_OVERLAP"] == ("untested", "antisense_gene_overlap")
    assert by_gene["G_ASYM"] == ("untested", "asymmetric_de_coverage_filter")
    assert by_gene["G_LOWCOV"] == ("untested", "below_coverage_threshold")
    assert by_gene["G_ZERO"] == ("unassessable", "zero_condition_expression")
    assert by_gene["G_MISS"] == ("unassessable", "chrom_not_in_valid_bams")
    assert ir_bundle.manifest.population.total_events == 7
    assert ir_bundle.manifest.population.tested == 2
    assert ir_bundle.manifest.population.untested == 3
    assert ir_bundle.manifest.population.unassessable == 2

    # 3. SE producer exercising asymmetric_de_boundary_filter via real CLI
    gff_se = tmp_path / "se_asym.gff3"
    gff_se.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=GSE_ASYM;Name=GSE_ASYM",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T1;Parent=GSE_ASYM",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3;Parent=T1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T2;Parent=GSE_ASYM",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E4;Parent=T2",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E5;Parent=T2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sq_se = [{"SN": "chr1", "LN": 800}]
    # f1 strongly higher expression than f2 with -d 1.1 triggers asymmetric_de_boundary_filter
    se_f1 = _write_indexed_bam(
        tmp_path / "se_asym_f1.bam",
        sq_se,
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 30
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 25
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 30
        + [{"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 300), (0, 20)]}] * 4,
    )
    se_f2 = _write_indexed_bam(
        tmp_path / "se_asym_f2.bam",
        sq_se,
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 5
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 4
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 5
        + [{"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 300), (0, 20)]}] * 4
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 71,
    )
    out_se = tmp_path / "se_asym_out"
    cp_se = _run_cli(
        [
            "-o",
            str(out_se),
            "-e",
            "SE",
            "-c",
            "0.5",
            "-d",
            "1.1",
            "-m",
            "BH",
            "--assembly",
            "synth_r10",
            str(gff_se),
            str(se_f1),
            str(se_f2),
        ]
    )
    assert cp_se.returncode == 0, cp_se.stderr
    se_bundle = load_result_bundle(out_se / "artifacts" / "manifest.json", verify_hashes=True)
    assert se_bundle.events["status"].to_list() == ["untested"]
    assert se_bundle.events["status_reason"].to_list() == ["asymmetric_de_boundary_filter"]
    assert se_bundle.manifest.population.untested == 1

    # 4. Reject deliberately invalid status/reason combinations (rehashed)
    # 4a. tested event with untested reason (antisense_gene_overlap) -> rejected
    bad1 = _clone_and_mutate_events_rehashed(
        out_ir / "artifacts",
        tmp_path / "bad_tested_antisense",
        lambda df: df.with_columns(
            pl.when(pl.col("status") == "tested")
            .then(pl.lit("antisense_gene_overlap"))
            .otherwise(pl.col("status_reason"))
            .alias("status_reason")
        ),
    )
    with pytest.raises(ValueError, match="status_reason"):
        load_result_bundle(bad1, verify_hashes=True)

    # 4b. untested event with unassessable reason -> rejected
    bad2 = _clone_and_mutate_events_rehashed(
        out_ir / "artifacts",
        tmp_path / "bad_untested_unassessable",
        lambda df: df.with_columns(
            pl.when(pl.col("status") == "untested")
            .then(pl.lit("zero_condition_expression"))
            .otherwise(pl.col("status_reason"))
            .alias("status_reason")
        ),
    )
    with pytest.raises(ValueError, match="status_reason"):
        load_result_bundle(bad2, verify_hashes=True)

    # 4c. unassessable event with arbitrary unknown reason -> rejected
    bad3 = _clone_and_mutate_events_rehashed(
        out_ir / "artifacts",
        tmp_path / "bad_unknown_reason",
        lambda df: df.with_columns(
            pl.when(pl.col("status") == "unassessable")
            .then(pl.lit("fabricated_unknown_reason"))
            .otherwise(pl.col("status_reason"))
            .alias("status_reason")
        ),
    )
    with pytest.raises(ValueError, match="status_reason"):
        load_result_bundle(bad3, verify_hashes=True)

    assert EventStatus.TESTED == ASSESSMENT_REASON_TO_STATUS[AssessmentReason.TESTED]


# ============================================================================
# R9-F02: Preserve validated indexed alignment access for staged BAM symlinks
# ============================================================================


def test_r9_f02_staged_symlink_bams_with_adjacent_indexes_and_alias_binding(
    tmp_path: Path,
) -> None:
    """Staged symlink BAMs with adjacent BAI indexes succeed and match direct-indexed evidence."""
    gff, direct_b1, direct_b2 = _write_two_gene_fixture(tmp_path / "direct_inputs")

    # Build exact director layout: targets/ has unindexed BAMs; staging/ has symlinks + .bai
    targets = tmp_path / "targets"
    staging = tmp_path / "staging"
    targets.mkdir()
    staging.mkdir()

    target_b1 = targets / "f1_target.bam"
    target_b2 = targets / "f2_target.bam"
    shutil.copy2(direct_b1, target_b1)
    shutil.copy2(direct_b2, target_b2)
    assert not target_b1.with_suffix(".bam.bai").exists()
    assert not target_b2.with_suffix(".bam.bai").exists()

    staged_b1 = staging / "f1_staged.bam"
    staged_b2 = staging / "f2_staged.bam"
    staged_b1.symlink_to(target_b1)
    staged_b2.symlink_to(target_b2)
    shutil.copy2(direct_b1.with_suffix(".bam.bai"), staging / "f1_staged.bam.bai")
    shutil.copy2(direct_b2.with_suffix(".bam.bai"), staging / "f2_staged.bam.bai")

    # Verify exact pysam index-resolution precondition from director review
    with pysam.AlignmentFile(str(staged_b1), "rb") as f_s1:
        assert f_s1.has_index() is True
    with pysam.AlignmentFile(str(staged_b2), "rb") as f_s2:
        assert f_s2.has_index() is True
    with pysam.AlignmentFile(str(target_b1), "rb") as f_t1:
        assert f_t1.has_index() is False
    with pysam.AlignmentFile(str(target_b2), "rb") as f_t2:
        assert f_t2.has_index() is False

    # Run CLI on directly indexed fixture (oracle)
    out_direct = tmp_path / "out_direct"
    cp_dir = _run_cli(
        [
            "-o",
            str(out_direct),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r10",
            str(gff),
            str(direct_b1),
            str(direct_b2),
        ]
    )
    assert cp_dir.returncode == 0, cp_dir.stderr
    direct_bundle = load_result_bundle(
        out_direct / "artifacts" / "manifest.json", verify_hashes=True
    )

    # Run CLI on staged symlinks with adjacent .bai indexes
    out_staged = tmp_path / "out_staged"
    cp_stg = _run_cli(
        [
            "-o",
            str(out_staged),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r10",
            str(gff),
            str(staged_b1),
            str(staged_b2),
        ]
    )
    assert cp_stg.returncode == 0, cp_stg.stderr
    staged_bundle = load_result_bundle(
        out_staged / "artifacts" / "manifest.json", verify_hashes=True
    )

    # Exact per-condition coverage, junctions, and events match directly indexed oracle
    assert staged_bundle.coverage.to_dicts() == direct_bundle.coverage.to_dicts()
    assert staged_bundle.junctions.to_dicts() == direct_bundle.junctions.to_dicts()
    assert staged_bundle.events.to_dicts() == direct_bundle.events.to_dicts()

    # Path-alias negative controls: aliases cannot bypass binding; prior bundle stays intact
    alias_b1 = staging / "alias_f1.bam"
    alias_b1.symlink_to(target_b1)
    shutil.copy2(direct_b1.with_suffix(".bam.bai"), staging / "alias_f1.bam.bai")

    alias_b2 = staging / "alias_f2.bam"
    alias_b2.symlink_to(target_b2)
    shutil.copy2(direct_b2.with_suffix(".bam.bai"), staging / "alias_f2.bam.bai")

    cfg_staged = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(staged_b1,),
        factor2bamfiles=(staged_b2,),
        outdir=tmp_path / "staged_api_out",
        coverage=0.5,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="synth_r10",
        inference_mode=InferenceMode.HISTORICAL_EXPLORATORY,
    )
    pre_staged = validate_bam_inputs(cfg_staged.factor1bamfiles, cfg_staged.factor2bamfiles)
    cat_staged = load_annotations(cfg_staged.genemodel, reference_assembly="synth_r10")
    genes_staged = makeModels(cat_staged, cfg_staged.outdir, verbose=False)
    computeIRStatistics(
        genes_staged,
        cfg_staged.to_namespace(),
        pre_staged.valid_chroms,
        pre_staged.factor1_norm_factors,
        pre_staged.factor2_norm_factors,
    )
    prior_hashes = _tree_hashes(out_staged / "artifacts")

    # Alias pointing to SAME target (different operational path) -> rejected, prior bundle untouched
    cfg_same_target_alias = cfg_staged.model_copy(update={"factor1bamfiles": (alias_b1,)})
    with pytest.raises(ValueError, match="mismatch|factor1"):
        write_result_artifacts(
            catalog=cat_staged,
            gene_records=genes_staged,
            config=cfg_same_target_alias,
            preflight=pre_staged,
            artifact_dir=out_staged / "artifacts",
        )
    assert _tree_hashes(out_staged / "artifacts") == prior_hashes

    # Swapped-target alias (alias_f2 in factor1 slot) -> rejected, prior bundle untouched
    cfg_swapped_alias = cfg_staged.model_copy(
        update={"factor1bamfiles": (alias_b2,), "factor2bamfiles": (alias_b1,)}
    )
    with pytest.raises(ValueError, match="mismatch|factor1"):
        write_result_artifacts(
            catalog=cat_staged,
            gene_records=genes_staged,
            config=cfg_swapped_alias,
            preflight=pre_staged,
            artifact_dir=out_staged / "artifacts",
        )
    assert _tree_hashes(out_staged / "artifacts") == prior_hashes


# ============================================================================
# R9-F03: Complete metadata validation contract
# ============================================================================


def test_r9_f03_rejects_three_director_metadata_defects_and_accepts_superset_disclosures(
    tmp_path: Path,
) -> None:
    """Reject collapsed limitations, bool krange, and reversed factorlabels; allow extra notes."""
    manifest_path, config, _cat, _pre, _genes = _build_valid_ir_bundle(tmp_path / "base")
    src_art = manifest_path.parent
    raw = json.loads(manifest_path.read_text(encoding="utf-8"))

    # Case 1: Collapsed single-string limitation listing only IDs -> rejected on manifest & notice
    m1 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "f03_collapsed_limitations",
        {"estimator_limitations": ["SCI-01 SCI-02 SCI-03 SCI-04 SCI-05"]},
    )
    with pytest.raises(ValueError, match="estimator_limitations|disclosure"):
        load_result_bundle(m1, verify_hashes=True)

    with pytest.raises(ValueError, match="estimator_limitations|disclosure"):
        QualificationNotice(
            inference_mode=InferenceMode.HISTORICAL_EXPLORATORY,
            inference_qualification="unqualified_historical_exploratory",  # type: ignore[arg-type]
            execution_status=ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY,
            mult_test=MultipleTestMethod.BH,
            event_type=EventType.IR,
            legacy_discovery_lists_written=False,
            estimator_limitations=("SCI-01 SCI-02 SCI-03 SCI-04 SCI-05",),
        )

    # Case 2: Boolean krange=[true, 4] -> rejected BEFORE coercion on manifest & config
    bad_krange_params = dict(raw["parameters"])
    bad_krange_params["krange"] = [True, 4]
    m2 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "f03_bool_krange",
        {"parameters": bad_krange_params},
    )
    with pytest.raises(ValueError, match="bool|krange"):
        load_result_bundle(m2, verify_hashes=True)

    with pytest.raises(ValueError, match="bool|krange"):
        IDiffIRRunConfig(
            genemodel=config.genemodel,
            factor1bamfiles=config.factor1bamfiles,
            factor2bamfiles=config.factor2bamfiles,
            krange=(True, 4),
        )

    # Case 3: Reversed parameters.factorlabels while samples keep original labels -> rejected
    orig_labels = raw["parameters"]["factorlabels"]
    assert len(orig_labels) == 2 and orig_labels[0] != orig_labels[1]
    bad_label_params = dict(raw["parameters"])
    bad_label_params["factorlabels"] = [orig_labels[1], orig_labels[0]]
    m3 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "f03_reversed_factorlabels",
        {"parameters": bad_label_params},
    )
    with pytest.raises(ValueError, match="condition_label|factorlabels"):
        load_result_bundle(m3, verify_hashes=True)

    # Also enforce non-empty factorlabels on IDiffIRRunConfig to match RunParametersSnapshot
    with pytest.raises(ValueError, match="factorlabels"):
        IDiffIRRunConfig(
            genemodel=config.genemodel,
            factor1bamfiles=config.factor1bamfiles,
            factor2bamfiles=config.factor2bamfiles,
            factorlabels=("   ", "Wildtype"),
        )

    # Positive control: authoritative ESTIMATOR_LIMITATIONS + extra disclosure accepted
    m_extra = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "f03_extra_disclosure_ok",
        {
            "estimator_limitations": [
                *ESTIMATOR_LIMITATIONS,
                "NOTE-01 (synthetic_qc): Synthetic benchmark run for local qualification only.",
            ]
        },
    )
    ok_bundle = load_result_bundle(m_extra, verify_hashes=True)
    assert len(ok_bundle.manifest.estimator_limitations) == len(ESTIMATOR_LIMITATIONS) + 1
    assert ok_bundle.manifest.schema_version == "2.0.0"

    # Suppress unused-import warnings for computeSEStatistics/ExonModel (checked via CLI above)
    assert callable(computeSEStatistics) and ExonModel is not None
