"""R7 red-green regression controls for R6-F01 through R6-F07 (#63, IDIR-D-004..008)."""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import pysam
import pytest
from pydantic import ValidationError

from iDiffIR.genomespy import build_locus_genomespy_spec
from iDiffIR.measurement import (
    CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY,
    MeasurementEvidenceState,
    OverlapTranscriptionPolicy,
    PairedFragmentPolicy,
    ReadEligibilityPolicy,
    measure_cohort_intron_evidence,
    measure_sample_intron_evidence,
)
from iDiffIR.results import load_result_bundle, load_result_manifest
from tests.test_r5_scientific_persistence_and_identity import (
    _build_valid_ir_bundle,
    _bundle_hashes,
)

ROOT = Path(__file__).resolve().parents[1]


def _write_indexed_bam(
    path: Path,
    sq_entries: list[dict[str, Any]],
    reads: list[dict[str, Any]],
    *,
    rg_entries: list[dict[str, str]] | None = None,
) -> Path:
    header: dict[str, Any] = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq_entries}
    if rg_entries:
        header["RG"] = rg_entries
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
            if "rg" in spec and spec["rg"] is not None:
                seg.set_tag("RG", str(spec["rg"]))
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


# ============================================================================
# R6-F01: Qualification isolation across default-QV CLI, --no-artifacts, tables
# ============================================================================


def test_r6_f01_qualification_isolation_and_explicit_historical_reproduction(
    tmp_path: Path,
) -> None:
    """Default exploratory CLI must not write unqualified allDIRs.txt or legacy 'significant'."""
    _, cfg, _, _, _ = _build_valid_ir_bundle(tmp_path / "src")

    # 1. Default exploratory QV run: no allDIR*.txt, no dirTable.tex, no 'significant' col
    out_exp = tmp_path / "out_exploratory_qv"
    cp_exp = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_exp),
            "-c",
            "0.5",
            "--assembly",
            "synth_r7",
            str(cfg.genemodel),
            str(cfg.factor1bamfiles[0]),
            str(cfg.factor2bamfiles[0]),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_exp.returncode == 0, cp_exp.stderr
    assert (out_exp / "lists" / "allIntrons.txt").is_file()
    assert not (out_exp / "lists" / "allDIRs.txt").exists()
    assert not (out_exp / "lists" / "allDIRGenes.txt").exists()
    assert not (out_exp / "lists" / "dirTable.tex").exists()
    notice_exp = json.loads((out_exp / "qualification_notice.json").read_text(encoding="utf-8"))
    assert notice_exp["qualified_significance_available"] is False
    assert notice_exp["legacy_discovery_lists_written"] is False

    bundle = load_result_bundle(out_exp / "artifacts" / "manifest.json", verify_hashes=True)
    assert "significant" not in bundle.events.columns
    assert "significant" not in bundle.manifest.population.model_dump()
    assert bundle.events["historical_threshold_crossed"].to_list() == [True, True]
    assert bundle.events["scientifically_qualified_significant"].to_list() == [None, None]

    # 2. Default exploratory run WITH --no-artifacts still writes qualification_notice.json
    # and still withholds unqualified allDIRs.txt
    out_no_art = tmp_path / "out_no_artifacts"
    cp_no_art = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_no_art),
            "-c",
            "0.5",
            "--no-artifacts",
            str(cfg.genemodel),
            str(cfg.factor1bamfiles[0]),
            str(cfg.factor2bamfiles[0]),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_no_art.returncode == 0, cp_no_art.stderr
    assert not (out_no_art / "artifacts").exists()
    assert not (out_no_art / "lists" / "allDIRs.txt").exists()
    notice_no_art = json.loads(
        (out_no_art / "qualification_notice.json").read_text(encoding="utf-8")
    )
    assert notice_no_art["qualified_significance_available"] is False
    assert notice_no_art["legacy_discovery_lists_written"] is False

    # 3. Explicit --inference-mode historical_reproduction writes legacy allDIR*.txt & dirTable.tex
    out_repro = tmp_path / "out_reproduction_qv"
    cp_repro = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_repro),
            "-c",
            "0.5",
            "--inference-mode",
            "historical_reproduction",
            "--assembly",
            "synth_r7",
            str(cfg.genemodel),
            str(cfg.factor1bamfiles[0]),
            str(cfg.factor2bamfiles[0]),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_repro.returncode == 0, cp_repro.stderr
    assert (out_repro / "lists" / "allDIRs.txt").is_file()
    assert (out_repro / "lists" / "dirTable.tex").is_file()
    notice_repro = json.loads((out_repro / "qualification_notice.json").read_text(encoding="utf-8"))
    assert notice_repro["inference_mode"] == "historical_reproduction"
    assert notice_repro["legacy_discovery_lists_written"] is True
    assert notice_repro["qualified_significance_available"] is False


# ============================================================================
# R6-F02: Deletion-aware evidence semantics (cross-checked with pysam aligned_pairs)
# ============================================================================


def test_r6_f02_deletion_aware_cigar_semantics_and_pysam_oracle(tmp_path: Path) -> None:
    """Deletions (D) must NEVER manufacture intronic body, boundary, or complete-span support."""
    sq = [{"SN": "chr1", "LN": 500}]

    # 1. Exact director counterexample: 120M vs 10M100N10M vs 10M100D10M on intron [101, 200]
    bam_120m = _write_indexed_bam(
        tmp_path / "c120m.bam",
        sq,
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    bam_100n = _write_indexed_bam(
        tmp_path / "c100n.bam",
        sq,
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 10), (3, 100), (0, 10)]}],
    )
    bam_100d = _write_indexed_bam(
        tmp_path / "c100d.bam",
        sq,
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 10), (2, 100), (0, 10)]}],
    )

    ev_m = measure_sample_intron_evidence(
        bam_120m, sample_id="m", chrom="chr1", intron_start=101, intron_end=200, strand="+"
    )
    assert ev_m.intronic_body_depths == (1,) * 100
    assert ev_m.left_boundary_reads == 1
    assert ev_m.right_boundary_reads == 1
    assert ev_m.complete_intron_spanning_reads == 1
    assert ev_m.excision_junction_reads == 0

    ev_n = measure_sample_intron_evidence(
        bam_100n, sample_id="n", chrom="chr1", intron_start=101, intron_end=200, strand="+"
    )
    assert ev_n.intronic_body_depths == (0,) * 100
    assert ev_n.left_boundary_reads == 0
    assert ev_n.right_boundary_reads == 0
    assert ev_n.complete_intron_spanning_reads == 0
    assert ev_n.excision_junction_reads == 1

    ev_d = measure_sample_intron_evidence(
        bam_100d, sample_id="d", chrom="chr1", intron_start=101, intron_end=200, strand="+"
    )
    assert ev_d.intronic_body_depths == (0,) * 100
    assert ev_d.left_boundary_reads == 0
    assert ev_d.right_boundary_reads == 0
    assert ev_d.exon_intron_boundary_reads == 0
    assert ev_d.complete_intron_spanning_reads == 0
    assert ev_d.excision_junction_reads == 0
    assert ev_d.intronic_deletion_reads == 1
    assert ev_d.complete_intron_deletion_reads == 1

    # 2. Boundary deletion (10M1D10M deleting base 101 at pos0=100) must yield left_boundary=0
    bam_bdel = _write_indexed_bam(
        tmp_path / "bdel.bam",
        sq,
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 10), (2, 1), (0, 10)]}],
    )
    ev_bdel = measure_sample_intron_evidence(
        bam_bdel, sample_id="bdel", chrom="chr1", intron_start=101, intron_end=200, strand="-"
    )
    assert ev_bdel.left_boundary_reads == 0
    assert ev_bdel.acceptor_boundary_reads == 0
    assert ev_bdel.intronic_deletion_reads == 1

    # 3. Internal 2bp deletion (15M2D103M from pos0=90): boundaries aligned, NOT complete span
    bam_idel = _write_indexed_bam(
        tmp_path / "idel.bam",
        sq,
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 15), (2, 2), (0, 103)]}],
    )
    ev_idel = measure_sample_intron_evidence(
        bam_idel, sample_id="idel", chrom="chr1", intron_start=101, intron_end=200, strand="+"
    )
    assert ev_idel.left_boundary_reads == 1
    assert ev_idel.right_boundary_reads == 1
    assert ev_idel.complete_intron_spanning_reads == 0
    assert ev_idel.intronic_deletion_reads == 1
    assert ev_idel.complete_intron_deletion_reads == 0

    # 4. Cross-check exact aligned depth against pysam.get_aligned_pairs(matches_only=True)
    # for =/X/I/D/N CIGAR mix
    bam_mix = _write_indexed_bam(
        tmp_path / "mix.bam",
        sq,
        [
            {"chrom": "chr1", "start0": 90, "cigar": [(7, 10), (8, 50), (1, 4), (7, 50), (7, 10)]},
            {"chrom": "chr1", "start0": 90, "cigar": [(0, 15), (2, 5), (0, 100)]},
        ],
    )
    ev_mix = measure_sample_intron_evidence(
        bam_mix, sample_id="mix", chrom="chr1", intron_start=101, intron_end=200, strand="+"
    )
    expected_depths = [0] * 100
    with pysam.AlignmentFile(str(bam_mix), "rb") as stream:
        for read in stream.fetch("chr1", 99, 201):
            for _qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if rpos is not None and 100 <= rpos < 200:
                    expected_depths[rpos - 100] += 1
    assert ev_mix.intronic_body_depths == tuple(expected_depths)
    assert ev_mix.complete_intron_spanning_reads == 1  # =/X/I read only, NOT the D read


# ============================================================================
# R6-F03: Cohort reference identity reconciliation & provenance
# ============================================================================


def test_r6_f03_cohort_measurement_reconciles_reference_m5_as_and_provenance(
    tmp_path: Path,
) -> None:
    """Cohort measurement must reject M5/AS conflicts and expose reference provenance."""
    m5_a = hashlib.md5(b"A" * 500).hexdigest()
    m5_b = hashlib.md5(b"T" * 500).hexdigest()
    b_m5_a = _write_indexed_bam(
        tmp_path / "m5_a.bam",
        [{"SN": "chr1", "LN": 500, "M5": m5_a, "AS": "asm_v1"}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    b_m5_b = _write_indexed_bam(
        tmp_path / "m5_b.bam",
        [{"SN": "chr1", "LN": 500, "M5": m5_b, "AS": "asm_v1"}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    b_as_b = _write_indexed_bam(
        tmp_path / "as_b.bam",
        [{"SN": "chr1", "LN": 500, "M5": m5_a, "AS": "asm_v2"}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    b_no_m5 = _write_indexed_bam(
        tmp_path / "no_m5.bam",
        [{"SN": "chr1", "LN": 500}],
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}],
    )
    b_missing = _write_indexed_bam(
        tmp_path / "missing_c1.bam",
        [{"SN": "chr_other", "LN": 500}],
        [{"chrom": "chr_other", "start0": 10, "cigar": [(0, 50)]}],
    )

    with pytest.raises(ValueError, match="M5"):
        measure_cohort_intron_evidence(
            [("s1", b_m5_a), ("s2", b_m5_b)],
            chrom="chr1",
            intron_start=101,
            intron_end=200,
        )

    with pytest.raises(ValueError, match="assembly|AS"):
        measure_cohort_intron_evidence(
            [("s1", b_m5_a), ("s2", b_as_b)],
            chrom="chr1",
            intron_start=101,
            intron_end=200,
        )

    # Matching M5 + AS -> sequence_verified provenance + SHA-256 + thresholds preserved
    cohort_ok = measure_cohort_intron_evidence(
        [("s1", b_m5_a), ("s2", b_m5_a)],
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        min_boundary_anchor=2,
        min_informative_reads=1,
    )
    assert cohort_ok.reference_identity_evidence == "sequence_verified"
    assert cohort_ok.header_assembly == "asm_v1"
    assert cohort_ok.min_boundary_anchor == 2
    assert cohort_ok.min_informative_reads == 1
    assert len(cohort_ok.samples[0].bam_sha256) == 64

    # Absent M5/AS with partial contig coverage -> whole-cohort unresolved, subset
    # target_contig_identity_evidence=name_length_compatible; missing contig stays MISSING_EVIDENCE
    cohort_partial = measure_cohort_intron_evidence(
        [("s1", b_no_m5), ("s2", b_missing)],
        chrom="chr1",
        intron_start=101,
        intron_end=200,
    )
    assert cohort_partial.reference_identity_evidence == "unresolved"
    assert cohort_partial.reference_identity_scope == "partial_subset_target_contig"
    assert cohort_partial.target_contig_identity_evidence == "name_length_compatible"
    assert cohort_partial.target_contig_present_samples == ("s1",)
    assert cohort_partial.target_contig_missing_samples == ("s2",)
    assert cohort_partial.header_md5_verified_against_fasta is False
    assert cohort_partial.samples[1].evidence_state == MeasurementEvidenceState.MISSING_EVIDENCE


# ============================================================================
# R6-F04: Informative observation counting (no multi-category inflation)
# ============================================================================


def test_r6_f04_informative_observation_counting_distinct_units(tmp_path: Path) -> None:
    """One 120M read supporting left+right+complete span counts as 1 observation, not 3."""
    sq = [{"SN": "chr1", "LN": 500}]
    bam_one = _write_indexed_bam(
        tmp_path / "one_120m.bam",
        sq,
        [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)], "qname": "frag1"}],
    )
    ev_one_t3 = measure_sample_intron_evidence(
        bam_one,
        sample_id="one",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        min_informative_reads=3,
    )
    assert ev_one_t3.left_boundary_reads == 1
    assert ev_one_t3.right_boundary_reads == 1
    assert ev_one_t3.exon_intron_boundary_reads == 1
    assert ev_one_t3.complete_intron_spanning_reads == 1
    assert ev_one_t3.informative_observations == 1
    assert ev_one_t3.evidence_state == MeasurementEvidenceState.INSUFFICIENT_EVIDENCE

    ev_one_t1 = measure_sample_intron_evidence(
        bam_one,
        sample_id="one",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        min_informative_reads=1,
    )
    assert ev_one_t1.evidence_state == MeasurementEvidenceState.MEASURED

    # Three independent fragments pass min_informative_reads=3
    bam_three = _write_indexed_bam(
        tmp_path / "three_frags.bam",
        sq,
        [
            {"chrom": "chr1", "start0": 90, "cigar": [(0, 120)], "qname": "f1"},
            {"chrom": "chr1", "start0": 90, "cigar": [(0, 20)], "qname": "f2"},
            {"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 100), (0, 20)], "qname": "f3"},
        ],
    )
    ev_three = measure_sample_intron_evidence(
        bam_three,
        sample_id="three",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        min_informative_reads=3,
    )
    assert ev_three.informative_observations == 3
    assert ev_three.evidence_state == MeasurementEvidenceState.MEASURED


# ============================================================================
# R6-F05: Executable read-policy truthfulness (fragment depth, RG, overlap_policy)
# ============================================================================


def test_r6_f05_fragment_depth_unit_rg_disambiguation_and_overlap_policy_enforcement(
    tmp_path: Path,
) -> None:
    """Fragment dedup applies consistently to depths, respects RG, and rejects unenforced policy."""
    sq = [{"SN": "chr1", "LN": 500}]
    rgs = [{"ID": "lane1", "SM": "s1"}, {"ID": "lane2", "SM": "s1"}]
    bam_rg = _write_indexed_bam(
        tmp_path / "rg_mates.bam",
        sq,
        [
            # Two overlapping mates in lane1 sharing QNAME 'fragA'
            {
                "chrom": "chr1",
                "start0": 90,
                "cigar": [(0, 120)],
                "qname": "fragA",
                "flag": 0x63,
                "rg": "lane1",
            },
            {
                "chrom": "chr1",
                "start0": 90,
                "cigar": [(0, 120)],
                "qname": "fragA",
                "flag": 0x93,
                "rg": "lane1",
            },
            # Same QNAME 'fragA' in a DIFFERENT read group lane2 -> distinct fragment!
            {
                "chrom": "chr1",
                "start0": 90,
                "cigar": [(0, 120)],
                "qname": "fragA",
                "flag": 0x63,
                "rg": "lane2",
            },
        ],
        rg_entries=rgs,
    )

    frag_policy = ReadEligibilityPolicy(
        policy_name="frag_dedup_bam_only",
        paired_fragment_policy=PairedFragmentPolicy.FRAGMENT_DEDUPLICATED_BY_QNAME,
        overlap_policy=OverlapTranscriptionPolicy.ALLOW_ALL_HISTORICAL,
    )
    ev_frag = measure_sample_intron_evidence(
        bam_rg,
        sample_id="rg_test",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        policy=frag_policy,
    )
    assert ev_frag.count_unit == "fragment"
    assert ev_frag.depth_unit == "fragment_base"
    # lane1 mates deduplicated to 1; lane2 is distinct -> total 2 fragments across ALL metrics
    assert ev_frag.left_boundary_reads == 2
    assert ev_frag.complete_intron_spanning_reads == 2
    assert ev_frag.informative_observations == 2
    assert ev_frag.intronic_body_depths == (2,) * 100

    # Unenforced overlap_policy must be rejected fail-closed without annotation overlap context
    unenforceable_policy = ReadEligibilityPolicy(
        policy_name="unenforceable_overlap",
        overlap_policy=OverlapTranscriptionPolicy.SENSE_ONLY_EXCLUDE_OVERLAP_AMBIGUOUS,
    )
    with pytest.raises(ValueError, match="overlap_policy"):
        measure_sample_intron_evidence(
            bam_rg,
            sample_id="bad_pol",
            chrom="chr1",
            intron_start=101,
            intron_end=200,
            policy=unenforceable_policy,
        )

    # Default executable presets succeed without claiming unimplemented overlap exclusion
    ev_strict = measure_sample_intron_evidence(
        bam_rg,
        sample_id="strict_ok",
        chrom="chr1",
        intron_start=101,
        intron_end=200,
        policy=CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY,
    )
    assert ev_strict.policy.overlap_policy == OverlapTranscriptionPolicy.ALLOW_ALL_HISTORICAL
    assert "paired_fragment_policy" in ev_strict.enforced_policy_fields


# ============================================================================
# R6-F06: Explicit artifact schema version 2.0.0 rejecting 1.0.0
# ============================================================================


def test_r6_f06_artifact_schema_version_2_0_0_rejects_legacy_1_0_0(tmp_path: Path) -> None:
    """New qualification-aware bundles declare schema_version 2.0.0 and reject 1.0.0."""
    manifest_path, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "v2")
    manifest = load_result_manifest(manifest_path, verify_hashes=True)
    assert manifest.schema_version == "2.0.0"

    spec = build_locus_genomespy_spec(manifest_path, gene_id="gene1", expected_assembly="synth_r5")
    assert "artifact_schema=2.0.0" in str(spec["description"])

    # Mutate manifest to simulate an R5 1.0.0 artifact -> rejected cleanly on schema_version
    v1_data = json.loads(manifest_path.read_text(encoding="utf-8"))
    v1_data["schema_version"] = "1.0.0"
    v1_path = manifest_path.parent / "v1_manifest.json"
    v1_path.write_text(json.dumps(v1_data, indent=2) + "\n", encoding="utf-8")
    with pytest.raises((ValidationError, ValueError), match="2\\.0\\.0"):
        load_result_manifest(v1_path, verify_hashes=False)


# ============================================================================
# R6-F07: Actual CLI persists undefined-inference evidence & preserves prior bundle
# ============================================================================


def test_r6_f07_cli_persists_undefined_inference_and_preserves_prior_bundle(
    tmp_path: Path,
) -> None:
    """CLI durably records degenerate-null evidence while preserving prior valid bundles."""
    sq = [{"SN": "chr1", "LN": 800}]
    # Single-event GFF3 (guarantees zero-variance degenerate null)
    gff_single = tmp_path / "single.gff3"
    gff_single.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_only;Name=G_only",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G_only",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    reads_f1 = (
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}] * 8
    )
    reads_f2 = (
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 90, "cigar": [(0, 120)]}] * 2
    )
    b1 = _write_indexed_bam(tmp_path / "s_f1.bam", sq, reads_f1)
    b2 = _write_indexed_bam(tmp_path / "s_f2.bam", sq, reads_f2)

    # 1. Fresh outdir with single-event CLI -> non-zero exit + durable undefined-inference bundle
    out_single = tmp_path / "out_single"
    cp_single = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_single),
            "-c",
            "0.5",
            "--assembly",
            "synth_r7",
            str(gff_single),
            str(b1),
            str(b2),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_single.returncode != 0
    deg_manifest = out_single / "artifacts" / "manifest.json"
    assert deg_manifest.is_file(), "CLI did not persist undefined-inference manifest"
    deg_bundle = load_result_bundle(deg_manifest, verify_hashes=True)
    assert deg_bundle.manifest.execution_status == "undefined_inference"
    assert deg_bundle.manifest.inference_qualification == "undefined_degenerate_null"
    assert deg_bundle.manifest.qualified_significance_available is False
    assert deg_bundle.manifest.inference_failure_reason is not None
    assert deg_bundle.events["status"].to_list() == ["unassessable"]
    assert deg_bundle.events["p_value"].to_list() == [None]
    assert deg_bundle.events["statistic"][0] is not None
    assert not (out_single / "lists" / "allDIRs.txt").exists()

    # 2. Identical-statistics 2-event fixture -> same durable undefined-inference persistence
    gff_ident = tmp_path / "ident.gff3"
    gff_ident.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_i1;Name=G_i1",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G_i1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
                "chr1\tsrc\tgene\t401\t700\t.\t+\t.\tID=G_i2;Name=G_i2",
                "chr1\tsrc\tmRNA\t401\t700\t.\t+\t.\tID=T2;Parent=G_i2",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3;Parent=T2",
                "chr1\tsrc\texon\t601\t700\t.\t+\t.\tID=E4;Parent=T2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    b1_ident = _write_indexed_bam(
        tmp_path / "ident_f1.bam",
        sq,
        reads_f1
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 490, "cigar": [(0, 120)]}] * 8,
    )
    b2_ident = _write_indexed_bam(
        tmp_path / "ident_f2.bam",
        sq,
        reads_f2
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 490, "cigar": [(0, 120)]}] * 2,
    )
    out_ident = tmp_path / "out_ident"
    cp_ident = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_ident),
            "-c",
            "0.5",
            "--assembly",
            "synth_r7",
            str(gff_ident),
            str(b1_ident),
            str(b2_ident),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_ident.returncode != 0
    ident_bundle = load_result_bundle(out_ident / "artifacts" / "manifest.json", verify_hashes=True)
    assert ident_bundle.manifest.execution_status == "undefined_inference"
    assert ident_bundle.events.height == 2
    assert ident_bundle.events["p_value"].to_list() == [None, None]

    # 3. Under R8 (R7-F01), re-running any CLI invocation (including a failing single-event
    # run) against an outdir with existing managed outputs MUST fail closed before any write,
    # preserving the previously accepted bundle byte-for-byte untouched without writing
    # undefined_inference_artifacts/ or mutating prior outputs.
    valid_manifest, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "prior_valid")
    prior_outdir = valid_manifest.parent.parent
    prior_hashes = _bundle_hashes(valid_manifest.parent)

    cp_overwrite_fail = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(prior_outdir),
            "-c",
            "0.5",
            "--assembly",
            "synth_r7",
            str(gff_single),
            str(b1),
            str(b2),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_overwrite_fail.returncode != 0
    assert _bundle_hashes(valid_manifest.parent) == prior_hashes
    preserved = load_result_bundle(valid_manifest, verify_hashes=True)
    assert preserved.events.height == 2
    assert not (prior_outdir / "undefined_inference_artifacts").exists()
