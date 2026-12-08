"""End-to-end integration tests for standalone iDiffIR CLIs (no SpliceGrapher/Matplotlib)."""

from __future__ import annotations

import csv
import gzip
import math
import subprocess
import sys
from pathlib import Path

import pytest

from iDiffIR.annotation import load_annotations
from iDiffIR.splice_core.graph import build_gene_splice_graph
from tests.helpers.alignment_fixture_builder import build_alignment_fixture
from tests.helpers.idiffir_fixture_builder import build_fixture

ROOT = Path(__file__).resolve().parents[1]
IDIFFIR_SCRIPT = ROOT / "scripts" / "idiffir.py"


def _run_idiffir(
    model: Path,
    factor1_bam: Path,
    factor2_bam: Path,
    output_dir: Path,
    *extra_args: str,
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            str(IDIFFIR_SCRIPT),
            str(model),
            str(factor1_bam),
            str(factor2_bam),
            "-p",
            "1",
            "-c",
            "0.1",
            "-o",
            str(output_dir),
            *extra_args,
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def _read_introns_table(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _assert_bounded_probability_fields(rows: list[dict[str, str]]) -> None:
    for row in rows:
        for field in ("pValue", "adjPValue"):
            value = float(row[field])
            assert math.isfinite(value)
            assert 0.0 <= value <= 1.0


def _write_strict_gtf(path: Path) -> Path:
    path.write_text(
        'chr1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "gene_gtf1"; transcript_id "gene_gtf1.1";\n'
        'chr1\ttest\texon\t201\t300\t.\t+\t.\tgene_id "gene_gtf1"; transcript_id "gene_gtf1.1";\n'
        'chr1\ttest\texon\t401\t500\t.\t+\t.\tgene_id "gene_gtf2"; transcript_id "gene_gtf2.1";\n'
        'chr1\ttest\texon\t601\t700\t.\t+\t.\tgene_id "gene_gtf2"; transcript_id "gene_gtf2.1";\n',
        encoding="utf-8",
    )
    return path


def _run_gff3_fixture(tmp_path: Path) -> list[dict[str, str]]:
    tmp_path.mkdir(parents=True, exist_ok=True)
    fixture = build_fixture(tmp_path)
    out_dir = tmp_path / "out"
    result = _run_idiffir(fixture.gff3, fixture.factor1_bam, fixture.factor2_bam, out_dir)
    assert result.returncode == 0, result.stdout + result.stderr
    return _read_introns_table(out_dir / "lists" / "allIntrons.txt")


@pytest.mark.integration
def test_idiffir_gff3_end_to_end_outputs_directional_ir_metrics(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    out_dir = tmp_path / "out"

    result = _run_idiffir(fixture.gff3, fixture.factor1_bam, fixture.factor2_bam, out_dir)
    assert result.returncode == 0, result.stdout + result.stderr

    lists_dir = out_dir / "lists"
    introns_path = lists_dir / "allIntrons.txt"
    assert introns_path.exists()
    assert not (lists_dir / "allDIRs.txt").exists()
    assert not (lists_dir / "allDIRGenes.txt").exists()
    assert (out_dir / "qualification_notice.json").exists()
    assert (out_dir / "artifacts" / "manifest.json").exists()

    rows = _read_introns_table(introns_path)
    assert rows
    assert {row["geneID"] for row in rows} == {"gene1", "gene2"}
    _assert_bounded_probability_fields(rows)

    gene1_rows = [row for row in rows if row["geneID"] == "gene1"]
    assert gene1_rows
    row = gene1_rows[0]
    assert float(row["logFoldChange"]) > 0
    assert float(row["IRR_ratio_diff"]) > 0
    assert float(row["IRRratio_1"]) > float(row["IRRratio_2"])


@pytest.mark.integration
def test_gtf_loader_regression_path_processes_gene_and_builds_graph(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    catalog = load_annotations(fixture.gtf)
    genes = catalog.genes_for_chrom("chr1")
    assert genes
    graph = build_gene_splice_graph(genes[0])
    assert len(graph.nodes()) > 0


@pytest.mark.integration
def test_idiffir_gtf_end_to_end_runs_and_writes_introns_table(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    strict_gtf = _write_strict_gtf(tmp_path / "strict_model.gtf")
    out_dir = tmp_path / "out_gtf"

    result = _run_idiffir(
        strict_gtf,
        fixture.factor1_bam,
        fixture.factor2_bam,
        out_dir,
        "--no-artifacts",
    )
    assert result.returncode == 0, result.stdout + result.stderr

    lists_dir = out_dir / "lists"
    introns_path = lists_dir / "allIntrons.txt"
    assert introns_path.exists()
    assert not (out_dir / "artifacts" / "manifest.json").exists()

    rows = _read_introns_table(introns_path)
    assert rows
    assert {row["geneID"] for row in rows} == {"gene_gtf1", "gene_gtf2"}
    _assert_bounded_probability_fields(rows)


@pytest.mark.integration
def test_idiffir_gff3_end_to_end_is_deterministic_for_core_invariants(tmp_path: Path) -> None:
    run_one_rows = _run_gff3_fixture(tmp_path / "run_one")
    run_two_rows = _run_gff3_fixture(tmp_path / "run_two")

    assert len(run_one_rows) == len(run_two_rows)
    assert {row["geneID"] for row in run_one_rows} == {row["geneID"] for row in run_two_rows}

    run_one_gene_map = {row["geneID"]: row for row in run_one_rows}
    run_two_gene_map = {row["geneID"]: row for row in run_two_rows}
    for gene_id in run_one_gene_map:
        run_one = run_one_gene_map[gene_id]
        run_two = run_two_gene_map[gene_id]
        assert (float(run_one["logFoldChange"]) > 0) == (float(run_two["logFoldChange"]) > 0)
        assert (float(run_one["IRR_ratio_diff"]) > 0) == (float(run_two["IRR_ratio_diff"]) > 0)


@pytest.mark.integration
def test_retained_utility_clis_run_end_to_end(tmp_path: Path) -> None:
    """Retained helper CLIs (convertSam, getDepths, gene/intron expression) must work standalone."""
    aln_fixture = build_alignment_fixture(tmp_path / "aln", repeat_scale=4)
    converted_bam = tmp_path / "converted.bam"

    cp_conv = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "convertSam.py"),
            str(aln_fixture.sam),
            "-o",
            str(converted_bam),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_conv.returncode == 0, cp_conv.stderr
    assert converted_bam.is_file()
    assert (tmp_path / "converted.bam.bai").is_file()

    depths_dir = tmp_path / "depths_out"
    cp_depths = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "getDepths.py"),
            str(converted_bam),
            "-o",
            str(depths_dir),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_depths.returncode == 0, cp_depths.stderr
    cnt_file = depths_dir / f"{aln_fixture.chrom.lower()}.cnt.gz"
    jct_file = depths_dir / f"{aln_fixture.chrom.lower()}.jct.gz"
    assert cnt_file.is_file() and jct_file.is_file()
    with gzip.open(jct_file, "rt", encoding="utf-8") as handle:
        assert handle.read().strip()

    fixture = build_fixture(tmp_path / "ir")
    gene_exp_out = tmp_path / "gene_exp.tsv"
    cp_gexp = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "get_gene_expression.py"),
            str(fixture.gff3),
            str(fixture.factor1_bam),
            str(fixture.factor2_bam),
            "-o",
            str(gene_exp_out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_gexp.returncode == 0, cp_gexp.stderr
    assert "gene1" in gene_exp_out.read_text(encoding="utf-8")

    intron_exp_out = tmp_path / "intron_exp.tsv"
    cp_iexp = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "get_intron_expression.py"),
            str(fixture.gff3),
            str(fixture.factor1_bam),
            str(fixture.factor2_bam),
            "-o",
            str(intron_exp_out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_iexp.returncode == 0, cp_iexp.stderr
    assert "gene1" in intron_exp_out.read_text(encoding="utf-8")


@pytest.mark.integration
def test_idiffir_se_mode_end_to_end_with_artifacts_and_genomespy(tmp_path: Path) -> None:
    """SE mode CLI executes end-to-end, writes SE tables, Parquet artifacts, and GenomeSpy spec."""
    gff = tmp_path / "se_model.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=GSE1;Name=GSE1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=TSE1_inc;Parent=GSE1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=TSE1_inc",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=TSE1_inc",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3;Parent=TSE1_inc",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=TSE1_skip;Parent=GSE1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1b;Parent=TSE1_skip",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3b;Parent=TSE1_skip",
                "chr1\tsrc\tgene\t601\t1100\t.\t-\t.\tID=GSE2;Name=GSE2",
                "chr1\tsrc\tmRNA\t601\t1100\t.\t-\t.\tID=TSE2_inc;Parent=GSE2",
                "chr1\tsrc\texon\t601\t700\t.\t-\t.\tID=E4;Parent=TSE2_inc",
                "chr1\tsrc\texon\t801\t900\t.\t-\t.\tID=E5;Parent=TSE2_inc",
                "chr1\tsrc\texon\t1001\t1100\t.\t-\t.\tID=E6;Parent=TSE2_inc",
                "chr1\tsrc\tmRNA\t601\t1100\t.\t-\t.\tID=TSE2_skip;Parent=GSE2",
                "chr1\tsrc\texon\t601\t700\t.\t-\t.\tID=E4b;Parent=TSE2_skip",
                "chr1\tsrc\texon\t1001\t1100\t.\t-\t.\tID=E6b;Parent=TSE2_skip",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    import pysam

    def _make_bam(path: Path, *, inc_g1: int, skip_g1: int, inc_g2: int, skip_g2: int) -> Path:
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
        raw = path.with_suffix(".unsorted.bam")
        with pysam.AlignmentFile(str(raw), "wb", header=header) as handle:
            idx = 0

            def _emit(start_0: int, cigar: list[tuple[int, int]], prefix: str) -> None:
                nonlocal idx
                idx += 1
                seg = pysam.AlignedSegment(handle.header)
                seg.query_name = f"{prefix}_{idx}_{start_0}"
                seg.reference_id = 0
                seg.reference_start = start_0
                seg.cigartuples = list(cigar)
                read_len = sum(length for op, length in cigar if op == 0)
                seg.query_sequence = "A" * read_len
                seg.query_qualities = pysam.qualitystring_to_array("I" * read_len)
                seg.mapping_quality = 60
                handle.write(seg)

            for start_0 in (10, 410, 610, 1010):
                for _ in range(18):
                    _emit(start_0, [(0, 80)], "const")
            for _ in range(inc_g1):
                _emit(210, [(0, 80)], "inc1")
                _emit(60, [(0, 40), (3, 100), (0, 40)], "inc1j")
                _emit(260, [(0, 40), (3, 100), (0, 40)], "inc1j")
            for _ in range(skip_g1):
                _emit(60, [(0, 40), (3, 300), (0, 40)], "skip1")
            for _ in range(inc_g2):
                _emit(810, [(0, 80)], "inc2")
                _emit(660, [(0, 40), (3, 100), (0, 40)], "inc2j")
                _emit(860, [(0, 40), (3, 100), (0, 40)], "inc2j")
            for _ in range(skip_g2):
                _emit(660, [(0, 40), (3, 300), (0, 40)], "skip2")
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()
        return path

    b1 = _make_bam(tmp_path / "f1_se.bam", inc_g1=20, skip_g1=1, inc_g2=3, skip_g2=15)
    b2 = _make_bam(tmp_path / "f2_se.bam", inc_g1=2, skip_g1=18, inc_g2=19, skip_g2=2)
    out_dir = tmp_path / "se_out"

    cp = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            str(gff),
            str(b1),
            str(b2),
            "-e",
            "SE",
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_se",
            "--genomespy-spec",
            "-o",
            str(out_dir),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp.returncode == 0, cp.stdout + cp.stderr
    assert (out_dir / "lists" / "allSEs.txt").is_file()
    assert not (out_dir / "lists" / "dirTableSE.tex").exists()
    assert (out_dir / "qualification_notice.json").is_file()
    assert (out_dir / "artifacts" / "manifest.json").is_file()
    assert (out_dir / "artifacts" / "events.parquet").is_file()
    assert (out_dir / "genomespy" / "GSE1.genomespy.json").is_file()
