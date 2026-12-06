"""Regression tests for Stat.py junction iterator exhaustion and serial/parallel equivalence."""

from __future__ import annotations

import csv
import math
import subprocess
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import pysam
import pytest

from iDiffIR.annotation import load_annotations
from iDiffIR.IntronModel import ExonModel, IntronModel, makeModels
from iDiffIR.Stat import EPS, computeIRStatistics, computeSEStatistics

ROOT = Path(__file__).resolve().parents[1]
HEADER = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}


def _write_bam(path: Path, records: list[tuple[int, list[tuple[int, int]]]]) -> Path:
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as out:
        for idx, (start, cigar) in enumerate(sorted(records, key=lambda item: item[0])):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"r{idx}"
            qlen = sum(length for op, length in cigar if op in (0, 1, 4, 7, 8))
            seg.query_sequence = "A" * qlen
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = 60
            seg.cigartuples = cigar
            seg.query_qualities = pysam.qualitystring_to_array("I" * qlen)
            out.write(seg)
    pysam.index(str(path))
    return path


def _write_two_gene_gff(path: Path) -> Path:
    path.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\tgene\t1\t300\t.\t+\t.\tID=G1;Name=G1\n"
        "chr1\tsynth\tmRNA\t1\t300\t.\t+\t.\tID=G1.1;Parent=G1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=G1.e1;Parent=G1.1\n"
        "chr1\tsynth\texon\t201\t300\t.\t+\t.\tID=G1.e2;Parent=G1.1\n"
        "chr1\tsynth\tgene\t401\t700\t.\t+\t.\tID=G2;Name=G2\n"
        "chr1\tsynth\tmRNA\t401\t700\t.\t+\t.\tID=G2.1;Parent=G2\n"
        "chr1\tsynth\texon\t401\t500\t.\t+\t.\tID=G2.e1;Parent=G2.1\n"
        "chr1\tsynth\texon\t601\t700\t.\t+\t.\tID=G2.e2;Parent=G2.1\n",
        encoding="utf-8",
    )
    return path


def _build_sample_bam(
    path: Path,
    *,
    g1_ir: int,
    g1_sj: int,
    g2_ir: int,
    g2_sj: int,
) -> Path:
    recs: list[tuple[int, list[tuple[int, int]]]] = []
    for _ in range(20):
        recs.append((0, [(0, 100)]))
        recs.append((200, [(0, 100)]))
        recs.append((400, [(0, 100)]))
        recs.append((600, [(0, 100)]))
    recs.extend([(90, [(0, 120)])] * g1_ir)
    recs.extend([(490, [(0, 120)])] * g2_ir)
    recs.extend([(80, [(0, 20), (3, 100), (0, 20)])] * g1_sj)
    recs.extend([(480, [(0, 20), (3, 100), (0, 20)])] * g2_sj)
    return _write_bam(path, recs)


def _run_ir_stats(
    gff: Path,
    f1: list[Path],
    f2: list[Path],
    out_dir: Path,
    *,
    procs: int = 1,
) -> list[IntronModel]:
    (out_dir / "lists").mkdir(parents=True, exist_ok=True)
    catalog = load_annotations(gff, outdir=out_dir)
    records = makeModels(catalog, out_dir, verbose=False, exonic=False, procs=1)
    nspace = Namespace(
        factor1bamfiles=[str(p) for p in f1],
        factor2bamfiles=[str(p) for p in f2],
        krange=[2, 6],
        coverage=0.1,
        dexpThresh=10.0,
        procs=procs,
        multTest="BH",
        verbose=False,
    )
    computeIRStatistics(records, nspace, {"chr1"}, [1.0] * len(f1), [1.0] * len(f2))
    return records


@pytest.mark.integration
def test_multi_sample_junction_counts_match_independent_expectations(tmp_path: Path) -> None:
    """Multi-replicate IRR ratios must use common junctions across every replicate and condition."""
    gff = _write_two_gene_gff(tmp_path / "model.gff3")
    f1_r1 = _build_sample_bam(tmp_path / "f1_r1.bam", g1_ir=10, g1_sj=40, g2_ir=5, g2_sj=20)
    f1_r2 = _build_sample_bam(tmp_path / "f1_r2.bam", g1_ir=10, g1_sj=40, g2_ir=5, g2_sj=20)
    f2_r1 = _build_sample_bam(tmp_path / "f2_r1.bam", g1_ir=2, g1_sj=40, g2_ir=5, g2_sj=20)
    f2_r2 = _build_sample_bam(tmp_path / "f2_r2.bam", g1_ir=2, g1_sj=40, g2_ir=5, g2_sj=20)

    fwd_recs = _run_ir_stats(gff, [f1_r1, f1_r2], [f2_r1, f2_r2], tmp_path / "fwd", procs=1)
    par_recs = _run_ir_stats(gff, [f1_r1, f1_r2], [f2_r1, f2_r2], tmp_path / "par", procs=2)
    swap_recs = _run_ir_stats(gff, [f2_r1, f2_r2], [f1_r1, f1_r2], tmp_path / "swap", procs=1)

    fwd = {
        g.gid: (float(g.IRRrat1[0] or 0.0), float(g.IRRrat2[0] or 0.0))
        for g in fwd_recs
        if g.IRGTested
    }
    swapped = {
        g.gid: (float(g.IRRrat1[0] or 0.0), float(g.IRRrat2[0] or 0.0))
        for g in swap_recs
        if g.IRGTested
    }

    expected_g1_r1 = 10.0 / (40.0 + EPS)
    expected_g1_r2 = 2.0 / (40.0 + EPS)
    expected_g2 = 5.0 / (20.0 + EPS)

    assert math.isclose(fwd["G1"][0], expected_g1_r1, rel_tol=1e-5)
    assert math.isclose(fwd["G1"][1], expected_g1_r2, rel_tol=1e-5)
    assert math.isclose(fwd["G1"][0] - fwd["G1"][1], expected_g1_r1 - expected_g1_r2, abs_tol=1e-5)

    assert math.isclose(fwd["G2"][0], expected_g2, rel_tol=1e-5)
    assert math.isclose(fwd["G2"][1], expected_g2, rel_tol=1e-5)
    assert math.isclose(fwd["G2"][0] - fwd["G2"][1], 0.0, abs_tol=1e-9)

    # Factor-swap antisymmetry
    assert math.isclose(fwd["G1"][0], swapped["G1"][1], rel_tol=1e-9)
    assert math.isclose(fwd["G1"][1], swapped["G1"][0], rel_tol=1e-9)
    assert math.isclose(
        (fwd["G1"][0] - fwd["G1"][1]),
        -(swapped["G1"][0] - swapped["G1"][1]),
        abs_tol=1e-9,
    )

    # Genuine serial (procs=1) vs parallel (procs=2) exact equivalence
    for g_ser, g_par in zip(fwd_recs, par_recs, strict=True):
        assert g_ser.gid == g_par.gid
        assert g_ser.IRGTested == g_par.IRGTested
        assert math.isclose(g_ser.serr, g_par.serr, rel_tol=1e-12)
        assert math.isclose(g_ser.f1Norm, g_par.f1Norm, rel_tol=1e-12)
        assert math.isclose(g_ser.f2Norm, g_par.f2Norm, rel_tol=1e-12)
        assert g_ser.IRPvals == g_par.IRPvals
        assert g_ser.IRQvals == g_par.IRQvals
        assert g_ser.IRRrat1 == g_par.IRRrat1
        assert g_ser.IRRrat2 == g_par.IRRrat2


@pytest.mark.integration
def test_within_factor_replicate_order_invariance(tmp_path: Path) -> None:
    """Reordering replicates within a factor must not change mean IRR ratios."""
    gff = _write_two_gene_gff(tmp_path / "model.gff3")
    f1_a = _build_sample_bam(tmp_path / "f1_a.bam", g1_ir=5, g1_sj=40, g2_ir=5, g2_sj=20)
    f1_b = _build_sample_bam(tmp_path / "f1_b.bam", g1_ir=5, g1_sj=10, g2_ir=5, g2_sj=20)
    f2_a = _build_sample_bam(tmp_path / "f2_a.bam", g1_ir=2, g1_sj=40, g2_ir=5, g2_sj=20)
    f2_b = _build_sample_bam(tmp_path / "f2_b.bam", g1_ir=2, g1_sj=10, g2_ir=5, g2_sj=20)

    ab_recs = _run_ir_stats(gff, [f1_a, f1_b], [f2_a, f2_b], tmp_path / "ab")
    ba_recs = _run_ir_stats(gff, [f1_b, f1_a], [f2_b, f2_a], tmp_path / "ba")
    order_ab = {
        g.gid: (float(g.IRRrat1[0] or 0.0), float(g.IRRrat2[0] or 0.0))
        for g in ab_recs
        if g.IRGTested
    }
    order_ba = {
        g.gid: (float(g.IRRrat1[0] or 0.0), float(g.IRRrat2[0] or 0.0))
        for g in ba_recs
        if g.IRGTested
    }

    expected_f1 = float(np.mean([5.0 / (40.0 + EPS), 5.0 / (10.0 + EPS)]))
    expected_f2 = float(np.mean([2.0 / (40.0 + EPS), 2.0 / (10.0 + EPS)]))

    assert math.isclose(order_ab["G1"][0], expected_f1, rel_tol=1e-5)
    assert math.isclose(order_ba["G1"][0], expected_f1, rel_tol=1e-5)
    assert math.isclose(order_ab["G1"][1], expected_f2, rel_tol=1e-5)
    assert math.isclose(order_ba["G1"][1], expected_f2, rel_tol=1e-5)


@pytest.mark.integration
def test_se_statistics_serial_parallel_equivalence(tmp_path: Path) -> None:
    """Exon-skipping statistics must produce identical outputs across procs=1 and procs=2."""
    gff = tmp_path / "se.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\tgene\t1\t500\t.\t+\t.\tID=SE1;Name=SE1\n"
        "chr1\tsynth\tmRNA\t1\t500\t.\t+\t.\tID=SE1.inc;Parent=SE1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=SE1.e1;Parent=SE1.inc\n"
        "chr1\tsynth\texon\t201\t300\t.\t+\t.\tID=SE1.e2;Parent=SE1.inc\n"
        "chr1\tsynth\texon\t401\t500\t.\t+\t.\tID=SE1.e3;Parent=SE1.inc\n"
        "chr1\tsynth\tmRNA\t1\t500\t.\t+\t.\tID=SE1.skp;Parent=SE1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=SE1.s1;Parent=SE1.skp\n"
        "chr1\tsynth\texon\t401\t500\t.\t+\t.\tID=SE1.s3;Parent=SE1.skp\n"
        "chr1\tsynth\tgene\t601\t1100\t.\t+\t.\tID=SE2;Name=SE2\n"
        "chr1\tsynth\tmRNA\t601\t1100\t.\t+\t.\tID=SE2.inc;Parent=SE2\n"
        "chr1\tsynth\texon\t601\t700\t.\t+\t.\tID=SE2.e1;Parent=SE2.inc\n"
        "chr1\tsynth\texon\t801\t900\t.\t+\t.\tID=SE2.e2;Parent=SE2.inc\n"
        "chr1\tsynth\texon\t1001\t1100\t.\t+\t.\tID=SE2.e3;Parent=SE2.inc\n"
        "chr1\tsynth\tmRNA\t601\t1100\t.\t+\t.\tID=SE2.skp;Parent=SE2\n"
        "chr1\tsynth\texon\t601\t700\t.\t+\t.\tID=SE2.s1;Parent=SE2.skp\n"
        "chr1\tsynth\texon\t1001\t1100\t.\t+\t.\tID=SE2.s3;Parent=SE2.skp\n",
        encoding="utf-8",
    )

    def _se_bam(path: Path, se1_depth: int, se2_depth: int) -> Path:
        recs: list[tuple[int, list[tuple[int, int]]]] = []
        for _ in range(25):
            recs.extend(
                [
                    (0, [(0, 100)]),
                    (400, [(0, 100)]),
                    (600, [(0, 100)]),
                    (1000, [(0, 100)]),
                ]
            )
        recs.extend([(200, [(0, 100)])] * se1_depth)
        recs.extend([(800, [(0, 100)])] * se2_depth)
        return _write_bam(path, recs)

    b1 = _se_bam(tmp_path / "se_f1.bam", se1_depth=30, se2_depth=10)
    b2 = _se_bam(tmp_path / "se_f2.bam", se1_depth=5, se2_depth=10)

    def _run_se(procs: int, tag: str) -> list[ExonModel]:
        out = tmp_path / tag
        (out / "lists").mkdir(parents=True)
        catalog = load_annotations(gff, outdir=out)
        models = [m for m in makeModels(catalog, out, exonic=True) if isinstance(m, ExonModel)]
        ns = Namespace(
            factor1bamfiles=[str(b1)],
            factor2bamfiles=[str(b2)],
            krange=[2, 5],
            coverage=0.1,
            dexpThresh=10.0,
            procs=procs,
            multTest="BH",
            verbose=False,
        )
        computeSEStatistics(models, ns, {"chr1"}, [1.0], [1.0])
        return models

    ser = _run_se(1, "se_ser")
    par = _run_se(2, "se_par")
    assert all(m.SEGTested for m in ser)
    for m_s, m_p in zip(ser, par, strict=True):
        assert m_s.gid == m_p.gid
        assert m_s.SEPvals == m_p.SEPvals
        assert m_s.SEQvals == m_p.SEQvals
        assert m_s.SEfc == m_p.SEfc


@pytest.mark.integration
def test_idiffir_cli_end_to_end_multi_sample_irr_ratios(tmp_path: Path) -> None:
    """End-to-end CLI output allIntrons.txt must reflect corrected multi-sample IRR ratios."""
    gff = _write_two_gene_gff(tmp_path / "model.gff3")
    f1_r1 = _build_sample_bam(tmp_path / "f1_r1.bam", g1_ir=10, g1_sj=40, g2_ir=5, g2_sj=20)
    f1_r2 = _build_sample_bam(tmp_path / "f1_r2.bam", g1_ir=10, g1_sj=40, g2_ir=5, g2_sj=20)
    f2_r1 = _build_sample_bam(tmp_path / "f2_r1.bam", g1_ir=2, g1_sj=40, g2_ir=5, g2_sj=20)
    f2_r2 = _build_sample_bam(tmp_path / "f2_r2.bam", g1_ir=2, g1_sj=40, g2_ir=5, g2_sj=20)
    out_dir = tmp_path / "cli_out"

    completed = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            str(gff),
            f"{f1_r1}:{f1_r2}",
            f"{f2_r1}:{f2_r2}",
            "-p",
            "2",
            "-c",
            "0.1",
            "-m",
            "BH",
            "-o",
            str(out_dir),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr

    with (out_dir / "lists" / "allIntrons.txt").open(encoding="utf-8") as handle:
        rows = {row["geneID"]: row for row in csv.DictReader(handle, delimiter="\t")}

    assert set(rows) == {"G1", "G2"}
    assert math.isclose(float(rows["G1"]["IRRratio_1"]), 0.25, abs_tol=1e-4)
    assert math.isclose(float(rows["G1"]["IRRratio_2"]), 0.05, abs_tol=1e-4)
    assert math.isclose(float(rows["G1"]["IRR_ratio_diff"]), 0.20, abs_tol=1e-4)
    assert math.isclose(float(rows["G2"]["IRRratio_1"]), 0.25, abs_tol=1e-4)
    assert math.isclose(float(rows["G2"]["IRRratio_2"]), 0.25, abs_tol=1e-4)
    assert math.isclose(float(rows["G2"]["IRR_ratio_diff"]), 0.0, abs_tol=1e-4)
