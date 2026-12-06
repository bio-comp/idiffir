"""Tests for invalid BAM/CLI inputs, zero-variance Z-scores, and resource hygiene."""

from __future__ import annotations

import subprocess
import sys
import warnings
from argparse import Namespace
from pathlib import Path

import pysam
import pytest

from iDiffIR.IntronModel import makeModels
from iDiffIR.SpliceGrapher.formats.annotation_io import load_gene_models
from iDiffIR.SpliceGrapher.formats.loader import loadGeneModels
from iDiffIR.Stat import computeIRStatistics
from iDiffIR.Stat import testIR as run_test_ir
from iDiffIR.Stat import testSE as run_test_se

ROOT = Path(__file__).resolve().parents[1]


def _write_bam(
    path: Path,
    chrom: str,
    starts: list[int],
    *,
    index: bool = True,
) -> Path:
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": 2000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for idx, start in enumerate(sorted(starts)):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"r{idx}"
            seg.query_sequence = "A" * 100
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = 60
            seg.cigartuples = [(0, 100)]
            seg.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(seg)
    if index:
        pysam.index(str(path))
    return path


def _write_single_gene_gff(path: Path) -> Path:
    path.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\tgene\t1\t300\t.\t+\t.\tID=G1;Name=G1\n"
        "chr1\tsynth\tmRNA\t1\t300\t.\t+\t.\tID=G1.1;Parent=G1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=G1.e1;Parent=G1.1\n"
        "chr1\tsynth\texon\t201\t300\t.\t+\t.\tID=G1.e2;Parent=G1.1\n",
        encoding="utf-8",
    )
    return path


@pytest.mark.integration
def test_cli_rejects_empty_unindexed_and_disjoint_bams_cleanly(tmp_path: Path) -> None:
    gff = _write_single_gene_gff(tmp_path / "model.gff3")
    good_bam = _write_bam(tmp_path / "good.bam", "chr1", [0, 200], index=True)
    empty_bam = _write_bam(tmp_path / "empty.bam", "chr1", [], index=True)
    unindexed_bam = _write_bam(tmp_path / "unindexed.bam", "chr1", [0, 200], index=False)
    other_chr_bam = _write_bam(tmp_path / "chr2.bam", "chr2", [0, 200], index=True)

    # Empty BAM must fail cleanly (no ZeroDivisionError)
    cp_empty = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            str(gff),
            str(empty_bam),
            str(good_bam),
            "-n",
            "-o",
            str(tmp_path / "out_empty"),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_empty.returncode != 0
    assert "zero mapped reads" in cp_empty.stderr
    assert "ZeroDivisionError" not in cp_empty.stderr

    # Unindexed BAM must fail cleanly
    cp_noidx = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            str(gff),
            str(unindexed_bam),
            str(good_bam),
            "-n",
            "-o",
            str(tmp_path / "out_noidx"),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_noidx.returncode != 0
    assert "indexed" in cp_noidx.stderr.lower()

    # Disjoint reference chromosomes must raise clear error
    cp_disjoint = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            str(gff),
            str(good_bam),
            str(other_chr_bam),
            "-n",
            "-o",
            str(tmp_path / "out_disjoint"),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_disjoint.returncode != 0
    assert "No common reference chromosomes" in cp_disjoint.stderr


@pytest.mark.unit
def test_zero_variance_ir_and_empty_tested_populations(tmp_path: Path) -> None:
    gff = _write_single_gene_gff(tmp_path / "model.gff3")
    b1 = _write_bam(tmp_path / "f1.bam", "chr1", [0, 90, 110, 200] * 5, index=True)
    b2 = _write_bam(tmp_path / "f2.bam", "chr1", [0, 90, 110, 200] * 5, index=True)
    out_dir = tmp_path / "out"
    (out_dir / "lists").mkdir(parents=True)

    gm = loadGeneModels(str(gff), verbose=False, outdir=str(out_dir))
    records = makeModels(gm, str(out_dir), verbose=False, exonic=False, procs=1)
    nspace = Namespace(
        factor1bamfiles=[str(b1)],
        factor2bamfiles=[str(b2)],
        krange=[2, 4],
        coverage=0.1,
        dexpThresh=10.0,
        procs=1,
        multTest="BH",
        verbose=False,
    )
    # Single tested event has sigma == 0 -> explicit ValueError rather than FloatingPointError
    with pytest.raises(ValueError, match="zero-variance IR statistic population"):
        computeIRStatistics(records, nspace, {"chr1"}, [1.0], [1.0])

    # Empty tested-event populations in testIR and testSE must not crash
    run_test_ir([], range(2, 5), nspace)
    run_test_se([], range(2, 5), nspace)


@pytest.mark.unit
def test_annotation_io_closes_sqlite_connection_without_resource_warning(tmp_path: Path) -> None:
    gff = _write_single_gene_gff(tmp_path / "model.gff3")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ResourceWarning)
        model = load_gene_models(str(gff))
        assert len(model.getAllGenes()) == 1
    sqlite_warnings = [
        w
        for w in caught
        if issubclass(w.category, ResourceWarning) and "unclosed database" in str(w.message)
    ]
    assert not sqlite_warnings
