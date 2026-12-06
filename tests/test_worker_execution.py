"""Tests for parallel worker lifecycle, error propagation, and deadlock prevention."""

from __future__ import annotations

import multiprocessing
import os
import subprocess
import sys
import time
from pathlib import Path

import pysam
import pytest

from iDiffIR.execution import WorkerExecutionError, execute_tasks

ROOT = Path(__file__).resolve().parents[1]


def _square_with_jitter(value: int) -> int:
    # Reverse delay so higher indices finish first, testing deterministic output ordering.
    time.sleep(0.01 * max(0, 4 - value))
    return value * value


def _return_none_on_even(value: int) -> int | None:
    return None if value % 2 == 0 else value


def _raise_on_three(value: int) -> int:
    if value == 3:
        raise ValueError("intentional worker failure on item 3")
    return value


def _crash_on_two(value: int) -> int:
    if value == 2:
        os._exit(1)
    time.sleep(0.05)
    return value


@pytest.mark.unit
def test_execute_tasks_empty_and_invalid_procs() -> None:
    assert execute_tasks(_square_with_jitter, [], procs=2) == []
    with pytest.raises(ValueError, match="procs must be an integer >= 1"):
        execute_tasks(_square_with_jitter, [1], procs=0)
    with pytest.raises(ValueError, match="procs must be an integer >= 1"):
        execute_tasks(_square_with_jitter, [1], procs=True)


@pytest.mark.unit
@pytest.mark.parametrize("procs", [1, 2])
def test_execute_tasks_preserves_order_and_none_results(procs: int) -> None:
    seen: list[int | None] = []
    ctx = multiprocessing.get_context("spawn")
    results = execute_tasks(
        _return_none_on_even,
        [0, 1, 2, 3, 4],
        procs=procs,
        on_result=seen.append,
        mp_context=ctx,
    )
    assert results == [None, 1, None, 3, None]
    assert len(seen) == 5

    ordered = execute_tasks(_square_with_jitter, [1, 2, 3, 4], procs=procs, mp_context=ctx)
    assert ordered == [1, 4, 9, 16]


@pytest.mark.unit
@pytest.mark.parametrize("procs", [1, 2])
def test_execute_tasks_propagates_worker_exception(procs: int) -> None:
    ctx = multiprocessing.get_context("spawn")
    with pytest.raises(ValueError, match="intentional worker failure on item 3"):
        execute_tasks(_raise_on_three, [1, 2, 3, 4], procs=procs, mp_context=ctx)


@pytest.mark.integration
def test_execute_tasks_detects_abrupt_worker_exit_without_hanging() -> None:
    ctx = multiprocessing.get_context("spawn")
    with pytest.raises(WorkerExecutionError, match="terminated abruptly"):
        execute_tasks(_crash_on_two, [1, 2, 3, 4], procs=2, mp_context=ctx)


@pytest.mark.integration
@pytest.mark.parametrize("event_mode", ["IR", "SE"])
@pytest.mark.parametrize("procs", [1, 2])
def test_stat_worker_failure_propagates_in_bounded_subprocess(
    tmp_path: Path,
    event_mode: str,
    procs: int,
) -> None:
    """Missing BAM inside worker must fail fast rather than blocking forever on Queue.get()."""
    gff = tmp_path / "model.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\tgene\t1\t500\t.\t+\t.\tID=G1;Name=G1\n"
        "chr1\tsynth\tmRNA\t1\t500\t.\t+\t.\tID=G1.1;Parent=G1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=G1.e1;Parent=G1.1\n"
        "chr1\tsynth\texon\t201\t300\t.\t+\t.\tID=G1.e2;Parent=G1.1\n"
        "chr1\tsynth\texon\t401\t500\t.\t+\t.\tID=G1.e3;Parent=G1.1\n"
        "chr1\tsynth\tgene\t601\t900\t.\t+\t.\tID=G2;Name=G2\n"
        "chr1\tsynth\tmRNA\t601\t900\t.\t+\t.\tID=G2.1;Parent=G2\n"
        "chr1\tsynth\texon\t601\t700\t.\t+\t.\tID=G2.e1;Parent=G2.1\n"
        "chr1\tsynth\texon\t801\t900\t.\t+\t.\tID=G2.e2;Parent=G2.1\n",
        encoding="utf-8",
    )
    good_bam = tmp_path / "good.bam"
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
    with pysam.AlignmentFile(str(good_bam), "wb", header=header) as out:
        for start in (0, 200, 400, 600, 800):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"r_{start}"
            seg.query_sequence = "A" * 100
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = 60
            seg.cigartuples = [(0, 100)]
            seg.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(seg)
    pysam.index(str(good_bam))
    missing_bam = tmp_path / "missing.bam"

    out_ok = tmp_path / f"ok_{event_mode}_{procs}"
    (out_ok / "lists").mkdir(parents=True)
    out_fail = tmp_path / f"fail_{event_mode}_{procs}"
    (out_fail / "lists").mkdir(parents=True)

    fn_name = "computeIRStatistics" if event_mode == "IR" else "computeSEStatistics"
    exonic_flag = "True" if event_mode == "SE" else "False"
    script = (
        "import sys; from argparse import Namespace; "
        "from iDiffIR.SpliceGrapher.formats.loader import loadGeneModels; "
        "from iDiffIR.IntronModel import makeModels; "
        f"from iDiffIR.Stat import {fn_name}; "
        "gff, b1, b2, out, procs = sys.argv[1:6]; "
        "gm = loadGeneModels(gff, verbose=False, outdir=out); "
        f"recs = makeModels(gm, out, verbose=False, exonic={exonic_flag}, procs=1); "
        "ns = Namespace(factor1bamfiles=[b1], factor2bamfiles=[b2], krange=[2,6], "
        "coverage=0.1, dexpThresh=10.0, procs=int(procs), multTest='BH', verbose=False); "
        f"{fn_name}(recs, ns, {{'chr1'}}, [1.0], [1.0]); "
        "print('CLEAN_EXIT')"
    )

    # Healthy negative control completes cleanly (even with untestable events)
    cp_ok = subprocess.run(
        [
            sys.executable,
            "-c",
            script,
            str(gff),
            str(good_bam),
            str(good_bam),
            str(out_ok),
            str(procs),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert cp_ok.returncode == 0, cp_ok.stdout + cp_ok.stderr
    assert "CLEAN_EXIT" in cp_ok.stdout

    # Failing worker must exit non-zero promptly without timing out
    cp_fail = subprocess.run(
        [
            sys.executable,
            "-c",
            script,
            str(gff),
            str(missing_bam),
            str(good_bam),
            str(out_fail),
            str(procs),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert cp_fail.returncode != 0
    assert "FileNotFoundError" in cp_fail.stderr or "Could not open" in cp_fail.stderr
