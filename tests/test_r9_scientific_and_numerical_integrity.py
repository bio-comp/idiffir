"""R9 regression suite for R8-F01 through R8-F04 scientific and numerical integrity.

Covers:
- R8-F01: Exact constant-population degeneracy detection (no rounded-std bypass, no epsilon).
- R8-F02: Atomic single-run directory ownership with deterministic process/thread synchronization.
- R8-F03: Complete scientific artifact & notice semantic validation (schema 2.0.0).
- R8-F04: Sample identity binding between IDiffIRRunConfig and BamPreflightSummary before writes.
"""

from __future__ import annotations

import hashlib
import json
import multiprocessing
import shutil
import subprocess
import sys
import threading
from argparse import Namespace
from collections.abc import Callable
from multiprocessing.queues import Queue
from multiprocessing.synchronize import Barrier
from pathlib import Path
from typing import Any

import polars as pl
import pytest

import iDiffIR.results as results_mod
import scripts.idiffir as idiffir_cli
from iDiffIR.annotation import Exon, Gene, Strand, Transcript, load_annotations
from iDiffIR.BamfileIO import validate_bam_inputs
from iDiffIR.config import EventType, IDiffIRRunConfig, InferenceMode, MultipleTestMethod
from iDiffIR.IntronModel import ExonModel, IntronModel, makeModels
from iDiffIR.results import (
    ExecutionStatus,
    InferenceQualificationState,
    QualificationNotice,
    load_result_bundle,
    write_result_artifacts,
)
from iDiffIR.splice_core.graph import build_gene_splice_graph
from iDiffIR.Stat import (
    DegenerateNullInferenceError,
    computeIRStatistics,
)
from iDiffIR.Stat import testIR as run_test_ir
from iDiffIR.Stat import testSE as run_test_se
from tests.test_r5_scientific_persistence_and_identity import _build_valid_ir_bundle
from tests.test_r8_scientific_integrity_corrections import (
    _clone_bundle_with_manifest_edit,
    _run_cli,
    _tree_hashes,
    _write_indexed_bam,
    _write_single_event_fixture,
    _write_two_gene_fixture,
)

ROOT = Path(__file__).resolve().parents[1]


def _write_director_three_gene_constant_fixture(
    base_dir: Path,
    *,
    f1_spanning: int = 5,
    f2_spanning: int = 2,
) -> tuple[Path, Path, Path]:
    """Build the exact R8-F01 director three-gene identical-statistic fixture."""
    base_dir.mkdir(parents=True, exist_ok=True)
    gff_lines = ["##gff-version 3"]
    f1_reads: list[dict[str, Any]] = []
    f2_reads: list[dict[str, Any]] = []

    for idx, offset in enumerate((0, 400, 800), start=1):
        gid = f"G{idx}"
        tid = f"T{idx}"
        gff_lines.extend(
            [
                f"chr1\tsrc\tgene\t{offset + 1}\t{offset + 300}\t.\t+\t.\tID={gid};Name={gid}",
                f"chr1\tsrc\tmRNA\t{offset + 1}\t{offset + 300}\t.\t+\t.\tID={tid};Parent={gid}",
                f"chr1\tsrc\texon\t{offset + 1}\t{offset + 100}\t.\t+\t.\tID=E{idx}a;Parent={tid}",
                (
                    f"chr1\tsrc\texon\t{offset + 201}\t{offset + 300}"
                    f"\t.\t+\t.\tID=E{idx}b;Parent={tid}"
                ),
            ]
        )
        base_pattern: list[dict[str, Any]] = (
            [{"chrom": "chr1", "start0": offset, "cigar": [(0, 100)]}] * 10
            + [{"chrom": "chr1", "start0": offset + 200, "cigar": [(0, 100)]}] * 10
            + [{"chrom": "chr1", "start0": offset + 80, "cigar": [(0, 20), (3, 100), (0, 20)]}] * 10
        )
        f1_reads.extend(base_pattern)
        f1_reads.extend(
            [{"chrom": "chr1", "start0": offset + 90, "cigar": [(0, 120)]}] * f1_spanning
        )
        f2_reads.extend(base_pattern)
        f2_reads.extend(
            [{"chrom": "chr1", "start0": offset + 90, "cigar": [(0, 120)]}] * f2_spanning
        )

    gff = base_dir / "three_identical.gff3"
    gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    sq = [{"SN": "chr1", "LN": 1500}]
    b1 = _write_indexed_bam(base_dir / "f1.bam", sq, f1_reads)
    b2 = _write_indexed_bam(base_dir / "f2.bam", sq, f2_reads)
    return gff, b1, b2


def _make_dummy_ir_genes(stat_vectors: list[list[float]]) -> list[IntronModel]:
    genes: list[IntronModel] = []
    for idx, vec in enumerate(stat_vectors, start=1):
        gid = f"G{idx}"
        tx = Transcript(
            transcript_id=f"T{idx}",
            gene_id=gid,
            chrom="chr1",
            strand=Strand.PLUS,
            exons=(
                Exon(start=1, end=100, chrom="chr1", strand=Strand.PLUS),
                Exon(start=201, end=300, chrom="chr1", strand=Strand.PLUS),
            ),
        )
        gene = Gene(
            gene_id=gid,
            name=gid,
            chrom="chr1",
            strand=Strand.PLUS,
            start=1,
            end=300,
            transcripts={tx.transcript_id: tx},
        )
        graph = build_gene_splice_graph(gene)
        g = IntronModel(
            gene=gene,
            graph=graph,
            ogene=gene,
            origGraph=graph,
            exonsI_genomic=[(1, 100), (201, 300)],
            retained=[False],
        )
        g.IRGTested = True
        g.IRTested = [True]
        g.IRstat = [list(vec)]
        g.IRfc = [1.0]
        g.IRexp = [4.0]
        g.IRZ = [[]]
        g.IRPvals = [[]]
        g.IRQvals = [[]]
        g.ir_event_status_reasons = ["tested"]
        genes.append(g)
    return genes


def _make_dummy_se_genes(stat_vectors: list[list[float]]) -> list[ExonModel]:
    genes: list[ExonModel] = []
    for idx, vec in enumerate(stat_vectors, start=1):
        gid = f"GS{idx}"
        tx1 = Transcript(
            transcript_id=f"T{idx}a",
            gene_id=gid,
            chrom="chr1",
            strand=Strand.PLUS,
            exons=(
                Exon(start=1, end=100, chrom="chr1", strand=Strand.PLUS),
                Exon(start=201, end=300, chrom="chr1", strand=Strand.PLUS),
                Exon(start=401, end=500, chrom="chr1", strand=Strand.PLUS),
            ),
        )
        tx2 = Transcript(
            transcript_id=f"T{idx}b",
            gene_id=gid,
            chrom="chr1",
            strand=Strand.PLUS,
            exons=(
                Exon(start=1, end=100, chrom="chr1", strand=Strand.PLUS),
                Exon(start=401, end=500, chrom="chr1", strand=Strand.PLUS),
            ),
        )
        gene = Gene(
            gene_id=gid,
            name=gid,
            chrom="chr1",
            strand=Strand.PLUS,
            start=1,
            end=500,
            transcripts={tx1.transcript_id: tx1, tx2.transcript_id: tx2},
        )
        graph = build_gene_splice_graph(gene)
        g = ExonModel(
            gene=gene,
            graph=graph,
            ogene=gene,
            origGraph=graph,
            exonsI_genomic=[(1, 100), (201, 300), (401, 500)],
            retained=[False, False],
            flavorDict={"SE": [((0, 99), (200, 299), (400, 499))]},
        )
        g.SEGTested = True
        g.SETested = [True]
        g.SEstat = [list(vec)]
        g.SEfc = [1.0]
        g.SEexp = [4.0]
        g.SEZ = [[]]
        g.SEPvals = [[]]
        g.SEQvals = [[]]
        g.se_event_status_reasons = ["tested"]
        genes.append(g)
    return genes


def _stat_ns(mult_test: str = "QV") -> Namespace:

    return Namespace(
        multTest=mult_test,
        fdrlevel=0.05,
        coverage=0.5,
        dexpThresh=10.0,
        krange=[2, 2],
        procs=1,
        verbose=False,
        factor1bamfiles=[],
        factor2bamfiles=[],
    )


# ============================================================================
# R8-F01: Exact constant-population degeneracy detection
# ============================================================================


@pytest.mark.parametrize(
    "values",
    [
        [0.1, 0.1, 0.1],
        [1.7245633022362976, 1.7245633022362976, 1.7245633022362976],
        [0.1],
        [-0.3, -0.3, -0.3, -0.3, -0.3],
        [0.0, -0.0, 0.0],
        [1e-12] * 7,
        [1e12] * 4,
    ],
)
@pytest.mark.parametrize("mult_test", ["QV", "BH", "BF"])
def test_r8_f01_constant_populations_rejected_across_ir_se_and_mult_tests(
    values: list[float],
    mult_test: str,
) -> None:
    """Every constant finite statistic population must raise DegenerateNullInferenceError."""
    ir_genes = _make_dummy_ir_genes([[v] for v in values])
    with pytest.raises(DegenerateNullInferenceError) as ir_exc:
        run_test_ir(ir_genes, [2], _stat_ns(mult_test))
    assert ir_exc.value.std == 0.0
    assert ir_exc.value.mean == values[0]
    assert all(not g.IRGTested for g in ir_genes)
    assert all(g.IRPvals == [[]] and g.IRQvals == [[]] and g.IRZ == [[]] for g in ir_genes)
    assert all(g.ir_event_status_reasons == ["degenerate_zero_variance_null"] for g in ir_genes)
    assert all(g.IRstat[0] == [values[idx]] for idx, g in enumerate(ir_genes))

    se_genes = _make_dummy_se_genes([[v] for v in values])
    with pytest.raises(DegenerateNullInferenceError) as se_exc:
        run_test_se(se_genes, [2], _stat_ns(mult_test))
    assert se_exc.value.std == 0.0
    assert se_exc.value.mean == values[0]
    assert all(not g.SEGTested for g in se_genes)
    assert all(g.SEPvals == [[]] and g.SEQvals == [[]] and g.SEZ == [[]] for g in se_genes)
    assert all(g.se_event_status_reasons == ["degenerate_zero_variance_null"] for g in se_genes)


def test_r8_f01_distinct_close_values_and_multi_pseudocount_degeneracy() -> None:
    """Closely spaced distinct values stay valid; multi-pseudocount degeneracy clears p-vals."""
    # Closely spaced genuinely distinct finite values must NOT be misclassified as degenerate
    close_vals = [0.1, 0.1, 0.1 + 1e-12]
    ir_close = _make_dummy_ir_genes([[v] for v in close_vals])
    run_test_ir(ir_close, [2], _stat_ns("BH"))
    assert all(g.IRGTested and g.IRTested == [True] for g in ir_close)
    assert all(len(g.IRPvals[0]) == 1 and 0.0 <= g.IRPvals[0][0] <= 1.0 for g in ir_close)

    # Multi-pseudocount execution: a=2 nondegenerate, a=3 constant [0.1, 0.1, 0.1]
    multi_ir = _make_dummy_ir_genes([[1.0, 0.1], [2.0, 0.1], [3.0, 0.1]])
    with pytest.raises(DegenerateNullInferenceError) as exc_info:
        run_test_ir(multi_ir, [2, 3], _stat_ns("QV"))
    assert exc_info.value.pseudocount == 3
    assert exc_info.value.std == 0.0
    assert all(not g.IRGTested and g.IRTested == [False] for g in multi_ir)
    assert all(g.IRZ == [[]] and g.IRPvals == [[]] and g.IRQvals == [[]] for g in multi_ir)
    assert all(g.ir_event_status_reasons == ["degenerate_zero_variance_null"] for g in multi_ir)
    # Raw statistics preserved intact
    assert [g.IRstat[0] for g in multi_ir] == [[1.0, 0.1], [2.0, 0.1], [3.0, 0.1]]

    multi_se = _make_dummy_se_genes([[1.0, 0.1], [2.0, 0.1], [3.0, 0.1]])
    with pytest.raises(DegenerateNullInferenceError) as se_exc:
        run_test_se(multi_se, [2, 3], _stat_ns("BH"))
    assert se_exc.value.pseudocount == 3
    assert all(not g.SEGTested and g.SETested == [False] for g in multi_se)
    assert all(g.SEZ == [[]] and g.SEPvals == [[]] and g.SEQvals == [[]] for g in multi_se)


def test_r8_f01_director_three_gene_cli_end_to_end_constant_degeneracy(tmp_path: Path) -> None:
    """Exact R8-F01 director 3-gene fixture must exit 2 with undefined_inference across QV/BH/BF."""
    gff, b1, b2 = _write_director_three_gene_constant_fixture(
        tmp_path / "inputs_5span", f1_spanning=5, f2_spanning=2
    )
    for mult_test in ("QV", "BH", "BF"):
        outdir = tmp_path / f"out_{mult_test}"
        cp = _run_cli(
            [
                "-o",
                str(outdir),
                "-c",
                "0.5",
                "-k",
                "2",
                "2",
                "-m",
                mult_test,
                "--assembly",
                "synth_r8",
                str(gff),
                str(b1),
                str(b2),
            ]
        )
        assert cp.returncode == 2, f"{mult_test}: expected exit 2, got {cp.returncode}: {cp.stderr}"
        bundle = load_result_bundle(outdir / "artifacts" / "manifest.json", verify_hashes=True)
        assert bundle.manifest.execution_status == ExecutionStatus.UNDEFINED_INFERENCE
        assert (
            bundle.manifest.inference_qualification
            == InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
        )
        assert bundle.manifest.population.total_events == 3
        assert bundle.manifest.population.tested == 0
        assert bundle.manifest.population.historical_threshold_crossed == 0
        assert bundle.manifest.population.unassessable == 3
        assert bundle.events["p_value"].to_list() == [None, None, None]
        assert bundle.events["adj_p_value"].to_list() == [None, None, None]
        assert bundle.events["z_score"].to_list() == [None, None, None]
        assert bundle.events["best_pseudocount_a"].to_list() == [None, None, None]
        assert bundle.events["historical_threshold_crossed"].to_list() == [False, False, False]
        assert bundle.events["inference_qualification"].to_list() == [
            "undefined_degenerate_null",
            "undefined_degenerate_null",
            "undefined_degenerate_null",
        ]
        raw_stats = bundle.events["statistic"].to_list()
        assert all(s is not None and abs(float(s) - 1.7245633022362976) < 1e-9 for s in raw_stats)

        notice = QualificationNotice.model_validate_json(
            (outdir / "qualification_notice.json").read_text(encoding="utf-8")
        )
        assert notice.execution_status == ExecutionStatus.UNDEFINED_INFERENCE
        assert (
            notice.inference_qualification == InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
        )
        assert notice.legacy_discovery_lists_written is False


# ============================================================================
# R8-F02: Atomic single-run directory ownership (deterministic synchronization)
# ============================================================================


def _run_paused_race(
    *,
    monkeypatch: pytest.MonkeyPatch,
    paused_argv: list[str],
    winner_argv: list[str],
    winner_expected_rc: int,
) -> tuple[int, int, dict[str, str], dict[str, str]]:
    """Deterministically pause invocation B right after freshness check while A runs to end."""
    outdir = Path(paused_argv[paused_argv.index("-o") + 1])
    b_checked = threading.Event()
    a_done = threading.Event()
    b_thread_id: list[int] = []
    orig_validate = results_mod.validate_fresh_output_directory

    def synchronized_validate(target: Path) -> None:
        orig_validate(target)
        if b_thread_id and threading.get_ident() == b_thread_id[0]:
            b_checked.set()
            assert a_done.wait(timeout=30.0), "Timed out waiting for winner invocation"

    monkeypatch.setattr(results_mod, "validate_fresh_output_directory", synchronized_validate)
    if hasattr(idiffir_cli, "validate_fresh_output_directory"):
        monkeypatch.setattr(idiffir_cli, "validate_fresh_output_directory", synchronized_validate)

    b_rc: list[int] = []

    def run_b() -> None:
        b_thread_id.append(threading.get_ident())
        try:
            b_rc.append(idiffir_cli.main(paused_argv))
        except SystemExit as exc:
            code = exc.code if isinstance(exc.code, int) else 1
            b_rc.append(code)

    thread_b = threading.Thread(target=run_b)
    thread_b.start()
    assert b_checked.wait(timeout=30.0), "Timed out waiting for paused invocation to pass check"

    # Winner A runs completely while B is paused between freshness check and persistence
    try:
        a_rc = idiffir_cli.main(winner_argv)
    except SystemExit as exc:
        a_rc = exc.code if isinstance(exc.code, int) else 1
    assert a_rc == winner_expected_rc
    before_hashes = _tree_hashes(outdir)
    assert before_hashes

    a_done.set()
    thread_b.join(timeout=30.0)
    assert not thread_b.is_alive()
    after_hashes = _tree_hashes(outdir)
    return a_rc, b_rc[0], before_hashes, after_hashes


def _mp_race_worker(argv: list[str], barrier: Barrier, out_q: Queue[tuple[int, str]]) -> None:
    barrier.wait()
    cp = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "idiffir.py"), *argv],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    out_q.put((cp.returncode, cp.stderr))


def test_r8_f02_deterministic_concurrent_ownership_both_orders_and_undef(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Losing concurrent invocation must fail closed without touching ANY winner output."""
    gff2, b1_2, b2_2 = _write_two_gene_fixture(tmp_path / "inputs2")
    gff1, b1_1, b2_1 = _write_single_event_fixture(tmp_path / "inputs1")

    # Order 1 (exact director failure): B=exploratory BH --no-artifacts pauses -> A=repro QV+GS wins
    out1 = tmp_path / "race_order1"
    a_rc, b_rc, before1, after1 = _run_paused_race(
        monkeypatch=monkeypatch,
        paused_argv=[
            "-o",
            str(out1),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--no-artifacts",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ],
        winner_argv=[
            "-o",
            str(out1),
            "--inference-mode",
            "historical_reproduction",
            "-m",
            "QV",
            "-c",
            "0.5",
            "--assembly",
            "synth_r9",
            "--genomespy-spec",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ],
        winner_expected_rc=0,
    )
    assert a_rc == 0
    assert b_rc != 0
    assert after1 == before1
    notice1 = QualificationNotice.model_validate_json(
        (out1 / "qualification_notice.json").read_text(encoding="utf-8")
    )
    assert notice1.inference_mode == InferenceMode.HISTORICAL_REPRODUCTION
    assert notice1.mult_test == MultipleTestMethod.QV

    # Order 2 (reverse): A=repro QV+GS pauses -> B=exploratory BH with artifacts wins
    out2 = tmp_path / "race_order2"
    w_rc, l_rc, before2, after2 = _run_paused_race(
        monkeypatch=monkeypatch,
        paused_argv=[
            "-o",
            str(out2),
            "--inference-mode",
            "historical_reproduction",
            "-m",
            "QV",
            "-c",
            "0.5",
            "--assembly",
            "synth_r9",
            "--genomespy-spec",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ],
        winner_argv=[
            "-o",
            str(out2),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r9",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ],
        winner_expected_rc=0,
    )
    assert w_rc == 0
    assert l_rc != 0
    assert after2 == before2
    assert not (out2 / "lists" / "allDIRs.txt").exists()
    assert not (out2 / "genomespy").exists()

    # Order 3: Undefined-inference winner vs competing valid exploratory run
    out3 = tmp_path / "race_undef"
    u_rc, l3_rc, before3, after3 = _run_paused_race(
        monkeypatch=monkeypatch,
        paused_argv=[
            "-o",
            str(out3),
            "--inference-mode",
            "historical_exploratory",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r9",
            str(gff2),
            str(b1_2),
            str(b2_2),
        ],
        winner_argv=[
            "-o",
            str(out3),
            "-c",
            "0.5",
            "--assembly",
            "synth_r9",
            str(gff1),
            str(b1_1),
            str(b2_1),
        ],
        winner_expected_rc=2,
    )
    assert u_rc == 2
    assert l3_rc != 0
    assert after3 == before3
    b_undef = load_result_bundle(out3 / "artifacts" / "manifest.json", verify_hashes=True)
    assert b_undef.manifest.execution_status == ExecutionStatus.UNDEFINED_INFERENCE


def test_r8_f02_two_process_barrier_race_on_empty_preexisting_dir(tmp_path: Path) -> None:
    """Two OS processes racing on an empty preexisting dir yield strictly 1 winner & 1 loser."""
    gff, b1, b2 = _write_two_gene_fixture(tmp_path / "inputs_mp")
    empty_out = tmp_path / "empty_race_dir"
    empty_out.mkdir()

    ctx = multiprocessing.get_context("spawn")
    barrier = ctx.Barrier(2)
    q: Any = ctx.Queue()
    argv_repro = [
        "-o",
        str(empty_out),
        "--inference-mode",
        "historical_reproduction",
        "-m",
        "QV",
        "-c",
        "0.5",
        "--assembly",
        "synth_r9",
        str(gff),
        str(b1),
        str(b2),
    ]
    argv_exp = [
        "-o",
        str(empty_out),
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
    p1 = ctx.Process(target=_mp_race_worker, args=(argv_repro, barrier, q))
    p2 = ctx.Process(target=_mp_race_worker, args=(argv_exp, barrier, q))
    p1.start()
    p2.start()
    p1.join(timeout=60.0)
    p2.join(timeout=60.0)
    results = [q.get(timeout=5.0), q.get(timeout=5.0)]
    rcs = sorted(rc for rc, _ in results)
    assert rcs[0] == 0 and rcs[1] != 0, f"Expected 1 winner (0) and 1 loser (!=0), got {results}"

    notice = QualificationNotice.model_validate_json(
        (empty_out / "qualification_notice.json").read_text(encoding="utf-8")
    )
    if notice.inference_mode == InferenceMode.HISTORICAL_REPRODUCTION:
        assert (empty_out / "lists" / "allDIRs.txt").is_file()
        assert (empty_out / "artifacts" / "manifest.json").is_file()
    else:
        assert not (empty_out / "lists" / "allDIRs.txt").exists()
        assert not (empty_out / "artifacts").exists()


# ============================================================================
# R8-F03: Complete scientific artifact & notice semantic validation
# ============================================================================


def _clone_and_mutate_events_rehashed(
    src_art: Path,
    dst_art: Path,
    mutator: Callable[[pl.DataFrame], pl.DataFrame],
) -> Path:
    dst_art.mkdir(parents=True, exist_ok=True)
    for pq in src_art.glob("*.parquet"):
        (dst_art / pq.name).write_bytes(pq.read_bytes())
    df = mutator(pl.read_parquet(dst_art / "events.parquet"))
    df.write_parquet(dst_art / "events.parquet")
    raw = json.loads((src_art / "manifest.json").read_text(encoding="utf-8"))
    raw["events_table"]["sha256"] = hashlib.sha256(
        (dst_art / "events.parquet").read_bytes()
    ).hexdigest()
    raw["events_table"]["row_count"] = df.height
    target = dst_art / "manifest.json"
    target.write_text(json.dumps(raw, indent=2) + "\n", encoding="utf-8")
    return target


def test_r8_f03_rejects_all_seven_director_invalid_cases_and_accepts_valid_controls(
    tmp_path: Path,
) -> None:
    """Reproduce and reject all 7 director semantic failures while preserving valid bundles."""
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
            "synth_r9",
            str(gff),
            str(b1),
            str(b2),
        ]
    )
    assert cp.returncode == 0, cp.stderr
    src_art = out_exp / "artifacts"

    # 1. Tested event with status_reason="zero_condition_expression" (rehashed) -> rejected
    m1 = _clone_and_mutate_events_rehashed(
        src_art,
        tmp_path / "f03_case1_tested_bad_reason",
        lambda df: df.with_columns(pl.lit("zero_condition_expression").alias("status_reason")),
    )
    with pytest.raises(ValueError):
        load_result_bundle(m1, verify_hashes=True)

    # 2. Tested event with null raw statistic (rehashed) -> rejected
    m2 = _clone_and_mutate_events_rehashed(
        src_art,
        tmp_path / "f03_case2_tested_null_stat",
        lambda df: df.with_columns(pl.lit(None, dtype=pl.Float64).alias("statistic")),
    )
    with pytest.raises(ValueError):
        load_result_bundle(m2, verify_hashes=True)

    # 3. Empty estimator_limitations -> rejected
    m3 = _clone_bundle_with_manifest_edit(
        src_art, tmp_path / "f03_case3_empty_limitations", {"estimator_limitations": []}
    )
    with pytest.raises(ValueError):
        load_result_bundle(m3, verify_hashes=True)

    # 4. Arbitrary unrelated estimator_version -> rejected
    m4 = _clone_bundle_with_manifest_edit(
        src_art,
        tmp_path / "f03_case4_unknown_estimator",
        {"estimator_version": "unrelated_estimator_v9"},
    )
    with pytest.raises(ValueError):
        load_result_bundle(m4, verify_hashes=True)

    # 5. Unsupported mult_test adjustment -> rejected
    raw_base = json.loads((src_art / "manifest.json").read_text(encoding="utf-8"))
    bad_mt_params = dict(raw_base["parameters"])
    bad_mt_params["mult_test"] = "BOGUS_MT"
    m5 = _clone_bundle_with_manifest_edit(
        src_art, tmp_path / "f03_case5_bad_mult_test", {"parameters": bad_mt_params}
    )
    with pytest.raises(ValueError):
        load_result_bundle(m5, verify_hashes=True)

    # 6. Invalid parameter domains: coverage=-10 and procs=0 (and negative dexp_thresh) -> rejected
    bad_dom_params = dict(raw_base["parameters"])
    bad_dom_params["coverage"] = -10.0
    bad_dom_params["procs"] = 0
    m6 = _clone_bundle_with_manifest_edit(
        src_art, tmp_path / "f03_case6_bad_domains", {"parameters": bad_dom_params}
    )
    with pytest.raises(ValueError):
        load_result_bundle(m6, verify_hashes=True)

    bad_dexp_params = dict(raw_base["parameters"])
    bad_dexp_params["dexp_thresh"] = 0.0
    m6b = _clone_bundle_with_manifest_edit(
        src_art, tmp_path / "f03_case6b_bad_dexp", {"parameters": bad_dexp_params}
    )
    with pytest.raises(ValueError):
        load_result_bundle(m6b, verify_hashes=True)

    # 7. QualificationNotice: exploratory mode with legacy_discovery_lists_written=True -> rejected
    notice_raw = json.loads((out_exp / "qualification_notice.json").read_text(encoding="utf-8"))
    notice_bad_exp = dict(notice_raw)
    notice_bad_exp["legacy_discovery_lists_written"] = True
    with pytest.raises(ValueError):
        QualificationNotice.model_validate(notice_bad_exp)

    # Also reject unsupported mult_test, unknown estimator_version, empty limitations on Notice
    notice_bad_mt = dict(notice_raw)
    notice_bad_mt["mult_test"] = "BOGUS"
    with pytest.raises(ValueError):
        QualificationNotice.model_validate(notice_bad_mt)

    notice_bad_lim = dict(notice_raw)
    notice_bad_lim["estimator_limitations"] = []
    with pytest.raises(ValueError):
        QualificationNotice.model_validate(notice_bad_lim)

    # Positive controls: exploratory (--no-artifacts), IR reproduction, and SE reproduction
    out_no_art = tmp_path / "valid_exp_no_art"
    cp_na = _run_cli(
        [
            "-o",
            str(out_no_art),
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
    assert cp_na.returncode == 0, cp_na.stderr
    na_notice = QualificationNotice.model_validate_json(
        (out_no_art / "qualification_notice.json").read_text(encoding="utf-8")
    )
    assert na_notice.legacy_discovery_lists_written is False
    assert na_notice.artifacts_manifest_path is None

    # Valid SE historical_reproduction: writes dirTableSE.tex (not allDIR*.txt), validates OK
    se_gff = tmp_path / "se_repro.gff3"
    se_gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=GSE1;Name=GSE1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T1;Parent=GSE1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3;Parent=T1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T2;Parent=GSE1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E4;Parent=T2",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E5;Parent=T2",
                "chr1\tsrc\tgene\t601\t1100\t.\t+\t.\tID=GSE2;Name=GSE2",
                "chr1\tsrc\tmRNA\t601\t1100\t.\t+\t.\tID=T3;Parent=GSE2",
                "chr1\tsrc\texon\t601\t700\t.\t+\t.\tID=E6;Parent=T3",
                "chr1\tsrc\texon\t801\t900\t.\t+\t.\tID=E7;Parent=T3",
                "chr1\tsrc\texon\t1001\t1100\t.\t+\t.\tID=E8;Parent=T3",
                "chr1\tsrc\tmRNA\t601\t1100\t.\t+\t.\tID=T4;Parent=GSE2",
                "chr1\tsrc\texon\t601\t700\t.\t+\t.\tID=E9;Parent=T4",
                "chr1\tsrc\texon\t1001\t1100\t.\t+\t.\tID=E10;Parent=T4",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sq_se = [{"SN": "chr1", "LN": 1200}]
    se_f1 = _write_indexed_bam(
        tmp_path / "se_f1.bam",
        sq_se,
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 300), (0, 20)]}] * 4
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 800, "cigar": [(0, 100)]}] * 2
        + [{"chrom": "chr1", "start0": 1000, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 680, "cigar": [(0, 20), (3, 300), (0, 20)]}] * 4,
    )
    se_f2 = _write_indexed_bam(
        tmp_path / "se_f2.bam",
        sq_se,
        [{"chrom": "chr1", "start0": 0, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 200, "cigar": [(0, 100)]}] * 2
        + [{"chrom": "chr1", "start0": 400, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 80, "cigar": [(0, 20), (3, 300), (0, 20)]}] * 4
        + [{"chrom": "chr1", "start0": 600, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 800, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 1000, "cigar": [(0, 100)]}] * 10
        + [{"chrom": "chr1", "start0": 680, "cigar": [(0, 20), (3, 300), (0, 20)]}] * 4,
    )
    out_se = tmp_path / "valid_se_repro"
    cp_se = _run_cli(
        [
            "-o",
            str(out_se),
            "-e",
            "SE",
            "--inference-mode",
            "historical_reproduction",
            "-m",
            "BH",
            "-c",
            "0.5",
            "--assembly",
            "synth_r9",
            str(se_gff),
            str(se_f1),
            str(se_f2),
        ]
    )
    assert cp_se.returncode == 0, cp_se.stderr
    assert (out_se / "lists" / "dirTableSE.tex").is_file()
    assert not (out_se / "lists" / "allDIRs.txt").exists()
    se_notice = QualificationNotice.model_validate_json(
        (out_se / "qualification_notice.json").read_text(encoding="utf-8")
    )
    assert se_notice.execution_status == ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION
    assert se_notice.legacy_discovery_lists_written is True


# ============================================================================
# R8-F04: Bind sample identity before scientific artifact production
# ============================================================================


def _depth_at_pos(cov_df: pl.DataFrame, gene_id: str, condition_id: str, pos_1b: int) -> int:
    rows = cov_df.filter(
        (pl.col("gene_id") == gene_id)
        & (pl.col("condition_id") == condition_id)
        & (pl.col("pos_start") <= pos_1b)
        & (pl.col("pos_end") >= pos_1b)
    )
    assert rows.height == 1
    return int(rows["depth"][0])


def test_r8_f04_binds_sample_identity_and_preserves_accepted_bundle(tmp_path: Path) -> None:
    """Reject swapped factors, reordered reps, count mismatches, and stale BAM fingerprints."""
    manifest_path, config, catalog, preflight, gene_records = _build_valid_ir_bundle(
        tmp_path / "orig"
    )
    artifact_dir = manifest_path.parent
    orig_bundle = load_result_bundle(manifest_path, verify_hashes=True)

    # Confirm exact director oracle on original valid bundle (gene1 @ pos 150: factor1=8, factor2=2)
    assert _depth_at_pos(orig_bundle.coverage, "gene1", "factor1", 150) == 8
    assert _depth_at_pos(orig_bundle.coverage, "gene1", "factor2", 150) == 2
    prior_hashes = _tree_hashes(artifact_dir)

    # 1. Swapped factor1/factor2 BAM paths in config while retaining original preflight -> rejected
    #    AND existing accepted artifact_dir must remain byte-for-byte untouched!
    swapped_cfg = config.model_copy(
        update={
            "factor1bamfiles": config.factor2bamfiles,
            "factor2bamfiles": config.factor1bamfiles,
        }
    )
    with pytest.raises(ValueError, match="mismatch|factor1"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=gene_records,
            config=swapped_cfg,
            preflight=preflight,
            artifact_dir=artifact_dir,
        )
    assert _tree_hashes(artifact_dir) == prior_hashes

    # 2. Within-factor sample reordering & 3. sample-count mismatch (2 replicates per factor)
    gff, b1_a, b2_a = _write_two_gene_fixture(tmp_path / "multi_rep_a")
    b1_b = tmp_path / "multi_rep_a" / "f1_rep2.bam"
    b2_b = tmp_path / "multi_rep_a" / "f2_rep2.bam"
    shutil.copy2(b1_a, b1_b)
    shutil.copy2(b1_a.with_suffix(".bam.bai"), b1_b.with_suffix(".bam.bai"))
    shutil.copy2(b2_a, b2_b)
    shutil.copy2(b2_a.with_suffix(".bam.bai"), b2_b.with_suffix(".bam.bai"))

    cfg_2rep = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(b1_a, b1_b),
        factor2bamfiles=(b2_a, b2_b),
        outdir=tmp_path / "two_rep_out",
        coverage=0.5,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="synth_r9",
        inference_mode=InferenceMode.HISTORICAL_EXPLORATORY,
    )
    pre_2rep = validate_bam_inputs(cfg_2rep.factor1bamfiles, cfg_2rep.factor2bamfiles)
    cat_2rep = load_annotations(cfg_2rep.genemodel, reference_assembly="synth_r9")
    genes_2rep = makeModels(cat_2rep, cfg_2rep.outdir, verbose=False)
    computeIRStatistics(
        genes_2rep,
        cfg_2rep.to_namespace(),
        pre_2rep.valid_chroms,
        pre_2rep.factor1_norm_factors,
        pre_2rep.factor2_norm_factors,
    )

    # Reordered factor1 replicates -> rejected
    reordered_cfg = cfg_2rep.model_copy(update={"factor1bamfiles": (b1_b, b1_a)})
    with pytest.raises(ValueError, match="mismatch|factor1"):
        write_result_artifacts(
            catalog=cat_2rep,
            gene_records=genes_2rep,
            config=reordered_cfg,
            preflight=pre_2rep,
            artifact_dir=tmp_path / "reordered_art",
        )

    # Sample-count mismatch -> rejected
    count_cfg = cfg_2rep.model_copy(update={"factor1bamfiles": (b1_a,)})
    with pytest.raises(ValueError, match="count|mismatch"):
        write_result_artifacts(
            catalog=cat_2rep,
            gene_records=genes_2rep,
            config=count_cfg,
            preflight=pre_2rep,
            artifact_dir=tmp_path / "count_art",
        )

    # 4. Distinct BAM file substituted in place at same path after preflight -> SHA-256 rejected
    sub_dir = tmp_path / "sub_in_place"
    sub_dir.mkdir()
    sub_f1 = sub_dir / "f1_slot.bam"
    sub_f2 = sub_dir / "f2_slot.bam"
    shutil.copy2(b1_a, sub_f1)
    shutil.copy2(b1_a.with_suffix(".bam.bai"), sub_f1.with_suffix(".bam.bai"))
    shutil.copy2(b2_a, sub_f2)
    shutil.copy2(b2_a.with_suffix(".bam.bai"), sub_f2.with_suffix(".bam.bai"))

    cfg_sub = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(sub_f1,),
        factor2bamfiles=(sub_f2,),
        outdir=tmp_path / "sub_out",
        coverage=0.5,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="synth_r9",
        inference_mode=InferenceMode.HISTORICAL_EXPLORATORY,
    )
    pre_sub = validate_bam_inputs(cfg_sub.factor1bamfiles, cfg_sub.factor2bamfiles)
    # Overwrite sub_f1 with b2_a bytes (distinct BAM content at identical path!)
    shutil.copy2(b2_a, sub_f1)
    shutil.copy2(b2_a.with_suffix(".bam.bai"), sub_f1.with_suffix(".bam.bai"))
    with pytest.raises(ValueError, match="SHA-256|fingerprint|mismatch"):
        write_result_artifacts(
            catalog=cat_2rep,
            gene_records=genes_2rep,
            config=cfg_sub,
            preflight=pre_sub,
            artifact_dir=tmp_path / "sub_art",
        )
