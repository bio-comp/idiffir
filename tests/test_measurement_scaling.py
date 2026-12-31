"""Reproducible engineering envelope; no production-scale extrapolation."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

pytestmark = pytest.mark.performance
HELPER = Path(__file__).parent / "helpers" / "measurement_scaling.py"


def _assert_work_parity(result: dict[str, Any]) -> None:
    assert (
        result["observed_sequential_records"],
        result["observed_indexed_records"],
    ) == (result["sequential_records"], result["indexed_records"])


def _call(
    mode: str,
    root: Path,
    events: int | None = None,
    *,
    dense: bool = False,
    extra_work: bool = False,
    receipted_work: bool = False,
    double_pass: bool = False,
) -> dict[str, Any]:
    command = [sys.executable, str(HELPER), mode, str(root)]
    if events is not None:
        command.extend(["--events", str(events)])
    if dense:
        command.append("--dense")
    if extra_work:
        command.append("--extra-work")
    if receipted_work:
        command.append("--receipted-work")
    if double_pass:
        command.append("--double-pass")
    env = dict(os.environ, PYTHONHASHSEED="6401")
    completed = subprocess.run(command, capture_output=True, text=True, env=env, check=False)
    if completed.returncode:
        raise AssertionError(completed.stderr)
    result: dict[str, Any] = json.loads(completed.stdout)
    return result


@pytest.mark.parametrize(
    ("events", "dense"), [(10, False), (100, False), (1000, False), (100, True)]
)
def test_scaling_envelope_and_serial_equality(tmp_path: Path, events: int, dense: bool) -> None:
    root = tmp_path / (f"dense-{events}" if dense else f"fixed-{events}")
    _call("prepare", root, events, dense=dense)
    producer = _call("producer", root)
    oracle = _call("oracle", root)
    expected_records = events * 2
    assert producer["whole_file_hashes"] == 8
    assert producer["file_opens"] == 2
    assert producer["observed_whole_file_hashes"] == 8
    assert producer["observed_file_opens"] == 2
    _assert_work_parity(producer)
    assert producer["sequential_records"] == expected_records
    assert producer["indexed_records"] == expected_records
    assert oracle["full_cell_equality"]
    assert oracle["compared_cells"] == expected_records
    assert oracle["serial_file_opens"] == expected_records
    assert oracle["serial_whole_file_hashes"] == expected_records
    report = {
        "events": events,
        "dense": dense,
        "samples": 2,
        "producer": producer,
        "oracle": oracle,
        "limits": "Observed synthetic envelope only; no extrapolation to production data.",
    }
    print("MEASUREMENT_SCALING " + json.dumps(report, sort_keys=True))


def test_placed_unmapped_record_is_not_scientific_mapped_work(tmp_path: Path) -> None:
    import hashlib

    import pysam

    from iDiffIR.measurement_bundle import read_measurements

    root = tmp_path / "placed"
    _call("prepare", root, 10)
    plan_path = root / "samples.json"
    plan = json.loads(plan_path.read_bytes())
    sample = plan["samples"][0]
    bam = root / sample["bam"]
    replacement = root / "with_placed.bam"
    with (
        pysam.AlignmentFile(str(bam), "rb") as source,
        pysam.AlignmentFile(str(replacement), "wb", header=source.header) as destination,
    ):
        for record in source.fetch(until_eof=True):
            destination.write(record)
        unmapped = pysam.AlignedSegment(destination.header)
        unmapped.query_name = "placed-unmapped"
        unmapped.flag = 4
        unmapped.reference_id = 0
        unmapped.reference_start = 1910
        unmapped.query_sequence = "AAA"
        destination.write(unmapped)
    pysam.index(str(replacement))
    index = Path(str(replacement) + ".bai")
    sample.update(
        bam=replacement.name,
        index=index.name,
        bam_sha256=hashlib.sha256(replacement.read_bytes()).hexdigest(),
        index_sha256=hashlib.sha256(index.read_bytes()).hexdigest(),
    )
    plan_path.write_text(json.dumps(plan))
    result = _call("producer", root)
    assert (
        result["observed_sequential_records"],
        result["observed_indexed_records"],
    ) == (21, 21)
    assert (result["sequential_records"], result["indexed_records"]) == (21, 20)
    _, tables = read_measurements(root / "measurements")
    audit = next(
        row for row in tables["audit"].to_dicts() if row["sample_id"] == sample["sample_id"]
    )
    assert (audit["unmapped"], audit["eligible"]) == (1, 10)
    assert tables["audit"]["unmapped"].sum() == 1
    assert tables["audit"]["eligible"].sum() == 20
    assert tables["evidence"]["informative_records"].sum() == 20


def test_producer_restores_interceptors_after_injected_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import pysam

    from iDiffIR import measurement_producer as producer
    from iDiffIR import measurement_scan as scan
    from tests.helpers import measurement_scaling as bench

    root = tmp_path / "failure"
    bench.prepare(root, 10, dense=False)
    original_hash = producer.__dict__["compute_file_sha256"]
    original_alignment = pysam.AlignmentFile
    original_validate = scan._validate_index

    def fail(*_args: object, **_kwargs: object) -> None:
        raise RuntimeError("injected producer failure")

    monkeypatch.setattr(bench, "build_measurements", fail)
    with pytest.raises(RuntimeError, match="injected producer failure"):
        bench.producer(root)
    assert producer.__dict__["compute_file_sha256"] is original_hash
    assert pysam.AlignmentFile is original_alignment
    assert scan._validate_index is original_validate


def test_injected_real_digest_and_open_calls_are_visible(tmp_path: Path) -> None:
    baseline_root = tmp_path / "baseline"
    injected_root = tmp_path / "injected"
    receipted_root = tmp_path / "receipted"
    doubled_root = tmp_path / "doubled"
    for root in (baseline_root, injected_root, receipted_root, doubled_root):
        _call("prepare", root, 10)
    baseline = _call("producer", baseline_root)
    injected = _call("producer", injected_root, extra_work=True)
    receipted = _call("producer", receipted_root, receipted_work=True)
    doubled = _call("producer", doubled_root, double_pass=True)
    assert (baseline["whole_file_hashes"], baseline["file_opens"]) == (8, 2)
    assert (baseline["observed_whole_file_hashes"], baseline["observed_file_opens"]) == (8, 2)
    assert (
        baseline["observed_sequential_records"],
        baseline["observed_indexed_records"],
    ) == (20, 20)
    assert (
        baseline["observed_sequential_records"],
        baseline["observed_indexed_records"],
    ) == (baseline["sequential_records"], baseline["indexed_records"])
    # Actual extra producer calls are observed even though the stale audit still
    # reports 8/2; a harness that trusts only the audit must fail this assertion.
    assert (injected["observed_whole_file_hashes"], injected["observed_file_opens"]) == (10, 4)
    assert (injected["whole_file_hashes"], injected["file_opens"]) == (8, 2)
    assert (injected["whole_file_hashes"], injected["file_opens"]) != (10, 4)
    # The normal instrumented boundary records the same extra work.
    assert (receipted["observed_whole_file_hashes"], receipted["observed_file_opens"]) == (10, 4)
    assert (receipted["whole_file_hashes"], receipted["file_opens"]) == (10, 4)
    assert (
        doubled["observed_sequential_records"],
        doubled["observed_indexed_records"],
    ) == (40, 40)
    assert (doubled["sequential_records"], doubled["indexed_records"]) == (20, 20)
    _assert_work_parity(baseline)
    _assert_work_parity(receipted)
    with pytest.raises(AssertionError):
        _assert_work_parity(doubled)
    assert (
        injected["measurement_id"]
        == receipted["measurement_id"]
        == doubled["measurement_id"]
        == baseline["measurement_id"]
    )
    print(
        "MEASUREMENT_INSTRUMENTATION "
        + json.dumps(
            {
                "baseline": baseline,
                "injected": injected,
                "receipted": receipted,
                "doubled": doubled,
            }
        )
    )
