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
    assert (
        doubled["observed_sequential_records"],
        doubled["observed_indexed_records"],
    ) != (doubled["sequential_records"], doubled["indexed_records"])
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
