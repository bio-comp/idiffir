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
    mode: str, root: Path, events: int | None = None, *, dense: bool = False
) -> dict[str, Any]:
    command = [sys.executable, str(HELPER), mode, str(root)]
    if events is not None:
        command.extend(["--events", str(events)])
    if dense:
        command.append("--dense")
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
