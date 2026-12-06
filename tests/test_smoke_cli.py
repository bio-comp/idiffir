"""Smoke tests verifying --help works cleanly for every retained iDiffIR CLI script."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

SCRIPTS: tuple[str, ...] = (
    "scripts/convertSam.py",
    "scripts/export_genomespy_spec.py",
    "scripts/getDepths.py",
    "scripts/get_gene_expression.py",
    "scripts/get_intron_expression.py",
    "scripts/idiffir.py",
    "scripts/train_splice_site_svm.py",
)


def run_help(script_path: str, cwd: Path | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(ROOT / script_path), "--help"],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.smoke
@pytest.mark.parametrize("script_path", SCRIPTS)
def test_script_help_runs(script_path: str) -> None:
    result = run_help(script_path)
    assert result.returncode == 0, result.stderr
    assert "usage" in result.stdout.lower()
