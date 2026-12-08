"""Negative controls verifying complete SpliceGrapher & legacy-plotting removal (IDIR-D-008)."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path

import pytest

from scripts.check_before_push import ZERO_SHA, parse_pre_push_shas

ROOT = Path(__file__).resolve().parents[1]
PROHIBITED_MODULES = frozenset({"matplotlib", "seaborn", "plotly", "altair"})


def _iter_python_files() -> list[Path]:
    files: list[Path] = []
    for folder in ("iDiffIR", "scripts", "tests"):
        files.extend(sorted((ROOT / folder).rglob("*.py")))
    return files


@pytest.mark.unit
def test_splicegrapher_and_legacy_plotting_are_absent() -> None:
    assert not (ROOT / "iDiffIR" / "SpliceGrapher").exists()
    assert not (ROOT / "iDiffIR" / "Plot.py").exists()
    assert importlib.util.find_spec("iDiffIR.SpliceGrapher") is None
    for pkg in PROHIBITED_MODULES:
        assert importlib.util.find_spec(pkg) is None, (
            f"Prohibited plotting backend installed: {pkg}"
        )


@pytest.mark.unit
def test_no_executable_imports_of_splicegrapher_or_legacy_plotting() -> None:
    violations: list[str] = []
    for py_file in _iter_python_files():
        tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    if "SpliceGrapher" in alias.name or top in PROHIBITED_MODULES:
                        violations.append(f"{py_file}: import {alias.name}")
            elif isinstance(node, ast.ImportFrom) and node.module:
                top = node.module.split(".")[0]
                if "SpliceGrapher" in node.module or top in PROHIBITED_MODULES:
                    violations.append(f"{py_file}: from {node.module} import ...")
    assert not violations, f"Found prohibited imports: {violations}"


@pytest.mark.unit
def test_pyproject_excludes_splicegrapher_and_legacy_plotting_backends() -> None:
    pyproject_text = (ROOT / "pyproject.toml").read_text(encoding="utf-8").lower()
    assert "splicegrapher" not in pyproject_text
    for pkg in PROHIBITED_MODULES:
        assert f'"{pkg}' not in pyproject_text


@pytest.mark.unit
def test_pre_push_sha_parser_filters_deletes_and_deduplicates() -> None:
    sha_a = "a" * 40
    sha_b = "b" * 40
    lines = [
        f"refs/heads/feat {sha_a} refs/heads/feat {ZERO_SHA}\n",
        f"refs/heads/old {ZERO_SHA} refs/heads/old {sha_a}\n",
        f"refs/heads/dup {sha_a} refs/heads/dup {sha_b}\n",
        f"refs/heads/two {sha_b} refs/heads/two {ZERO_SHA}\n",
    ]
    assert parse_pre_push_shas(lines) == [sha_a, sha_b]
