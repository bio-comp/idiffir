"""Contract tests for the CPython 3.14 CI workflow and pyproject runtime policy."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _ci_workflow_text() -> str:
    return (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")


def _pyproject_text() -> str:
    return (ROOT / "pyproject.toml").read_text(encoding="utf-8")


@pytest.mark.unit
def test_ci_workflow_does_not_use_python_m_pip() -> None:
    ci_workflow = _ci_workflow_text()
    assert "python -m pip" not in ci_workflow


@pytest.mark.unit
def test_ci_workflow_uses_locked_dependency_groups_not_extras() -> None:
    ci_workflow = _ci_workflow_text()
    assert "uv lock --check" in ci_workflow
    assert "uv sync --locked --group dev" in ci_workflow
    assert "--extra test" not in ci_workflow


@pytest.mark.unit
def test_ci_workflow_targets_python314_hard_cutover() -> None:
    ci_workflow = _ci_workflow_text()
    assert '"3.14"' in ci_workflow
    for legacy_py in ('"3.9"', '"3.10"', '"3.11"', '"3.12"', '"3.13"'):
        assert legacy_py not in ci_workflow


@pytest.mark.unit
def test_project_requires_python_314() -> None:
    pyproject_text = _pyproject_text()
    assert re.search(
        r'^\s*requires-python\s*=\s*">=3\.14,<3\.15"\s*$',
        pyproject_text,
        re.MULTILINE,
    )
    assert '"Programming Language :: Python :: 3.14"' in pyproject_text
    assert '"Programming Language :: Python :: 3.10"' not in pyproject_text


@pytest.mark.unit
def test_ci_workflow_enforces_lint_type_compile_coverage_and_wheel_gates() -> None:
    ci_workflow = _ci_workflow_text()
    assert "ruff check --no-fix ." in ci_workflow
    assert "ruff format --check ." in ci_workflow
    assert "mypy iDiffIR scripts tests" in ci_workflow
    assert '-m "not performance"' in ci_workflow
    assert "--cov" in ci_workflow
    assert "uv build --wheel --no-build-isolation" in ci_workflow
    assert "SpliceGrapher" in ci_workflow
