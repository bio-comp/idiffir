"""Exact-outgoing-ref local pre-push qualification gate mirroring CPython 3.14 CI.

Qualifies each actual outgoing commit SHA in a clean detached temporary Git
worktree (never relying on the dirty working copy) and verifies:
1. Lockfile freshness and locked environment sync
2. Strict compileall (SyntaxWarning as error)
3. Ruff lint and format checks
4. Strict repository-wide mypy
5. Non-performance pytest + branch/subprocess coverage (>=85%)
6. Reproducible wheel build (--no-build-isolation using locked hatchling)
7. Locked wheel install outside the source tree + absent-SpliceGrapher/Matplotlib smoke
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ZERO_SHA = "0" * 40


def parse_pre_push_shas(stdin_lines: Sequence[str]) -> list[str]:
    """Parse unique non-delete outgoing local SHAs from Git pre-push hook stdin."""
    shas: list[str] = []
    seen: set[str] = set()
    for raw_line in stdin_lines:
        parts = raw_line.strip().split()
        if len(parts) < 2:
            continue
        local_sha = parts[1]
        if local_sha == ZERO_SHA or local_sha in seen:
            continue
        seen.add(local_sha)
        shas.append(local_sha)
    return shas


def _run_step(label: str, cmd: list[str], *, cwd: Path) -> int:
    sys.stderr.write(f"[pre-push] Running {label}...\n")
    completed = subprocess.run(cmd, cwd=cwd, check=False)
    if completed.returncode != 0:
        sys.stderr.write(f"[pre-push] FAILED: {label} exited with code {completed.returncode}\n")
    return completed.returncode


def _qualify_wheel_outside_tree(worktree: Path) -> int:
    wheels = sorted((worktree / "dist").glob("*.whl"))
    if len(wheels) != 1:
        sys.stderr.write(f"[pre-push] FAILED: expected 1 wheel in dist/, found {len(wheels)}\n")
        return 1
    wheel = wheels[0]

    with tempfile.TemporaryDirectory(prefix="idiffir_wheel_check_") as tmp_dir:
        tmp_root = Path(tmp_dir)
        constraints = tmp_root / "constraints.txt"
        export_cp = subprocess.run(
            ["uv", "export", "--locked", "--no-dev", "--no-hashes", "--no-emit-project"],
            cwd=worktree,
            capture_output=True,
            text=True,
            check=False,
        )
        if export_cp.returncode != 0:
            sys.stderr.write(export_cp.stderr)
            return export_cp.returncode
        constraints.write_text(export_cp.stdout, encoding="utf-8")

        venv_dir = tmp_root / "venv"
        rc = _run_step(
            "wheel venv create",
            ["uv", "venv", str(venv_dir), "--python", "3.14"],
            cwd=tmp_root,
        )
        if rc != 0:
            return rc

        venv_python = venv_dir / "bin" / "python"
        rc = _run_step(
            "locked wheel install",
            [
                "uv",
                "pip",
                "install",
                "--python",
                str(venv_python),
                "-c",
                str(constraints),
                "--force-reinstall",
                str(wheel),
            ],
            cwd=tmp_root,
        )
        if rc != 0:
            return rc

        smoke_code = (
            "import importlib.util, iDiffIR; "
            "assert importlib.util.find_spec('iDiffIR.SpliceGrapher') is None; "
            "assert importlib.util.find_spec('matplotlib') is None; "
            "print('wheel_ok', iDiffIR.__version__)"
        )
        rc = _run_step(
            "outside-tree wheel import smoke", [str(venv_python), "-c", smoke_code], cwd=tmp_root
        )
        if rc != 0:
            return rc

        cli_bin = venv_dir / "bin" / "idiffir.py"
        return _run_step("outside-tree CLI help smoke", [str(cli_bin), "--help"], cwd=tmp_root)


def qualify_commit(repo_root: Path, commit_sha: str) -> int:
    """Qualify one exact commit SHA in a clean detached temporary worktree."""
    resolved = subprocess.run(
        ["git", "-C", str(repo_root), "rev-parse", "--verify", f"{commit_sha}^{{commit}}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if resolved.returncode != 0:
        sys.stderr.write(f"[pre-push] Invalid commit ref '{commit_sha}': {resolved.stderr}\n")
        return 1
    exact_sha = resolved.stdout.strip()
    sys.stderr.write(f"[pre-push] Qualifying exact commit {exact_sha}\n")

    tmp_parent = Path(tempfile.mkdtemp(prefix="idiffir_prepush_wt_"))
    wt_dir = tmp_parent / "checkout"
    added = False
    try:
        add_cp = subprocess.run(
            ["git", "-C", str(repo_root), "worktree", "add", "--detach", str(wt_dir), exact_sha],
            capture_output=True,
            text=True,
            check=False,
        )
        if add_cp.returncode != 0:
            sys.stderr.write(f"[pre-push] Failed to create clean worktree: {add_cp.stderr}\n")
            return add_cp.returncode
        added = True

        checks: tuple[tuple[str, list[str]], ...] = (
            ("uv lock --check", ["uv", "lock", "--check"]),
            ("uv sync --locked --group dev", ["uv", "sync", "--locked", "--group", "dev"]),
            (
                "compileall",
                [
                    "uv",
                    "run",
                    "--no-sync",
                    "python",
                    "-W",
                    "error::SyntaxWarning",
                    "-m",
                    "compileall",
                    "-f",
                    "-q",
                    "iDiffIR",
                    "scripts",
                    "tests",
                ],
            ),
            ("ruff check", ["uv", "run", "--no-sync", "ruff", "check", "--no-fix", "."]),
            ("ruff format", ["uv", "run", "--no-sync", "ruff", "format", "--check", "."]),
            ("mypy", ["uv", "run", "--no-sync", "mypy", "iDiffIR", "scripts", "tests"]),
            (
                "pytest + coverage",
                [
                    "uv",
                    "run",
                    "--no-sync",
                    "pytest",
                    "-m",
                    "not performance",
                    "--cov",
                    "--cov-report=term",
                ],
            ),
            (
                "uv build --wheel --no-build-isolation",
                ["uv", "build", "--wheel", "--no-build-isolation"],
            ),
        )
        for label, cmd in checks:
            rc = _run_step(label, cmd, cwd=wt_dir)
            if rc != 0:
                return rc
        return _qualify_wheel_outside_tree(wt_dir)
    finally:
        if added:
            subprocess.run(
                ["git", "-C", str(repo_root), "worktree", "remove", "--force", str(wt_dir)],
                capture_output=True,
                check=False,
            )
        shutil.rmtree(tmp_parent, ignore_errors=True)


def main(argv: Sequence[str] | None = None) -> int:
    """Qualify all outgoing refs (from --ref, pre-push stdin, or HEAD)."""
    parser = argparse.ArgumentParser(
        description="Qualify exact outgoing Git commit SHA(s) in clean detached worktrees."
    )
    parser.add_argument(
        "--ref",
        action="append",
        default=[],
        help="Explicit commit SHA/ref to qualify (may be repeated)",
    )
    parser.add_argument(
        "--repo",
        type=Path,
        default=ROOT,
        help="Repository path [default: repo root]",
    )
    args, _extra = parser.parse_known_args(argv)

    target_refs: list[str] = list(args.ref)
    stdin_lines: list[str] = []
    if not target_refs and not sys.stdin.isatty():
        stdin_lines = sys.stdin.readlines()
        target_refs = parse_pre_push_shas(stdin_lines)
    if not target_refs:
        env_ref = (
            os.environ.get("PRE_COMMIT_TO_REF")
            or os.environ.get("PRE_COMMIT_SOURCE")
            or os.environ.get("PREK_TO_REF")
        )
        if env_ref == ZERO_SHA:
            sys.stderr.write("[pre-push] Remote ref delete only; nothing to qualify.\n")
            return 0
        if env_ref:
            target_refs = [env_ref]
    if not target_refs and stdin_lines:
        sys.stderr.write("[pre-push] Only delete refs in pre-push stdin; nothing to qualify.\n")
        return 0
    if not target_refs:
        target_refs = ["HEAD"]

    for ref in target_refs:
        rc = qualify_commit(args.repo, ref)
        if rc != 0:
            return rc
    sys.stderr.write("[pre-push] All required exact-ref local checks passed.\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
