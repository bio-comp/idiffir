"""Exact-outgoing-ref local pre-push qualification gate mirroring CPython 3.14 CI.

Qualifies EVERY actual outgoing commit SHA from the complete native Git
``pre-push`` stdin stream (or explicit ``--ref`` arguments) in a clean detached
temporary Git worktree. Never silently substitutes ``HEAD`` when outgoing ref
identity is missing or truncated.

Checks enforced per outgoing commit:
1. Lockfile freshness and locked environment sync
2. Strict compileall (SyntaxWarning as error)
3. Ruff lint and format checks
4. Strict repository-wide mypy
5. Non-performance pytest + branch/subprocess coverage (>=85%)
6. Reproducible wheel build (--no-build-isolation using locked hatchling)
7. Locked wheel install outside the source tree + deterministic scientific
   end-to-end execution + absent-SpliceGrapher/Matplotlib verification
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ZERO_SHA = "0" * 40
_HEX40_RE = re.compile(r"^[0-9a-fA-F]{40}$")


def parse_pre_push_stream(stdin_lines: Sequence[str]) -> tuple[list[str], int]:
    """Parse complete native Git pre-push stdin lines strictly.

    Each non-empty line must follow Git's 4-field format:
    ``<local_ref> <local_sha> <remote_ref> <remote_sha>``.

    Returns ``(unique_non_delete_shas, total_valid_ref_lines)``.
    Raises ``ValueError`` on malformed lines or invalid 40-hex SHAs.
    """
    shas: list[str] = []
    seen: set[str] = set()
    valid_lines = 0
    for line_no, raw_line in enumerate(stdin_lines, start=1):
        stripped = raw_line.strip()
        if not stripped:
            continue
        parts = stripped.split()
        if len(parts) != 4:
            raise ValueError(
                f"Malformed pre-push ref line {line_no}: expected 4 fields, got {len(parts)}."
            )
        _local_ref, local_sha, _remote_ref, remote_sha = parts
        if not _HEX40_RE.match(local_sha) or not _HEX40_RE.match(remote_sha):
            raise ValueError(
                f"Malformed SHA on pre-push ref line {line_no}: "
                f"local='{local_sha}', remote='{remote_sha}'."
            )
        valid_lines += 1
        if local_sha == ZERO_SHA or local_sha in seen:
            continue
        seen.add(local_sha)
        shas.append(local_sha)
    return shas, valid_lines


def parse_pre_push_shas(stdin_lines: Sequence[str]) -> list[str]:
    """Parse unique non-delete outgoing local SHAs from valid Git pre-push stdin lines."""
    shas, _count = parse_pre_push_stream(stdin_lines)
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
            "outside-tree wheel venv creation",
            ["uv", "venv", "--python", "3.14", str(venv_dir)],
            cwd=tmp_root,
        )
        if rc != 0:
            return rc

        venv_python = venv_dir / "bin" / "python"
        rc = _run_step(
            "outside-tree locked wheel install",
            [
                "uv",
                "pip",
                "install",
                "--python",
                str(venv_python),
                "--constraint",
                str(constraints),
                str(wheel),
            ],
            cwd=tmp_root,
        )
        if rc != 0:
            return rc

        rc = _run_step(
            "outside-tree installed-wheel scientific E2E fixture",
            [
                str(venv_python),
                "-m",
                "scripts.wheel_scientific_smoke",
                str(worktree),
            ],
            cwd=tmp_root,
        )
        if rc != 0:
            return rc

        return _run_step(
            "outside-tree CLI help smoke",
            [str(venv_dir / "bin" / "idiffir.py"), "--help"],
            cwd=tmp_root,
        )


def qualify_commit(repo_root: Path, commit_sha: str) -> int:
    """Qualify one exact commit SHA in a clean detached temporary Git worktree."""
    rev_cp = subprocess.run(
        ["git", "-C", str(repo_root), "rev-parse", "--verify", f"{commit_sha}^{{commit}}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if rev_cp.returncode != 0:
        sys.stderr.write(f"[pre-push] FAILED: unable to resolve commit '{commit_sha}'\n")
        return 1
    resolved_sha = rev_cp.stdout.strip()
    sys.stderr.write(f"[pre-push] Qualifying exact commit {resolved_sha}\n")

    tmp_parent = Path(tempfile.mkdtemp(prefix="idiffir_prepush_wt_"))
    wt_path = tmp_parent / "checkout"
    added_worktree = False
    try:
        add_cp = subprocess.run(
            [
                "git",
                "-C",
                str(repo_root),
                "worktree",
                "add",
                "--detach",
                str(wt_path),
                resolved_sha,
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if add_cp.returncode != 0:
            sys.stderr.write(f"[pre-push] FAILED: git worktree add failed:\n{add_cp.stderr}\n")
            return 1
        added_worktree = True

        steps: list[tuple[str, list[str]]] = [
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
                ["uv", "run", "--no-sync", "pytest", "-m", "not performance", "--cov"],
            ),
            ("wheel build", ["uv", "build", "--wheel", "--no-build-isolation"]),
        ]
        for label, cmd in steps:
            rc = _run_step(label, cmd, cwd=wt_path)
            if rc != 0:
                return rc

        return _qualify_wheel_outside_tree(wt_path)
    finally:
        if added_worktree:
            subprocess.run(
                ["git", "-C", str(repo_root), "worktree", "remove", "--force", str(wt_path)],
                capture_output=True,
                check=False,
            )
        shutil.rmtree(tmp_parent, ignore_errors=True)


def main(argv: Sequence[str] | None = None) -> int:
    """Qualify every outgoing commit from ``--ref`` or complete native ``--from-stdin`` stream.

    Fails closed (exit code 2) if outgoing ref identity cannot be established;
    never silently substitutes ``HEAD``.
    """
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
        "--from-stdin",
        action="store_true",
        help="Read the complete native Git pre-push stdin ref stream",
    )
    parser.add_argument(
        "--repo",
        type=Path,
        default=ROOT,
        help="Repository path [default: repo root]",
    )
    args = parser.parse_args(argv)

    target_refs: list[str] = list(args.ref)
    if args.from_stdin:
        if sys.stdin.isatty():
            sys.stderr.write(
                "[pre-push] REFUSED: --from-stdin requires a piped Git pre-push ref stream.\n"
            )
            return 2
        raw_lines = sys.stdin.readlines()
        try:
            stdin_shas, valid_count = parse_pre_push_stream(raw_lines)
        except ValueError as exc:
            sys.stderr.write(f"[pre-push] REFUSED: {exc}\n")
            return 2
        if valid_count == 0:
            sys.stderr.write(
                "[pre-push] REFUSED: empty pre-push stdin stream; complete outgoing ref set "
                "cannot be established (e.g., prek 0.5.10 drops multi-ref stdin). "
                "Configure native hooks via 'git config core.hooksPath .githooks' or pass "
                "explicit --ref <sha>.\n"
            )
            return 2
        if not stdin_shas:
            sys.stderr.write("[pre-push] Delete-only push stream; no commits to qualify.\n")
            return 0
        target_refs.extend(stdin_shas)

    if not target_refs:
        sys.stderr.write(
            "[pre-push] REFUSED: no outgoing commit refs supplied. "
            "Pass --from-stdin (from native Git pre-push hook) or explicit --ref <sha>; "
            "refusing to silently substitute HEAD.\n"
        )
        return 2

    for ref in target_refs:
        rc = qualify_commit(args.repo, ref)
        if rc != 0:
            return rc
    sys.stderr.write(
        f"[pre-push] All required exact-ref checks passed for {len(target_refs)} outgoing ref(s).\n"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
