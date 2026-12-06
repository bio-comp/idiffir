"""Local pre-push qualification gate mirroring the repository's CPython 3.14 CI contract."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

CHECKS: tuple[tuple[str, list[str]], ...] = (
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
    ("uv build --wheel", ["uv", "build", "--wheel"]),
)


def main() -> int:
    """Execute all required pre-push checks, failing closed on the first error."""
    for label, cmd in CHECKS:
        sys.stderr.write(f"[pre-push] Running {label}...\n")
        completed = subprocess.run(cmd, cwd=ROOT, check=False)
        if completed.returncode != 0:
            sys.stderr.write(
                f"[pre-push] FAILED: {label} exited with code {completed.returncode}\n"
            )
            return completed.returncode
    sys.stderr.write("[pre-push] All required local checks passed.\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
