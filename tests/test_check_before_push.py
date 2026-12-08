"""Unit tests for the exact-outgoing-ref pre-push qualification harness."""

from __future__ import annotations

import io
import sys
from pathlib import Path

import pytest

from scripts import check_before_push


@pytest.mark.unit
def test_parse_pre_push_stream_deduplicates_skips_deletes_and_rejects_malformed() -> None:
    sha_a = "a" * 40
    sha_b = "b" * 40
    lines = [
        f"refs/heads/main {sha_a} refs/heads/main {'1' * 40}\n",
        f"refs/heads/dup {sha_a} refs/heads/dup {'2' * 40}\n",
        f"(delete) {check_before_push.ZERO_SHA} refs/heads/old {'3' * 40}\n",
        f"refs/heads/feat {sha_b} refs/heads/feat {check_before_push.ZERO_SHA}\n",
    ]
    shas, valid_count = check_before_push.parse_pre_push_stream(lines)
    assert shas == [sha_a, sha_b]
    assert valid_count == 4
    assert check_before_push.parse_pre_push_shas(lines) == [sha_a, sha_b]

    with pytest.raises(ValueError, match="Malformed pre-push ref line"):
        check_before_push.parse_pre_push_stream(["malformed_line\n"])

    with pytest.raises(ValueError, match="Malformed SHA"):
        check_before_push.parse_pre_push_stream(
            ["refs/heads/main not_a_sha refs/heads/main " + ("0" * 40)]
        )


@pytest.mark.unit
def test_run_step_reports_success_and_failure(tmp_path: Path) -> None:
    assert check_before_push._run_step("ok", [sys.executable, "-c", "pass"], cwd=tmp_path) == 0
    assert (
        check_before_push._run_step(
            "fail", [sys.executable, "-c", "raise SystemExit(7)"], cwd=tmp_path
        )
        == 7
    )


@pytest.mark.unit
def test_qualify_commit_rejects_unknown_ref() -> None:
    rc = check_before_push.qualify_commit(check_before_push.ROOT, "0" * 40)
    assert rc != 0


@pytest.mark.unit
def test_main_enforces_complete_stream_and_never_substitutes_head(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seen: list[tuple[Path, str]] = []

    def _fake_qualify(repo_root: Path, commit_sha: str) -> int:
        seen.append((repo_root, commit_sha))
        return 0 if commit_sha != "b" * 40 else 2

    monkeypatch.setattr(check_before_push, "qualify_commit", _fake_qualify)

    # Explicit --ref (multiple)
    sha_a = "a" * 40
    sha_b = "b" * 40
    sha_c = "c" * 40
    assert check_before_push.main(["--ref", sha_a, "--ref", sha_c]) == 0
    assert [sha for _, sha in seen[-2:]] == [sha_a, sha_c]

    # Failure on second ref stops push
    assert check_before_push.main(["--ref", sha_a, "--ref", sha_b]) == 2

    # Native multi-ref stdin stream qualifies ALL non-delete SHAs
    seen.clear()
    monkeypatch.setattr(
        sys,
        "stdin",
        io.StringIO(
            f"refs/heads/ok {sha_a} refs/heads/ok {'0' * 40}\n"
            f"refs/heads/bad {sha_b} refs/heads/bad {'0' * 40}\n"
        ),
    )
    assert check_before_push.main(["--from-stdin"]) == 2
    assert [sha for _, sha in seen] == [sha_a, sha_b]

    # Delete-only stream succeeds cleanly without qualifying any commit
    seen.clear()
    monkeypatch.setattr(
        sys,
        "stdin",
        io.StringIO(f"(delete) {check_before_push.ZERO_SHA} refs/heads/old {sha_a}\n"),
    )
    assert check_before_push.main(["--from-stdin"]) == 0
    assert seen == []

    # Empty stdin fails closed (exit 2) — NEVER silently substitutes HEAD
    seen.clear()
    monkeypatch.setattr(sys, "stdin", io.StringIO(""))
    assert check_before_push.main(["--from-stdin"]) == 2
    assert seen == []

    # No --ref and no --from-stdin fails closed (exit 2) — NEVER substitutes HEAD
    assert check_before_push.main([]) == 2
    assert seen == []


@pytest.mark.integration
def test_wheel_scientific_smoke_runs_and_enforces_source_root_guard() -> None:
    """Deterministic wheel scientific smoke runs end-to-end and rejects source-tree imports."""
    from scripts import wheel_scientific_smoke

    # Negative control: forbidding the active repo root must reject in-tree iDiffIR import.
    with pytest.raises(RuntimeError, match="instead of installed wheel"):
        wheel_scientific_smoke.run_wheel_scientific_smoke(
            forbidden_source_root=check_before_push.ROOT
        )

    # Full deterministic scientific fixture (without source-root restriction inside repo venv).
    wheel_scientific_smoke.run_wheel_scientific_smoke(forbidden_source_root=None)
