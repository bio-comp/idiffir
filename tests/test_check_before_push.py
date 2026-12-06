"""Unit tests for the exact-outgoing-ref pre-push qualification harness."""

from __future__ import annotations

import io
import sys
from pathlib import Path

import pytest

from scripts import check_before_push


@pytest.mark.unit
def test_parse_pre_push_shas_deduplicates_and_skips_deletes() -> None:
    sha_a = "a" * 40
    sha_b = "b" * 40
    lines = [
        f"refs/heads/main {sha_a} refs/heads/main {'1' * 40}\n",
        f"refs/heads/dup {sha_a} refs/heads/dup {'2' * 40}\n",
        f"(delete) {check_before_push.ZERO_SHA} refs/heads/old {'3' * 40}\n",
        "malformed_line\n",
        f"refs/heads/feat {sha_b} refs/heads/feat {check_before_push.ZERO_SHA}\n",
    ]
    assert check_before_push.parse_pre_push_shas(lines) == [sha_a, sha_b]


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
def test_qualify_commit_rejects_unknown_ref(tmp_path: Path) -> None:
    rc = check_before_push.qualify_commit(check_before_push.ROOT, "0" * 40)
    assert rc != 0


@pytest.mark.unit
def test_main_resolves_explicit_ref_stdin_and_env(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seen: list[tuple[Path, str]] = []

    def _fake_qualify(repo_root: Path, commit_sha: str) -> int:
        seen.append((repo_root, commit_sha))
        return 0 if commit_sha != "badref" else 2

    monkeypatch.setattr(check_before_push, "qualify_commit", _fake_qualify)

    # Explicit --ref
    assert check_before_push.main(["--ref", "abc123"]) == 0
    assert seen[-1][1] == "abc123"

    # Failure propagation
    assert check_before_push.main(["--ref", "badref"]) == 2

    # Stdin pre-push payload
    sha_x = "f" * 40
    monkeypatch.setattr(
        sys, "stdin", io.StringIO(f"refs/heads/x {sha_x} refs/heads/x {'0' * 40}\n")
    )
    assert check_before_push.main([]) == 0
    assert seen[-1][1] == sha_x

    # Empty stdin falls back to PRE_COMMIT_TO_REF / HEAD
    monkeypatch.setattr(sys, "stdin", io.StringIO(""))
    monkeypatch.setenv("PRE_COMMIT_TO_REF", "deadbeef")
    assert check_before_push.main([]) == 0
    assert seen[-1][1] == "deadbeef"

    monkeypatch.setattr(sys, "stdin", io.StringIO(""))
    monkeypatch.delenv("PRE_COMMIT_TO_REF", raising=False)
    monkeypatch.delenv("PREK_TO_REF", raising=False)
    assert check_before_push.main([]) == 0
    assert seen[-1][1] == "HEAD"
