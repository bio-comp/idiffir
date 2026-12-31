"""Failure-isolated, sanitized measurement CLI diagnostics."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from typing import NoReturn

import logfire
import pytest
from logfire.testing import CaptureLogfire

from iDiffIR import observability
from iDiffIR.measurement_bundle import read_measurements
from scripts import measure
from tests.helpers.measurement_fixtures import frozen_catalog, measurement_plan, write_plan

_COMPLETED = "idiffir_measurement_completed"
_FAILED = "idiffir_measurement_failed"


def _invoke(monkeypatch: pytest.MonkeyPatch, args: list[str]) -> None:
    monkeypatch.setattr(sys, "argv", ["idiffir-measure", *args])
    measure.main()


def _capture_logger(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        observability,
        "configure_observability",
        lambda *_args, **_kwargs: logfire.DEFAULT_LOGFIRE_INSTANCE,
    )


def test_completion_failure_events_and_logger_restoration(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    previous_logger = observability._active_logger
    previous_disabled = observability._bootstrap_disabled
    _capture_logger(monkeypatch)
    catalog, catalog_id = frozen_catalog(tmp_path)
    request = write_plan(tmp_path, measurement_plan(tmp_path, catalog_id))
    output = tmp_path / "measurements"
    try:
        _invoke(monkeypatch, ["build", str(catalog), str(request), str(output)])
        captured = capsys.readouterr()
        manifest, _ = read_measurements(output)
        assert captured.out == manifest.measurement_id + "\n"
        assert captured.err == ""
        (event,) = [
            span for span in capfire.exporter.exported_spans_as_dict() if span["name"] == _COMPLETED
        ]
        assert event["attributes"]["measurement_id"] == manifest.measurement_id
        assert "error_message" not in str(event["attributes"])

        with pytest.raises(SystemExit) as exited:
            _invoke(monkeypatch, ["build", str(catalog), str(request), str(output)])
        assert exited.value.code == 1
        failure = capsys.readouterr()
        assert failure.out == ""
        assert "Output already exists" not in failure.out
        events = [
            span for span in capfire.exporter.exported_spans_as_dict() if span["name"] == _FAILED
        ]
        assert len(events) == 1
        assert "error_message" not in events[0]["attributes"]
    finally:
        monkeypatch.setattr(observability, "_active_logger", previous_logger)
        monkeypatch.setattr(observability, "_bootstrap_disabled", previous_disabled)
    assert observability._active_logger is previous_logger
    assert observability._bootstrap_disabled is previous_disabled


def test_broken_sink_preserves_success_and_original_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    class BrokenLogger:
        def log(self, *_args: object, **_kwargs: object) -> NoReturn:
            raise RuntimeError("injected broken sink")

    monkeypatch.setattr(
        observability, "configure_observability", lambda *_args, **_kwargs: BrokenLogger()
    )
    catalog, catalog_id = frozen_catalog(tmp_path)
    request = write_plan(tmp_path, measurement_plan(tmp_path, catalog_id))
    output = tmp_path / "measurements"
    _invoke(monkeypatch, ["build", str(catalog), str(request), str(output)])
    success = capsys.readouterr()
    manifest, _ = read_measurements(output)
    assert success.out == manifest.measurement_id + "\n"
    with pytest.raises(SystemExit) as exited:
        _invoke(monkeypatch, ["build", str(catalog), str(request), str(output)])
    assert exited.value.code == 1
    assert capsys.readouterr().out == ""


def test_enabled_console_uses_stderr_and_sanitizes_failures(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    request = write_plan(tmp_path, measurement_plan(tmp_path, catalog_id))
    output = tmp_path / "measurements"
    env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith(("IDIFFIR_", "LOGFIRE_", "OTEL_"))
    }
    env.update(
        IDIFFIR_CONSOLE_LOGGING="true",
        LOGFIRE_TOKEN="pylf_v1_fake_do_not_export",
        LOGFIRE_SEND_TO_LOGFIRE="true",
        OTEL_EXPORTER_OTLP_ENDPOINT="http://127.0.0.1:9",
        OTEL_TRACES_EXPORTER="otlp",
    )
    built = subprocess.run(
        [sys.executable, "-m", "scripts.measure", "build", str(catalog), str(request), str(output)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert built.returncode == 0
    assert built.stderr.count(_COMPLETED) == 1
    assert built.stdout.strip()

    secret = "planted-measurement-secret"
    invalid = tmp_path / "invalid.json"
    invalid.write_text(json.dumps({"schema_version": "1.0.0", "credential": secret}))
    rejected = subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.measure",
            "build",
            str(catalog),
            str(invalid),
            str(tmp_path / "invalid-output"),
        ],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert rejected.returncode == 1
    assert rejected.stdout == ""
    assert rejected.stderr.count(_FAILED) == 1
    assert secret not in rejected.stderr
    assert "credential" not in rejected.stderr
