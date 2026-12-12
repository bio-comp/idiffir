"""Structured terminal diagnostics for the discovery CLI operation boundary."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from typing import Any, Literal, NoReturn, TypedDict

import logfire
import pysam
import pytest
from logfire import ConsoleOptions
from logfire.testing import CaptureLogfire

from iDiffIR import observability
from iDiffIR.config import ObservabilitySettings
from iDiffIR.discovery import build_catalog
from iDiffIR.discovery_catalog import read_catalog
from iDiffIR.observability import configure_observability
from scripts import discover

_COMPLETED = "idiffir_discovery_completed"
_FAILED = "idiffir_discovery_failed"


def _digest(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


class _ContigFixture(TypedDict):
    id: str
    length: int
    sha256: str
    aliases: list[str]


class _ReferenceFixture(TypedDict):
    assembly: str
    fasta: str
    fasta_sha256: str
    contigs: list[_ContigFixture]


class _PolicyFixture(TypedDict):
    strand: Literal["unstranded"]
    min_mapq: int
    unique_mapping: Literal["nh1"]
    min_observations: int
    min_specimens: int
    min_anchor: int


class _SampleFixture(TypedDict):
    sample_id: str
    library_id: str
    specimen_id: str
    role: Literal["discovery"]
    bam: str
    bam_sha256: str
    index: str
    index_sha256: str
    aligner: str
    alignment_provenance: str


class _PlanFixture(TypedDict):
    schema_version: Literal["1.0.0"]
    reference: _ReferenceFixture
    policy: _PolicyFixture
    samples: list[_SampleFixture]


def _plan(root: Path) -> _PlanFixture:
    fasta = root / "ref.fa"
    fasta.write_text(">toy\n" + "A" * 300 + "\n")
    bam = root / "sample.bam"
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chrToy", "LN": 300}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as stream:
        read = pysam.AlignedSegment(stream.header)
        read.query_name = "synthetic-positive"
        read.reference_id = 0
        read.reference_start = 92
        read.cigarstring = "8M20N8M"
        read.mapping_quality = 60
        read.set_tag("NH", 1)
        stream.write(read)
    pysam.index(str(bam))
    index = Path(str(bam) + ".bai")
    return {
        "schema_version": "1.0.0",
        "reference": {
            "assembly": "fixture:toy-v1",
            "fasta": fasta.name,
            "fasta_sha256": _digest(fasta.read_bytes()),
            "contigs": [
                {"id": "toy", "length": 300, "sha256": _digest(b"A" * 300), "aliases": ["chrToy"]}
            ],
        },
        "policy": {
            "strand": "unstranded",
            "min_mapq": 20,
            "unique_mapping": "nh1",
            "min_observations": 1,
            "min_specimens": 1,
            "min_anchor": 8,
        },
        "samples": [
            {
                "sample_id": "sample",
                "library_id": "sample",
                "specimen_id": "sample",
                "role": "discovery",
                "bam": bam.name,
                "bam_sha256": _digest(bam.read_bytes()),
                "index": index.name,
                "index_sha256": _digest(index.read_bytes()),
                "aligner": "fixture",
                "alignment_provenance": "independent synthetic CIGAR truth",
            }
        ],
    }


def _request(root: Path) -> Path:
    path = root / "request.json"
    path.write_text(json.dumps(_plan(root)))
    return path


def _invoke(monkeypatch: pytest.MonkeyPatch, args: list[str]) -> None:
    monkeypatch.setattr(sys, "argv", ["idiffir-discover", *args])
    discover.main()


def _capture_cli_logger(monkeypatch: pytest.MonkeyPatch) -> None:
    def configure(*_args: object, **_kwargs: object) -> logfire.Logfire:
        return logfire.DEFAULT_LOGFIRE_INSTANCE

    monkeypatch.setattr(observability, "configure_observability", configure)


def _events(capfire: CaptureLogfire, name: str) -> list[dict[str, Any]]:
    return [span for span in capfire.exporter.exported_spans_as_dict() if span["name"] == name]


def _bundle_bytes(root: Path) -> dict[str, bytes]:
    return {path.name: path.read_bytes() for path in root.iterdir()}


def _run_module(
    root: Path, args: list[str], env: dict[str, str]
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "scripts.discover", *args],
        cwd=root,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def test_build_emits_one_terminal_completion_with_verified_catalog(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    _capture_cli_logger(monkeypatch)
    request = _request(tmp_path)
    output = tmp_path / "catalog"

    _invoke(monkeypatch, ["build", str(request), str(output)])

    captured = capsys.readouterr()
    manifest, tables = read_catalog(output)
    assert captured.out == manifest.catalog_id + "\n"
    assert captured.err == ""
    (event,) = tables["events"].to_dicts()
    assert (event["contig"], event["start0"], event["end0"], event["strand"]) == (
        "toy",
        100,
        120,
        ".",
    )
    assert tables["support"].select("raw", "passing", "short_anchor").rows() == [(1, 1, 0)]
    (completed,) = _events(capfire, _COMPLETED)
    assert completed["attributes"]["command"] == "build"
    assert completed["attributes"]["catalog_id"] == manifest.catalog_id
    assert _events(capfire, _FAILED) == []


def test_verify_emits_one_terminal_completion_without_mutating_bundle(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    request = _request(tmp_path)
    output = tmp_path / "catalog"
    manifest = build_catalog(request, output)
    before = _bundle_bytes(output)
    _capture_cli_logger(monkeypatch)

    _invoke(monkeypatch, ["verify", str(output)])

    captured = capsys.readouterr()
    assert captured.out == manifest.catalog_id + "\n"
    assert captured.err == ""
    assert _bundle_bytes(output) == before
    (completed,) = _events(capfire, _COMPLETED)
    assert completed["attributes"]["command"] == "verify"
    assert completed["attributes"]["catalog_id"] == manifest.catalog_id
    assert _events(capfire, _FAILED) == []


def test_invalid_study_emits_failure_without_completion_or_bundle(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    request = tmp_path / "invalid.json"
    request.write_text(json.dumps({"schema_version": "1.0.0", "api_key": "planted-secret-64a"}))
    output = tmp_path / "catalog"
    _capture_cli_logger(monkeypatch)

    with pytest.raises(SystemExit) as exited:
        _invoke(monkeypatch, ["build", str(request), str(output)])

    captured = capsys.readouterr()
    assert exited.value.code == 1
    assert captured.out == ""
    assert "Discovery failed:" in captured.err
    assert not output.exists()
    (failure,) = _events(capfire, _FAILED)
    assert failure["attributes"]["command"] == "build"
    assert failure["attributes"]["error_type"] == "ValidationError"
    assert "catalog_id" not in failure["attributes"]
    assert "error_message" not in failure["attributes"]
    assert "planted-secret-64a" not in str(failure["attributes"])
    assert _events(capfire, _COMPLETED) == []


def test_existing_destination_preserves_bytes_and_emits_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    request = _request(tmp_path)
    output = tmp_path / "catalog"
    build_catalog(request, output)
    before = _bundle_bytes(output)
    _capture_cli_logger(monkeypatch)

    with pytest.raises(SystemExit) as exited:
        _invoke(monkeypatch, ["build", str(request), str(output)])

    captured = capsys.readouterr()
    assert exited.value.code == 1
    assert captured.out == ""
    assert "Output already exists" in captured.err
    assert _bundle_bytes(output) == before
    (failure,) = _events(capfire, _FAILED)
    assert failure["attributes"]["command"] == "build"
    assert failure["attributes"]["error_type"] == "FileExistsError"
    assert "catalog_id" not in failure["attributes"]
    assert _events(capfire, _COMPLETED) == []


def test_corrupt_catalog_emits_verify_failure_without_mutation(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    request = _request(tmp_path)
    output = tmp_path / "catalog"
    build_catalog(request, output)
    with (output / "events.parquet").open("ab") as stream:
        stream.write(b"corruption")
    before = _bundle_bytes(output)
    _capture_cli_logger(monkeypatch)

    with pytest.raises(SystemExit) as exited:
        _invoke(monkeypatch, ["verify", str(output)])

    captured = capsys.readouterr()
    assert exited.value.code == 1
    assert captured.out == ""
    assert "hash mismatch" in captured.err
    assert _bundle_bytes(output) == before
    (failure,) = _events(capfire, _FAILED)
    assert failure["attributes"]["command"] == "verify"
    assert failure["attributes"]["error_type"] == "ValueError"
    assert _events(capfire, _COMPLETED) == []


def test_unexpected_operation_failure_emits_then_reraises_original(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    request = _request(tmp_path)
    output = tmp_path / "catalog"
    original = RuntimeError("injected unexpected producer failure")

    def fail(_request: Path, _output: Path) -> NoReturn:
        raise original

    monkeypatch.setattr(discover, "build_catalog", fail)
    _capture_cli_logger(monkeypatch)

    with pytest.raises(RuntimeError) as caught:
        _invoke(monkeypatch, ["build", str(request), str(output)])

    assert caught.value is original
    assert capsys.readouterr().out == ""
    (failure,) = _events(capfire, _FAILED)
    assert failure["attributes"]["command"] == "build"
    assert failure["attributes"]["error_type"] == "RuntimeError"
    assert "error_message" not in failure["attributes"]
    assert _events(capfire, _COMPLETED) == []


def test_bootstrap_failure_preserves_success_and_original_domain_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    def fail_bootstrap(*_args: object, **_kwargs: object) -> NoReturn:
        raise RuntimeError("injected bootstrap failure")

    monkeypatch.setattr(observability, "configure_observability", fail_bootstrap)
    request = _request(tmp_path)
    output = tmp_path / "catalog"

    _invoke(monkeypatch, ["build", str(request), str(output)])
    success = capsys.readouterr()
    manifest, _ = read_catalog(output)
    assert success.out == manifest.catalog_id + "\n"
    assert "Bootstrap failed (RuntimeError)" in success.err

    with pytest.raises(SystemExit) as exited:
        _invoke(monkeypatch, ["build", str(request), str(output)])
    failure = capsys.readouterr()
    assert exited.value.code == 1
    assert failure.out == ""
    assert "Output already exists" in failure.err


def test_event_sink_failure_preserves_success_and_original_domain_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    class BrokenLogger:
        def log(self, *_args: object, **_kwargs: object) -> NoReturn:
            raise RuntimeError("injected event sink failure")

    def broken_bootstrap(*_args: object, **_kwargs: object) -> object:
        return BrokenLogger()

    monkeypatch.setattr(observability, "configure_observability", broken_bootstrap)
    request = _request(tmp_path)
    output = tmp_path / "catalog"

    _invoke(monkeypatch, ["build", str(request), str(output)])
    success = capsys.readouterr()
    manifest, _ = read_catalog(output)
    assert success.out == manifest.catalog_id + "\n"

    with pytest.raises(SystemExit) as exited:
        _invoke(monkeypatch, ["build", str(request), str(output)])
    failure = capsys.readouterr()
    assert exited.value.code == 1
    assert failure.out == ""
    assert "Output already exists" in failure.err


def test_repeated_cli_calls_keep_command_and_catalog_context_distinct(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    _capture_cli_logger(monkeypatch)
    request = _request(tmp_path)
    output = tmp_path / "catalog"

    _invoke(monkeypatch, ["build", str(request), str(output)])
    first = capsys.readouterr()
    _invoke(monkeypatch, ["verify", str(output)])
    second = capsys.readouterr()

    manifest, _ = read_catalog(output)
    assert first.out == second.out == manifest.catalog_id + "\n"
    completed = _events(capfire, _COMPLETED)
    assert [event["attributes"]["command"] for event in completed] == ["build", "verify"]
    assert [event["attributes"]["catalog_id"] for event in completed] == [
        manifest.catalog_id,
        manifest.catalog_id,
    ]
    assert _events(capfire, _FAILED) == []


def test_help_and_invalid_usage_do_not_emit_terminal_events(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    _capture_cli_logger(monkeypatch)

    with pytest.raises(SystemExit) as help_exit:
        _invoke(monkeypatch, ["--help"])
    assert help_exit.value.code == 0
    assert "usage:" in capsys.readouterr().out

    with pytest.raises(SystemExit) as usage_exit:
        _invoke(monkeypatch, ["unknown"])
    assert usage_exit.value.code == 2
    assert "invalid choice" in capsys.readouterr().err
    assert _events(capfire, _COMPLETED) == []
    assert _events(capfire, _FAILED) == []


def test_console_logging_uses_stderr_and_blocks_conflicting_export_settings(
    tmp_path: Path,
) -> None:
    received_paths: list[str] = []

    class SinkHandler(BaseHTTPRequestHandler):
        def do_POST(self) -> None:  # noqa: N802
            received_paths.append(self.path)
            self.send_response(200)
            self.end_headers()

        def log_message(self, _format: str, *_args: object) -> None:
            return

    server = HTTPServer(("127.0.0.1", 0), SinkHandler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    endpoint = f"http://127.0.0.1:{server.server_address[1]}"
    env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith(("IDIFFIR_", "LOGFIRE_", "OTEL_"))
    }
    env.update(
        IDIFFIR_CONSOLE_LOGGING="true",
        LOGFIRE_TOKEN="pylf_v1_fake_do_not_export",
        LOGFIRE_SEND_TO_LOGFIRE="true",
        OTEL_EXPORTER_OTLP_ENDPOINT=endpoint,
        OTEL_EXPORTER_OTLP_TRACES_ENDPOINT=f"{endpoint}/v1/traces",
        OTEL_TRACES_EXPORTER="otlp",
    )
    request = _request(tmp_path)
    output = tmp_path / "catalog"
    try:
        built = _run_module(tmp_path, ["build", str(request), str(output)], env)
        assert built.returncode == 0
        manifest, _ = read_catalog(output)
        assert built.stdout == manifest.catalog_id + "\n"
        assert built.stderr.count(_COMPLETED) == 1
        assert _FAILED not in built.stderr

        verified = _run_module(tmp_path, ["verify", str(output)], env)
        assert verified.returncode == 0
        assert verified.stdout == manifest.catalog_id + "\n"
        assert verified.stderr.count(_COMPLETED) == 1
        assert _FAILED not in verified.stderr

        failed = _run_module(tmp_path, ["build", str(request), str(output)], env)
        assert failed.returncode == 1
        assert failed.stdout == ""
        assert failed.stderr.count(_FAILED) == 1
        assert _COMPLETED not in failed.stderr

        secret = "planted-console-secret-64a"
        invalid = tmp_path / "invalid.json"
        invalid.write_text(json.dumps({"schema_version": "1.0.0", "api_key": secret}))
        rejected = _run_module(
            tmp_path, ["build", str(invalid), str(tmp_path / "invalid-output")], env
        )
        assert rejected.returncode == 1
        assert rejected.stdout == ""
        diagnostic_lines = "\n".join(
            line
            for line in rejected.stderr.splitlines()
            if _FAILED in line or "error_message" in line or "error_type" in line
        )
        assert secret not in diagnostic_lines
        assert received_paths == []
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


def test_catalog_identity_is_invariant_across_enabled_disabled_and_broken_diagnostics(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    capfire: CaptureLogfire,
) -> None:
    class BrokenLogger:
        def log(self, *_args: object, **_kwargs: object) -> NoReturn:
            raise RuntimeError("injected event sink failure")

    previous_logger = observability._active_logger
    previous_bootstrap_disabled = observability._bootstrap_disabled
    request = _request(tmp_path)
    manifests = []
    logical_tables = []
    try:
        # Establish an already-configured logger independently of test order.
        monkeypatch.setattr(observability, "_active_logger", logfire.DEFAULT_LOGFIRE_INSTANCE)
        monkeypatch.setattr(observability, "_bootstrap_disabled", False)
        broken_logger = BrokenLogger()
        for name, configured_logger, active_logger, bootstrap_disabled in (
            (
                "enabled",
                logfire.DEFAULT_LOGFIRE_INSTANCE,
                logfire.DEFAULT_LOGFIRE_INSTANCE,
                False,
            ),
            ("disabled", None, None, True),
            ("broken", broken_logger, broken_logger, False),
        ):
            monkeypatch.setattr(
                observability,
                "configure_observability",
                lambda *_args, _logger=configured_logger, **_kwargs: _logger,
            )
            monkeypatch.setattr(observability, "_active_logger", active_logger)
            monkeypatch.setattr(observability, "_bootstrap_disabled", bootstrap_disabled)
            output = tmp_path / name
            _invoke(monkeypatch, ["build", str(request), str(output)])
            assert capsys.readouterr().out.endswith("\n")
            manifest, tables = read_catalog(output)
            manifests.append(manifest)
            logical_tables.append(
                {table: (frame.schema, frame.to_dicts()) for table, frame in tables.items()}
            )
            assert len(_events(capfire, _COMPLETED)) == 1

        assert len({manifest.catalog_id for manifest in manifests}) == 1
        assert logical_tables[0] == logical_tables[1] == logical_tables[2]
        assert len(_events(capfire, _COMPLETED)) == 1
    finally:
        monkeypatch.setattr(observability, "_active_logger", previous_logger)
        monkeypatch.setattr(observability, "_bootstrap_disabled", previous_bootstrap_disabled)

    assert observability._active_logger is previous_logger
    assert observability._bootstrap_disabled == previous_bootstrap_disabled


def test_observability_console_output_defaults_and_explicit_stream(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    captured: list[dict[str, object]] = []

    def fake_configure(**kwargs: object) -> logfire.Logfire:
        captured.append(kwargs)
        return logfire.DEFAULT_LOGFIRE_INSTANCE

    monkeypatch.setattr(logfire, "configure", fake_configure)
    settings = ObservabilitySettings(console_logging=True)

    configure_observability(settings, local=True)
    configure_observability(settings, local=True, console_output=sys.stderr)

    first = captured[0]["console"]
    second = captured[1]["console"]
    assert isinstance(first, ConsoleOptions)
    assert isinstance(second, ConsoleOptions)
    assert first.output is None
    assert second.output is sys.stderr
