"""Tests for Pydantic v2 config, OTLP/Logfire non-export guarantees, and failure isolation."""

from __future__ import annotations

import os
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import logfire
import pytest
from logfire.testing import CaptureLogfire
from pydantic import ValidationError

from iDiffIR.config import (
    EventType,
    IDiffIRRunConfig,
    LogLevel,
    MultipleTestMethod,
    ObservabilitySettings,
)
from iDiffIR.observability import (
    configure_observability,
    emit_event,
    emit_exception,
    operation_span,
)


def _extract_exporter_class_names(instance: logfire.Logfire) -> list[str]:
    tp = instance.config.get_tracer_provider()
    inner = getattr(tp, "provider", tp)
    asp = getattr(inner, "_active_span_processor", None)
    stack: list[object] = [asp] if asp is not None else []
    seen: set[int] = set()
    names: list[str] = []
    while stack:
        current = stack.pop()
        if current is None or id(current) in seen:
            continue
        seen.add(id(current))
        for attr in (
            "processor",
            "_processor",
            "synchronous_end_processor",
            "background_end_processor",
            "span_processor",
        ):
            child = getattr(current, attr, None)
            if child is not None:
                stack.append(child)
        for seq_attr in ("_span_processors", "processors"):
            children = getattr(current, seq_attr, None)
            if isinstance(children, (list, tuple)):
                stack.extend(children)
        for exp_attr in ("span_exporter", "_exporter", "exporter"):
            exporter = getattr(current, exp_attr, None)
            if exporter is not None:
                names.append(type(exporter).__name__)
    return names


@pytest.mark.unit
def test_run_config_validation_valid_and_malformed(tmp_path: Path) -> None:
    gff = tmp_path / "model.gff3"
    gff.write_text("##gff-version 3\n", encoding="utf-8")
    b1 = tmp_path / "f1.bam"
    b1.write_bytes(b"placeholder")
    b2 = tmp_path / "f2.bam"
    b2.write_bytes(b"placeholder")

    cfg = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(b1,),
        factor2bamfiles=(b2,),
        outdir=tmp_path / "out",
        coverage=0.5,
        dexp_thresh=5.0,
        procs=2,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="tair10",
    )
    ns = cfg.to_namespace()
    assert ns.coverage == 0.5
    assert ns.procs == 2
    assert ns.multTest == "BH"
    assert ns.reference_assembly == "tair10"

    with pytest.raises(ValidationError):
        IDiffIRRunConfig(genemodel=gff, factor1bamfiles=(b1,), factor2bamfiles=(b2,), coverage=1.5)
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(
            genemodel=gff,
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
            coverage=True,
        )
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(
            genemodel=gff,
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
            coverage=float("nan"),
        )
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(genemodel=gff, factor1bamfiles=(b1,), factor2bamfiles=(b2,), krange=(6, 2))
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(genemodel=gff, factor1bamfiles=(b1,), factor2bamfiles=(b2,), procs=0)
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(
            genemodel=tmp_path / "missing.gff3",
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
        )


@pytest.mark.unit
def test_observability_blocks_both_logfire_and_otel_otlp_export(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Neither LOGFIRE_* nor OTEL_EXPORTER_OTLP_* env vars may cause export by default."""
    received_paths: list[str] = []

    class _SinkHandler(BaseHTTPRequestHandler):
        def do_POST(self) -> None:  # noqa: N802
            received_paths.append(self.path)
            self.send_response(200)
            self.end_headers()

        def log_message(self, _fmt: str, *_args: object) -> None:
            return

    server = HTTPServer(("127.0.0.1", 0), _SinkHandler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()

    try:
        endpoint = f"http://127.0.0.1:{port}"
        monkeypatch.setenv("IDIFFIR_LOG_LEVEL", "debug")
        monkeypatch.setenv("IDIFFIR_SERVICE_NAME", "idiffir-test")
        monkeypatch.setenv("LOGFIRE_TOKEN", "pylf_v1_fake_do_not_export")
        monkeypatch.setenv("LOGFIRE_SEND_TO_LOGFIRE", "true")
        monkeypatch.setenv("OTEL_EXPORTER_OTLP_ENDPOINT", endpoint)
        monkeypatch.setenv("OTEL_EXPORTER_OTLP_TRACES_ENDPOINT", f"{endpoint}/v1/traces")
        monkeypatch.setenv("OTEL_EXPORTER_OTLP_LOGS_ENDPOINT", f"{endpoint}/v1/logs")
        monkeypatch.setenv("OTEL_TRACES_EXPORTER", "otlp")

        # Discriminating negative control: raw logfire.configure(send_to_logfire=False)
        # WITHOUT our OTLP guard DOES attach an OTLPSpanExporter.
        unguarded = logfire.configure(
            local=True,
            send_to_logfire=False,
            console=False,
            metrics=False,
            distributed_tracing=False,
            inspect_arguments=False,
            fleet=False,
        )
        assert "OTLPSpanExporter" in _extract_exporter_class_names(unguarded)

        # Our guarded bootstrap must attach ZERO OTLP exporters and send ZERO requests.
        settings = ObservabilitySettings()
        assert settings.send_to_logfire is False
        assert settings.log_level is LogLevel.DEBUG
        assert settings.service_name == "idiffir-test"

        guarded = configure_observability(settings, local=True)
        assert guarded is not None
        assert guarded.config.send_to_logfire is False
        assert "OTLPSpanExporter" not in _extract_exporter_class_names(guarded)
        emit_event("no_export_probe", logger=guarded, item=1)
        guarded.force_flush(timeout_millis=200)
        assert received_paths == []
        # Caller's OTEL env vars must be restored cleanly after configure_observability.
        assert os.environ.get("OTEL_EXPORTER_OTLP_ENDPOINT") == endpoint
    finally:
        server.shutdown()
        server.server_close()


@pytest.mark.unit
def test_logfire_structured_events_scrubbing_and_full_failure_isolation(
    capfire: CaptureLogfire,
) -> None:
    emit_event(
        "idiffir_probe_event",
        logger=logfire.DEFAULT_LOGFIRE_INSTANCE,
        sample_count=4,
        api_key="super-secret-value-123",
    )
    emit_exception(
        "idiffir_probe_failure",
        ValueError("bad bam input"),
        logger=logfire.DEFAULT_LOGFIRE_INSTANCE,
        stage="preflight",
    )
    with operation_span(
        "idiffir_probe_span",
        logger=logfire.DEFAULT_LOGFIRE_INSTANCE,
        event="IR",
    ):
        pass

    exported = capfire.exporter.exported_spans_as_dict()
    names = [span["name"] for span in exported]
    assert "idiffir_probe_event" in names
    assert "idiffir_probe_failure" in names
    assert "idiffir_probe_span" in names

    event_span = next(span for span in exported if span["name"] == "idiffir_probe_event")
    attrs = event_span["attributes"]
    assert attrs["sample_count"] == 4
    assert "super-secret-value-123" not in str(attrs)

    fail_span = next(span for span in exported if span["name"] == "idiffir_probe_failure")
    assert fail_span["attributes"]["error_type"] == "ValueError"
    assert fail_span["attributes"]["error_message"] == "bad bam input"

    # Negative controls: broken .log(), broken span.__enter__(), and broken span.__exit__()
    # must NEVER mask normal domain results or domain exceptions.
    class _BrokenEnterSpan:
        def __enter__(self) -> None:
            raise RuntimeError("enter exploded")

        def __exit__(self, *_args: object) -> None:
            return None

    class _BrokenExitSpan:
        def __enter__(self) -> None:
            return None

        def __exit__(self, *_args: object) -> None:
            raise RuntimeError("exit exploded")

    class _BrokenLogger:
        def __init__(self, span_factory: type[_BrokenEnterSpan] | type[_BrokenExitSpan]) -> None:
            self._factory = span_factory

        def log(self, *_args: object, **_kwargs: object) -> None:
            raise RuntimeError("sink exploded")

        def span(self, *_args: object, **_kwargs: object) -> object:
            return self._factory()

    enter_broken = _BrokenLogger(_BrokenEnterSpan)
    exit_broken = _BrokenLogger(_BrokenExitSpan)

    emit_event("ignored_failure", logger=enter_broken)  # type: ignore[arg-type]
    emit_exception("ignored_exc", ValueError("domain"), logger=enter_broken)  # type: ignore[arg-type]

    ran_enter = False
    with operation_span("broken_enter_ok", logger=enter_broken):  # type: ignore[arg-type]
        ran_enter = True
    assert ran_enter

    ran_exit = False
    with operation_span("broken_exit_ok", logger=exit_broken):  # type: ignore[arg-type]
        ran_exit = True
    assert ran_exit

    # Original domain exception must propagate even when span.__exit__() explodes!
    with pytest.raises(ValueError, match="original domain failure"):
        with operation_span("broken_exit_exc", logger=exit_broken):  # type: ignore[arg-type]
            raise ValueError("original domain failure")
