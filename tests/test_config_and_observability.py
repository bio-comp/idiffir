"""Tests for Pydantic v2 config, pydantic-settings, and non-exporting Logfire observability."""

from __future__ import annotations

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


@pytest.mark.unit
def test_run_config_validation_valid_and_malformed(tmp_path: Path) -> None:
    gff = tmp_path / "model.gff3"
    gff.write_text("##gff-version 3\n", encoding="utf-8")
    b1 = tmp_path / "f1.bam"
    b1.write_bytes(b"placeholder")
    b2 = tmp_path / "f2.bam"
    b2.write_bytes(b"placeholder")
    gdir = tmp_path / "graphs"
    gdir.mkdir()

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
        graph_dirs=(gdir,),
    )
    ns = cfg.to_namespace()
    assert ns.coverage == 0.5
    assert ns.procs == 2
    assert ns.multTest == "BH"

    # Malformed numeric / path / exclusivity cases
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(genemodel=gff, factor1bamfiles=(b1,), factor2bamfiles=(b2,), coverage=1.5)
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(
            genemodel=gff,
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
            coverage=True,  # type: ignore[arg-type]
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
        IDiffIRRunConfig(
            genemodel=gff,
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
            procs=0,
        )
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(
            genemodel=gff,
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
            graph_dirs=(gdir,),
            graph_dirs_only=(gdir,),
        )
    with pytest.raises(ValidationError):
        IDiffIRRunConfig(
            genemodel=tmp_path / "missing.gff3",
            factor1bamfiles=(b1,),
            factor2bamfiles=(b2,),
        )


@pytest.mark.unit
def test_observability_settings_env_precedence_and_non_exporting_default(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("IDIFFIR_LOG_LEVEL", "debug")
    monkeypatch.setenv("IDIFFIR_SERVICE_NAME", "idiffir-test")
    monkeypatch.setenv("LOGFIRE_TOKEN", "pylf_v1_fake_do_not_export")
    monkeypatch.setenv("LOGFIRE_SEND_TO_LOGFIRE", "true")

    settings = ObservabilitySettings()
    assert settings.send_to_logfire is False
    assert settings.log_level is LogLevel.DEBUG
    assert settings.service_name == "idiffir-test"

    # Programmatic send_to_logfire=False must override external LOGFIRE_TOKEN / env flags.
    instance = configure_observability(settings, local=True)
    assert instance.config.send_to_logfire is False


@pytest.mark.unit
def test_logfire_structured_events_scrubbing_and_failure_isolation(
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

    # Verify secret scrubbing and consequential failure fields
    event_span = next(span for span in exported if span["name"] == "idiffir_probe_event")
    attrs = event_span["attributes"]
    assert attrs["sample_count"] == 4
    assert "super-secret-value-123" not in str(attrs)

    fail_span = next(span for span in exported if span["name"] == "idiffir_probe_failure")
    assert fail_span["attributes"]["error_type"] == "ValueError"
    assert fail_span["attributes"]["error_message"] == "bad bam input"

    # Negative control: broken observability sink must never raise or mask domain errors.
    class _BrokenLogger:
        def log(self, *_args: object, **_kwargs: object) -> None:
            raise RuntimeError("sink exploded")

    emit_event("ignored_failure", logger=_BrokenLogger())  # type: ignore[arg-type]
    emit_exception("ignored_exc", ValueError("domain"), logger=_BrokenLogger())  # type: ignore[arg-type]
