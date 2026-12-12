"""Non-exporting Logfire structured observability bootstrap for iDiffIR.

This module intentionally performs no import-time configuration. Callers invoke
:func:`configure_observability` explicitly at application entrypoints or tests.
When ``send_to_logfire`` is ``False`` (the default), both Logfire hosted export
AND OpenTelemetry OTLP environment exporters (``OTEL_EXPORTER_OTLP_*`` /
``OTEL_*_EXPORTER``) and Fleet endpoints are explicitly blocked.
"""

from __future__ import annotations

import os
import sys
from collections.abc import Iterator
from contextlib import AbstractContextManager, contextmanager
from types import TracebackType
from typing import Literal, TextIO

import logfire
from logfire import ConsoleOptions, ScrubbingOptions

from iDiffIR.config import LogLevel, ObservabilitySettings

LogfireLevelName = Literal["debug", "info", "warning", "error", "fatal"]

_LEVEL_MAP: dict[LogLevel, LogfireLevelName] = {
    LogLevel.DEBUG: "debug",
    LogLevel.INFO: "info",
    LogLevel.WARNING: "warning",
    LogLevel.ERROR: "error",
    LogLevel.CRITICAL: "fatal",
}

_OTEL_EXPORTER_DISABLE_ENV: dict[str, str | None] = {
    "OTEL_TRACES_EXPORTER": "none",
    "OTEL_METRICS_EXPORTER": "none",
    "OTEL_LOGS_EXPORTER": "none",
    "OTEL_EXPORTER_OTLP_ENDPOINT": None,
    "OTEL_EXPORTER_OTLP_TRACES_ENDPOINT": None,
    "OTEL_EXPORTER_OTLP_METRICS_ENDPOINT": None,
    "OTEL_EXPORTER_OTLP_LOGS_ENDPOINT": None,
}

_active_logger: logfire.Logfire | None = None
_bootstrap_disabled: bool = False


def _to_logfire_level(level: LogLevel | str) -> LogfireLevelName:
    """Convert an iDiffIR log level into Logfire's literal level union."""
    if isinstance(level, LogLevel):
        return _LEVEL_MAP[level]
    normalized = level.lower()
    if normalized == "debug":
        return "debug"
    if normalized == "warning":
        return "warning"
    if normalized == "error":
        return "error"
    if normalized in {"critical", "fatal"}:
        return "fatal"
    return "info"


@contextmanager
def _suppress_otel_otlp_env() -> Iterator[None]:
    """Temporarily disable OTLP exporter env vars while configuring local-only Logfire."""
    previous: dict[str, str | None] = {
        key: os.environ.get(key) for key in _OTEL_EXPORTER_DISABLE_ENV
    }
    try:
        for key, override in _OTEL_EXPORTER_DISABLE_ENV.items():
            if override is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = override
        yield
    finally:
        for key, old_value in previous.items():
            if old_value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = old_value


def configure_observability(
    settings: ObservabilitySettings | None = None,
    *,
    local: bool = False,
    fail_open: bool = True,
    console_output: TextIO | None = None,
) -> logfire.Logfire | None:
    """Configure Logfire explicitly with non-exporting defaults and bootstrap isolation."""
    global _active_logger, _bootstrap_disabled

    try:
        resolved = settings if settings is not None else ObservabilitySettings()
        min_level = _to_logfire_level(resolved.log_level)
        console_cfg: ConsoleOptions | Literal[False] = (
            ConsoleOptions(min_log_level=min_level, output=console_output)
            if resolved.console_logging
            else False
        )
        scrubbing_cfg = ScrubbingOptions(extra_patterns=list(resolved.scrub_extra_patterns))
        send_flag: bool = bool(resolved.send_to_logfire)

        def _do_configure() -> logfire.Logfire:
            return logfire.configure(
                local=local,
                send_to_logfire=send_flag,
                token=None,
                api_key=None,
                service_name=resolved.service_name,
                console=console_cfg,
                scrubbing=scrubbing_cfg,
                min_level=min_level,
                metrics=False,
                distributed_tracing=False,
                inspect_arguments=False,
                fleet=False,
            )

        if not send_flag:
            # Block both Logfire hosted export and OTLP env-triggered export.
            with _suppress_otel_otlp_env():
                instance = _do_configure()
        else:
            instance = _do_configure()

        if not local:
            _active_logger = instance
            _bootstrap_disabled = False
        return instance
    except Exception as exc:
        if not local:
            _active_logger = None
            _bootstrap_disabled = True
        if not fail_open:
            raise
        sys.stderr.write(
            f"[observability] Bootstrap failed ({type(exc).__name__}); "
            "continuing with observability disabled.\n"
        )
        return None


def get_logger() -> logfire.Logfire | None:
    """Return the configured Logfire instance, or ``None`` if bootstrap failed."""
    global _active_logger
    if _active_logger is None and not _bootstrap_disabled:
        _active_logger = configure_observability()
    return _active_logger


def emit_event(
    event_name: str,
    *,
    level: LogLevel | str = LogLevel.INFO,
    logger: logfire.Logfire | None = None,
    **fields: object,
) -> None:
    """Emit a structured diagnostic event without allowing observability to break callers."""
    try:
        target = logger if logger is not None else get_logger()
        if target is None:
            return
        target.log(_to_logfire_level(level), event_name, attributes=dict(fields))
    except Exception:
        return


def emit_exception(
    event_name: str,
    exc: BaseException,
    *,
    logger: logfire.Logfire | None = None,
    include_error_message: bool = True,
    **fields: object,
) -> None:
    """Record a consequential failure event while preserving original exception semantics."""
    error_fields: dict[str, object] = {"error_type": type(exc).__name__}
    if include_error_message:
        error_fields["error_message"] = str(exc)
    emit_event(
        event_name,
        level=LogLevel.ERROR,
        logger=logger,
        **error_fields,
        **fields,
    )


@contextmanager
def operation_span(
    span_name: str,
    *,
    logger: logfire.Logfire | None = None,
    **fields: object,
) -> Iterator[None]:
    """Wrap an operation in a failure-isolated span that never masks domain outcomes."""
    span_cm: AbstractContextManager[object] | None = None
    entered = False
    try:
        target = logger if logger is not None else get_logger()
        if target is not None:
            span_cm = target.span(span_name, _level="info", **fields)  # type: ignore[arg-type]
            span_cm.__enter__()
            entered = True
    except Exception:
        span_cm = None
        entered = False

    domain_exc: tuple[type[BaseException] | None, BaseException | None, TracebackType | None] = (
        None,
        None,
        None,
    )
    try:
        yield
    except BaseException as exc:
        domain_exc = (type(exc), exc, exc.__traceback__)
        raise
    finally:
        if entered and span_cm is not None:
            try:
                span_cm.__exit__(*domain_exc)
            except Exception:
                # Never allow observability teardown to mask domain results or exceptions.
                pass
