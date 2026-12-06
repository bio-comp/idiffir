"""Non-exporting Logfire structured observability bootstrap for iDiffIR.

This module intentionally performs no import-time configuration. Callers invoke
:func:`configure_observability` explicitly at application entrypoints or tests.
Export to any hosted Logfire endpoint is disabled by default even when external
environment tokens are present.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from typing import Literal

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

_active_logger: logfire.Logfire | None = None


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


def configure_observability(
    settings: ObservabilitySettings | None = None,
    *,
    local: bool = False,
) -> logfire.Logfire:
    """Configure Logfire explicitly with non-exporting defaults and scrubbing."""
    global _active_logger

    resolved = settings if settings is not None else ObservabilitySettings()
    min_level = _to_logfire_level(resolved.log_level)
    console_cfg: ConsoleOptions | Literal[False] = (
        ConsoleOptions(min_log_level=min_level) if resolved.console_logging else False
    )
    scrubbing_cfg = ScrubbingOptions(extra_patterns=list(resolved.scrub_extra_patterns))

    # Explicitly disable hosted telemetry when send_to_logfire is False so
    # external LOGFIRE_TOKEN / LOGFIRE_SEND_TO_LOGFIRE env vars cannot trigger export.
    send_flag: bool = bool(resolved.send_to_logfire)
    instance = logfire.configure(
        local=local,
        send_to_logfire=send_flag,
        token=None,
        service_name=resolved.service_name,
        console=console_cfg,
        scrubbing=scrubbing_cfg,
        min_level=min_level,
        metrics=False,
        distributed_tracing=False,
        inspect_arguments=False,
    )
    if not local:
        _active_logger = instance
    return instance


def get_logger() -> logfire.Logfire:
    """Return the configured Logfire instance, initializing a safe local default."""
    global _active_logger
    if _active_logger is None:
        _active_logger = configure_observability(ObservabilitySettings())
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
        target.log(_to_logfire_level(level), event_name, attributes=dict(fields))
    except Exception:
        # Observability failure must never mask domain results or exceptions.
        return


def emit_exception(
    event_name: str,
    exc: BaseException,
    *,
    logger: logfire.Logfire | None = None,
    **fields: object,
) -> None:
    """Record a consequential failure event while preserving original exception semantics."""
    emit_event(
        event_name,
        level=LogLevel.ERROR,
        logger=logger,
        error_type=type(exc).__name__,
        error_message=str(exc),
        **fields,
    )


@contextmanager
def operation_span(
    span_name: str,
    *,
    logger: logfire.Logfire | None = None,
    **fields: object,
) -> Iterator[None]:
    """Wrap an application operation in a safe span without suppressing domain errors."""
    target: logfire.Logfire | None
    try:
        target = logger if logger is not None else get_logger()
    except Exception:
        target = None

    if target is None:
        yield
        return

    with target.span(span_name, _level="info", **fields):  # type: ignore[arg-type]
        yield
