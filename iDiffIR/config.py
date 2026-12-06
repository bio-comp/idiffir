"""Validated Pydantic v2 configuration and runtime settings for iDiffIR."""

from __future__ import annotations

import math
from argparse import Namespace
from enum import StrEnum
from pathlib import Path

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator
from pydantic_settings import BaseSettings, SettingsConfigDict


class LogLevel(StrEnum):
    """Supported application diagnostic log levels."""

    DEBUG = "debug"
    INFO = "info"
    WARNING = "warning"
    ERROR = "error"
    CRITICAL = "critical"


class EventType(StrEnum):
    """Alternative splicing event classes supported by iDiffIR."""

    IR = "IR"
    SE = "SE"


class MultipleTestMethod(StrEnum):
    """Multiple-testing adjustment families supported by iDiffIR."""

    BF = "BF"
    BH = "BH"
    QV = "QV"


DEFAULT_SCRUB_PATTERNS: tuple[str, ...] = (
    "token",
    "secret",
    "password",
    "api_key",
    "authorization",
    "credential",
)


def _reject_bool_numeric(value: object, *, field_name: str) -> object:
    """Reject Python booleans passed into numeric fields."""
    if isinstance(value, bool):
        raise ValueError(f"'{field_name}' must be a numeric value, not bool")
    return value


def _require_finite_float(value: float, *, field_name: str) -> float:
    """Reject NaN and infinite floating-point values."""
    if not math.isfinite(value):
        raise ValueError(f"'{field_name}' must be a finite number")
    return value


class ObservabilitySettings(BaseSettings):
    """Environment-layered observability configuration (non-exporting by default)."""

    model_config = SettingsConfigDict(
        env_prefix="IDIFFIR_",
        extra="forbid",
        frozen=True,
    )

    send_to_logfire: bool = False
    console_logging: bool = False
    log_level: LogLevel = LogLevel.INFO
    service_name: str = Field(default="idiffir", min_length=1)
    scrub_extra_patterns: tuple[str, ...] = DEFAULT_SCRUB_PATTERNS


class IDiffIRRunConfig(BaseModel):
    """Validated boundary configuration for an `idiffir.py` execution."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    genemodel: Path
    factor1bamfiles: tuple[Path, ...] = Field(min_length=1)
    factor2bamfiles: tuple[Path, ...] = Field(min_length=1)
    outdir: Path = Path("iDiffIR_output")
    factorlabels: tuple[str, str] = ("factor1", "factor2")
    krange: tuple[int, int] = (2, 6)
    coverage: float = 0.99
    dexp_thresh: float = 10.0
    procs: int = 1
    fdrlevel: float = 0.05
    mult_test: MultipleTestMethod = MultipleTestMethod.QV
    event: EventType = EventType.IR
    verbose: bool = False
    noplot: bool = False
    shrink_introns: bool = False
    graph_dirs: tuple[Path, ...] | None = None
    graph_dirs_only: tuple[Path, ...] | None = None

    @field_validator("coverage", "dexp_thresh", "fdrlevel", mode="before")
    @classmethod
    def _reject_bool_for_floats(cls, value: object, info: object) -> object:
        field_name = getattr(info, "field_name", "float_field")
        return _reject_bool_numeric(value, field_name=str(field_name))

    @field_validator("procs", mode="before")
    @classmethod
    def _reject_bool_for_procs(cls, value: object) -> object:
        return _reject_bool_numeric(value, field_name="procs")

    @field_validator("coverage")
    @classmethod
    def _validate_coverage(cls, value: float) -> float:
        _require_finite_float(value, field_name="coverage")
        if value < 0.0 or value > 1.0:
            raise ValueError("coverage must be between 0.0 and 1.0 inclusive")
        return value

    @field_validator("dexp_thresh")
    @classmethod
    def _validate_dexp_thresh(cls, value: float) -> float:
        _require_finite_float(value, field_name="dexp_thresh")
        if value <= 0.0:
            raise ValueError("dexp_thresh must be > 0.0")
        return value

    @field_validator("fdrlevel")
    @classmethod
    def _validate_fdrlevel(cls, value: float) -> float:
        _require_finite_float(value, field_name="fdrlevel")
        if value <= 0.0 or value > 1.0:
            raise ValueError("fdrlevel must be in (0.0, 1.0]")
        return value

    @field_validator("procs")
    @classmethod
    def _validate_procs(cls, value: int) -> int:
        if value < 1:
            raise ValueError("procs must be >= 1")
        return value

    @field_validator("krange")
    @classmethod
    def _validate_krange(cls, value: tuple[int, int]) -> tuple[int, int]:
        if value[0] > value[1]:
            raise ValueError("krange start must be <= krange end")
        return value

    @field_validator("genemodel")
    @classmethod
    def _validate_genemodel_exists(cls, value: Path) -> Path:
        if not value.is_file():
            raise ValueError(f"Gene model file not found: {value}")
        return value

    @field_validator("factor1bamfiles", "factor2bamfiles")
    @classmethod
    def _validate_bamfiles_exist(cls, value: tuple[Path, ...]) -> tuple[Path, ...]:
        for bam_path in value:
            if not bam_path.is_file():
                raise ValueError(f"BAM file not found: {bam_path}")
        return value

    @field_validator("graph_dirs", "graph_dirs_only")
    @classmethod
    def _validate_graph_dirs_exist(
        cls,
        value: tuple[Path, ...] | None,
    ) -> tuple[Path, ...] | None:
        if value is None:
            return None
        for directory in value:
            if not directory.is_dir():
                raise ValueError(f"Graph directory not found: {directory}")
        return value

    @model_validator(mode="after")
    def _validate_graph_dir_exclusivity(self) -> IDiffIRRunConfig:
        if self.graph_dirs is not None and self.graph_dirs_only is not None:
            raise ValueError("Specify at most one of graph_dirs or graph_dirs_only")
        return self

    def to_namespace(self) -> Namespace:
        """Convert validated config to the legacy argparse Namespace shape."""
        return Namespace(
            genemodel=str(self.genemodel),
            factor1bamfiles=[str(path) for path in self.factor1bamfiles],
            factor2bamfiles=[str(path) for path in self.factor2bamfiles],
            outdir=str(self.outdir),
            factorlabels=list(self.factorlabels),
            krange=list(self.krange),
            coverage=self.coverage,
            dexpThresh=self.dexp_thresh,
            procs=self.procs,
            fdrlevel=self.fdrlevel,
            multTest=self.mult_test.value,
            event=self.event.value,
            verbose=self.verbose,
            noplot=self.noplot,
            shrink_introns=self.shrink_introns,
            graphDirs=[str(p) for p in self.graph_dirs] if self.graph_dirs else None,
            graphDirsOnly=(
                [str(p) for p in self.graph_dirs_only] if self.graph_dirs_only else None
            ),
        )
