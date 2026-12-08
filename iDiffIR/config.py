"""Validated Pydantic v2 configuration and runtime settings for iDiffIR."""

from __future__ import annotations

import math
from argparse import Namespace
from enum import StrEnum
from pathlib import Path

from pydantic import BaseModel, ConfigDict, Field, field_validator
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


class InferenceMode(StrEnum):
    """Explicit separation of historical exploratory runs and historical reproduction."""

    HISTORICAL_EXPLORATORY = "historical_exploratory"
    HISTORICAL_REPRODUCTION = "historical_reproduction"


class EventStatus(StrEnum):
    """Explicit event assessment state preserving the complete candidate population."""

    TESTED = "tested"
    UNTESTED = "untested"
    UNASSESSABLE = "unassessable"


class AssessmentReason(StrEnum):
    """Authoritative finite inventory of event/gene assessment reasons shared by Stat & results."""

    TESTED = "tested"
    ANTISENSE_GENE_OVERLAP = "antisense_gene_overlap"
    BELOW_COVERAGE_THRESHOLD = "below_coverage_threshold"
    ASYMMETRIC_DE_COVERAGE_FILTER = "asymmetric_de_coverage_filter"
    ASYMMETRIC_DE_BOUNDARY_FILTER = "asymmetric_de_boundary_filter"
    DIFFERENTIAL_GENE_EXPRESSION_EXCEEDED = "differential_gene_expression_exceeded"
    NO_ELIGIBLE_INTRONS = "no_eligible_introns"
    NO_ELIGIBLE_SE_EVENTS = "no_eligible_se_events"
    CHROM_NOT_IN_VALID_BAMS = "chrom_not_in_valid_bams"
    GENE_NO_INTRONS = "gene_no_introns"
    GENE_NO_SE_EVENTS = "gene_no_se_events"
    ZERO_CONDITION_EXPRESSION = "zero_condition_expression"
    INVALID_FLANKING_SPAN = "invalid_flanking_span"
    EMPTY_SE_SPAN = "empty_se_span"
    DEGENERATE_ZERO_VARIANCE_NULL = "degenerate_zero_variance_null"
    NOT_RUN = "not_run"


ASSESSMENT_REASON_TO_STATUS: dict[AssessmentReason, EventStatus] = {
    AssessmentReason.TESTED: EventStatus.TESTED,
    AssessmentReason.ANTISENSE_GENE_OVERLAP: EventStatus.UNTESTED,
    AssessmentReason.BELOW_COVERAGE_THRESHOLD: EventStatus.UNTESTED,
    AssessmentReason.ASYMMETRIC_DE_COVERAGE_FILTER: EventStatus.UNTESTED,
    AssessmentReason.ASYMMETRIC_DE_BOUNDARY_FILTER: EventStatus.UNTESTED,
    AssessmentReason.DIFFERENTIAL_GENE_EXPRESSION_EXCEEDED: EventStatus.UNTESTED,
    AssessmentReason.NO_ELIGIBLE_INTRONS: EventStatus.UNTESTED,
    AssessmentReason.NO_ELIGIBLE_SE_EVENTS: EventStatus.UNTESTED,
    AssessmentReason.CHROM_NOT_IN_VALID_BAMS: EventStatus.UNASSESSABLE,
    AssessmentReason.GENE_NO_INTRONS: EventStatus.UNASSESSABLE,
    AssessmentReason.GENE_NO_SE_EVENTS: EventStatus.UNASSESSABLE,
    AssessmentReason.ZERO_CONDITION_EXPRESSION: EventStatus.UNASSESSABLE,
    AssessmentReason.INVALID_FLANKING_SPAN: EventStatus.UNASSESSABLE,
    AssessmentReason.EMPTY_SE_SPAN: EventStatus.UNASSESSABLE,
    AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL: EventStatus.UNASSESSABLE,
    AssessmentReason.NOT_RUN: EventStatus.UNASSESSABLE,
}
TESTED_ASSESSMENT_REASONS: frozenset[str] = frozenset(
    reason.value
    for reason, status in ASSESSMENT_REASON_TO_STATUS.items()
    if status == EventStatus.TESTED
)
UNTESTED_ASSESSMENT_REASONS: frozenset[str] = frozenset(
    reason.value
    for reason, status in ASSESSMENT_REASON_TO_STATUS.items()
    if status == EventStatus.UNTESTED
)
UNASSESSABLE_ASSESSMENT_REASONS: frozenset[str] = frozenset(
    reason.value
    for reason, status in ASSESSMENT_REASON_TO_STATUS.items()
    if status == EventStatus.UNASSESSABLE
)


DEFAULT_SCRUB_PATTERNS: tuple[str, ...] = (
    "token",
    "secret",
    "password",
    "api_key",
    "authorization",
    "credential",
)


def reject_bool_numeric(value: object, *, field_name: str) -> object:
    """Reject boolean values where a numeric execution parameter is required."""
    if isinstance(value, bool):
        raise ValueError(f"'{field_name}' must be a numeric value, not bool")
    return value


def _require_finite_float(value: float, *, field_name: str) -> float:
    if not math.isfinite(value):
        raise ValueError(f"'{field_name}' must be a finite number")
    return value


def validate_coverage_value(value: float) -> float:
    """Validate historical minimum covered fraction in ``[0.0, 1.0]``."""
    _require_finite_float(value, field_name="coverage")
    if value < 0.0 or value > 1.0:
        raise ValueError("coverage must be between 0.0 and 1.0 inclusive")
    return value


def validate_dexp_thresh_value(value: float) -> float:
    """Validate finite strictly positive differential gene expression threshold."""
    _require_finite_float(value, field_name="dexp_thresh")
    if value <= 0.0:
        raise ValueError("dexp_thresh must be > 0.0")
    return value


def validate_fdrlevel_value(value: float) -> float:
    """Validate finite historical cutoff threshold in ``(0.0, 1.0]``."""
    _require_finite_float(value, field_name="fdrlevel")
    if value <= 0.0 or value > 1.0:
        raise ValueError("fdrlevel must be in (0.0, 1.0]")
    return value


def validate_procs_value(value: int) -> int:
    """Validate worker process count ``>= 1``."""
    if value < 1:
        raise ValueError("procs must be >= 1")
    return value


def reject_bool_krange(value: object) -> object:
    """Reject boolean pseudocount exponents in ``krange`` before Pydantic int coercion."""
    if isinstance(value, (list, tuple)):
        for item in value:
            if isinstance(item, bool):
                raise ValueError("'krange' entries must be integers, not bool")
    return value


def validate_krange_value(value: tuple[int, int]) -> tuple[int, int]:
    """Validate pseudocount exponent range ``kmin <= kmax``."""
    if isinstance(value[0], bool) or isinstance(value[1], bool):
        raise ValueError("'krange' entries must be integers, not bool")
    if value[0] > value[1]:
        raise ValueError("krange start must be <= krange end")
    return value


def validate_factorlabels_value(value: tuple[str, str]) -> tuple[str, str]:
    """Validate that both condition display labels are non-empty strings."""
    if not value[0].strip() or not value[1].strip():
        raise ValueError("factorlabels must contain two non-empty labels.")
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
    """Validated boundary configuration for an ``idiffir.py`` execution."""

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
    reference_assembly: str = Field(default="unknown", min_length=1)
    write_artifacts: bool = True
    export_genomespy_specs: bool = False
    inference_mode: InferenceMode = InferenceMode.HISTORICAL_EXPLORATORY

    @field_validator("coverage", "dexp_thresh", "fdrlevel", mode="before")
    @classmethod
    def _reject_bool_for_floats(cls, value: object, info: object) -> object:
        field_name = getattr(info, "field_name", "float_field")
        return reject_bool_numeric(value, field_name=str(field_name))

    @field_validator("procs", mode="before")
    @classmethod
    def _reject_bool_for_procs(cls, value: object) -> object:
        return reject_bool_numeric(value, field_name="procs")

    @field_validator("coverage")
    @classmethod
    def _validate_coverage(cls, value: float) -> float:
        return validate_coverage_value(value)

    @field_validator("dexp_thresh")
    @classmethod
    def _validate_dexp_thresh(cls, value: float) -> float:
        return validate_dexp_thresh_value(value)

    @field_validator("fdrlevel")
    @classmethod
    def _validate_fdrlevel(cls, value: float) -> float:
        return validate_fdrlevel_value(value)

    @field_validator("procs")
    @classmethod
    def _validate_procs(cls, value: int) -> int:
        return validate_procs_value(value)

    @field_validator("krange", mode="before")
    @classmethod
    def _reject_bool_for_krange(cls, value: object) -> object:
        return reject_bool_krange(value)

    @field_validator("krange")
    @classmethod
    def _validate_krange(cls, value: tuple[int, int]) -> tuple[int, int]:
        return validate_krange_value(value)

    @field_validator("factorlabels")
    @classmethod
    def _validate_factorlabels(cls, value: tuple[str, str]) -> tuple[str, str]:
        return validate_factorlabels_value(value)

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

    def to_namespace(self) -> Namespace:
        """Convert validated config to the StatNamespace-compatible argparse Namespace."""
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
            reference_assembly=self.reference_assembly,
            write_artifacts=self.write_artifacts,
            export_genomespy_specs=self.export_genomespy_specs,
            inference_mode=self.inference_mode.value,
        )
