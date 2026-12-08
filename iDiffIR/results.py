"""Scientific result summaries, legacy text writers, and versioned Parquet/Pydantic artifacts.

Separates all nonvisual result generation from legacy plotting (deleted under
IDIR-D-008). Produces both the historical text tables (``allIntrons.txt``,
``allSEs.txt``, ``allDIR*.txt``, ``dirTable*.tex``) and a versioned,
provenance-bound result-artifact seam (``manifest.json`` + Polars Parquet
tables) validated symmetrically at both write time and read time.
"""

from __future__ import annotations

import hashlib
import math
import os
import platform
import re
import secrets
import shutil
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from enum import StrEnum
from pathlib import Path
from typing import Literal

import numpy
import polars as pl
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

import iDiffIR
from iDiffIR.annotation import (
    AnnotationCatalog,
    CoordinateSystem,
    ReferenceIdentity,
    compute_file_sha256,
    ensure_safe_output_target,
    reconcile_assembly_declaration,
)
from iDiffIR.annotation import (
    safe_write_bytes as safe_write_bytes,
)
from iDiffIR.annotation import (
    safe_write_gzip_text as safe_write_gzip_text,
)
from iDiffIR.annotation import (
    safe_write_text as safe_write_text,
)
from iDiffIR.BamfileIO import BamPreflightSummary, SampleBamPreflight, getDepthsFromBamfiles
from iDiffIR.config import (
    TESTED_ASSESSMENT_REASONS,
    UNASSESSABLE_ASSESSMENT_REASONS,
    UNTESTED_ASSESSMENT_REASONS,
    AssessmentReason,
    EventType,
    IDiffIRRunConfig,
    InferenceMode,
    MultipleTestMethod,
    reject_bool_krange,
    reject_bool_numeric,
    validate_coverage_value,
    validate_dexp_thresh_value,
    validate_factorlabels_value,
    validate_fdrlevel_value,
    validate_krange_value,
    validate_procs_value,
)
from iDiffIR.config import EventStatus as EventStatus
from iDiffIR.IntronModel import ExonModel, IntronModel

ARTIFACT_SCHEMA_VERSION: Literal["2.0.0"] = "2.0.0"
ESTIMATOR_VERSION: str = "historical_v0.4"
ESTIMATOR_LIMITATIONS: tuple[str, ...] = (
    "SCI-01 (qv_pi0_zero): Historical QV spline estimator (iDiffIR.multi_test.qvalues) can "
    "produce pi0=0 and adj_p_value=0.0 from finite positive p-values; preserved for parity only.",
    "SCI-02 (replicate_variance_ignored): Historical IR/SE statistic averages replicate depths "
    "before scoring and does not model replicate-level dispersion.",
    "SCI-03 (empirical_population_zscore): Historical Z-scores standardize the observed statistic "
    "vector itself rather than a calibrated null distribution (affine-invariant p-values).",
    "SCI-04 (degenerate_null_variance): Zero-variance statistic populations yield undefined "
    "inference (degenerate_zero_variance_null) with no fabricated p-value or biological negative.",
    "SCI-05 (min_across_pseudocounts_multiplicity): Separate multiple-testing adjustment per "
    "pseudocount followed by minimum selection across krange lacks overall error control.",
)

SUPPORTED_ESTIMATOR_VERSIONS: frozenset[str] = frozenset({ESTIMATOR_VERSION})
_TESTED_REASONS: frozenset[str] = TESTED_ASSESSMENT_REASONS
_UNTESTED_REASONS: frozenset[str] = UNTESTED_ASSESSMENT_REASONS
_UNASSESSABLE_REASONS: frozenset[str] = UNASSESSABLE_ASSESSMENT_REASONS
_VALID_STRANDS: frozenset[str] = frozenset({"+", "-", "."})
_SAFE_STEM_RE = re.compile(r"[^A-Za-z0-9._-]")
ConditionId = Literal["factor1", "factor2"]


class InferenceQualificationState(StrEnum):
    """Machine-readable scientific qualification state of differential splicing inference."""

    UNQUALIFIED_HISTORICAL_EXPLORATORY = "unqualified_historical_exploratory"
    UNDEFINED_DEGENERATE_NULL = "undefined_degenerate_null"
    UNASSESSABLE = "unassessable"
    SCIENTIFICALLY_QUALIFIED = "scientifically_qualified"


class ExecutionStatus(StrEnum):
    """Machine-readable execution outcome distinguishing valid runs from undefined inference."""

    COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY = "completed_unqualified_historical_exploratory"
    COMPLETED_HISTORICAL_REPRODUCTION = "completed_historical_reproduction"
    UNDEFINED_INFERENCE = "undefined_inference"


_COMPLETED_STATUS_TO_MODE: dict[ExecutionStatus, InferenceMode] = {
    ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY: (
        InferenceMode.HISTORICAL_EXPLORATORY
    ),
    ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION: InferenceMode.HISTORICAL_REPRODUCTION,
}


def _validate_execution_state_contract(
    *,
    inference_mode: InferenceMode,
    execution_status: ExecutionStatus,
    inference_qualification: InferenceQualificationState,
    inference_failure_reason: str | None,
    qualified_significance_available: bool,
    context_label: str,
) -> None:
    """Enforce consistent mode, execution status, qualification, and failure-reason invariants."""
    if (
        not qualified_significance_available
        and inference_qualification == InferenceQualificationState.SCIENTIFICALLY_QUALIFIED
    ):
        raise ValueError(
            f"{context_label} cannot declare inference_qualification='scientifically_qualified' "
            "when qualified_significance_available is False."
        )

    expected_mode = _COMPLETED_STATUS_TO_MODE.get(execution_status)
    if expected_mode is not None:
        if inference_mode != expected_mode:
            raise ValueError(
                f"{context_label} execution_status='{execution_status.value}' requires "
                f"inference_mode='{expected_mode.value}', got '{inference_mode.value}'."
            )
        if (
            inference_qualification
            != InferenceQualificationState.UNQUALIFIED_HISTORICAL_EXPLORATORY
        ):
            raise ValueError(
                f"{context_label} execution_status='{execution_status.value}' requires "
                "inference_qualification='unqualified_historical_exploratory', "
                f"got '{inference_qualification.value}'."
            )
        if inference_failure_reason is not None:
            raise ValueError(
                f"{context_label} completed execution cannot carry non-null "
                f"inference_failure_reason={inference_failure_reason!r}."
            )
        return

    if inference_qualification != InferenceQualificationState.UNDEFINED_DEGENERATE_NULL:
        raise ValueError(
            f"{context_label} execution_status='undefined_inference' requires "
            "inference_qualification='undefined_degenerate_null', "
            f"got '{inference_qualification.value}'."
        )
    if inference_failure_reason is None or not inference_failure_reason.strip():
        raise ValueError(
            f"{context_label} execution_status='undefined_inference' requires a non-empty "
            "inference_failure_reason."
        )


def _validate_estimator_contract(
    *,
    estimator_version: str,
    estimator_limitations: tuple[str, ...],
    context_label: str,
) -> None:
    """Reject unknown estimator identities and omitted mandatory historical disclosures.

    Requires every authoritative disclosure in :data:`ESTIMATOR_LIMITATIONS` verbatim
    for ``historical_v0.4`` (preventing collapsed ID-only strings, omissions, or
    replacements) while permitting additional non-empty truthful disclosures.
    """
    if estimator_version not in SUPPORTED_ESTIMATOR_VERSIONS:
        raise ValueError(
            f"{context_label} declares unsupported estimator_version {estimator_version!r}; "
            f"supported historical estimator versions: {sorted(SUPPORTED_ESTIMATOR_VERSIONS)}."
        )
    if not estimator_limitations or any(not entry.strip() for entry in estimator_limitations):
        raise ValueError(
            f"{context_label} must declare non-empty estimator_limitations for "
            f"estimator_version='{estimator_version}'."
        )
    if len(set(estimator_limitations)) != len(estimator_limitations):
        raise ValueError(
            f"{context_label} estimator_limitations must not contain duplicate entries."
        )
    if estimator_version == ESTIMATOR_VERSION:
        observed = set(estimator_limitations)
        missing_disclosures = [
            required for required in ESTIMATOR_LIMITATIONS if required not in observed
        ]
        if missing_disclosures:
            raise ValueError(
                f"{context_label} estimator_limitations for '{estimator_version}' is missing "
                f"{len(missing_disclosures)} mandatory authoritative disclosure(s): "
                f"{[d.split(':', 1)[0] for d in missing_disclosures]}."
            )


class QualificationNotice(BaseModel):
    """Standalone machine-readable qualification notice written even under ``--no-artifacts``.

    ``legacy_discovery_lists_written`` records whether legacy reproduction discovery
    outputs were written for the run: ``allDIR*.txt`` / ``upDIR*.txt`` / ``downDIR*.txt``
    and ``dirTable.tex`` for ``IR``, or ``dirTableSE.tex`` for ``SE``. It must be
    ``True`` only for ``completed_historical_reproduction`` runs and ``False`` for
    ``completed_unqualified_historical_exploratory`` and ``undefined_inference`` runs.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["2.0.0"] = ARTIFACT_SCHEMA_VERSION
    estimator_version: str = ESTIMATOR_VERSION
    inference_mode: InferenceMode
    inference_qualification: InferenceQualificationState
    execution_status: ExecutionStatus
    qualified_significance_available: Literal[False] = False
    mult_test: MultipleTestMethod
    event_type: EventType
    legacy_discovery_lists_written: bool
    legacy_discovery_lists_policy: str = "confined_to_historical_reproduction_mode"
    inference_failure_reason: str | None = None
    artifacts_manifest_path: str | None = None
    estimator_limitations: tuple[str, ...] = ESTIMATOR_LIMITATIONS

    @model_validator(mode="after")
    def _validate_notice_state(self) -> QualificationNotice:
        _validate_estimator_contract(
            estimator_version=self.estimator_version,
            estimator_limitations=self.estimator_limitations,
            context_label="QualificationNotice",
        )
        _validate_execution_state_contract(
            inference_mode=self.inference_mode,
            execution_status=self.execution_status,
            inference_qualification=self.inference_qualification,
            inference_failure_reason=self.inference_failure_reason,
            qualified_significance_available=self.qualified_significance_available,
            context_label="QualificationNotice",
        )
        expected_legacy = self.execution_status == ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION
        if self.legacy_discovery_lists_written != expected_legacy:
            raise ValueError(
                "QualificationNotice legacy_discovery_lists_written="
                f"{self.legacy_discovery_lists_written} is inconsistent with "
                f"execution_status='{self.execution_status.value}' "
                f"(expected {expected_legacy})."
            )
        return self


def write_qualification_notice(
    outdir: Path,
    notice: QualificationNotice,
) -> Path:
    """Safely write ``qualification_notice.json`` inside ``outdir``."""
    target = outdir / "qualification_notice.json"
    return safe_write_text(
        target,
        notice.model_dump_json(indent=2) + "\n",
        base_dir=outdir,
    )


MANAGED_OUTPUT_SUBDIRS: tuple[str, ...] = (
    "artifacts",
    "undefined_inference_artifacts",
    "genomespy",
    "lists",
    ".idiffir_cache",
)
MANAGED_OUTPUT_FILES: tuple[str, ...] = (
    "qualification_notice.json",
    "manifest.json",
)
MANAGED_LIST_FILES: frozenset[str] = frozenset(
    {
        "allIntrons.txt",
        "allSEs.txt",
        "allDIRGenes.txt",
        "upDIRGenes.txt",
        "downDIRGenes.txt",
        "allDIRs.txt",
        "upDIRs.txt",
        "downDIRs.txt",
        "geneClusters.txt",
    }
)


def _is_managed_top_level_entry(entry: Path) -> str | None:
    name = entry.name
    if name in MANAGED_OUTPUT_SUBDIRS:
        return f"{name}/" if entry.is_dir() else name
    if (
        name in MANAGED_OUTPUT_FILES
        or name in MANAGED_LIST_FILES
        or name.endswith((".genomespy.json", ".parquet"))
        or name.startswith("dirTable")
    ):
        return name
    return None


def validate_fresh_output_directory(outdir: Path) -> None:
    """Enforce the bounded single-run output-directory contract before any writes.

    Fresh non-existent directories and genuinely empty preexisting directories
    are accepted. Any symlink output directory or directory already containing
    managed iDiffIR outputs (lists, artifacts, GenomeSpy exports, qualification
    notices, or undefined-inference bundles) is rejected fail-closed before any
    filesystem mutation occurs.
    """
    if outdir.is_symlink():
        raise ValueError(f"Unsafe output directory: refusing to write inside symlink '{outdir}'.")
    if not outdir.exists():
        return
    if not outdir.is_dir():
        raise ValueError(
            f"Output path '{outdir}' already exists and is not a directory. "
            "Select a fresh or empty output directory."
        )

    for managed_name in (*MANAGED_OUTPUT_SUBDIRS, *MANAGED_OUTPUT_FILES):
        candidate = outdir / managed_name
        if candidate.is_symlink():
            raise ValueError(
                f"Unsafe output directory: refusing to write inside symlink '{candidate}'."
            )

    found = [
        label
        for entry in outdir.iterdir()
        if (label := _is_managed_top_level_entry(entry)) is not None
    ]
    if found:
        listed = ", ".join(sorted(set(found)))
        raise ValueError(
            f"Output directory reuse refused: '{outdir}' already contains managed iDiffIR "
            f"outputs ({listed}). Each analysis run requires a fresh or empty output directory "
            "to prevent mixing outputs across generations; choose a new -o/--output-dir."
        )


def acquire_fresh_output_directory(outdir: Path) -> Path:
    """Validate and atomically claim exclusive single-run ownership of ``outdir``.

    Fresh non-existent directories and preexisting directories containing no
    managed iDiffIR outputs (including genuinely empty directories; unrelated
    non-managed files are permitted) are accepted. Exclusive ownership is
    established via an atomic ``mkdir(exist_ok=False)`` on ``outdir / "lists"``
    before any scientific persistence begins, so concurrent invocations cannot
    interleave outputs or overwrite a winning run's evidence.
    """
    validate_fresh_output_directory(outdir)

    if not outdir.exists():
        outdir.parent.mkdir(parents=True, exist_ok=True)
        try:
            outdir.mkdir(parents=False, exist_ok=False)
        except FileExistsError:
            pass

    if outdir.is_symlink():
        raise ValueError(f"Unsafe output directory: refusing to write inside symlink '{outdir}'.")
    if not outdir.is_dir():
        raise ValueError(
            f"Output path '{outdir}' already exists and is not a directory. "
            "Select a fresh or empty output directory."
        )

    lists_dir = outdir / "lists"
    if lists_dir.is_symlink():
        raise ValueError(
            f"Unsafe output directory: refusing to write inside symlink '{lists_dir}'."
        )
    try:
        lists_dir.mkdir(parents=False, exist_ok=False)
    except FileExistsError as exc:
        raise ValueError(
            f"Output directory reuse refused: '{outdir}' already has an active or completed "
            "iDiffIR run (exclusive 'lists/' ownership could not be acquired). Each analysis "
            "run requires a fresh output directory without managed iDiffIR outputs; choose a "
            "new -o/--output-dir."
        ) from exc

    other_managed = [
        label
        for entry in outdir.iterdir()
        if entry.name != "lists" and (label := _is_managed_top_level_entry(entry)) is not None
    ]
    if other_managed:
        lists_dir.rmdir()
        listed = ", ".join(sorted(set(other_managed)))
        raise ValueError(
            f"Output directory reuse refused: '{outdir}' already contains managed iDiffIR "
            f"outputs ({listed}). Each analysis run requires a fresh output directory without "
            "managed iDiffIR outputs; choose a new -o/--output-dir."
        )
    return lists_dir


def _validate_hex_sha256(value: str, *, field_name: str) -> str:
    stripped = value.strip().lower()
    if len(stripped) != 64 or any(ch not in "0123456789abcdef" for ch in stripped):
        raise ValueError(f"{field_name} must be a 64-character lowercase hex SHA-256 digest.")
    return stripped


_ensure_safe_output_target = ensure_safe_output_target


def safe_write_parquet(
    frame: pl.DataFrame,
    target: Path,
    *,
    base_dir: Path | None = None,
) -> Path:
    """Atomically write a Polars Parquet file without following symlinks."""
    checked = ensure_safe_output_target(target, base_dir=base_dir)
    checked.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = checked.parent / f".{checked.name}.{secrets.token_hex(6)}.tmp"
    try:
        frame.write_parquet(tmp_path)
        if checked.is_symlink():
            raise ValueError(f"Refusing to overwrite symlink destination: '{checked}'.")
        os.replace(tmp_path, checked)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise
    return checked


def safe_artifact_filename(
    identifier: str,
    *,
    suffix: str,
    disambiguate: bool = False,
) -> str:
    """Derive a collision-safe, traversal-proof filename from a scientific identifier."""
    if not identifier or "\x00" in identifier:
        raise ValueError("Artifact identifier must be a non-empty string without null bytes.")
    if not suffix or "/" in suffix or "\\" in suffix or ".." in suffix:
        raise ValueError(f"Invalid artifact suffix: {suffix!r}")
    sanitized = _SAFE_STEM_RE.sub("_", identifier).strip(".")
    if not sanitized or sanitized in {".", ".."}:
        sanitized = "item"
    if disambiguate or sanitized != identifier or ".." in identifier:
        digest = hashlib.sha256(identifier.encode("utf-8")).hexdigest()[:10]
        return f"{sanitized}__{digest}{suffix}"
    return f"{sanitized}{suffix}"


def resolve_safe_output_path(
    base_dir: Path,
    identifier: str,
    *,
    suffix: str,
    disambiguate: bool = False,
) -> Path:
    """Resolve a contained, non-symlink output path inside ``base_dir`` from an identifier."""
    if base_dir.is_symlink():
        raise ValueError(f"Refusing to write inside symlink directory: '{base_dir}'.")
    base_dir.mkdir(parents=True, exist_ok=True)
    resolved_base = base_dir.resolve()
    filename = safe_artifact_filename(identifier, suffix=suffix, disambiguate=disambiguate)
    candidate = resolved_base / filename
    return _ensure_safe_output_target(candidate, base_dir=resolved_base)


def resolve_contained_artifact_path(artifact_dir: Path, filename: str) -> Path:
    """Resolve a Parquet table path strictly contained inside ``artifact_dir``.

    Always rejects absolute paths, path separators, traversal segments, and
    symlinks regardless of whether checksum verification is enabled.
    """
    if (
        not filename
        or "\x00" in filename
        or "/" in filename
        or "\\" in filename
        or Path(filename).name != filename
        or filename in {".", ".."}
        or Path(filename).is_absolute()
    ):
        raise ValueError(
            f"Artifact filename '{filename}' must be a plain relative filename without traversal."
        )
    if artifact_dir.is_symlink():
        raise ValueError(f"Refusing symlink artifact directory: '{artifact_dir}'.")
    resolved_dir = artifact_dir.resolve()
    candidate = artifact_dir / filename
    if candidate.is_symlink():
        raise ValueError(f"Refusing symlink artifact path: '{candidate}'.")
    if not candidate.exists():
        raise FileNotFoundError(f"Referenced artifact table missing: '{candidate}'.")
    if not candidate.is_file():
        raise ValueError(f"Referenced artifact table is not a regular file: '{candidate}'.")
    resolved_candidate = candidate.resolve()
    if resolved_candidate.parent != resolved_dir or not resolved_candidate.is_relative_to(
        resolved_dir
    ):
        raise ValueError(
            f"Artifact path '{candidate}' resolves outside bundle directory '{resolved_dir}'."
        )
    return resolved_candidate


class TableArtifactRef(BaseModel):
    """Integrity-checked reference to one Parquet table within an artifact bundle."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    filename: str = Field(min_length=1)
    sha256: str = Field(min_length=64, max_length=64)
    row_count: int = Field(ge=0)

    @field_validator("filename")
    @classmethod
    def _validate_filename(cls, value: str) -> str:
        if (
            "\x00" in value
            or "/" in value
            or "\\" in value
            or value in {".", ".."}
            or Path(value).name != value
            or Path(value).is_absolute()
            or not value.endswith(".parquet")
        ):
            raise ValueError(
                f"Artifact table filename '{value}' must be a contained '*.parquet' filename."
            )
        return value

    @field_validator("sha256")
    @classmethod
    def _validate_sha(cls, value: str) -> str:
        return _validate_hex_sha256(value, field_name="sha256")


class SampleProvenance(BaseModel):
    """Validated metadata separating immutable sample/condition identity from display labels."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    sample_id: str = Field(min_length=1)
    condition_id: ConditionId
    condition_label: str = Field(min_length=1)
    replicate_index: int = Field(ge=1)
    bam_path: str = Field(min_length=1)
    bam_sha256: str = Field(min_length=64, max_length=64)
    mapped_reads: int = Field(ge=1)
    library_norm_factor: float = Field(gt=0.0)

    @field_validator("bam_sha256")
    @classmethod
    def _validate_bam_sha(cls, value: str) -> str:
        return _validate_hex_sha256(value, field_name="bam_sha256")

    @field_validator("library_norm_factor")
    @classmethod
    def _validate_finite_norm(cls, value: float) -> float:
        if not math.isfinite(value):
            raise ValueError("library_norm_factor must be finite.")
        return value


class PopulationSummary(BaseModel):
    """Complete candidate-event population counts across all assessment states (schema 2.0.0)."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    total_events: int = Field(ge=0)
    tested: int = Field(ge=0)
    untested: int = Field(ge=0)
    unassessable: int = Field(ge=0)
    historical_threshold_crossed: int = Field(ge=0)
    scientifically_qualified_significant: int = Field(default=0, ge=0)

    @model_validator(mode="after")
    def _validate_counts(self) -> PopulationSummary:
        if self.total_events != self.tested + self.untested + self.unassessable:
            raise ValueError(
                f"Population total_events ({self.total_events}) != "
                f"tested ({self.tested}) + untested ({self.untested}) + "
                f"unassessable ({self.unassessable})."
            )
        if self.historical_threshold_crossed > self.tested:
            raise ValueError(
                f"Population historical_threshold_crossed ({self.historical_threshold_crossed}) "
                f"cannot exceed tested ({self.tested})."
            )
        if self.scientifically_qualified_significant > self.tested:
            raise ValueError(
                "Population scientifically_qualified_significant "
                f"({self.scientifically_qualified_significant}) cannot exceed "
                f"tested ({self.tested})."
            )
        return self


class RunParametersSnapshot(BaseModel):
    """Immutable snapshot of execution parameters recorded in the artifact manifest."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    factorlabels: tuple[str, str]
    krange: tuple[int, int]
    coverage: float
    dexp_thresh: float
    procs: int
    fdrlevel: float
    mult_test: MultipleTestMethod
    event: EventType

    @field_validator("coverage", "dexp_thresh", "fdrlevel", mode="before")
    @classmethod
    def _reject_bool_floats(cls, value: object, info: object) -> object:
        field_name = getattr(info, "field_name", "float_field")
        return reject_bool_numeric(value, field_name=str(field_name))

    @field_validator("procs", mode="before")
    @classmethod
    def _reject_bool_procs(cls, value: object) -> object:
        return reject_bool_numeric(value, field_name="procs")

    @field_validator("krange", mode="before")
    @classmethod
    def _reject_bool_krange(cls, value: object) -> object:
        return reject_bool_krange(value)

    @field_validator("factorlabels")
    @classmethod
    def _validate_factorlabels(cls, value: tuple[str, str]) -> tuple[str, str]:
        return validate_factorlabels_value(value)

    @model_validator(mode="after")
    def _validate_params(self) -> RunParametersSnapshot:
        validate_krange_value(self.krange)
        validate_coverage_value(self.coverage)
        validate_dexp_thresh_value(self.dexp_thresh)
        validate_procs_value(self.procs)
        validate_fdrlevel_value(self.fdrlevel)
        return self


def _validate_manifest_samples(
    samples: tuple[SampleProvenance, ...],
    factorlabels: tuple[str, str],
) -> None:
    if not samples:
        raise ValueError("Manifest must declare at least one sample.")
    sample_ids = [s.sample_id for s in samples]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"Duplicate sample_id values in manifest: {sample_ids}.")
    cond_reps = [(s.condition_id, s.replicate_index) for s in samples]
    if len(cond_reps) != len(set(cond_reps)):
        raise ValueError(f"Duplicate (condition_id, replicate_index) entries: {cond_reps}.")
    expected_labels: dict[ConditionId, str] = {
        "factor1": factorlabels[0],
        "factor2": factorlabels[1],
    }
    for sample in samples:
        expected_label = expected_labels[sample.condition_id]
        if sample.condition_label != expected_label:
            raise ValueError(
                f"Sample '{sample.sample_id}' ({sample.condition_id}) condition_label "
                f"'{sample.condition_label}' conflicts with parameters.factorlabels "
                f"'{expected_label}'."
            )


class ResultArtifactManifest(BaseModel):
    """Versioned root manifest for iDiffIR's 1-based closed scientific result-artifact seam."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["2.0.0"]
    estimator_version: str = Field(min_length=1)
    inference_mode: InferenceMode
    inference_qualification: InferenceQualificationState
    execution_status: ExecutionStatus
    inference_failure_reason: str | None = None
    qualified_significance_available: Literal[False]
    estimator_limitations: tuple[str, ...]
    idiffir_version: str
    python_version: str
    created_at_utc: str
    event_type: EventType
    coordinate_system: Literal[CoordinateSystem.ONE_BASED_CLOSED]
    reference: ReferenceIdentity
    annotation_path: str = Field(min_length=1)
    annotation_sha256: str = Field(min_length=64, max_length=64)
    annotation_extents: dict[str, int] = Field(default_factory=dict)
    samples: tuple[SampleProvenance, ...]
    parameters: RunParametersSnapshot
    population: PopulationSummary
    events_table: TableArtifactRef
    exons_table: TableArtifactRef
    coverage_table: TableArtifactRef
    junctions_table: TableArtifactRef

    @field_validator("schema_version", mode="before")
    @classmethod
    def _validate_schema_version(cls, value: object) -> str:
        if value != ARTIFACT_SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported artifact schema_version {value!r}; expected "
                f"'{ARTIFACT_SCHEMA_VERSION}' (pre-release breaking qualification schema change)."
            )
        return ARTIFACT_SCHEMA_VERSION

    @field_validator("annotation_sha256")
    @classmethod
    def _validate_annotation_sha(cls, value: str) -> str:
        return _validate_hex_sha256(value, field_name="annotation_sha256")

    @model_validator(mode="after")
    def _validate_manifest_invariants(self) -> ResultArtifactManifest:
        if self.reference.coordinate_system is not CoordinateSystem.ONE_BASED_CLOSED:
            raise ValueError(
                "Manifest reference.coordinate_system must be '1-based-closed', "
                f"got '{self.reference.coordinate_system.value}'."
            )
        _validate_manifest_samples(self.samples, self.parameters.factorlabels)
        if not self.reference.contigs:
            raise ValueError(
                "Manifest reference.contigs must declare authoritative contig lengths."
            )
        if self.event_type != self.parameters.event:
            raise ValueError(
                f"Manifest event_type '{self.event_type.value}' conflicts with "
                f"parameters.event '{self.parameters.event.value}'."
            )
        _validate_estimator_contract(
            estimator_version=self.estimator_version,
            estimator_limitations=self.estimator_limitations,
            context_label="Manifest",
        )
        _validate_execution_state_contract(
            inference_mode=self.inference_mode,
            execution_status=self.execution_status,
            inference_qualification=self.inference_qualification,
            inference_failure_reason=self.inference_failure_reason,
            qualified_significance_available=self.qualified_significance_available,
            context_label="Manifest",
        )
        if (
            not self.qualified_significance_available
            and self.population.scientifically_qualified_significant != 0
        ):
            raise ValueError(
                "Manifest cannot report nonzero scientifically_qualified_significant "
                "when qualified_significance_available is False."
            )
        if self.execution_status == ExecutionStatus.UNDEFINED_INFERENCE:
            if self.population.tested != 0:
                raise ValueError(
                    "Manifest execution_status='undefined_inference' cannot report "
                    f"population.tested={self.population.tested} (must be 0)."
                )
            if self.population.historical_threshold_crossed != 0:
                raise ValueError(
                    "Manifest execution_status='undefined_inference' cannot report "
                    "population.historical_threshold_crossed="
                    f"{self.population.historical_threshold_crossed} (must be 0)."
                )
            if self.population.unassessable < 1:
                raise ValueError(
                    "Manifest execution_status='undefined_inference' requires at least one "
                    "unassessable degenerate-null event (population.unassessable >= 1)."
                )
        return self


@dataclass(frozen=True)
class LoadedResultBundle:
    """Validated manifest plus loaded, integrity-checked Polars artifact tables."""

    manifest: ResultArtifactManifest
    events: pl.DataFrame
    exons: pl.DataFrame
    coverage: pl.DataFrame
    junctions: pl.DataFrame


IRSummaryBucket = dict[str, set[str]]
IRSummaryPerA = dict[str, IRSummaryBucket]
IRSummaryTable = dict[int | str, IRSummaryPerA | IRSummaryBucket]
SESummaryTable = dict[int | str, IRSummaryBucket]


def _empty_bucket() -> IRSummaryBucket:
    return {
        "upgenes": set(),
        "downgenes": set(),
        "upirs": set(),
        "downirs": set(),
    }


def _union_len(sets: Sequence[set[str]]) -> int:
    return len(set.union(*sets)) if sets else 0


def summary(
    geneRecords: Sequence[IntronModel],
    aVals: Sequence[int],
    level: float = 0.05,
) -> IRSummaryTable:
    """Summarize significant differential IR events across pseudocount grid ``aVals``."""
    per_a: dict[int, IRSummaryPerA] = {}
    for aidx, a_val in enumerate(aVals):
        novel = _empty_bucket()
        known = _empty_bucket()
        for gene in geneRecords:
            if not gene.IRGTested:
                continue
            min_gene = 1.0
            for idx, qvals in enumerate(gene.IRQvals):
                p_val = gene.IRPvals[idx][aidx]
                if p_val < min_gene:
                    min_gene = p_val
                if qvals[aidx] < level:
                    int_id = f"{gene.gid}_{idx}"
                    fc_val = gene.IRfc[idx]
                    target = known if gene.retained[idx] else novel
                    if fc_val is not None and fc_val > 0:
                        target["upirs"].add(int_id)
                        target["upgenes"].add(gene.gid)
                    else:
                        target["downirs"].add(int_id)
                        target["downgenes"].add(gene.gid)
            gene.minGene = min_gene
        per_a[a_val] = {"novel": novel, "known": known}

    summary_table: IRSummaryTable = {k: v for k, v in per_a.items()}
    summary_table["novel"] = {
        key: set.union(*(per_a[a]["novel"][key] for a in aVals)) if aVals else set()
        for key in ("upgenes", "downgenes", "upirs", "downirs")
    }
    summary_table["known"] = {
        key: set.union(*(per_a[a]["known"][key] for a in aVals)) if aVals else set()
        for key in ("upgenes", "downgenes", "upirs", "downirs")
    }
    return summary_table


def summarySE(
    geneRecords: Sequence[ExonModel],
    aVals: Sequence[int],
    level: float = 0.05,
) -> SESummaryTable:
    """Summarize significant differential SE events across pseudocount grid ``aVals``."""
    summary_table: SESummaryTable = {}
    for aidx, a_val in enumerate(aVals):
        known = _empty_bucket()
        for gene in geneRecords:
            if not gene.SEGTested:
                continue
            min_gene = 1.0
            for idx, qvals in enumerate(gene.SEQvals):
                p_val = gene.SEPvals[idx][aidx]
                if p_val < min_gene:
                    min_gene = p_val
                if qvals[aidx] < level:
                    se_id = f"{gene.gid}_{idx}"
                    fc_val = gene.SEfc[idx]
                    if fc_val is not None and fc_val > 0:
                        known["upirs"].add(se_id)
                        known["upgenes"].add(gene.gid)
                    else:
                        known["downirs"].add(se_id)
                        known["downgenes"].add(gene.gid)
            gene.minGene = min_gene
        summary_table[a_val] = known

    summary_table["known"] = {
        key: set.union(*(summary_table[a][key] for a in aVals)) if aVals else set()
        for key in ("upgenes", "downgenes", "upirs", "downirs")
    }
    return summary_table


def writeAll(
    geneRecords: Sequence[IntronModel],
    aVals: Sequence[int],
    odir: str | Path,
) -> Path:
    """Write legacy ``allIntrons.txt`` table for tested IR events."""
    out_dir = Path(odir)
    out_path = out_dir / "allIntrons.txt"
    header = "\t".join(
        [
            "geneID",
            "lowExonCoords",
            "intronCoords",
            "highExonCoords",
            "pValue",
            "adjPValue",
            "logFoldChange",
            "intronExp",
            "statistic",
            "bestA",
            "known",
            "IRAratio_1",
            "IRAratio_2",
            "IRRratio_1",
            "IRRratio_2",
            "IRR_ratio_diff",
        ]
    )
    lines: list[str] = [header + "\n"]
    for gene in geneRecords:
        if not gene.IRGTested:
            continue
        for idx in range(len(gene.introns)):
            if not gene.IRTested[idx]:
                continue
            stat_vec = gene.IRstat[idx]
            fc_val = gene.IRfc[idx]
            exp_val = gene.IRexp[idx]
            arat1 = gene.IRArat1[idx]
            arat2 = gene.IRArat2[idx]
            rrat1 = gene.IRRrat1[idx]
            rrat2 = gene.IRRrat2[idx]
            if (
                stat_vec is None
                or fc_val is None
                or exp_val is None
                or arat1 is None
                or arat2 is None
                or rrat1 is None
                or rrat2 is None
            ):
                continue
            best_idx = int(numpy.argmin(gene.IRPvals[idx]))
            lines.append(
                f"{gene.gid}\t{gene.exonsR[idx]}\t{gene.intronsR[idx]}\t"
                f"{gene.exonsR[idx + 1]}\t{min(1.0, min(gene.IRPvals[idx])):f}\t"
                f"{min(1.0, min(gene.IRQvals[idx])):f}\t{fc_val:f}\t{exp_val:f}\t"
                f"{stat_vec[best_idx]:f}\t{aVals[best_idx]:d}\t{gene.retained[idx]}\t"
                f"{arat1:f}\t{arat2:f}\t{rrat1:f}\t{rrat2:f}\t{rrat1 - rrat2:f}\n"
            )
    return safe_write_text(out_path, "".join(lines), base_dir=out_dir)


def writeAllSE(
    geneRecords: Sequence[ExonModel],
    aVals: Sequence[int],
    odir: str | Path,
) -> Path:
    """Write legacy ``allSEs.txt`` table for tested exon-skipping events."""
    out_dir = Path(odir)
    out_path = out_dir / "allSEs.txt"
    header = "\t".join(
        [
            "geneID",
            "lowExonCoords",
            "SECoords",
            "highExonCoords",
            "pValue",
            "adjPValue",
            "logFoldChange",
            "SEExp",
            "statistic",
            "bestA",
        ]
    )
    lines: list[str] = [header + "\n"]
    for gene in geneRecords:
        if not gene.SEGTested:
            continue
        for idx, event in enumerate(gene.flavorDict.get("SE", [])):
            if not gene.SETested[idx]:
                continue
            stat_vec = gene.SEstat[idx]
            fc_val = gene.SEfc[idx]
            exp_val = gene.SEexp[idx]
            if stat_vec is None or fc_val is None or exp_val is None:
                continue
            best_idx = int(numpy.argmin(gene.SEPvals[idx]))
            lines.append(
                f"{gene.gid}\t{event[0]}\t{event[1]}\t{event[2]}\t"
                f"{min(1.0, min(gene.SEPvals[idx])):f}\t"
                f"{min(1.0, min(gene.SEQvals[idx])):f}\t{fc_val:f}\t{exp_val:f}\t"
                f"{stat_vec[best_idx]:f}\t{aVals[best_idx]:d}\n"
            )
    return safe_write_text(out_path, "".join(lines), base_dir=out_dir)


def writeLists(summaryDict: IRSummaryTable, odir: str | Path) -> None:
    """Write legacy gene and differential-IR identifier list files."""
    out_dir = Path(odir)
    out_dir.mkdir(parents=True, exist_ok=True)
    known_raw = summaryDict["known"]
    novel_raw = summaryDict["novel"]
    known: IRSummaryBucket = {k: v for k, v in known_raw.items() if isinstance(v, set)}
    novel: IRSummaryBucket = {k: v for k, v in novel_raw.items() if isinstance(v, set)}
    files = {
        "allDIRGenes.txt": sorted(
            known["upgenes"] | known["downgenes"] | novel["upgenes"] | novel["downgenes"]
        ),
        "upDIRGenes.txt": sorted(known["upgenes"] | novel["upgenes"]),
        "downDIRGenes.txt": sorted(known["downgenes"] | novel["downgenes"]),
        "allDIRs.txt": sorted(
            known["upirs"] | known["downirs"] | novel["upirs"] | novel["downirs"]
        ),
        "upDIRs.txt": sorted(known["upirs"] | novel["upirs"]),
        "downDIRs.txt": sorted(known["downirs"] | novel["downirs"]),
    }
    for filename, entries in files.items():
        safe_write_text(
            out_dir / filename,
            "".join(f"{entry}\n" for entry in entries),
            base_dir=out_dir,
        )


def fullTexTable(summaryTable: IRSummaryTable, odir: str | Path) -> Path:
    """Write legacy LaTeX summary table ``dirTable.tex`` for IR results."""
    out_path = Path(odir) / "dirTable.tex"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ks = sorted(key for key in summaryTable if isinstance(key, int))

    def _row(prefix: str, field_names: tuple[str, ...]) -> str:
        parts = [prefix]
        k_sets: list[set[str]] = []
        n_sets: list[set[str]] = []
        for key in ks:
            entry = summaryTable[key]
            known_entry = entry["known"]
            novel_entry = entry["novel"]
            assert isinstance(known_entry, dict) and isinstance(novel_entry, dict)
            k_count = sum(len(known_entry[f]) for f in field_names)
            n_count = sum(len(novel_entry[f]) for f in field_names)
            parts.append(f" & {k_count}/{n_count}")
            for fname in field_names:
                k_sets.append(known_entry[fname])
                n_sets.append(novel_entry[fname])
        parts.append(f"& {_union_len(k_sets)}/{_union_len(n_sets)}\\\\\n")
        return "".join(parts)

    lines = [
        _row("& Up", ("upirs",)),
        _row("& Down", ("downirs",)),
        _row("& Tot", ("downirs", "upirs")),
        _row("& Up", ("upgenes",)),
        _row("& Down", ("downgenes",)),
        _row("% Tot", ("downgenes", "upgenes")),
    ]
    safe_write_text(out_path, "".join(lines), base_dir=Path(odir))
    return out_path


def fullTexTableSE(summaryTable: SESummaryTable, odir: str | Path) -> Path:
    """Write legacy LaTeX summary table ``dirTableSE.tex`` for SE results."""
    out_path = Path(odir) / "dirTableSE.tex"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ks = sorted(key for key in summaryTable if isinstance(key, int))

    def _row(prefix: str, field_names: tuple[str, ...]) -> str:
        parts = [prefix]
        sets: list[set[str]] = []
        for key in ks:
            count = sum(len(summaryTable[key][f]) for f in field_names)
            parts.append(f" & {count}")
            for fname in field_names:
                sets.append(summaryTable[key][fname])
        parts.append(f"& {_union_len(sets)}\\\\\n")
        return "".join(parts)

    lines = [
        _row("& Up", ("upirs",)),
        _row("& Down", ("downirs",)),
        _row("& Tot", ("downirs", "upirs")),
    ]
    safe_write_text(out_path, "".join(lines), base_dir=Path(odir))
    return out_path


def _classify_event_status(tested: bool, reason: str) -> EventStatus:
    if tested:
        return EventStatus.TESTED
    if reason in _UNASSESSABLE_REASONS:
        return EventStatus.UNASSESSABLE
    return EventStatus.UNTESTED


def _build_ir_event_rows(
    gene_records: Sequence[IntronModel],
    a_vals: Sequence[int],
    fdr_level: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in gene_records:
        for idx, intron_r in enumerate(gene.intronsR):
            # Historical IntronModel stores intronsR as (left_exon_end+1, right_exon_start).
            # Convert explicitly to exact 1-based closed intron interval [start, end].
            intron_start = intron_r[0]
            intron_end = intron_r[1] - 1
            up_exon = gene.exonsR[idx]
            dn_exon = gene.exonsR[idx + 1]
            is_tested = bool(gene.IRGTested and idx < len(gene.IRTested) and gene.IRTested[idx])
            reason = (
                gene.ir_event_status_reasons[idx]
                if idx < len(gene.ir_event_status_reasons)
                else gene.ir_gene_status_reason
            )
            status = _classify_event_status(is_tested, reason)

            p_val: float | None = None
            adj_p_val: float | None = None
            z_val: float | None = None
            stat_val: float | None = None
            best_a: int | None = None
            fc_val: float | None = None
            exp_val: float | None = None
            significant = False

            if is_tested and gene.IRPvals[idx]:
                best_idx = int(numpy.argmin(gene.IRPvals[idx]))
                p_val = float(min(gene.IRPvals[idx]))
                adj_p_val = float(min(gene.IRQvals[idx]))
                z_val = float(gene.IRZ[idx][best_idx])
                stat_vec = gene.IRstat[idx]
                stat_val = float(stat_vec[best_idx]) if stat_vec is not None else None
                best_a = int(a_vals[best_idx])
                fc_val = gene.IRfc[idx]
                exp_val = gene.IRexp[idx]
                significant = adj_p_val < fdr_level
                qualification = InferenceQualificationState.UNQUALIFIED_HISTORICAL_EXPLORATORY
            elif reason == AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL:
                stat_vec = gene.IRstat[idx] if idx < len(gene.IRstat) else None
                stat_val = float(stat_vec[0]) if stat_vec else None
                fc_val = gene.IRfc[idx] if idx < len(gene.IRfc) else None
                exp_val = gene.IRexp[idx] if idx < len(gene.IRexp) else None
                qualification = InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
            else:
                qualification = InferenceQualificationState.UNASSESSABLE

            arat1 = gene.IRArat1[idx] if idx < len(gene.IRArat1) else None
            arat2 = gene.IRArat2[idx] if idx < len(gene.IRArat2) else None
            rrat1 = gene.IRRrat1[idx] if idx < len(gene.IRRrat1) else None
            rrat2 = gene.IRRrat2[idx] if idx < len(gene.IRRrat2) else None
            rrat_diff = (rrat1 - rrat2) if (rrat1 is not None and rrat2 is not None) else None

            rows.append(
                {
                    "event_id": f"{gene.gid}:IR:{intron_start}-{intron_end}",
                    "gene_id": gene.gid,
                    "chrom": gene.chrom,
                    "strand": gene.strand,
                    "event_type": EventType.IR.value,
                    "event_start": intron_start,
                    "event_end": intron_end,
                    "upstream_exon_start": up_exon[0],
                    "upstream_exon_end": up_exon[1],
                    "downstream_exon_start": dn_exon[0],
                    "downstream_exon_end": dn_exon[1],
                    "known_retained": bool(gene.retained[idx]),
                    "status": status.value,
                    "status_reason": reason,
                    "p_value": p_val,
                    "adj_p_value": adj_p_val,
                    "z_score": z_val,
                    "log2_fold_change": fc_val,
                    "mean_log2_expression": exp_val,
                    "statistic": stat_val,
                    "best_pseudocount_a": best_a,
                    "ira_ratio_f1": arat1,
                    "ira_ratio_f2": arat2,
                    "irr_ratio_f1": rrat1,
                    "irr_ratio_f2": rrat2,
                    "irr_ratio_diff": rrat_diff,
                    "gene_std_error": float(gene.serr) if gene.serr else None,
                    "gene_norm_f1": float(gene.f1Norm),
                    "gene_norm_f2": float(gene.f2Norm),
                    "historical_threshold_crossed": significant,
                    "inference_qualification": qualification.value,
                    "scientifically_qualified_significant": None,
                }
            )
    return rows


def _build_se_event_rows(
    gene_records: Sequence[ExonModel],
    a_vals: Sequence[int],
    fdr_level: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in gene_records:
        offset = gene.minpos
        se_events = gene.flavorDict.get("SE", [])
        span_counts: dict[tuple[int, int], int] = {}
        for _l, skipped_rel, _r in se_events:
            span = (skipped_rel[0] + offset, skipped_rel[1] + offset)
            span_counts[span] = span_counts.get(span, 0) + 1
        for idx, (left_rel, skipped_rel, right_rel) in enumerate(se_events):
            event_start = skipped_rel[0] + offset
            event_end = skipped_rel[1] + offset
            up_start = left_rel[0] + offset
            up_end = left_rel[1] + offset
            dn_start = right_rel[0] + offset
            dn_end = right_rel[1] + offset
            is_tested = bool(gene.SEGTested and idx < len(gene.SETested) and gene.SETested[idx])
            reason = (
                gene.se_event_status_reasons[idx]
                if idx < len(gene.se_event_status_reasons)
                else gene.se_gene_status_reason
            )
            status = _classify_event_status(is_tested, reason)

            p_val: float | None = None
            adj_p_val: float | None = None
            z_val: float | None = None
            stat_val: float | None = None
            best_a: int | None = None
            fc_val: float | None = None
            exp_val: float | None = None
            significant = False

            if is_tested and gene.SEPvals[idx]:
                best_idx = int(numpy.argmin(gene.SEPvals[idx]))
                p_val = float(min(gene.SEPvals[idx]))
                adj_p_val = float(min(gene.SEQvals[idx]))
                z_val = float(gene.SEZ[idx][best_idx])
                stat_vec = gene.SEstat[idx]
                stat_val = float(stat_vec[best_idx]) if stat_vec is not None else None
                best_a = int(a_vals[best_idx])
                fc_val = gene.SEfc[idx]
                exp_val = gene.SEexp[idx]
                significant = adj_p_val < fdr_level
                qualification = InferenceQualificationState.UNQUALIFIED_HISTORICAL_EXPLORATORY
            elif reason == AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL:
                stat_vec = gene.SEstat[idx] if idx < len(gene.SEstat) else None
                stat_val = float(stat_vec[0]) if stat_vec else None
                fc_val = gene.SEfc[idx] if idx < len(gene.SEfc) else None
                exp_val = gene.SEexp[idx] if idx < len(gene.SEexp) else None
                qualification = InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
            else:
                qualification = InferenceQualificationState.UNASSESSABLE

            event_id = (
                f"{gene.gid}:SE:{event_start}-{event_end}:{up_start}-{up_end}:{dn_start}-{dn_end}"
                if span_counts[(event_start, event_end)] > 1
                else f"{gene.gid}:SE:{event_start}-{event_end}"
            )
            rows.append(
                {
                    "event_id": event_id,
                    "gene_id": gene.gid,
                    "chrom": gene.chrom,
                    "strand": gene.strand,
                    "event_type": EventType.SE.value,
                    "event_start": event_start,
                    "event_end": event_end,
                    "upstream_exon_start": left_rel[0] + offset,
                    "upstream_exon_end": left_rel[1] + offset,
                    "downstream_exon_start": right_rel[0] + offset,
                    "downstream_exon_end": right_rel[1] + offset,
                    "known_retained": False,
                    "status": status.value,
                    "status_reason": reason,
                    "p_value": p_val,
                    "adj_p_value": adj_p_val,
                    "z_score": z_val,
                    "log2_fold_change": fc_val,
                    "mean_log2_expression": exp_val,
                    "statistic": stat_val,
                    "best_pseudocount_a": best_a,
                    "ira_ratio_f1": None,
                    "ira_ratio_f2": None,
                    "irr_ratio_f1": None,
                    "irr_ratio_f2": None,
                    "irr_ratio_diff": None,
                    "gene_std_error": float(gene.serr) if gene.serr else None,
                    "gene_norm_f1": float(gene.f1Norm),
                    "gene_norm_f2": float(gene.f2Norm),
                    "historical_threshold_crossed": significant,
                    "inference_qualification": qualification.value,
                    "scientifically_qualified_significant": None,
                }
            )
    return rows


def _run_length_encode_depths(
    gene: IntronModel,
    sample: SampleProvenance,
    depths: Sequence[int],
) -> list[dict[str, object]]:
    if len(depths) == 0:
        return []
    rows: list[dict[str, object]] = []
    run_start = 0
    run_val = int(depths[0])
    for idx in range(1, len(depths)):
        val = int(depths[idx])
        if val != run_val:
            rows.append(
                {
                    "gene_id": gene.gid,
                    "chrom": gene.chrom,
                    "sample_id": sample.sample_id,
                    "condition_id": sample.condition_id,
                    "condition_label": sample.condition_label,
                    "pos_start": gene.minpos + run_start,
                    "pos_end": gene.minpos + idx - 1,
                    "depth": run_val,
                }
            )
            run_start = idx
            run_val = val
    rows.append(
        {
            "gene_id": gene.gid,
            "chrom": gene.chrom,
            "sample_id": sample.sample_id,
            "condition_id": sample.condition_id,
            "condition_label": sample.condition_label,
            "pos_start": gene.minpos + run_start,
            "pos_end": gene.minpos + len(depths) - 1,
            "depth": run_val,
        }
    )
    return rows


def _operational_entry_identity(path: Path) -> Path:
    """Normalize ancestor directory symlinks without dereferencing the BAM filename itself."""
    abs_path = Path(os.path.abspath(path))
    return abs_path.parent.resolve() / abs_path.name


@dataclass(frozen=True)
class _BoundSampleSource:
    """Bound sample provenance paired with validated operational & canonical BAM paths."""

    provenance: SampleProvenance
    operational_path: Path
    canonical_path: Path


def _collect_coverage_and_junction_rows(
    gene_records: Sequence[IntronModel],
    config: IDiffIRRunConfig,
    valid_chroms: frozenset[str],
    bound_samples: Sequence[_BoundSampleSource],
    contig_lengths: dict[str, int],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    cov_rows: list[dict[str, object]] = []
    jct_rows: list[dict[str, object]] = []
    f1_bound = [b for b in bound_samples if b.provenance.condition_id == "factor1"]
    f2_bound = [b for b in bound_samples if b.provenance.condition_id == "factor2"]
    f1_samples = [b.provenance for b in f1_bound]
    f2_samples = [b.provenance for b in f2_bound]
    f1_op_paths = tuple(b.operational_path for b in f1_bound)
    f2_op_paths = tuple(b.operational_path for b in f2_bound)

    if (
        tuple(_operational_entry_identity(Path(p)) for p in config.factor1bamfiles)
        != tuple(_operational_entry_identity(p) for p in f1_op_paths)
        or tuple(_operational_entry_identity(Path(p)) for p in config.factor2bamfiles)
        != tuple(_operational_entry_identity(p) for p in f2_op_paths)
        or tuple(Path(p).resolve() for p in config.factor1bamfiles)
        != tuple(b.canonical_path for b in f1_bound)
        or tuple(Path(p).resolve() for p in config.factor2bamfiles)
        != tuple(b.canonical_path for b in f2_bound)
    ):
        raise ValueError(
            "Config BAM paths do not match bound operational/canonical sample sources during "
            "coverage collection."
        )

    for gene in gene_records:
        if gene.chrom not in valid_chroms:
            continue
        contig_len = contig_lengths[gene.chrom]
        f1_depths, f2_depths, f1_juncs, f2_juncs = getDepthsFromBamfiles(
            gene, f1_op_paths, f2_op_paths
        )
        for rep_idx, sample in enumerate(f1_samples):
            cov_rows.extend(_run_length_encode_depths(gene, sample, f1_depths[rep_idx].tolist()))
            for (rel_s, rel_e), count in sorted(f1_juncs[rep_idx].items()):
                j_start = gene.minpos + rel_s
                j_end = gene.minpos + rel_e - 1
                if 1 <= j_start <= j_end <= contig_len and int(count) >= 1:
                    jct_rows.append(
                        {
                            "gene_id": gene.gid,
                            "chrom": gene.chrom,
                            "sample_id": sample.sample_id,
                            "condition_id": sample.condition_id,
                            "condition_label": sample.condition_label,
                            "junction_start": j_start,
                            "junction_end": j_end,
                            "count": int(count),
                        }
                    )
        for rep_idx, sample in enumerate(f2_samples):
            cov_rows.extend(_run_length_encode_depths(gene, sample, f2_depths[rep_idx].tolist()))
            for (rel_s, rel_e), count in sorted(f2_juncs[rep_idx].items()):
                j_start = gene.minpos + rel_s
                j_end = gene.minpos + rel_e - 1
                if 1 <= j_start <= j_end <= contig_len and int(count) >= 1:
                    jct_rows.append(
                        {
                            "gene_id": gene.gid,
                            "chrom": gene.chrom,
                            "sample_id": sample.sample_id,
                            "condition_id": sample.condition_id,
                            "condition_label": sample.condition_label,
                            "junction_start": j_start,
                            "junction_end": j_end,
                            "count": int(count),
                        }
                    )
    return cov_rows, jct_rows


def _build_exon_rows(catalog: AnnotationCatalog) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in catalog.all_genes():
        for transcript_id, transcript in sorted(gene.transcripts.items()):
            use_cds = not transcript.exons and bool(transcript.cds)
            for exon_idx, exon in enumerate(transcript.sorted_exons(use_cds=use_cds), start=1):
                rows.append(
                    {
                        "gene_id": gene.gene_id,
                        "transcript_id": transcript_id,
                        "chrom": gene.chrom,
                        "strand": gene.strand.value,
                        "exon_start": exon.start,
                        "exon_end": exon.end,
                        "exon_index": exon_idx,
                    }
                )
    return rows


_EVENTS_SCHEMA: dict[str, pl.DataType] = {
    "event_id": pl.String(),
    "gene_id": pl.String(),
    "chrom": pl.String(),
    "strand": pl.String(),
    "event_type": pl.String(),
    "event_start": pl.Int64(),
    "event_end": pl.Int64(),
    "upstream_exon_start": pl.Int64(),
    "upstream_exon_end": pl.Int64(),
    "downstream_exon_start": pl.Int64(),
    "downstream_exon_end": pl.Int64(),
    "known_retained": pl.Boolean(),
    "status": pl.String(),
    "status_reason": pl.String(),
    "p_value": pl.Float64(),
    "adj_p_value": pl.Float64(),
    "z_score": pl.Float64(),
    "log2_fold_change": pl.Float64(),
    "mean_log2_expression": pl.Float64(),
    "statistic": pl.Float64(),
    "best_pseudocount_a": pl.Int64(),
    "ira_ratio_f1": pl.Float64(),
    "ira_ratio_f2": pl.Float64(),
    "irr_ratio_f1": pl.Float64(),
    "irr_ratio_f2": pl.Float64(),
    "irr_ratio_diff": pl.Float64(),
    "gene_std_error": pl.Float64(),
    "gene_norm_f1": pl.Float64(),
    "gene_norm_f2": pl.Float64(),
    "historical_threshold_crossed": pl.Boolean(),
    "inference_qualification": pl.String(),
    "scientifically_qualified_significant": pl.Boolean(),
}

_EVENTS_REQUIRED_NON_NULL: tuple[str, ...] = (
    "event_id",
    "gene_id",
    "chrom",
    "strand",
    "event_type",
    "event_start",
    "event_end",
    "known_retained",
    "status",
    "status_reason",
    "historical_threshold_crossed",
    "inference_qualification",
)

_EVENTS_FLOAT_COLUMNS: tuple[str, ...] = (
    "p_value",
    "adj_p_value",
    "z_score",
    "log2_fold_change",
    "mean_log2_expression",
    "statistic",
    "ira_ratio_f1",
    "ira_ratio_f2",
    "irr_ratio_f1",
    "irr_ratio_f2",
    "irr_ratio_diff",
    "gene_std_error",
    "gene_norm_f1",
    "gene_norm_f2",
)

_EXONS_SCHEMA: dict[str, pl.DataType] = {
    "gene_id": pl.String(),
    "transcript_id": pl.String(),
    "chrom": pl.String(),
    "strand": pl.String(),
    "exon_start": pl.Int64(),
    "exon_end": pl.Int64(),
    "exon_index": pl.Int64(),
}

_COVERAGE_SCHEMA: dict[str, pl.DataType] = {
    "gene_id": pl.String(),
    "chrom": pl.String(),
    "sample_id": pl.String(),
    "condition_id": pl.String(),
    "condition_label": pl.String(),
    "pos_start": pl.Int64(),
    "pos_end": pl.Int64(),
    "depth": pl.Int64(),
}

_JUNCTIONS_SCHEMA: dict[str, pl.DataType] = {
    "gene_id": pl.String(),
    "chrom": pl.String(),
    "sample_id": pl.String(),
    "condition_id": pl.String(),
    "condition_label": pl.String(),
    "junction_start": pl.Int64(),
    "junction_end": pl.Int64(),
    "count": pl.Int64(),
}


def _build_dataframe(rows: list[dict[str, object]], schema: dict[str, pl.DataType]) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=schema) if rows else pl.DataFrame(schema=schema)


def _write_parquet_table(
    frame: pl.DataFrame,
    target_path: Path,
    *,
    artifact_dir: Path,
) -> TableArtifactRef:
    safe_write_parquet(frame, target_path, base_dir=artifact_dir)
    return TableArtifactRef(
        filename=target_path.name,
        sha256=compute_file_sha256(target_path),
        row_count=frame.height,
    )


def _bind_factor_samples(
    *,
    factor_id: ConditionId,
    condition_label: str,
    config_paths: Sequence[Path],
    preflight_samples: Sequence[SampleBamPreflight],
    preflight_norms: Sequence[float],
) -> list[_BoundSampleSource]:
    """Bind ordered config BAM paths to preflight identities while preserving indexed access.

    Separates canonical target identity (``Path.resolve()``) from the operational
    alignment path validated during preflight so staged symlink BAMs with adjacent
    ``.bai`` indexes retain indexed access during coverage/junction extraction.
    Verifies sample counts, factor assignment, replicate ordering, operational entry
    identity (preventing alias bypass), canonical target identity, and live on-disk
    SHA-256 correspondence against preflight metadata. Assumes input BAM files and
    indexes remain stable on disk between preflight validation and artifact emission;
    does not claim to authenticate externally fabricated in-memory gene records.
    """
    if len(config_paths) != len(preflight_samples) or len(config_paths) != len(preflight_norms):
        raise ValueError(
            f"Sample count mismatch for {factor_id}: config declares {len(config_paths)} BAM(s), "
            f"preflight declares {len(preflight_samples)} sample(s) and "
            f"{len(preflight_norms)} norm factor(s)."
        )
    bound: list[_BoundSampleSource] = []
    for rep_idx, (cfg_path, sample, norm) in enumerate(
        zip(config_paths, preflight_samples, preflight_norms, strict=True), start=1
    ):
        cfg_op = Path(os.path.abspath(cfg_path))
        pre_op = Path(os.path.abspath(sample.path))
        cfg_entry = _operational_entry_identity(cfg_op)
        pre_entry = _operational_entry_identity(pre_op)
        cfg_canonical = cfg_op.resolve()
        pre_canonical = pre_op.resolve()
        if cfg_canonical != pre_canonical:
            raise ValueError(
                f"Sample identity mismatch for {factor_id}_rep{rep_idx}: config target "
                f"'{cfg_canonical}' does not match preflight target '{pre_canonical}'."
            )
        if cfg_entry != pre_entry:
            raise ValueError(
                f"Sample operational path mismatch for {factor_id}_rep{rep_idx}: config path "
                f"'{cfg_entry}' does not match preflight path '{pre_entry}' "
                "(path aliases cannot substitute for validated indexed BAM inputs)."
            )
        if not cfg_op.is_file():
            raise ValueError(f"Sample BAM missing for {factor_id}_rep{rep_idx}: '{cfg_op}'.")
        observed_sha = compute_file_sha256(cfg_op)
        if observed_sha != sample.sha256:
            raise ValueError(
                f"Sample SHA-256 fingerprint mismatch for {factor_id}_rep{rep_idx} "
                f"('{cfg_op}'): observed '{observed_sha}' != preflight '{sample.sha256}'."
            )
        bound.append(
            _BoundSampleSource(
                provenance=SampleProvenance(
                    sample_id=f"{factor_id}_rep{rep_idx}",
                    condition_id=factor_id,
                    condition_label=condition_label,
                    replicate_index=rep_idx,
                    bam_path=str(pre_entry),
                    bam_sha256=sample.sha256,
                    mapped_reads=sample.mapped_reads,
                    library_norm_factor=norm,
                ),
                operational_path=pre_op,
                canonical_path=pre_canonical,
            )
        )
    return bound


def _build_sample_provenance(
    config: IDiffIRRunConfig,
    preflight: BamPreflightSummary,
) -> list[_BoundSampleSource]:
    f1 = _bind_factor_samples(
        factor_id="factor1",
        condition_label=config.factorlabels[0],
        config_paths=config.factor1bamfiles,
        preflight_samples=preflight.factor1_samples,
        preflight_norms=preflight.factor1_norm_factors,
    )
    f2 = _bind_factor_samples(
        factor_id="factor2",
        condition_label=config.factorlabels[1],
        config_paths=config.factor2bamfiles,
        preflight_samples=preflight.factor2_samples,
        preflight_norms=preflight.factor2_norm_factors,
    )
    return [*f1, *f2]


_BUNDLE_FILENAMES: tuple[str, ...] = (
    "events.parquet",
    "exons.parquet",
    "coverage.parquet",
    "junctions.parquet",
    "manifest.json",
)


def _snapshot_existing_bundle(artifact_dir: Path, backup_dir: Path) -> set[str]:
    """Snapshot any existing bundle members into ``backup_dir`` prior to commit."""
    backed_up: set[str] = set()
    for name in _BUNDLE_FILENAMES:
        live_path = artifact_dir / name
        if not live_path.exists():
            continue
        backup_path = backup_dir / name
        try:
            os.link(live_path, backup_path)
        except OSError:
            shutil.copy2(live_path, backup_path)
        backed_up.add(name)
    return backed_up


class BundleRecoveryError(RuntimeError):
    """Raised when bundle commit fails AND rollback cannot restore all prior artifacts.

    Preserves ``retained_backup_dir`` (and ``retained_stage_dir`` when available)
    on disk so recovery material is never deleted during an incomplete rollback.
    """

    def __init__(
        self,
        message: str,
        *,
        artifact_dir: Path,
        retained_backup_dir: Path,
        retained_stage_dir: Path | None,
        unrestored_files: tuple[str, ...],
        rollback_errors: Mapping[str, str],
        original_error: BaseException,
    ) -> None:
        super().__init__(message)
        self.artifact_dir = artifact_dir
        self.retained_backup_dir = retained_backup_dir
        self.retained_stage_dir = retained_stage_dir
        self.unrestored_files = unrestored_files
        self.rollback_errors = dict(rollback_errors)
        self.original_error = original_error


def _commit_staged_bundle(artifact_dir: Path, stage_dir: Path) -> None:
    """Publish staged bundle files into ``artifact_dir`` with failure-preserving rollback.

    Each individual file replacement uses POSIX ``os.replace``. Ordinary commit
    failures roll back every already-replaced member from ``backup_dir`` and
    clean up temporary directories. If rollback itself fails on any member, all
    remaining files are still attempted, ``backup_dir`` is retained intact on
    disk, and :class:`BundleRecoveryError` is raised with the retained location.
    """
    backup_dir = Path(tempfile.mkdtemp(prefix=".bundle_backup_", dir=artifact_dir))
    backed_up: set[str] = set()
    committed: list[str] = []
    preserve_backup = False
    try:
        backed_up = _snapshot_existing_bundle(artifact_dir, backup_dir)
        for name in _BUNDLE_FILENAMES:
            dest = artifact_dir / name
            if dest.is_symlink():
                raise ValueError(f"Refusing to overwrite symlink destination: '{dest}'.")
            os.replace(stage_dir / name, dest)
            committed.append(name)
    except BaseException as commit_exc:
        unrestored: list[str] = []
        rollback_errors: dict[str, str] = {}
        for name in reversed(committed):
            dest = artifact_dir / name
            try:
                if name in backed_up:
                    os.replace(backup_dir / name, dest)
                else:
                    dest.unlink(missing_ok=True)
            except BaseException as rb_exc:
                unrestored.append(name)
                rollback_errors[name] = f"{type(rb_exc).__name__}: {rb_exc}"
        if unrestored:
            preserve_backup = True
            raise BundleRecoveryError(
                f"Bundle publication failed ({type(commit_exc).__name__}: {commit_exc}) and "
                f"rollback failed for {unrestored}. Recovery backup retained at '{backup_dir}' "
                f"(staged artifacts at '{stage_dir}').",
                artifact_dir=artifact_dir,
                retained_backup_dir=backup_dir,
                retained_stage_dir=stage_dir,
                unrestored_files=tuple(unrestored),
                rollback_errors=rollback_errors,
                original_error=commit_exc,
            ) from commit_exc
        raise
    finally:
        if not preserve_backup:
            shutil.rmtree(backup_dir, ignore_errors=True)


def write_result_artifacts(
    *,
    catalog: AnnotationCatalog,
    gene_records: Sequence[IntronModel],
    config: IDiffIRRunConfig,
    preflight: BamPreflightSummary,
    artifact_dir: Path,
    execution_status: ExecutionStatus | None = None,
    inference_failure_reason: str | None = None,
) -> Path:
    """Stage, validate, and publish versioned Parquet tables and ``manifest.json``.

    All four Parquet tables and the manifest are staged into a private sibling
    directory inside ``artifact_dir`` and validated via
    :func:`_validate_bundle_semantics` (shared with :func:`load_result_bundle`)
    before any previously published artifact is replaced.
    """
    if artifact_dir.is_symlink():
        raise ValueError(f"Refusing to write artifacts into symlink directory: '{artifact_dir}'.")
    artifact_dir.mkdir(parents=True, exist_ok=True)
    for filename in _BUNDLE_FILENAMES:
        ensure_safe_output_target(artifact_dir / filename, base_dir=artifact_dir)

    a_vals = list(range(config.krange[0], config.krange[1] + 1))
    bound_samples = _build_sample_provenance(config, preflight)
    samples = [item.provenance for item in bound_samples]

    if config.event == EventType.SE:
        se_records = [rec for rec in gene_records if isinstance(rec, ExonModel)]
        event_rows = _build_se_event_rows(se_records, a_vals, config.fdrlevel)
    else:
        event_rows = _build_ir_event_rows(gene_records, a_vals, config.fdrlevel)

    exon_rows = _build_exon_rows(catalog)
    cov_rows, jct_rows = _collect_coverage_and_junction_rows(
        gene_records, config, preflight.valid_chroms, bound_samples, preflight.contig_lengths
    )

    events_df = _build_dataframe(event_rows, _EVENTS_SCHEMA)
    exons_df = _build_dataframe(exon_rows, _EXONS_SCHEMA)
    cov_df = _build_dataframe(cov_rows, _COVERAGE_SCHEMA)
    jct_df = _build_dataframe(jct_rows, _JUNCTIONS_SCHEMA)

    tested_count = sum(1 for row in event_rows if row["status"] == EventStatus.TESTED.value)
    untested_count = sum(1 for row in event_rows if row["status"] == EventStatus.UNTESTED.value)
    unassessable_count = sum(
        1 for row in event_rows if row["status"] == EventStatus.UNASSESSABLE.value
    )
    crossed_count = sum(1 for row in event_rows if bool(row["historical_threshold_crossed"]))

    resolved_assembly, assembly_source = reconcile_assembly_declaration(
        caller_assembly=config.reference_assembly,
        header_assembly=preflight.header_assembly,
    )

    stage_dir = Path(tempfile.mkdtemp(prefix=".bundle_stage_", dir=artifact_dir))
    preserve_stage = False
    try:
        events_ref = _write_parquet_table(
            events_df, stage_dir / "events.parquet", artifact_dir=stage_dir
        )
        exons_ref = _write_parquet_table(
            exons_df, stage_dir / "exons.parquet", artifact_dir=stage_dir
        )
        cov_ref = _write_parquet_table(
            cov_df, stage_dir / "coverage.parquet", artifact_dir=stage_dir
        )
        jct_ref = _write_parquet_table(
            jct_df, stage_dir / "junctions.parquet", artifact_dir=stage_dir
        )

        has_degenerate_null = any(
            row["inference_qualification"]
            == InferenceQualificationState.UNDEFINED_DEGENERATE_NULL.value
            for row in event_rows
        )
        resolved_exec_status = execution_status or (
            ExecutionStatus.UNDEFINED_INFERENCE
            if has_degenerate_null
            else (
                ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION
                if config.inference_mode == InferenceMode.HISTORICAL_REPRODUCTION
                else ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY
            )
        )
        manifest_qual = (
            InferenceQualificationState.UNDEFINED_DEGENERATE_NULL
            if resolved_exec_status == ExecutionStatus.UNDEFINED_INFERENCE
            else InferenceQualificationState.UNQUALIFIED_HISTORICAL_EXPLORATORY
        )
        resolved_failure_reason = inference_failure_reason
        if (
            resolved_exec_status == ExecutionStatus.UNDEFINED_INFERENCE
            and execution_status is None
            and resolved_failure_reason is None
            and has_degenerate_null
        ):
            resolved_failure_reason = (
                "degenerate_zero_variance_null: zero-variance historical statistic "
                "population prevented Z-score standardization."
            )
        manifest = ResultArtifactManifest(
            schema_version=ARTIFACT_SCHEMA_VERSION,
            estimator_version=ESTIMATOR_VERSION,
            inference_mode=config.inference_mode,
            inference_qualification=manifest_qual,
            execution_status=resolved_exec_status,
            inference_failure_reason=resolved_failure_reason,
            qualified_significance_available=False,
            estimator_limitations=ESTIMATOR_LIMITATIONS,
            idiffir_version=iDiffIR.__version__,
            python_version=platform.python_version(),
            created_at_utc=datetime.now(UTC).isoformat(),
            event_type=config.event,
            coordinate_system=CoordinateSystem.ONE_BASED_CLOSED,
            reference=ReferenceIdentity(
                assembly=resolved_assembly,
                assembly_source=assembly_source,
                contigs=dict(sorted(preflight.contig_lengths.items())),
                contig_metadata=dict(sorted(preflight.contig_metadata.items())),
                contig_length_source="bam_header",
                identity_evidence=preflight.identity_evidence,
                sequence_source_path=None,
                sequence_sha256=None,
            ),
            annotation_path=str(config.genemodel),
            annotation_sha256=catalog.source_sha256 or compute_file_sha256(config.genemodel),
            annotation_extents=dict(sorted(catalog.observed_contig_extents.items())),
            samples=tuple(samples),
            parameters=RunParametersSnapshot(
                factorlabels=config.factorlabels,
                krange=config.krange,
                coverage=config.coverage,
                dexp_thresh=config.dexp_thresh,
                procs=config.procs,
                fdrlevel=config.fdrlevel,
                mult_test=config.mult_test,
                event=config.event,
            ),
            population=PopulationSummary(
                total_events=len(event_rows),
                tested=tested_count,
                untested=untested_count,
                unassessable=unassessable_count,
                historical_threshold_crossed=crossed_count,
                scientifically_qualified_significant=0,
            ),
            events_table=events_ref,
            exons_table=exons_ref,
            coverage_table=cov_ref,
            junctions_table=jct_ref,
        )
        _validate_bundle_semantics(manifest, events_df, exons_df, cov_df, jct_df)
        safe_write_text(
            stage_dir / "manifest.json",
            manifest.model_dump_json(indent=2) + "\n",
            base_dir=stage_dir,
        )
        try:
            _commit_staged_bundle(artifact_dir, stage_dir)
        except BundleRecoveryError:
            preserve_stage = True
            raise
    finally:
        if not preserve_stage:
            shutil.rmtree(stage_dir, ignore_errors=True)
    return artifact_dir / "manifest.json"


def _load_and_check_table(
    artifact_dir: Path,
    ref: TableArtifactRef,
    expected_schema: dict[str, pl.DataType],
    *,
    table_label: str,
    verify_hashes: bool,
) -> pl.DataFrame:
    table_path = resolve_contained_artifact_path(artifact_dir, ref.filename)
    if verify_hashes:
        actual_sha = compute_file_sha256(table_path)
        if actual_sha != ref.sha256:
            raise ValueError(
                f"Artifact SHA-256 mismatch for '{table_path}': "
                f"expected {ref.sha256}, observed {actual_sha}."
            )
    frame = pl.read_parquet(table_path)
    if frame.height != ref.row_count:
        raise ValueError(
            f"Artifact row_count mismatch for {table_label} ('{ref.filename}'): "
            f"manifest declares {ref.row_count}, observed {frame.height}."
        )
    actual_cols = list(frame.columns)
    expected_cols = list(expected_schema.keys())
    if actual_cols != expected_cols:
        raise ValueError(
            f"Schema column mismatch for {table_label}: "
            f"expected {expected_cols}, observed {actual_cols}."
        )
    for col, expected_dtype in expected_schema.items():
        if frame.schema[col] != expected_dtype:
            raise ValueError(
                f"Schema dtype mismatch for {table_label}.{col}: "
                f"expected {expected_dtype}, observed {frame.schema[col]}."
            )
    return frame


def _assert_non_null_columns(
    frame: pl.DataFrame,
    columns: Sequence[str],
    *,
    table_label: str,
) -> None:
    if frame.height == 0:
        return
    for col in columns:
        if frame[col].null_count() > 0:
            raise ValueError(f"Null value(s) found in required column {table_label}.{col}.")


def _validate_interval_rows(
    frame: pl.DataFrame,
    *,
    table_label: str,
    start_col: str,
    end_col: str,
    contigs: dict[str, int],
    require_in_reference: bool,
) -> None:
    if frame.height == 0:
        return
    for row in frame.select(["chrom", start_col, end_col]).iter_rows():
        chrom, start_val, end_val = row
        if chrom is None or start_val is None or end_val is None:
            raise ValueError(f"Null coordinate or chrom in {table_label}.")
        chrom_s = str(chrom)
        s_i = int(start_val)
        e_i = int(end_val)
        if s_i < 1 or e_i < s_i:
            raise ValueError(
                f"Invalid 1-based closed interval [{s_i}, {e_i}] in {table_label} on '{chrom_s}'."
            )
        if chrom_s in contigs:
            if e_i > contigs[chrom_s]:
                raise ValueError(
                    f"Coordinate [{s_i}, {e_i}] in {table_label} exceeds reference contig "
                    f"'{chrom_s}' length {contigs[chrom_s]}."
                )
        elif require_in_reference:
            raise ValueError(
                f"Table {table_label} references contig '{chrom_s}' absent from reference.contigs."
            )


def _validate_exons_table(
    contigs: dict[str, int],
    exons_df: pl.DataFrame,
) -> tuple[dict[str, str], dict[str, str]]:
    _assert_non_null_columns(exons_df, list(_EXONS_SCHEMA.keys()), table_label="exons")
    _validate_interval_rows(
        exons_df,
        table_label="exons",
        start_col="exon_start",
        end_col="exon_end",
        contigs=contigs,
        require_in_reference=False,
    )
    if exons_df.height > 0:
        unique_exons = exons_df.select(["gene_id", "transcript_id", "exon_index"]).n_unique()
        if unique_exons != exons_df.height:
            raise ValueError("Duplicate (gene_id, transcript_id, exon_index) key in exons table.")
        min_idx = exons_df["exon_index"].min()
        if min_idx is None or int(min_idx) < 1:  # type: ignore[arg-type]
            raise ValueError("exons.exon_index must be >= 1.")
        bad_exon_strands = set(exons_df["strand"].to_list()) - _VALID_STRANDS
        if bad_exon_strands:
            raise ValueError(f"Invalid strand values in exons table: {sorted(bad_exon_strands)}.")

    gene_chrom_map: dict[str, str] = {}
    for g_id, chrom in exons_df.select(["gene_id", "chrom"]).unique().iter_rows():
        g_s = str(g_id)
        c_s = str(chrom)
        if g_s in gene_chrom_map and gene_chrom_map[g_s] != c_s:
            raise ValueError(f"Gene '{g_s}' spans multiple chromosomes in exons table.")
        gene_chrom_map[g_s] = c_s

    gene_strand_map: dict[str, str] = {}
    for g_id, strand in exons_df.select(["gene_id", "strand"]).unique().iter_rows():
        g_s = str(g_id)
        st_s = str(strand)
        if g_s in gene_strand_map and gene_strand_map[g_s] != st_s:
            raise ValueError(f"Gene '{g_s}' has conflicting strands in exons table.")
        gene_strand_map[g_s] = st_s

    return gene_chrom_map, gene_strand_map


def _validate_event_numeric_domains(
    manifest: ResultArtifactManifest,
    events_df: pl.DataFrame,
) -> None:
    if events_df.height == 0:
        return
    for col in _EVENTS_FLOAT_COLUMNS:
        series = events_df[col].drop_nulls()
        if series.len() == 0:
            continue
        if bool(series.is_nan().any()) or bool(series.is_infinite().any()):
            raise ValueError(f"Non-finite (NaN/inf) value found in events.{col}.")

    for prob_col in ("p_value", "adj_p_value"):
        series = events_df[prob_col].drop_nulls()
        if series.len() == 0:
            continue
        min_v = float(series.min())  # type: ignore[arg-type]
        max_v = float(series.max())  # type: ignore[arg-type]
        if min_v < 0.0 or max_v > 1.0:
            raise ValueError(
                f"Probability column events.{prob_col} out of [0.0, 1.0] domain: "
                f"observed range [{min_v}, {max_v}]."
            )

    kmin, kmax = manifest.parameters.krange
    a_series = events_df["best_pseudocount_a"].drop_nulls()
    if a_series.len() > 0:
        min_a = int(a_series.min())  # type: ignore[arg-type]
        max_a = int(a_series.max())  # type: ignore[arg-type]
        if min_a < kmin or max_a > kmax:
            raise ValueError(
                f"events.best_pseudocount_a [{min_a}, {max_a}] outside declared krange "
                f"[{kmin}, {kmax}]."
            )


def _validate_flanking_exon_interval(
    *,
    start_val: object,
    end_val: object,
    label: str,
    event_id: str,
    chrom: str,
    event_start: int,
    event_end: int,
    contigs: dict[str, int],
    is_upstream: bool,
) -> None:
    if start_val is None and end_val is None:
        return
    if start_val is None or end_val is None:
        raise ValueError(
            f"Event '{event_id}' has partially null {label} coordinates ({start_val}, {end_val})."
        )
    s_i = int(start_val)  # type: ignore[call-overload]
    e_i = int(end_val)  # type: ignore[call-overload]
    if s_i < 1 or e_i < s_i:
        raise ValueError(
            f"Invalid 1-based closed {label} interval [{s_i}, {e_i}] for event '{event_id}' "
            f"on '{chrom}'."
        )
    if chrom in contigs and e_i > contigs[chrom]:
        raise ValueError(
            f"Coordinate [{s_i}, {e_i}] in events.{label} exceeds reference contig "
            f"'{chrom}' length {contigs[chrom]}."
        )
    if is_upstream and e_i >= event_start:
        raise ValueError(
            f"Event '{event_id}' {label} [{s_i}, {e_i}] must precede event_start={event_start}."
        )
    if not is_upstream and s_i <= event_end:
        raise ValueError(
            f"Event '{event_id}' {label} [{s_i}, {e_i}] must follow event_end={event_end}."
        )


def _validate_exons_and_events(
    manifest: ResultArtifactManifest,
    exons_df: pl.DataFrame,
    events_df: pl.DataFrame,
) -> dict[str, str]:
    contigs = manifest.reference.contigs
    gene_chrom_map, gene_strand_map = _validate_exons_table(contigs, exons_df)
    _assert_non_null_columns(events_df, _EVENTS_REQUIRED_NON_NULL, table_label="events")
    _validate_interval_rows(
        events_df,
        table_label="events",
        start_col="event_start",
        end_col="event_end",
        contigs=contigs,
        require_in_reference=False,
    )
    if events_df.height == 0:
        return gene_chrom_map

    if events_df["event_id"].n_unique() != events_df.height:
        raise ValueError("Duplicate event_id keys found in events table.")
    bad_event_strands = set(events_df["strand"].to_list()) - _VALID_STRANDS
    if bad_event_strands:
        raise ValueError(f"Invalid strand values in events table: {sorted(bad_event_strands)}.")

    expected_etype = manifest.event_type.value
    event_cols = [
        "event_id",
        "gene_id",
        "chrom",
        "strand",
        "event_type",
        "event_start",
        "event_end",
        "upstream_exon_start",
        "upstream_exon_end",
        "downstream_exon_start",
        "downstream_exon_end",
        "status",
    ]
    for row in events_df.select(event_cols).iter_rows():
        (
            ev_id,
            g_id,
            chrom,
            strand,
            etype,
            ev_start,
            ev_end,
            up_s,
            up_e,
            dn_s,
            dn_e,
            status,
        ) = row
        ev_s, g_s, c_s, st_s, et_s = str(ev_id), str(g_id), str(chrom), str(strand), str(etype)
        ev_start_i, ev_end_i = int(ev_start), int(ev_end)
        if et_s != expected_etype:
            raise ValueError(
                f"Event '{ev_s}' has event_type '{et_s}', expected '{expected_etype}'."
            )
        expected_id = f"{g_s}:{et_s}:{ev_start_i}-{ev_end_i}"
        valid_ids = {expected_id}
        if (
            et_s == EventType.SE.value
            and up_s is not None
            and up_e is not None
            and dn_s is not None
            and dn_e is not None
        ):
            valid_ids.add(f"{expected_id}:{int(up_s)}-{int(up_e)}:{int(dn_s)}-{int(dn_e)}")
        if ev_s not in valid_ids:
            raise ValueError(
                f"Event identity '{ev_s}' disagrees with declared "
                f"(gene_id='{g_s}', event_type='{et_s}', interval={ev_start_i}-{ev_end_i}); "
                f"expected '{expected_id}'."
            )
        if g_s not in gene_chrom_map or gene_chrom_map[g_s] != c_s:
            raise ValueError(f"Event gene reference ({g_s}, {c_s}) does not match exons table.")
        expected_strand = gene_strand_map[g_s]
        if st_s != expected_strand:
            raise ValueError(
                f"Event '{ev_s}' strand '{st_s}' disagrees with annotation strand "
                f"'{expected_strand}' for gene '{g_s}'."
            )
        _validate_flanking_exon_interval(
            start_val=up_s,
            end_val=up_e,
            label="upstream_exon",
            event_id=ev_s,
            chrom=c_s,
            event_start=ev_start_i,
            event_end=ev_end_i,
            contigs=contigs,
            is_upstream=True,
        )
        _validate_flanking_exon_interval(
            start_val=dn_s,
            end_val=dn_e,
            label="downstream_exon",
            event_id=ev_s,
            chrom=c_s,
            event_start=ev_start_i,
            event_end=ev_end_i,
            contigs=contigs,
            is_upstream=False,
        )
        if c_s not in contigs and str(status) == EventStatus.TESTED.value:
            raise ValueError(
                f"Tested event for gene '{g_s}' references contig '{c_s}' missing from reference."
            )

    _validate_event_numeric_domains(manifest, events_df)
    return gene_chrom_map


def _validate_tested_row_qualification(
    manifest: ResultArtifactManifest,
    ev_id: str,
    reason_s: str,
    qual_s: str,
) -> None:
    if manifest.execution_status == ExecutionStatus.UNDEFINED_INFERENCE:
        raise ValueError(
            f"Tested event '{ev_id}' is forbidden under execution_status='undefined_inference'."
        )
    if reason_s not in _TESTED_REASONS:
        raise ValueError(
            f"Tested event '{ev_id}' has invalid status_reason='{reason_s}'; "
            f"expected one of {sorted(_TESTED_REASONS)}."
        )
    if qual_s != InferenceQualificationState.UNQUALIFIED_HISTORICAL_EXPLORATORY.value:
        raise ValueError(
            f"Tested historical event '{ev_id}' has unexpected qualification '{qual_s}'."
        )


def _validate_unassessable_row_qualification(
    manifest: ResultArtifactManifest,
    ev_id: str,
    reason_s: str,
    qual_s: str,
) -> None:
    if reason_s not in _UNASSESSABLE_REASONS:
        raise ValueError(
            f"Unassessable event '{ev_id}' has invalid status_reason='{reason_s}'; "
            f"expected one of {sorted(_UNASSESSABLE_REASONS)}."
        )
    if reason_s == "degenerate_zero_variance_null":
        if qual_s != InferenceQualificationState.UNDEFINED_DEGENERATE_NULL.value:
            raise ValueError(
                f"Degenerate-null event '{ev_id}' must declare "
                "inference_qualification='undefined_degenerate_null'."
            )
        if manifest.execution_status != ExecutionStatus.UNDEFINED_INFERENCE:
            raise ValueError(
                f"Degenerate-null event '{ev_id}' is incompatible with "
                f"execution_status='{manifest.execution_status.value}'."
            )
        return
    if qual_s != InferenceQualificationState.UNASSESSABLE.value:
        raise ValueError(
            f"Non-degenerate unassessable event '{ev_id}' (reason='{reason_s}') must declare "
            f"inference_qualification='unassessable', got '{qual_s}'."
        )


def _validate_event_qualification_row(
    *,
    manifest: ResultArtifactManifest,
    ev_id: str,
    status_s: str,
    reason_s: str,
    qual_s: str,
    qual_sig: object,
    valid_quals: set[str],
) -> None:
    if qual_s not in valid_quals:
        raise ValueError(f"Invalid inference_qualification '{qual_s}' for event '{ev_id}'.")
    if not manifest.qualified_significance_available:
        if qual_sig is not None:
            raise ValueError(
                f"Event '{ev_id}' declares scientifically_qualified_significant={qual_sig!r} "
                "while qualified_significance_available is False (must be null)."
            )
        if qual_s == InferenceQualificationState.SCIENTIFICALLY_QUALIFIED.value:
            raise ValueError(
                f"Event '{ev_id}' cannot claim 'scientifically_qualified' "
                "while qualified_significance_available is False."
            )
    if status_s == EventStatus.TESTED.value:
        _validate_tested_row_qualification(manifest, ev_id, reason_s, qual_s)
    elif status_s == EventStatus.UNTESTED.value:
        if reason_s not in _UNTESTED_REASONS:
            raise ValueError(
                f"Untested event '{ev_id}' has invalid status_reason='{reason_s}'; "
                f"expected one of {sorted(_UNTESTED_REASONS)}."
            )
        if qual_s != InferenceQualificationState.UNASSESSABLE.value:
            raise ValueError(
                f"Untested event '{ev_id}' must declare inference_qualification='unassessable', "
                f"got '{qual_s}'."
            )
    else:
        _validate_unassessable_row_qualification(manifest, ev_id, reason_s, qual_s)


def _validate_non_tested_stat_fields(
    *,
    ev_id: str,
    status_label: str,
    hist_crossed: bool,
    stat_values: tuple[object, ...],
) -> None:
    if hist_crossed:
        raise ValueError(f"{status_label} event row cannot have historical_threshold_crossed=True.")
    if any(v is not None for v in stat_values):
        raise ValueError(
            f"{status_label} event '{ev_id}' must have null p_value, adj_p_value, z_score, "
            "and best_pseudocount_a."
        )


def _validate_degenerate_null_population(
    manifest: ResultArtifactManifest,
    degenerate_null: int,
) -> None:
    if manifest.execution_status == ExecutionStatus.UNDEFINED_INFERENCE:
        if degenerate_null < 1:
            raise ValueError(
                "Manifest execution_status='undefined_inference' requires at least one event "
                "with inference_qualification='undefined_degenerate_null'."
            )
        return
    if degenerate_null > 0:
        raise ValueError(
            f"Completed execution_status='{manifest.execution_status.value}' cannot contain "
            f"{degenerate_null} event(s) with inference_qualification='undefined_degenerate_null'."
        )


def _validate_population_consistency(
    manifest: ResultArtifactManifest,
    events_df: pl.DataFrame,
) -> None:
    valid_statuses = {status.value for status in EventStatus}
    valid_quals = {state.value for state in InferenceQualificationState}
    tested = untested = unassessable = crossed = degenerate_null = 0
    fdr_level = manifest.parameters.fdrlevel
    cols = [
        "event_id",
        "status",
        "status_reason",
        "historical_threshold_crossed",
        "inference_qualification",
        "scientifically_qualified_significant",
        "p_value",
        "adj_p_value",
        "z_score",
        "log2_fold_change",
        "mean_log2_expression",
        "statistic",
        "best_pseudocount_a",
    ]
    for row in events_df.select(cols).iter_rows():
        (
            ev_id,
            status_raw,
            reason_raw,
            hist_crossed,
            qual_raw,
            qual_sig,
            p_val,
            adj_val,
            z_val,
            fc_val,
            exp_val,
            stat_val,
            best_a,
        ) = row
        ev_s, status_s, reason_s, qual_s = (
            str(ev_id),
            str(status_raw),
            str(reason_raw),
            str(qual_raw),
        )
        if status_s not in valid_statuses:
            raise ValueError(f"Invalid event status '{status_s}' in events table.")
        _validate_event_qualification_row(
            manifest=manifest,
            ev_id=ev_s,
            status_s=status_s,
            reason_s=reason_s,
            qual_s=qual_s,
            qual_sig=qual_sig,
            valid_quals=valid_quals,
        )
        crossed_flag = bool(hist_crossed)
        if status_s == EventStatus.TESTED.value:
            tested += 1
            if any(v is None for v in (p_val, adj_val, z_val, fc_val, exp_val, stat_val, best_a)):
                raise ValueError(
                    f"Tested event '{ev_s}' is missing required statistical measurements."
                )
            if crossed_flag != (float(adj_val) < fdr_level):
                raise ValueError(
                    f"Tested event '{ev_s}' historical_threshold_crossed={crossed_flag} "
                    f"contradicts adj_p_value={adj_val} < fdrlevel={fdr_level}."
                )
        elif status_s == EventStatus.UNTESTED.value:
            untested += 1
            _validate_non_tested_stat_fields(
                ev_id=ev_s,
                status_label="Untested",
                hist_crossed=crossed_flag,
                stat_values=(p_val, adj_val, z_val, best_a),
            )
        else:
            unassessable += 1
            _validate_non_tested_stat_fields(
                ev_id=ev_s,
                status_label="Unassessable",
                hist_crossed=crossed_flag,
                stat_values=(p_val, adj_val, z_val, best_a),
            )
            if qual_s == InferenceQualificationState.UNDEFINED_DEGENERATE_NULL.value:
                degenerate_null += 1
        if crossed_flag:
            crossed += 1

    _validate_degenerate_null_population(manifest, degenerate_null)

    pop = manifest.population
    observed = (events_df.height, tested, untested, unassessable, crossed)
    declared = (
        pop.total_events,
        pop.tested,
        pop.untested,
        pop.unassessable,
        pop.historical_threshold_crossed,
    )
    if observed != declared:
        raise ValueError(
            "Population summary mismatch: manifest declares (total, tested, untested, "
            f"unassessable, historical_threshold_crossed)={declared}, observed={observed}."
        )


def _validate_sample_foreign_keys(
    frame: pl.DataFrame,
    *,
    table_label: str,
    value_col: str,
    min_allowed: int,
    sample_lookup: Mapping[str, tuple[str, str]],
    gene_chrom_map: dict[str, str],
) -> None:
    if frame.height == 0:
        return
    min_val = frame[value_col].min()
    if min_val is None or int(min_val) < min_allowed:  # type: ignore[arg-type]
        raise ValueError(f"Invalid {value_col} (< {min_allowed}) found in {table_label} table.")
    cols = ["gene_id", "chrom", "sample_id", "condition_id", "condition_label"]
    for g_id, chrom, s_id, c_id, c_lbl in frame.select(cols).unique().iter_rows():
        s_key = str(s_id)
        if s_key not in sample_lookup:
            raise ValueError(f"{table_label} table references undeclared sample_id '{s_key}'.")
        if sample_lookup[s_key] != (str(c_id), str(c_lbl)):
            raise ValueError(
                f"{table_label} sample '{s_key}' condition metadata ({c_id}, {c_lbl}) "
                f"conflicts with manifest {sample_lookup[s_key]}."
            )
        if gene_chrom_map.get(str(g_id)) != str(chrom):
            raise ValueError(f"{table_label} gene reference ({g_id}, {chrom}) missing from exons.")


def _validate_coverage_intervals(coverage_df: pl.DataFrame) -> None:
    if coverage_df.height == 0:
        return
    key_cols = ["gene_id", "chrom", "sample_id", "pos_start", "pos_end"]
    if coverage_df.select(key_cols).n_unique() != coverage_df.height:
        raise ValueError("Duplicate coverage interval keys found in coverage table.")
    ordered = coverage_df.select(key_cols).sort(key_cols)
    prev_group: tuple[str, str, str] | None = None
    prev_end = -1
    for g_id, chrom, s_id, pos_start, pos_end in ordered.iter_rows():
        group = (str(g_id), str(chrom), str(s_id))
        s_i = int(pos_start)
        e_i = int(pos_end)
        if group == prev_group and s_i <= prev_end:
            raise ValueError(
                f"Overlapping coverage intervals for {group}: previous end {prev_end} "
                f">= next start {s_i}."
            )
        prev_group = group
        prev_end = e_i


def _validate_sample_tables(
    manifest: ResultArtifactManifest,
    coverage_df: pl.DataFrame,
    junctions_df: pl.DataFrame,
    gene_chrom_map: dict[str, str],
) -> None:
    _assert_non_null_columns(coverage_df, list(_COVERAGE_SCHEMA.keys()), table_label="coverage")
    _assert_non_null_columns(junctions_df, list(_JUNCTIONS_SCHEMA.keys()), table_label="junctions")
    contigs = manifest.reference.contigs
    _validate_interval_rows(
        coverage_df,
        table_label="coverage",
        start_col="pos_start",
        end_col="pos_end",
        contigs=contigs,
        require_in_reference=True,
    )
    _validate_interval_rows(
        junctions_df,
        table_label="junctions",
        start_col="junction_start",
        end_col="junction_end",
        contigs=contigs,
        require_in_reference=True,
    )
    _validate_coverage_intervals(coverage_df)
    if junctions_df.height > 0:
        jct_keys = ["gene_id", "chrom", "sample_id", "junction_start", "junction_end"]
        if junctions_df.select(jct_keys).n_unique() != junctions_df.height:
            raise ValueError(
                "Duplicate junction evidence keys (gene_id, chrom, sample_id, "
                "junction_start, junction_end) found in junctions table."
            )
    sample_lookup = {s.sample_id: (s.condition_id, s.condition_label) for s in manifest.samples}
    _validate_sample_foreign_keys(
        coverage_df,
        table_label="Coverage",
        value_col="depth",
        min_allowed=0,
        sample_lookup=sample_lookup,
        gene_chrom_map=gene_chrom_map,
    )
    _validate_sample_foreign_keys(
        junctions_df,
        table_label="Junctions",
        value_col="count",
        min_allowed=1,
        sample_lookup=sample_lookup,
        gene_chrom_map=gene_chrom_map,
    )


def _validate_bundle_semantics(
    manifest: ResultArtifactManifest,
    events_df: pl.DataFrame,
    exons_df: pl.DataFrame,
    coverage_df: pl.DataFrame,
    junctions_df: pl.DataFrame,
) -> None:
    """Enforce the complete versioned scientific artifact contract on writer and reader paths."""
    gene_chrom_map = _validate_exons_and_events(manifest, exons_df, events_df)
    _validate_population_consistency(manifest, events_df)
    _validate_sample_tables(manifest, coverage_df, junctions_df, gene_chrom_map)


def load_result_bundle(
    manifest_path: Path | str,
    *,
    verify_hashes: bool = True,
) -> LoadedResultBundle:
    """Load and rigorously validate a result-artifact bundle (containment + semantics).

    Disabling ``verify_hashes`` skips only SHA-256 verification; path containment,
    row-count agreement, schema checks, non-null requirements, probability and
    finiteness domains, coordinate invariants, unique keys, interval consistency,
    cross-table referential integrity, and population consistency are ALWAYS enforced.
    """
    resolved = Path(manifest_path)
    if resolved.is_symlink():
        raise ValueError(f"Refusing symlink manifest path: '{resolved}'.")
    if not resolved.is_file():
        raise FileNotFoundError(f"Result manifest not found: {resolved}")

    manifest = ResultArtifactManifest.model_validate_json(resolved.read_text(encoding="utf-8"))
    base_dir = resolved.parent

    events_df = _load_and_check_table(
        base_dir,
        manifest.events_table,
        _EVENTS_SCHEMA,
        table_label="events",
        verify_hashes=verify_hashes,
    )
    exons_df = _load_and_check_table(
        base_dir,
        manifest.exons_table,
        _EXONS_SCHEMA,
        table_label="exons",
        verify_hashes=verify_hashes,
    )
    coverage_df = _load_and_check_table(
        base_dir,
        manifest.coverage_table,
        _COVERAGE_SCHEMA,
        table_label="coverage",
        verify_hashes=verify_hashes,
    )
    junctions_df = _load_and_check_table(
        base_dir,
        manifest.junctions_table,
        _JUNCTIONS_SCHEMA,
        table_label="junctions",
        verify_hashes=verify_hashes,
    )

    _validate_bundle_semantics(manifest, events_df, exons_df, coverage_df, junctions_df)

    return LoadedResultBundle(
        manifest=manifest,
        events=events_df,
        exons=exons_df,
        coverage=coverage_df,
        junctions=junctions_df,
    )


def load_result_manifest(
    manifest_path: Path | str,
    *,
    verify_hashes: bool = True,
) -> ResultArtifactManifest:
    """Load and fully validate a result-artifact manifest and its referenced Parquet tables."""
    return load_result_bundle(manifest_path, verify_hashes=verify_hashes).manifest
