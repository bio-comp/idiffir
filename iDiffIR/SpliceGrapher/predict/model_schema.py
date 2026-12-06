"""Pydantic v2 schema models for PyML -> scikit-learn classifier migration artifacts."""

from __future__ import annotations

import math
from collections.abc import Mapping
from enum import StrEnum
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

SCHEMA_VERSION: Literal["1"] = "1"


class ClassifierTask(StrEnum):
    """Supported task types for migrated classifier artifacts."""

    SITE_ACCEPTOR = "site_acceptor"
    SITE_DONOR = "site_donor"
    GAP = "gap"


class ArtifactFormat(StrEnum):
    """Supported serialization formats for migrated classifier assets."""

    JOBLIB = "joblib"
    SKOPS = "skops"


class FeatureMapping(BaseModel):
    """Maps one legacy feature name to the new extractor output name."""

    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)

    legacy_name: str = Field(min_length=1)
    sklearn_name: str = Field(min_length=1)
    notes: str = ""

    def to_dict(self) -> dict[str, str]:
        """Serialize this feature mapping to a JSON-compatible dictionary."""
        return {
            "legacy_name": self.legacy_name,
            "sklearn_name": self.sklearn_name,
            "notes": self.notes,
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, object]) -> FeatureMapping:
        """Validate and construct a feature mapping from a mapping payload."""
        if not isinstance(value, Mapping):
            raise ValueError(f"Expected mapping for FeatureMapping, got {type(value).__name__}")
        return cls.model_validate(dict(value))


class ModelMetadata(BaseModel):
    """Validated metadata stored alongside migrated model artifacts."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    classifier_task: ClassifierTask
    artifact_format: ArtifactFormat
    artifact_path: str = Field(min_length=1)
    sklearn_version: str = Field(min_length=1)
    feature_extractor: str = Field(min_length=1)
    feature_mappings: tuple[FeatureMapping, ...] = ()
    threshold: float | None = None
    legacy_config_path: str | None = None
    legacy_svm_path: str | None = None
    schema_version: str = SCHEMA_VERSION

    @field_validator("schema_version", mode="before")
    @classmethod
    def _validate_schema_version(cls, value: object) -> str:
        if not isinstance(value, str):
            raise ValueError(f"Expected string 'schema_version', got {type(value).__name__}.")
        if value != SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported model schema version '{value}'; expected '{SCHEMA_VERSION}'."
            )
        return value

    @field_validator(
        "artifact_path",
        "sklearn_version",
        "feature_extractor",
        mode="before",
    )
    @classmethod
    def _require_strict_str(cls, value: object, info: object) -> str:
        field_name = getattr(info, "field_name", "field")
        if not isinstance(value, str):
            raise ValueError(f"Expected string for '{field_name}', got {type(value).__name__}")
        return value

    @field_validator("legacy_config_path", "legacy_svm_path", mode="before")
    @classmethod
    def _require_optional_strict_str(cls, value: object, info: object) -> str | None:
        if value is None:
            return None
        field_name = getattr(info, "field_name", "field")
        if not isinstance(value, str):
            raise ValueError(
                f"Expected string or None for '{field_name}', got {type(value).__name__}"
            )
        return value

    @field_validator("threshold", mode="before")
    @classmethod
    def _validate_threshold(cls, value: object) -> float | None:
        if value is None:
            return None
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(
                f"Expected finite int/float or None for 'threshold', got {type(value).__name__}"
            )
        numeric = float(value)
        if not math.isfinite(numeric):
            raise ValueError("'threshold' must be a finite number")
        return numeric

    @field_validator("feature_mappings", mode="before")
    @classmethod
    def _validate_feature_mappings(cls, value: object) -> tuple[object, ...]:
        if isinstance(value, (list, tuple)):
            return tuple(value)
        raise ValueError(f"Expected 'feature_mappings' to be a list, got {type(value).__name__}")

    def to_dict(self) -> dict[str, object]:
        """Serialize model metadata to a JSON-compatible dictionary."""
        return self.model_dump(mode="json")

    @classmethod
    def from_dict(cls, value: Mapping[str, object]) -> ModelMetadata:
        """Validate and build model metadata from a mapping payload."""
        if not isinstance(value, Mapping):
            raise ValueError(f"Expected mapping for ModelMetadata, got {type(value).__name__}")
        return cls.model_validate(dict(value))


def save_model_metadata(metadata: ModelMetadata, output_path: Path) -> None:
    """Persist validated model metadata using Pydantic native JSON serialization."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        metadata.model_dump_json(indent=2) + "\n",
        encoding="utf-8",
    )


def load_model_metadata(path: Path) -> ModelMetadata:
    """Load and validate model metadata directly from JSON using Pydantic."""
    return ModelMetadata.model_validate_json(path.read_text(encoding="utf-8"))
