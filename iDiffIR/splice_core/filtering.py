"""Modern sklearn/skops splice-site filtering primitives with strict trust boundaries."""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass
from enum import IntEnum, StrEnum
from pathlib import Path
from typing import Literal, Protocol, cast

import numpy as np
import numpy.typing as npt
import pysam
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

SCHEMA_VERSION: Literal["1"] = "1"

# Explicitly qualified against skops==0.13.0 and scikit-learn==1.8.0 for the
# CountVectorizer -> StandardScaler(with_mean=False) -> SVC Pipeline persisted
# by SpliceSiteSvmModel.save(). Any artifact declaring types outside this set
# is rejected before deserialization.
ALLOWED_SKOPS_TYPES: frozenset[str] = frozenset({"scipy.sparse._csr.csr_matrix"})


class SpliceSiteType(StrEnum):
    """Splice-site classes consumed by context extraction and classification."""

    DONOR = "donor"
    ACCEPTOR = "acceptor"


class SequenceSiteLabel(IntEnum):
    """Binary labels used for training splice-site SVM classifiers."""

    NEGATIVE = 0
    POSITIVE = 1


@dataclass(frozen=True)
class TrainableSequenceRecord:
    """One labeled sequence row for SVM training."""

    sequence: str
    label: SequenceSiteLabel


@dataclass(frozen=True)
class SequenceSiteContext:
    """Extracted sequence context around one genomic splice-site position."""

    chrom: str
    position: int
    strand: str
    site_type: SpliceSiteType
    exon_sequence: str
    intron_sequence: str
    model_sequence: str
    dimer: str


class SpliceSiteModelMetadata(BaseModel):
    """Validated Pydantic v2 metadata persisted with skops model artifacts."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    site_type: SpliceSiteType
    dimer: str = Field(min_length=2, max_length=2)
    exon_window: int = Field(ge=1)
    intron_window: int = Field(ge=2)
    threshold: float
    ngram_min: int = Field(ge=1)
    ngram_max: int = Field(ge=1)
    schema_version: str = SCHEMA_VERSION

    @field_validator("schema_version", mode="before")
    @classmethod
    def _validate_schema_version(cls, value: object) -> str:
        if not isinstance(value, str):
            raise ValueError(f"Expected string 'schema_version', got {type(value).__name__}")
        if value != SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported splice-site model schema version '{value}'; "
                f"expected '{SCHEMA_VERSION}'."
            )
        return value

    @field_validator("dimer", mode="before")
    @classmethod
    def _validate_dimer(cls, value: object) -> str:
        if not isinstance(value, str):
            raise ValueError(f"Expected string 'dimer', got {type(value).__name__}")
        return value.upper()

    @field_validator("exon_window", "intron_window", "ngram_min", "ngram_max", mode="before")
    @classmethod
    def _validate_strict_int(cls, value: object, info: object) -> int:
        field_name = getattr(info, "field_name", "field")
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(f"Expected integer '{field_name}', got {type(value).__name__}")
        return value

    @field_validator("threshold", mode="before")
    @classmethod
    def _validate_threshold(cls, value: object) -> float:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"Expected finite float 'threshold', got {type(value).__name__}")
        numeric = float(value)
        if not math.isfinite(numeric):
            raise ValueError("'threshold' must be finite")
        return numeric

    @model_validator(mode="after")
    def _validate_ngram_bounds(self) -> SpliceSiteModelMetadata:
        if self.ngram_min > self.ngram_max:
            raise ValueError("ngram_min must be <= ngram_max")
        return self

    def to_dict(self) -> dict[str, object]:
        """Serialize metadata to a JSON-compatible dictionary."""
        return self.model_dump(mode="json")

    @classmethod
    def from_dict(cls, payload: Mapping[str, object]) -> SpliceSiteModelMetadata:
        """Validate and parse metadata from a mapping payload."""
        if not isinstance(payload, Mapping):
            raise ValueError(
                f"Expected mapping for SpliceSiteModelMetadata, got {type(payload).__name__}"
            )
        return cls.model_validate(dict(payload))


class _SequenceModel(Protocol):
    """Minimal sklearn-like contract needed by this module."""

    def fit(self, sequences: list[str], labels: npt.NDArray[np.int64]) -> _SequenceModel:
        """Train the model on sequence strings."""

    def predict(self, sequences: list[str]) -> npt.NDArray[np.int64]:
        """Predict class labels for sequence strings."""

    def decision_function(self, sequences: list[str]) -> npt.NDArray[np.float64]:
        """Return decision-function scores for sequence strings."""


def _validate_loaded_pipeline(loaded: object) -> _SequenceModel:
    """Verify a deserialized skops object satisfies the expected sklearn Pipeline contract."""
    from sklearn.pipeline import Pipeline

    if not isinstance(loaded, Pipeline):
        raise ValueError(
            f"Loaded skops artifact must be an sklearn Pipeline, got {type(loaded).__name__}."
        )
    if not callable(getattr(loaded, "predict", None)) or not callable(
        getattr(loaded, "decision_function", None)
    ):
        raise ValueError("Loaded skops Pipeline does not implement predict/decision_function.")
    return cast(_SequenceModel, loaded)


class SpliceSiteSvmModel:
    """Securely persisted char-kmer SVM classifier for splice-site filtering."""

    def __init__(self, *, pipeline: _SequenceModel, metadata: SpliceSiteModelMetadata) -> None:
        """Store trained pipeline and model metadata."""
        self._pipeline = pipeline
        self.metadata = metadata

    @classmethod
    def train(
        cls,
        records: list[TrainableSequenceRecord],
        *,
        site_type: SpliceSiteType = SpliceSiteType.DONOR,
        dimer: str = "GT",
        exon_window: int = 8,
        intron_window: int = 15,
        threshold: float = 0.0,
        ngram_min: int = 1,
        ngram_max: int = 3,
        c_value: float = 1.0,
    ) -> SpliceSiteSvmModel:
        """Train one SVC model with explicit StandardScaler normalization."""
        if not records:
            raise ValueError("At least one training record is required.")

        from sklearn.feature_extraction.text import CountVectorizer
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import StandardScaler
        from sklearn.svm import SVC

        sequences = [record.sequence.upper() for record in records]
        labels = np.asarray([int(record.label) for record in records], dtype=np.int64)
        raw_pipeline = Pipeline(
            [
                (
                    "vectorizer",
                    CountVectorizer(
                        analyzer="char",
                        ngram_range=(ngram_min, ngram_max),
                        lowercase=False,
                    ),
                ),
                ("scaler", StandardScaler(with_mean=False)),
                ("svc", SVC(C=c_value, kernel="linear", class_weight="balanced")),
            ]
        )
        raw_pipeline.fit(sequences, labels)
        pipeline = _validate_loaded_pipeline(raw_pipeline)
        metadata = SpliceSiteModelMetadata(
            site_type=site_type,
            dimer=dimer.upper(),
            exon_window=exon_window,
            intron_window=intron_window,
            threshold=threshold,
            ngram_min=ngram_min,
            ngram_max=ngram_max,
        )
        return cls(pipeline=pipeline, metadata=metadata)

    def predict_labels(self, sequences: list[str]) -> npt.NDArray[np.int64]:
        """Predict integer class labels for sequence strings."""
        normalized_sequences = [sequence.upper() for sequence in sequences]
        return np.asarray(self._pipeline.predict(normalized_sequences), dtype=np.int64)

    def predict_scores(self, sequences: list[str]) -> npt.NDArray[np.float64]:
        """Predict decision-function scores for sequence strings."""
        scores = self._pipeline.decision_function([sequence.upper() for sequence in sequences])
        return np.atleast_1d(np.asarray(scores, dtype=np.float64))

    def classify_context(self, context: SequenceSiteContext) -> tuple[int, float]:
        """Classify one extracted sequence context and return ``(label, score)``."""
        score = float(self.predict_scores([context.model_sequence])[0])
        label = int(score > self.metadata.threshold)
        return label, score

    def save(self, *, artifact_path: Path, metadata_path: Path) -> None:
        """Persist model pipeline with skops plus validated sidecar JSON metadata."""
        import skops.io as skops_io

        artifact_path.parent.mkdir(parents=True, exist_ok=True)
        metadata_path.parent.mkdir(parents=True, exist_ok=True)
        skops_io.dump(self._pipeline, str(artifact_path))
        metadata_path.write_text(
            self.metadata.model_dump_json(indent=2) + "\n",
            encoding="utf-8",
        )

    @classmethod
    def load(
        cls,
        *,
        artifact_path: Path,
        metadata_path: Path,
        allowed_types: frozenset[str] = ALLOWED_SKOPS_TYPES,
    ) -> SpliceSiteSvmModel:
        """Load a persisted model and metadata pair enforcing an explicit skops allowlist."""
        import skops.io as skops_io

        metadata = SpliceSiteModelMetadata.model_validate_json(
            metadata_path.read_text(encoding="utf-8")
        )
        untrusted_types = set(skops_io.get_untrusted_types(file=str(artifact_path)))
        disallowed_types = sorted(untrusted_types - allowed_types)
        if disallowed_types:
            raise ValueError(
                f"Refusing to load skops artifact '{artifact_path}' containing "
                f"untrusted types outside allowlist: {disallowed_types}"
            )
        loaded_obj = skops_io.load(str(artifact_path), trusted=sorted(untrusted_types))
        pipeline = _validate_loaded_pipeline(loaded_obj)
        return cls(pipeline=pipeline, metadata=metadata)


def load_splice_site_model(spec_path: str | Path) -> SpliceSiteSvmModel:
    """Load one model bundle from either ``.skops`` or ``.metadata.json`` path."""
    artifact_path, metadata_path = _resolve_bundle_paths(Path(spec_path))
    return SpliceSiteSvmModel.load(artifact_path=artifact_path, metadata_path=metadata_path)


def extract_sequence_context(
    *,
    fasta_path: str | Path,
    chrom: str,
    position: int,
    strand: str,
    site_type: SpliceSiteType,
    exon_window: int,
    intron_window: int,
) -> SequenceSiteContext:
    """Extract exon/intron sequence context with deterministic orientation handling."""
    if strand not in {"+", "-"}:
        raise ValueError("strand must be '+' or '-'")
    if position < 1:
        raise ValueError("position must be a 1-based genomic coordinate")
    if exon_window < 1 or intron_window < 2:
        raise ValueError("exon_window must be >=1 and intron_window must be >=2")

    with pysam.FastaFile(str(fasta_path)) as reference:
        exon_start, exon_end, intron_start, intron_end = _window_coordinates(
            position=position,
            strand=strand,
            site_type=site_type,
            exon_window=exon_window,
            intron_window=intron_window,
        )
        exon_sequence = _fetch_one_based(
            reference=reference,
            chrom=chrom,
            start=exon_start,
            end=exon_end,
        )
        intron_sequence = _fetch_one_based(
            reference=reference,
            chrom=chrom,
            start=intron_start,
            end=intron_end,
        )

    if strand == "-":
        exon_sequence = _reverse_complement(exon_sequence)
        intron_sequence = _reverse_complement(intron_sequence)

    if site_type == SpliceSiteType.DONOR:
        model_sequence = exon_sequence + intron_sequence
        dimer = intron_sequence[:2]
    else:
        model_sequence = intron_sequence + exon_sequence
        dimer = intron_sequence[-2:]

    return SequenceSiteContext(
        chrom=chrom,
        position=position,
        strand=strand,
        site_type=site_type,
        exon_sequence=exon_sequence.upper(),
        intron_sequence=intron_sequence.upper(),
        model_sequence=model_sequence.upper(),
        dimer=dimer.upper(),
    )


def _window_coordinates(
    *,
    position: int,
    strand: str,
    site_type: SpliceSiteType,
    exon_window: int,
    intron_window: int,
) -> tuple[int, int, int, int]:
    """Compute exon/intron windows around one splice-site position."""
    if site_type == SpliceSiteType.DONOR and strand == "+":
        return position - exon_window + 1, position, position + 1, position + intron_window
    if site_type == SpliceSiteType.DONOR and strand == "-":
        return position, position + exon_window - 1, position - intron_window, position - 1
    if site_type == SpliceSiteType.ACCEPTOR and strand == "+":
        return position, position + exon_window - 1, position - intron_window, position - 1
    return position - exon_window + 1, position, position + 1, position + intron_window


def _fetch_one_based(*, reference: pysam.FastaFile, chrom: str, start: int, end: int) -> str:
    """Fetch an inclusive 1-based reference interval from FASTA."""
    if start < 1 or end < start:
        raise ValueError(f"Invalid reference window [{start}, {end}]")
    return str(reference.fetch(chrom, start - 1, end))


def _reverse_complement(sequence: str) -> str:
    """Return DNA reverse complement for uppercase/lowercase ASCII sequence."""
    translation = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return sequence.translate(translation)[::-1]


def _resolve_bundle_paths(spec_path: Path) -> tuple[Path, Path]:
    """Resolve artifact and metadata paths from one user-provided model spec path."""
    if spec_path.suffix == ".skops":
        artifact_path = spec_path
        metadata_path = spec_path.with_suffix(".metadata.json")
        return artifact_path, metadata_path
    if spec_path.name.endswith(".metadata.json"):
        artifact_name = spec_path.name[: -len(".metadata.json")] + ".skops"
        artifact_path = spec_path.with_name(artifact_name)
        metadata_path = spec_path
        return artifact_path, metadata_path
    if spec_path.suffix == ".json":
        artifact_path = spec_path.with_suffix(".skops")
        metadata_path = spec_path
        return artifact_path, metadata_path
    raise ValueError(
        f"Unsupported model specification path '{spec_path}'. "
        "Use either <name>.skops or <name>.metadata.json."
    )
