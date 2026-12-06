"""Modern sklearn/skops splice-site filtering primitives with strict trust boundaries.

Enforces:
- Pydantic v2 metadata schema validation (``extra="forbid"``)
- Explicit ``skops`` untrusted-type allowlist before deserialization
- Exact sklearn ``Pipeline`` step contract (``CountVectorizer`` ->
  ``StandardScaler(with_mean=False)`` -> ``SVC``) and fitted-state verification
- Artifact SHA-256 compatibility checks and safe ZIP bundle containment
"""

from __future__ import annotations

import math
import stat
import tempfile
import zipfile
from collections.abc import Mapping
from dataclasses import dataclass
from enum import IntEnum, StrEnum
from pathlib import Path, PurePosixPath
from typing import Literal, Protocol, cast

import numpy as np
import numpy.typing as npt
import pysam
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from iDiffIR.annotation import (
    compute_file_sha256,
    ensure_safe_output_target,
    reverse_complement,
    safe_write_bytes,
    safe_write_text,
)

SCHEMA_VERSION: Literal["1"] = "1"

# Explicitly qualified against skops==0.13.0 and scikit-learn>=1.7.2 for the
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
    serializer: Literal["skops"] = "skops"
    sklearn_version: str | None = None
    artifact_filename: str | None = None
    artifact_sha256: str | None = None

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

    @field_validator("artifact_filename", mode="before")
    @classmethod
    def _validate_artifact_filename(cls, value: object) -> str | None:
        if value is None:
            return None
        if (
            not isinstance(value, str)
            or not value
            or "/" in value
            or "\\" in value
            or ".." in value
        ):
            raise ValueError(f"Invalid artifact_filename '{value}'; expected a bare filename.")
        return value

    @field_validator("artifact_sha256", mode="before")
    @classmethod
    def _validate_artifact_sha256(cls, value: object) -> str | None:
        if value is None:
            return None
        if not isinstance(value, str) or len(value) != 64:
            raise ValueError("'artifact_sha256' must be a 64-character hex SHA-256 digest.")
        int(value, 16)
        return value.lower()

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


def _parse_major_minor(version: str) -> tuple[int, int]:
    parts = version.strip().split(".")
    if len(parts) < 2 or not parts[0].isdigit() or not parts[1].isdigit():
        raise ValueError(f"Invalid scikit-learn version string: '{version}'.")
    return int(parts[0]), int(parts[1])


def _validate_runtime_compatibility(metadata: SpliceSiteModelMetadata) -> None:
    import sklearn

    if metadata.sklearn_version is None:
        return
    expected_mm = _parse_major_minor(metadata.sklearn_version)
    runtime_mm = _parse_major_minor(sklearn.__version__)
    if expected_mm != runtime_mm:
        raise ValueError(
            f"Incompatible scikit-learn version: artifact built with "
            f"{metadata.sklearn_version}, runtime is {sklearn.__version__}."
        )


def _validate_pipeline_semantics(
    vectorizer: object,
    scaler: object,
    svc: object,
    loaded: object,
    metadata: SpliceSiteModelMetadata,
) -> None:
    from sklearn.feature_extraction.text import CountVectorizer
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    assert isinstance(vectorizer, CountVectorizer)
    assert isinstance(scaler, StandardScaler)
    assert isinstance(svc, SVC)
    assert isinstance(loaded, Pipeline)

    expected_ngrams = (metadata.ngram_min, metadata.ngram_max)
    if vectorizer.analyzer != "char":
        raise ValueError(
            f"Pipeline CountVectorizer must use analyzer='char', got {vectorizer.analyzer!r}."
        )
    if tuple(vectorizer.ngram_range) != expected_ngrams:
        raise ValueError(
            f"Pipeline CountVectorizer ngram_range {tuple(vectorizer.ngram_range)} does not "
            f"match metadata {expected_ngrams}."
        )
    if vectorizer.lowercase:
        raise ValueError("Pipeline CountVectorizer must use lowercase=False for DNA k-mers.")
    if svc.kernel not in {"linear", "rbf", "poly", "sigmoid"}:
        raise ValueError(f"Unsupported SVC kernel '{svc.kernel}'.")

    vocab_size = len(getattr(vectorizer, "vocabulary_", {}))
    if vocab_size < 1:
        raise ValueError("Pipeline CountVectorizer has an empty vocabulary.")
    if getattr(scaler, "n_features_in_", None) != vocab_size:
        raise ValueError(
            f"StandardScaler n_features_in_ ({getattr(scaler, 'n_features_in_', None)}) "
            f"does not match vocabulary size ({vocab_size})."
        )
    if getattr(svc, "n_features_in_", None) != vocab_size:
        raise ValueError(
            f"SVC n_features_in_ ({getattr(svc, 'n_features_in_', None)}) "
            f"does not match vocabulary size ({vocab_size})."
        )

    classes = np.asarray(svc.classes_)
    if classes.ndim != 1 or classes.shape[0] != 2 or classes.tolist() != [0, 1]:
        raise ValueError(
            f"Loaded splice-site SVC must be binary with classes [0, 1], got {classes.tolist()}."
        )

    probe_len = max(metadata.exon_window + metadata.intron_window, metadata.ngram_max)
    probe_seq = ("A" * metadata.exon_window + metadata.dimer + "A" * probe_len)[:probe_len]
    scores = np.asarray(loaded.decision_function([probe_seq]), dtype=float)
    labels = np.asarray(loaded.predict([probe_seq]))
    if scores.ndim != 1 or scores.shape != (1,) or not bool(np.isfinite(scores[0])):
        raise ValueError(
            f"Loaded splice-site Pipeline decision_function returned invalid score shape "
            f"{scores.shape} (expected scalar shape (1,))."
        )
    if labels.ndim != 1 or labels.shape != (1,) or int(labels[0]) not in {0, 1}:
        raise ValueError(
            f"Loaded splice-site Pipeline predict returned invalid labels {labels.tolist()}."
        )


def _validate_loaded_pipeline(
    loaded: object,
    metadata: SpliceSiteModelMetadata,
) -> _SequenceModel:
    """Verify a deserialized skops object is a fitted, binary, metadata-compatible Pipeline."""
    from sklearn.exceptions import NotFittedError
    from sklearn.feature_extraction.text import CountVectorizer
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    from sklearn.utils.validation import check_is_fitted

    if not isinstance(loaded, Pipeline):
        raise ValueError(
            f"Loaded skops artifact must be an sklearn Pipeline, got {type(loaded).__name__}."
        )

    expected_steps = (
        ("vectorizer", CountVectorizer),
        ("scaler", StandardScaler),
        ("svc", SVC),
    )
    if len(loaded.steps) != len(expected_steps):
        raise ValueError(
            f"Loaded skops Pipeline must have steps {[n for n, _ in expected_steps]}, "
            f"got {[name for name, _ in loaded.steps]}."
        )
    for (actual_name, estimator), (expected_name, expected_cls) in zip(
        loaded.steps, expected_steps, strict=True
    ):
        if actual_name != expected_name or not isinstance(estimator, expected_cls):
            raise ValueError(
                f"Unexpected Pipeline step '{actual_name}' ({type(estimator).__name__}); "
                f"expected '{expected_name}' ({expected_cls.__name__})."
            )
        if isinstance(estimator, StandardScaler) and estimator.with_mean:
            raise ValueError("Pipeline StandardScaler must use with_mean=False for sparse k-mers.")
    for actual_name, estimator in loaded.steps:
        try:
            check_is_fitted(estimator)
        except NotFittedError as exc:
            raise ValueError(f"Loaded skops Pipeline step '{actual_name}' is not fitted.") from exc

    try:
        check_is_fitted(loaded)
    except NotFittedError as exc:
        raise ValueError("Loaded skops Pipeline is not fitted.") from exc

    _validate_pipeline_semantics(
        loaded.steps[0][1],
        loaded.steps[1][1],
        loaded.steps[2][1],
        loaded,
        metadata,
    )
    return cast(_SequenceModel, loaded)


def _safe_extract_zip(archive_path: Path, destination: Path) -> None:
    """Validate every ZIP entry before extraction, rejecting traversal, absolutes, and symlinks."""
    resolved_dest = destination.resolve()
    with zipfile.ZipFile(archive_path, "r") as bundle:
        for info in bundle.infolist():
            mode = info.external_attr >> 16
            if stat.S_ISLNK(mode):
                raise ValueError(
                    f"Refusing to extract symlink entry '{info.filename}' from {archive_path}"
                )
            raw_name = info.filename
            if raw_name.startswith("/") or raw_name.startswith("\\"):
                raise ValueError(
                    f"Refusing to extract absolute path '{raw_name}' from {archive_path}"
                )
            normalized_parts = PurePosixPath(raw_name.replace("\\", "/")).parts
            if any(part == ".." for part in normalized_parts):
                raise ValueError(
                    f"Refusing to extract traversal path '{raw_name}' from {archive_path}"
                )
            if not normalized_parts:
                continue
            target = (resolved_dest / Path(*normalized_parts)).resolve()
            if target != resolved_dest and not target.is_relative_to(resolved_dest):
                raise ValueError(f"Refusing to extract path escaping destination: '{raw_name}'")
            if info.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            with bundle.open(info, "r") as src:
                safe_write_bytes(target, src.read(), base_dir=resolved_dest)


class SpliceSiteSvmModel:
    """Securely persisted char-kmer SVM classifier for splice-site filtering."""

    def __init__(self, *, pipeline: _SequenceModel, metadata: SpliceSiteModelMetadata) -> None:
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
        """Train one SVC model with explicit sparse-safe StandardScaler normalization."""
        if not records:
            raise ValueError("At least one training record is required.")

        from sklearn import __version__ as sklearn_version
        from sklearn.feature_extraction.text import CountVectorizer
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import StandardScaler
        from sklearn.svm import SVC

        sequences = [record.sequence.upper() for record in records]
        labels = np.asarray([int(record.label) for record in records], dtype=np.int64)
        if len(set(labels.tolist())) < 2:
            raise ValueError("Training records must contain both positive (1) and negative (0).")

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
        metadata = SpliceSiteModelMetadata(
            site_type=site_type,
            dimer=dimer.upper(),
            exon_window=exon_window,
            intron_window=intron_window,
            threshold=threshold,
            ngram_min=ngram_min,
            ngram_max=ngram_max,
            sklearn_version=sklearn_version,
        )
        pipeline = _validate_loaded_pipeline(raw_pipeline, metadata)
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

    def save(self, *, artifact_path: Path, metadata_path: Path) -> SpliceSiteModelMetadata:
        """Persist model pipeline with skops plus validated sidecar JSON metadata."""
        import skops.io as skops_io
        from sklearn import __version__ as sklearn_version

        ensure_safe_output_target(artifact_path)
        ensure_safe_output_target(metadata_path)
        payload = bytes(skops_io.dumps(self._pipeline))
        safe_write_bytes(artifact_path, payload)
        artifact_digest = compute_file_sha256(artifact_path)
        persisted_meta = self.metadata.model_copy(
            update={
                "sklearn_version": self.metadata.sklearn_version or sklearn_version,
                "artifact_filename": artifact_path.name,
                "artifact_sha256": artifact_digest,
            }
        )
        self.metadata = persisted_meta
        safe_write_text(metadata_path, persisted_meta.model_dump_json(indent=2) + "\n")
        return persisted_meta

    def save_bundle_archive(self, archive_path: Path, *, stem: str = "model") -> Path:
        """Package model artifact and sidecar metadata into a self-contained ZIP bundle."""
        ensure_safe_output_target(archive_path)
        with tempfile.TemporaryDirectory(prefix="idiffir_clf_pack_") as tmp_dir:
            tmp_root = Path(tmp_dir)
            art = tmp_root / f"{stem}.skops"
            meta = tmp_root / f"{stem}.metadata.json"
            staged_zip = tmp_root / f"{stem}.zip"
            self.save(artifact_path=art, metadata_path=meta)
            with zipfile.ZipFile(staged_zip, "w", compression=zipfile.ZIP_DEFLATED) as bundle:
                bundle.write(art, arcname=art.name)
                bundle.write(meta, arcname=meta.name)
            safe_write_bytes(archive_path, staged_zip.read_bytes())
        return archive_path

    @classmethod
    def load(
        cls,
        *,
        artifact_path: Path,
        metadata_path: Path,
        allowed_types: frozenset[str] = ALLOWED_SKOPS_TYPES,
    ) -> SpliceSiteSvmModel:
        """Load a persisted model and metadata pair enforcing strict trust & integrity checks."""
        import skops.io as skops_io

        if not artifact_path.is_file():
            raise FileNotFoundError(f"Classifier artifact not found: {artifact_path}")
        if not metadata_path.is_file():
            raise FileNotFoundError(f"Classifier metadata not found: {metadata_path}")

        metadata = SpliceSiteModelMetadata.model_validate_json(
            metadata_path.read_text(encoding="utf-8")
        )
        if (
            metadata.artifact_filename is not None
            and metadata.artifact_filename != artifact_path.name
        ):
            raise ValueError(
                f"Metadata artifact_filename '{metadata.artifact_filename}' does not match "
                f"'{artifact_path.name}'."
            )
        if metadata.artifact_sha256 is not None:
            actual_sha = compute_file_sha256(artifact_path)
            if actual_sha != metadata.artifact_sha256:
                raise ValueError(
                    f"Artifact SHA-256 mismatch for '{artifact_path}': "
                    f"expected {metadata.artifact_sha256}, observed {actual_sha}."
                )

        untrusted_types = set(skops_io.get_untrusted_types(file=str(artifact_path)))
        disallowed_types = sorted(untrusted_types - allowed_types)
        if disallowed_types:
            raise ValueError(
                f"Refusing to load skops artifact '{artifact_path}' containing "
                f"untrusted types outside allowlist: {disallowed_types}"
            )
        _validate_runtime_compatibility(metadata)
        loaded_obj = skops_io.load(str(artifact_path), trusted=sorted(untrusted_types))
        pipeline = _validate_loaded_pipeline(loaded_obj, metadata)
        return cls(pipeline=pipeline, metadata=metadata)

    @classmethod
    def load_bundle_archive(
        cls,
        archive_path: Path,
        *,
        allowed_types: frozenset[str] = ALLOWED_SKOPS_TYPES,
    ) -> SpliceSiteSvmModel:
        """Safely extract and load one skops classifier bundle from a ZIP archive."""
        if not archive_path.is_file():
            raise FileNotFoundError(f"Classifier bundle archive not found: {archive_path}")
        if archive_path.suffix.lower() != ".zip":
            raise ValueError(f"Expected .zip classifier archive, got '{archive_path}'.")

        with tempfile.TemporaryDirectory(prefix="idiffir_clf_unpack_") as tmp_dir:
            root = Path(tmp_dir)
            _safe_extract_zip(archive_path, root)
            meta_files = sorted(root.glob("*.metadata.json"))
            if len(meta_files) != 1:
                raise ValueError(
                    f"Expected exactly one *.metadata.json in '{archive_path}', "
                    f"found {len(meta_files)}."
                )
            meta_path = meta_files[0]
            metadata = SpliceSiteModelMetadata.model_validate_json(
                meta_path.read_text(encoding="utf-8")
            )
            artifact_name = (
                metadata.artifact_filename
                if metadata.artifact_filename is not None
                else meta_path.name[: -len(".metadata.json")] + ".skops"
            )
            artifact_path = (root / artifact_name).resolve()
            if not artifact_path.is_relative_to(root.resolve()):
                raise ValueError(f"Artifact path '{artifact_name}' escapes bundle root.")
            return cls.load(
                artifact_path=artifact_path,
                metadata_path=meta_path,
                allowed_types=allowed_types,
            )


def load_splice_site_model(spec_path: str | Path) -> SpliceSiteSvmModel:
    """Load one model bundle from ``.skops``, ``.metadata.json``, or ``.zip`` path."""
    resolved = Path(spec_path)
    if resolved.suffix.lower() == ".zip":
        return SpliceSiteSvmModel.load_bundle_archive(resolved)
    artifact_path, metadata_path = _resolve_bundle_paths(resolved)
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
        exon_sequence = reverse_complement(exon_sequence)
        intron_sequence = reverse_complement(intron_sequence)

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
    if site_type == SpliceSiteType.DONOR and strand == "+":
        return position - exon_window + 1, position, position + 1, position + intron_window
    if site_type == SpliceSiteType.DONOR and strand == "-":
        return position, position + exon_window - 1, position - intron_window, position - 1
    if site_type == SpliceSiteType.ACCEPTOR and strand == "+":
        return position, position + exon_window - 1, position - intron_window, position - 1
    return position - exon_window + 1, position, position + 1, position + intron_window


def _fetch_one_based(*, reference: pysam.FastaFile, chrom: str, start: int, end: int) -> str:
    if start < 1 or end < start:
        raise ValueError(f"Invalid reference window [{start}, {end}]")
    return str(reference.fetch(chrom, start - 1, end))


def _resolve_bundle_paths(spec_path: Path) -> tuple[Path, Path]:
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
        "Use either <name>.skops, <name>.metadata.json, or <name>.zip."
    )
