"""Security and trust-boundary tests for skops loading, fitted-state checks, and ZIP bundles."""

from __future__ import annotations

import decimal
import stat
import zipfile
from pathlib import Path
from types import MappingProxyType

import pytest
import skops.io as skops_io
from pydantic import ValidationError
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from iDiffIR.splice_core.filtering import (
    SequenceSiteLabel,
    SpliceSiteModelMetadata,
    SpliceSiteSvmModel,
    SpliceSiteType,
    TrainableSequenceRecord,
    load_splice_site_model,
)


def _sample_records() -> list[TrainableSequenceRecord]:
    return [
        TrainableSequenceRecord("AAAAGTCCCC", SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord("AAAGGTCCCT", SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord("TTTTAGGGGG", SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord("TTTCAGGGGG", SequenceSiteLabel.NEGATIVE),
    ]


@pytest.mark.unit
def test_skops_loader_accepts_legit_model_and_rejects_untrusted_unfitted_and_tampered(
    tmp_path: Path,
) -> None:
    model = SpliceSiteSvmModel.train(_sample_records())
    legit_art = tmp_path / "legit.skops"
    legit_meta = tmp_path / "legit.metadata.json"
    saved_meta = model.save(artifact_path=legit_art, metadata_path=legit_meta)
    assert saved_meta.artifact_sha256 is not None
    assert saved_meta.artifact_filename == "legit.skops"

    loaded = SpliceSiteSvmModel.load(artifact_path=legit_art, metadata_path=legit_meta)
    assert loaded.metadata == saved_meta
    assert loaded.predict_labels(["AAAAGTCCCC"]).shape == (1,)

    # Negative control 1: tampered artifact bytes must fail SHA-256 verification.
    tampered_art = tmp_path / "tampered.skops"
    tampered_art.write_bytes(legit_art.read_bytes() + b"\x00")
    tampered_meta = tmp_path / "tampered.metadata.json"
    tampered_meta.write_text(
        saved_meta.model_copy(update={"artifact_filename": "tampered.skops"}).model_dump_json(),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        SpliceSiteSvmModel.load(artifact_path=tampered_art, metadata_path=tampered_meta)

    # Helper metadata without hash/filename pin for direct skops payload controls
    unpinned_meta = tmp_path / "unpinned.metadata.json"
    unpinned_meta.write_text(
        saved_meta.model_copy(
            update={"artifact_filename": None, "artifact_sha256": None}
        ).model_dump_json(),
        encoding="utf-8",
    )

    # Negative control 2: benign non-allowlisted stdlib type rejected before deserialization.
    rogue_type_art = tmp_path / "rogue_type.skops"
    skops_io.dump({"value": decimal.Decimal("1.25")}, str(rogue_type_art))
    with pytest.raises(ValueError, match="untrusted types outside allowlist"):
        SpliceSiteSvmModel.load(artifact_path=rogue_type_art, metadata_path=unpinned_meta)

    # Negative control 3: built-in non-Pipeline object rejected.
    wrong_obj_art = tmp_path / "wrong_obj.skops"
    skops_io.dump({"not": "a_pipeline"}, str(wrong_obj_art))
    with pytest.raises(ValueError, match="must be an sklearn Pipeline"):
        SpliceSiteSvmModel.load(artifact_path=wrong_obj_art, metadata_path=unpinned_meta)

    # Negative control 4: unfitted Pipeline must be rejected before inference.
    unfitted_pipe = Pipeline(
        [
            ("vectorizer", CountVectorizer(analyzer="char", ngram_range=(1, 2))),
            ("scaler", StandardScaler(with_mean=False)),
            ("svc", SVC(kernel="linear")),
        ]
    )
    unfitted_art = tmp_path / "unfitted.skops"
    skops_io.dump(unfitted_pipe, str(unfitted_art))
    with pytest.raises(ValueError, match="not fitted"):
        SpliceSiteSvmModel.load(artifact_path=unfitted_art, metadata_path=unpinned_meta)

    # Negative control 5: Pipeline with wrong step config (with_mean=True) rejected.
    bad_step_pipe = Pipeline(
        [
            ("vectorizer", CountVectorizer(analyzer="char", ngram_range=(1, 2))),
            ("scaler", StandardScaler(with_mean=True)),
            ("svc", SVC(kernel="linear")),
        ]
    )
    bad_step_art = tmp_path / "bad_step.skops"
    skops_io.dump(bad_step_pipe, str(bad_step_art))
    with pytest.raises(ValueError, match="with_mean=False"):
        SpliceSiteSvmModel.load(artifact_path=bad_step_art, metadata_path=unpinned_meta)


@pytest.mark.unit
def test_splice_site_metadata_validation_boundaries() -> None:
    valid = SpliceSiteModelMetadata(
        site_type=SpliceSiteType.DONOR,
        dimer="gt",
        exon_window=8,
        intron_window=15,
        threshold=0.0,
        ngram_min=1,
        ngram_max=3,
    )
    assert valid.dimer == "GT"
    assert SpliceSiteModelMetadata.from_dict(MappingProxyType(valid.to_dict())) == valid

    for bad_override in (
        {"threshold": True},
        {"threshold": float("nan")},
        {"threshold": float("inf")},
        {"ngram_min": 4, "ngram_max": 2},
        {"schema_version": "99"},
        {"artifact_filename": "../escape.skops"},
        {"artifact_sha256": "not-a-sha"},
        {"extra": 1},
    ):
        with pytest.raises((ValidationError, ValueError)):
            SpliceSiteModelMetadata.from_dict({**valid.to_dict(), **bad_override})


@pytest.mark.unit
def test_bundle_archive_roundtrip_and_zip_containment_controls(tmp_path: Path) -> None:
    model = SpliceSiteSvmModel.train(_sample_records())
    bundle_zip = model.save_bundle_archive(tmp_path / "donor_bundle.zip", stem="gt_donor")
    restored = load_splice_site_model(bundle_zip)
    assert restored.metadata == model.metadata
    assert (
        restored.predict_labels(["AAAAGTCCCC"]).tolist()
        == model.predict_labels(["AAAAGTCCCC"]).tolist()
    )

    # Traversal ZIP entry rejected
    traversal_zip = tmp_path / "traversal.zip"
    with zipfile.ZipFile(traversal_zip, "w") as bundle:
        bundle.writestr("../escape.metadata.json", "{}")
    with pytest.raises(ValueError, match="traversal path"):
        SpliceSiteSvmModel.load_bundle_archive(traversal_zip)

    # Absolute ZIP entry rejected
    abs_zip = tmp_path / "abs.zip"
    with zipfile.ZipFile(abs_zip, "w") as bundle:
        bundle.writestr("/tmp/escape.metadata.json", "{}")
    with pytest.raises(ValueError, match="absolute path"):
        SpliceSiteSvmModel.load_bundle_archive(abs_zip)

    # Symlink ZIP entry rejected
    symlink_zip = tmp_path / "symlink.zip"
    with zipfile.ZipFile(symlink_zip, "w") as bundle:
        info = zipfile.ZipInfo("link.skops")
        info.external_attr = (stat.S_IFLNK | 0o777) << 16
        bundle.writestr(info, "../outside.skops")
    with pytest.raises(ValueError, match="symlink entry"):
        SpliceSiteSvmModel.load_bundle_archive(symlink_zip)
