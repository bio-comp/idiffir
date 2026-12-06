"""Security and trust-boundary tests for skops loading, metadata schemas, and ZIP migration."""

from __future__ import annotations

import decimal
import stat
import zipfile
from pathlib import Path
from types import MappingProxyType

import pytest
import skops.io as skops_io
from pydantic import ValidationError

from iDiffIR.splice_core.filtering import (
    SequenceSiteLabel,
    SpliceSiteModelMetadata,
    SpliceSiteSvmModel,
    SpliceSiteType,
    TrainableSequenceRecord,
)
from iDiffIR.SpliceGrapher.predict.model_schema import (
    ModelMetadata,
    load_model_metadata,
)
from iDiffIR.SpliceGrapher.predict.sklearn_migration import migrate_archive


def _valid_model_metadata_payload() -> dict[str, object]:
    return {
        "schema_version": "1",
        "classifier_task": "site_donor",
        "artifact_format": "joblib",
        "artifact_path": "models/gt_don.joblib",
        "sklearn_version": "1.8.0",
        "feature_extractor": "char_ngram_count_v1",
        "feature_mappings": [
            {"legacy_name": "mink", "sklearn_name": "kmer_min", "notes": "ok"},
        ],
        "threshold": 0.5,
        "legacy_config_path": "gt_don.cfg",
        "legacy_svm_path": "gt_don.svm",
    }


@pytest.mark.unit
def test_skops_loader_accepts_legit_model_and_rejects_untrusted_types(tmp_path: Path) -> None:
    records = [
        TrainableSequenceRecord("AAAAGTCCCC", SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord("AAAGGTCCCT", SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord("TTTTAGGGGG", SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord("TTTCAGGGGG", SequenceSiteLabel.NEGATIVE),
    ]
    model = SpliceSiteSvmModel.train(records)
    legit_art = tmp_path / "legit.skops"
    legit_meta = tmp_path / "legit.metadata.json"
    model.save(artifact_path=legit_art, metadata_path=legit_meta)

    loaded = SpliceSiteSvmModel.load(artifact_path=legit_art, metadata_path=legit_meta)
    assert loaded.metadata == model.metadata
    assert loaded.predict_labels(["AAAAGTCCCC"]).shape == (1,)

    # Negative control 1: benign non-allowlisted stdlib type must be rejected before load.
    rogue_type_art = tmp_path / "rogue_type.skops"
    skops_io.dump({"value": decimal.Decimal("1.25")}, str(rogue_type_art))
    with pytest.raises(ValueError, match="untrusted types outside allowlist"):
        SpliceSiteSvmModel.load(artifact_path=rogue_type_art, metadata_path=legit_meta)

    # Negative control 2: built-in-only non-Pipeline payload must fail interface validation.
    wrong_obj_art = tmp_path / "wrong_obj.skops"
    skops_io.dump({"not": "a_pipeline"}, str(wrong_obj_art))
    with pytest.raises(ValueError, match="must be an sklearn Pipeline"):
        SpliceSiteSvmModel.load(artifact_path=wrong_obj_art, metadata_path=legit_meta)


@pytest.mark.unit
@pytest.mark.parametrize(
    "overrides",
    [
        {"feature_mappings": "not_a_list"},
        {"feature_mappings": None},
        {"feature_mappings": ["not_a_dict"]},
        {"feature_mappings": [{1: "a", "legacy_name": "a", "sklearn_name": "b"}]},
        {"feature_mappings": [{"legacy_name": "a"}]},
        {"feature_mappings": [{"legacy_name": None, "sklearn_name": "b"}]},
        {"feature_mappings": [{"legacy_name": "a", "sklearn_name": 123}]},
        {"threshold": True},
        {"threshold": [1.0]},
        {"threshold": float("nan")},
        {"threshold": float("inf")},
        {"artifact_path": None},
        {"artifact_path": ["x"]},
        {"legacy_config_path": {"bad": 1}},
        {"schema_version": 1},
        {"unexpected_extra_key": "rejected"},
    ],
)
def test_model_metadata_rejects_malformed_inputs(overrides: dict[str, object]) -> None:
    payload = _valid_model_metadata_payload()
    payload.update(overrides)
    with pytest.raises((ValidationError, ValueError)):
        ModelMetadata.from_dict(payload)


@pytest.mark.unit
def test_model_metadata_accepts_mapping_proxy_and_rejects_non_object_json(tmp_path: Path) -> None:
    payload = _valid_model_metadata_payload()
    parsed = ModelMetadata.from_dict(MappingProxyType(payload))
    assert parsed.artifact_path == "models/gt_don.joblib"

    bad_json = tmp_path / "bad.json"
    bad_json.write_text("[]", encoding="utf-8")
    with pytest.raises(ValidationError):
        load_model_metadata(bad_json)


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

    with pytest.raises(ValidationError):
        SpliceSiteModelMetadata.from_dict({**valid.to_dict(), "threshold": True})
    with pytest.raises(ValidationError):
        SpliceSiteModelMetadata.from_dict({**valid.to_dict(), "threshold": float("nan")})
    with pytest.raises(ValidationError):
        SpliceSiteModelMetadata.from_dict({**valid.to_dict(), "ngram_min": 4, "ngram_max": 2})
    with pytest.raises(ValidationError):
        SpliceSiteModelMetadata.from_dict({**valid.to_dict(), "extra": 1})


@pytest.mark.unit
def test_migrate_archive_rejects_zip_traversal_and_symlinks(tmp_path: Path) -> None:
    traversal_zip = tmp_path / "traversal.zip"
    with zipfile.ZipFile(traversal_zip, "w") as bundle:
        bundle.writestr("../escape.cfg", "[SpliceGrapherConfig]\n")
    with pytest.raises(ValueError, match="traversal path"):
        migrate_archive(traversal_zip, tmp_path / "out_traversal")

    abs_zip = tmp_path / "abs.zip"
    with zipfile.ZipFile(abs_zip, "w") as bundle:
        bundle.writestr("/tmp/escape.cfg", "[SpliceGrapherConfig]\n")
    with pytest.raises(ValueError, match="absolute path"):
        migrate_archive(abs_zip, tmp_path / "out_abs")

    symlink_zip = tmp_path / "symlink.zip"
    with zipfile.ZipFile(symlink_zip, "w") as bundle:
        info = zipfile.ZipInfo("link.fa")
        info.external_attr = (stat.S_IFLNK | 0o777) << 16
        bundle.writestr(info, "../outside.fa")
    with pytest.raises(ValueError, match="symlink entry"):
        migrate_archive(symlink_zip, tmp_path / "out_symlink")


@pytest.mark.unit
def test_migrate_archive_rejects_cfg_fasta_and_svm_path_escape(tmp_path: Path) -> None:
    outside_fa = tmp_path / "outside.fa"
    outside_fa.write_text(">p1 label=1\nAAAAGTCCCC\n", encoding="utf-8")

    # Config references ../outside.fa even though the ZIP itself has only safe member names.
    cfg_escape_zip = tmp_path / "cfg_escape.zip"
    with zipfile.ZipFile(cfg_escape_zip, "w") as bundle:
        bundle.writestr(
            "gt_don.cfg",
            "[SpliceGrapherConfig]\n"
            "dimer = gt\n"
            "acceptor = False\n"
            "fasta_path = ../outside.fa\n"
            "svm_path = gt_don.svm\n"
            "c = 1.0\n"
            "mink = 1\n"
            "maxk = 2\n",
        )
    with pytest.raises(ValueError, match="Unsafe path traversal"):
        migrate_archive(cfg_escape_zip, tmp_path / "out_cfg_escape")

    svm_escape_zip = tmp_path / "svm_escape.zip"
    with zipfile.ZipFile(svm_escape_zip, "w") as bundle:
        bundle.writestr("gt_don.fa", ">p1 label=1\nAAAAGTCCCC\n>n1 label=0\nTTTTAGGGGG\n")
        bundle.writestr(
            "gt_don.cfg",
            "[SpliceGrapherConfig]\n"
            "dimer = gt\n"
            "acceptor = False\n"
            "fasta_path = gt_don.fa\n"
            "svm_path = /etc/passwd\n"
            "c = 1.0\n"
            "mink = 1\n"
            "maxk = 2\n",
        )
    with pytest.raises(ValueError, match="Unsafe absolute path"):
        migrate_archive(svm_escape_zip, tmp_path / "out_svm_escape")
