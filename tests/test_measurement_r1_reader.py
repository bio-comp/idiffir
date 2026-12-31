"""R1 offline relational, scientific, and executable-inventory verification."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import polars as pl
import pytest

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery_catalog import catalog_identity
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import (
    MeasurementManifest,
    logical_digest,
    measurement_identity,
)
from tests.helpers.measurement_fixtures import frozen_catalog, measurement_plan
from tests.test_measurement_contract import _build, _custom_catalog


def _golden(root: Path) -> tuple[Path, MeasurementManifest]:
    catalog, catalog_id = frozen_catalog(root)
    plan = measurement_plan(root, catalog_id)
    output, manifest = _build(root, catalog, catalog_id, plan)
    return output, manifest


def _reseal(root: Path, changed: dict[str, pl.DataFrame] | None = None) -> MeasurementManifest:
    manifest_path = root / "manifest.json"
    values = json.loads(manifest_path.read_bytes())
    for name, frame in (changed or {}).items():
        path = root / f"{name}.parquet"
        frame.write_parquet(path)
        values["tables"][name] = {
            "sha256": compute_file_sha256(path),
            "logical_sha256": logical_digest(frame),
            "rows": frame.height,
        }
    manifest = MeasurementManifest.model_validate_json(json.dumps(values))
    manifest = manifest.model_copy(update={"measurement_id": measurement_identity(manifest)})
    manifest_path.write_text(manifest.model_dump_json(), encoding="utf-8")
    return manifest


def _table(root: Path, name: str) -> pl.DataFrame:
    return pl.read_parquet(root / f"{name}.parquet")


def _assert_rejected_api_and_cli(root: Path, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        read_measurements(root)
    result = subprocess.run(
        [sys.executable, "-m", "scripts.measure", "verify", str(root)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 1
    assert result.stdout == ""
    assert "invalid input or verification failure" in result.stderr


def test_negative_balanced_audit_rejected(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    audit = _table(output, "audit").with_columns(
        (pl.col("eligible") - 1).alias("eligible"),
        (pl.col("mapping_quality") + 1).alias("mapping_quality"),
        pl.lit('[["toy",6]]').alias("contig_eligible_counts"),
    )
    _reseal(output, {"audit": audit})
    _assert_rejected_api_and_cli(output, "Negative|multiplicity")


def test_raw_skip_cannot_coexist_with_body(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    evidence = _table(output, "evidence").with_columns(
        pl.lit("[[129,1]]").alias("channel_mask_counts"),
        pl.lit(1, dtype=pl.Int64).alias("raw_skips"),
        pl.lit(0, dtype=pl.Int64).alias("passing_skips"),
        pl.lit(1, dtype=pl.Int64).alias("failed_anchor_skips"),
        pl.lit(0, dtype=pl.Int64).alias("left_crossings"),
        pl.lit(0, dtype=pl.Int64).alias("right_crossings"),
        pl.lit(0, dtype=pl.Int64).alias("either_crossing"),
        pl.lit(0, dtype=pl.Int64).alias("both_crossings"),
        pl.lit(0, dtype=pl.Int64).alias("complete_spans"),
        pl.lit(0, dtype=pl.Int64).alias("overlapping_deletions"),
        pl.lit(0, dtype=pl.Int64).alias("complete_deletions"),
        pl.lit(1, dtype=pl.Int64).alias("informative_records"),
        pl.lit(0, dtype=pl.Int64).alias("mixed_evidence"),
    )
    _reseal(output, {"evidence": evidence})
    _assert_rejected_api_and_cli(output, "Impossible channel bitmask")


def test_declared_present_contig_cannot_be_nulled_to_missing(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    nullable = [
        "raw_skips",
        "passing_skips",
        "failed_anchor_skips",
        "left_crossings",
        "right_crossings",
        "either_crossing",
        "both_crossings",
        "complete_spans",
        "overlapping_deletions",
        "complete_deletions",
        "informative_records",
        "mixed_evidence",
        "channel_mask_counts",
        "aligned_read_bases",
        "assessed_bases",
        "effective_bases",
        "covered_bases",
        "mean_depth",
    ]
    frame = _table(output, "evidence")
    evidence = frame.with_columns(
        pl.lit("missing_contig").alias("availability"),
        pl.lit("missing").alias("support"),
        pl.lit(None, dtype=pl.String).alias("adequacy"),
        pl.lit("missing_contig").alias("reason"),
        *[pl.lit(None, dtype=frame.schema[name]).alias(name) for name in nullable],
    )
    coverage = _table(output, "coverage").head(0)
    _reseal(output, {"evidence": evidence, "coverage": coverage})
    _assert_rejected_api_and_cli(output, "availability")


def test_depth_above_body_record_support_rejected(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    evidence = _table(output, "evidence").with_columns(
        pl.lit(2040, dtype=pl.Int64).alias("aligned_read_bases"),
        pl.lit(102.0).alias("mean_depth"),
    )
    coverage = _table(output, "coverage").with_columns(pl.lit(102, dtype=pl.Int64).alias("depth"))
    _reseal(output, {"evidence": evidence, "coverage": coverage})
    _assert_rejected_api_and_cli(output, "BODY|body")


def test_mask_multiplicity_bounded_by_contig_eligibility(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    evidence = _table(output, "evidence").with_columns(
        pl.lit("[[128,30]]").alias("channel_mask_counts"),
        pl.lit(150, dtype=pl.Int64).alias("aligned_read_bases"),
        pl.lit(7.5).alias("mean_depth"),
        pl.lit(0, dtype=pl.Int64).alias("raw_skips"),
        pl.lit(0, dtype=pl.Int64).alias("passing_skips"),
        pl.lit(0, dtype=pl.Int64).alias("failed_anchor_skips"),
        pl.lit(0, dtype=pl.Int64).alias("left_crossings"),
        pl.lit(0, dtype=pl.Int64).alias("right_crossings"),
        pl.lit(0, dtype=pl.Int64).alias("either_crossing"),
        pl.lit(0, dtype=pl.Int64).alias("both_crossings"),
        pl.lit(0, dtype=pl.Int64).alias("complete_spans"),
        pl.lit(0, dtype=pl.Int64).alias("overlapping_deletions"),
        pl.lit(0, dtype=pl.Int64).alias("complete_deletions"),
        pl.lit(0, dtype=pl.Int64).alias("informative_records"),
        pl.lit(0, dtype=pl.Int64).alias("mixed_evidence"),
    )
    coverage = _table(output, "coverage").with_columns(pl.lit(7, dtype=pl.Int64).alias("depth"))
    _reseal(output, {"evidence": evidence, "coverage": coverage})
    _assert_rejected_api_and_cli(output, "eligible|multiplicity")


def test_unknown_contig_and_duplicate_audit_keys_rejected(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    audit = _table(output, "audit").with_columns(
        pl.lit('[["other",7]]').alias("contig_record_counts"),
        pl.lit('[["other",7]]').alias("contig_eligible_counts"),
    )
    _reseal(output, {"audit": audit})
    _assert_rejected_api_and_cli(output, "contig")

    second = tmp_path / "second"
    second.mkdir()
    output, _ = _golden(second)
    audit = _table(output, "audit").with_columns(
        pl.lit('[["toy",6],["toy",1]]').alias("contig_record_counts")
    )
    _reseal(output, {"audit": audit})
    _assert_rejected_api_and_cli(output, "Duplicate per-contig")


def test_empty_source_inventory_rejected_after_reseal(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    path = output / "manifest.json"
    values = json.loads(path.read_bytes())
    values["executable"]["sources"] = []
    path.write_text(json.dumps(values))
    _reseal(output)
    _assert_rejected_api_and_cli(output, "source inventory")


def test_two_real_families_cannot_exchange_ids_and_states(tmp_path: Path) -> None:
    catalog, catalog_id = _custom_catalog(
        tmp_path, discovery_rows=[("first", 92, "8M20N8M"), ("second", 112, "8M20N8M")]
    )
    plan = measurement_plan(tmp_path, catalog_id)
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    evidence = _table(output, "evidence")
    identifiers = evidence["family_id"].to_list()
    assert len(set(identifiers)) == 2
    evidence = evidence.with_columns(pl.Series("family_id", list(reversed(identifiers)))).sort(
        "family_id"
    )
    _reseal(output, {"evidence": evidence})
    _assert_rejected_api_and_cli(output, "coordinates|population")


def test_catalog_encoding_changes_preserve_logical_identity_only(tmp_path: Path) -> None:
    output, original = _golden(tmp_path)
    catalog = output / "catalog"
    # Losslessly re-encode one frozen table and change only its physical receipt.
    events = pl.read_parquet(catalog / "events.parquet")
    events.write_parquet(catalog / "events.parquet", compression="snappy")
    inner_path = catalog / "manifest.json"
    inner_values = json.loads(inner_path.read_bytes())
    inner_values["tables"]["events"]["sha256"] = compute_file_sha256(catalog / "events.parquet")
    inner_values["tables"]["events"]["logical_sha256"] = logical_digest(events)
    from iDiffIR.discovery_catalog import CatalogManifest

    inner = CatalogManifest.model_validate_json(json.dumps(inner_values))
    inner = inner.model_copy(update={"catalog_id": catalog_identity(inner)})
    inner_path.write_text(inner.model_dump_json())
    with inner_path.open("a", encoding="utf-8") as stream:
        stream.write("\n")
    values = json.loads((output / "manifest.json").read_bytes())
    values["catalog_files"]["events.parquet"] = compute_file_sha256(catalog / "events.parquet")
    values["catalog_files"]["manifest.json"] = compute_file_sha256(catalog / "manifest.json")
    (output / "manifest.json").write_text(json.dumps(values))
    recoded = _reseal(output)
    assert recoded.measurement_id == original.measurement_id
    read_measurements(output, expected_id=original.measurement_id)

    values["inputs"]["samples"][0]["bam_sha256"] = "0" * 64
    (output / "manifest.json").write_text(json.dumps(values))
    changed = _reseal(output)
    assert changed.measurement_id != original.measurement_id
    with pytest.raises(ValueError):
        read_measurements(output)


def test_coherent_distinct_bundle_fails_only_external_pin(tmp_path: Path) -> None:
    output, original = _golden(tmp_path)
    values = json.loads((output / "manifest.json").read_bytes())
    values["executable"]["git_commit"] = "a" * 40
    (output / "manifest.json").write_text(json.dumps(values))
    distinct = _reseal(output)
    read_measurements(output, expected_id=distinct.measurement_id)
    with pytest.raises(ValueError, match="trusted identity"):
        read_measurements(output, expected_id=original.measurement_id)


def test_changed_catalog_manifest_newline_does_not_change_id(tmp_path: Path) -> None:
    output, original = _golden(tmp_path)
    with (output / "catalog" / "manifest.json").open("a", encoding="utf-8") as stream:
        stream.write("\n")
    values = json.loads((output / "manifest.json").read_bytes())
    values["catalog_files"]["manifest.json"] = compute_file_sha256(
        output / "catalog" / "manifest.json"
    )
    (output / "manifest.json").write_text(json.dumps(values))
    recoded = _reseal(output)
    assert recoded.measurement_id == original.measurement_id


def test_source_aggregate_mismatch_rejected(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    values = json.loads((output / "manifest.json").read_bytes())
    values["executable"]["sources"][0]["sha256"] = "0" * 64
    (output / "manifest.json").write_text(json.dumps(values))
    _reseal(output)
    _assert_rejected_api_and_cli(output, "source inventory")
