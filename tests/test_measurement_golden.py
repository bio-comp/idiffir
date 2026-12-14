"""Independent literal truth for pooled unstranded family measurement."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from iDiffIR.measurement import (
    HISTORICAL_READ_ELIGIBILITY_POLICY,
    measure_sample_intron_evidence,
)
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_producer import build_measurements
from tests.helpers.measurement_fixtures import (
    DOT_EVENT,
    frozen_catalog,
    measurement_plan,
    write_plan,
)


def test_golden_cells_depth_runs_and_offline_identity(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    request = write_plan(tmp_path, plan)
    output = tmp_path / "measurements"

    built = build_measurements(request, catalog, output)
    manifest, tables = read_measurements(output, expected_id=built.measurement_id)

    assert manifest.product == "idiffir-measurement"
    assert manifest.schema_version == "1.0.0"
    assert manifest.expected_catalog_id == catalog_id
    assert tables["samples"].height == 1
    assert tables["assessments"]["event_id"].to_list() == [DOT_EVENT]
    (row,) = tables["evidence"].to_dicts()
    expected = {
        "raw_skips": 3,
        "passing_skips": 1,
        "failed_anchor_skips": 2,
        "left_crossings": 1,
        "right_crossings": 1,
        "either_crossing": 1,
        "both_crossings": 1,
        "complete_spans": 2,
        "overlapping_deletions": 1,
        "complete_deletions": 1,
        "informative_records": 5,
        "aligned_read_bases": 45,
        "body_length": 20,
        "assessed_bases": 20,
        "effective_bases": 20,
        "availability": "present",
        "support": "insufficient",
        "reason": "below_min_informative_records",
    }
    assert {key: row[key] for key in expected} == expected
    assert row["mean_depth"] == pytest.approx(9 / 4)
    assert tables["coverage"].select("start0", "end0", "depth").rows() == [
        (100, 108, 2),
        (108, 113, 3),
        (113, 120, 2),
    ]
    masks = dict(json.loads(row["channel_mask_counts"]))
    assert masks[1 | 2] == 1  # passing exact skip
    assert masks[1] == 2  # reciprocal weak-anchor skips
    assert masks[4 | 8 | 16 | 128] == 1  # 36M span crossing both edges
    assert masks[16 | 128] == 1  # 20M span without a boundary crossing
    assert masks[32 | 64] == 1  # deletion is not an N skip
    assert masks[128] == 1  # body-only record
    assert 0 not in masks

    # The original catalog, BAM, FASTA and plan are not consulted by readback.
    renamed = tmp_path / "offline"
    output.rename(renamed)
    catalog.rename(tmp_path / "catalog-moved")
    request.unlink()
    offline, offline_tables = read_measurements(renamed, expected_id=built.measurement_id)
    assert offline.measurement_id == built.measurement_id
    assert offline_tables["evidence"].equals(tables["evidence"])


def test_support_threshold_changes_only_adequacy_and_installed_cli(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["policy"]["min_informative_records"] = 5
    request = write_plan(tmp_path, plan)
    output = tmp_path / "cli-measurements"
    env = {"IDIFFIR_CONSOLE_LOGGING": "false"}
    built = subprocess.run(
        [sys.executable, "-m", "scripts.measure", "build", str(catalog), str(request), str(output)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
    )
    assert built.returncode == 0, built.stderr
    assert built.stderr == ""
    measurement_id = built.stdout.strip()
    verified = subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.measure",
            "verify",
            str(output),
            "--expected-id",
            measurement_id,
        ],
        check=False,
        capture_output=True,
        text=True,
        env=env,
    )
    assert (verified.returncode, verified.stdout, verified.stderr) == (
        0,
        measurement_id + "\n",
        "",
    )
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert row["informative_records"] == 5
    assert row["raw_skips"] == 3
    assert row["support"] == "sufficient"
    assert row["reason"] == "adequate"


def test_scalar_oracle_for_comparable_prefiltered_channels(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    request = write_plan(tmp_path, plan)
    output = tmp_path / "measurements"
    build_measurements(request, catalog, output)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()

    # The historical scalar policy is less strict (no NH filter, MAPQ 255 accepted).
    # All seven literal records are NH=1/MAPQ60, so its comparable channels are an
    # independent oracle here; new strict channels are asserted literally above.
    bam = tmp_path / "golden.bam"
    scalar = measure_sample_intron_evidence(
        bam,
        sample_id="golden",
        chrom="toy",
        intron_start=101,
        intron_end=120,
        strand=".",
        policy=HISTORICAL_READ_ELIGIBILITY_POLICY,
        min_boundary_anchor=1,
        min_informative_reads=6,
    )
    assert scalar.excision_junction_reads == row["raw_skips"]
    assert scalar.left_boundary_reads == row["left_crossings"]
    assert scalar.right_boundary_reads == row["right_crossings"]
    assert scalar.exon_intron_boundary_reads == row["either_crossing"]
    assert scalar.complete_intron_spanning_reads == row["complete_spans"]
    assert scalar.intronic_deletion_reads == row["overlapping_deletions"]
    assert scalar.complete_intron_deletion_reads == row["complete_deletions"]
    assert scalar.informative_observations == row["informative_records"]
    assert scalar.intronic_body_depths is not None
    assert sum(scalar.intronic_body_depths) == row["aligned_read_bases"]


def test_reciprocal_weak_pair_and_insertion_do_not_pass_skip_anchor(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    rows = [
        ("weak-left", 90, "10M20N2M"),
        ("weak-right", 98, "2M20N10M"),
        ("insertion-breaks-anchor", 92, "8M1I20N8M"),
    ]
    plan = measurement_plan(tmp_path, catalog_id)
    from tests.helpers.measurement_fixtures import write_bam

    plan["samples"] = [write_bam(tmp_path, "anchors", rows)]
    request = write_plan(tmp_path, plan)
    build_measurements(request, catalog, tmp_path / "measurements")
    _, tables = read_measurements(tmp_path / "measurements")
    (row,) = tables["evidence"].to_dicts()
    assert (row["raw_skips"], row["passing_skips"], row["failed_anchor_skips"]) == (3, 0, 3)
