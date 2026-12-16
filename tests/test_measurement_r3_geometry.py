"""R3 reader controls for crossing geometry and deletion-aware read-base bounds."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import polars as pl
import pytest

from iDiffIR import measurement_scan as scan
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import MeasurementPlan
from tests.helpers.measurement_fixtures import measurement_plan, write_bam
from tests.test_measurement_contract import _build, _custom_catalog
from tests.test_measurement_r1_reader import _assert_rejected_api_and_cli, _reseal, _table


def _case(
    root: Path,
    discovery: list[tuple[str, int, str]],
    records: list[tuple[str, int, str]],
    *,
    minimum: int = 1,
) -> tuple[Path, dict[str, Any]]:
    root.mkdir(parents=True)
    catalog, catalog_id = _custom_catalog(root, discovery_rows=discovery)
    plan = measurement_plan(root, catalog_id)
    plan["samples"] = [write_bam(root, "measurement", records)]
    plan["policy"]["min_boundary_anchor"] = 12
    plan["policy"]["min_informative_records"] = minimum
    output, _ = _build(root, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    return output, tables["evidence"].to_dicts()[0]


def _rewrite(output: Path, updates: dict[str, Any]) -> None:
    evidence = _table(output, "evidence").to_dicts()[0]
    evidence.update(updates)
    assessment = _table(output, "assessments").to_dicts()[0]
    for key in ("support", "adequacy", "reason"):
        if key in updates:
            assessment[key] = updates[key]
    _reseal(
        output,
        {
            "evidence": pl.DataFrame([evidence], schema=_table(output, "evidence").schema),
            "assessments": pl.DataFrame([assessment], schema=_table(output, "assessments").schema),
        },
    )


def test_two_short_records_cannot_claim_two_crossings(tmp_path: Path) -> None:
    output, row = _case(
        tmp_path / "short",
        [("positive", 92, "8M20N8M")],
        [("left", 88, "26M"), ("right", 110, "10M")],
        minimum=2,
    )
    assert (row["aligned_read_bases"], row["informative_records"], row["support"]) == (
        24,
        1,
        "insufficient",
    )
    _rewrite(
        output,
        {
            "channel_mask_counts": "[[132,1],[136,1]]",
            "left_crossings": 1,
            "right_crossings": 1,
            "either_crossing": 2,
            "both_crossings": 0,
            "informative_records": 2,
            "support": "sufficient",
            "adequacy": "sufficient",
            "reason": "adequate",
        },
    )
    _assert_rejected_api_and_cli(output, "Crossing anchor")


def test_true_two_sided_pair_passes(tmp_path: Path) -> None:
    _, row = _case(
        tmp_path / "valid",
        [("positive", 92, "8M20N8M")],
        [("left", 88, "24M"), ("right", 108, "24M")],
        minimum=2,
    )
    assert (row["aligned_read_bases"], row["informative_records"], row["support"]) == (
        24,
        2,
        "sufficient",
    )


def test_unavailable_reference_flanks_rejected(tmp_path: Path) -> None:
    left_output, _ = _case(
        tmp_path / "left",
        [("edge", 0, "8M20N8M")],
        [("left", 8, "12M")],
    )
    _rewrite(
        left_output,
        {
            "channel_mask_counts": "[[132,1]]",
            "left_crossings": 1,
            "either_crossing": 1,
            "informative_records": 1,
            "support": "sufficient",
            "adequacy": "sufficient",
            "reason": "adequate",
        },
    )
    _assert_rejected_api_and_cli(left_output, "LEFT crossing exceeds reference flank")

    right_output, _ = _case(
        tmp_path / "right",
        [("edge", 264, "8M20N8M")],
        [("right", 280, "12M")],
    )
    _rewrite(
        right_output,
        {
            "channel_mask_counts": "[[136,1]]",
            "right_crossings": 1,
            "either_crossing": 1,
            "informative_records": 1,
            "support": "sufficient",
            "adequacy": "sufficient",
            "reason": "adequate",
        },
    )
    _assert_rejected_api_and_cli(right_output, "RIGHT crossing exceeds reference flank")


def test_deletion_and_overlap_bounds(tmp_path: Path) -> None:
    split_output, _ = _case(
        tmp_path / "split",
        [("positive", 92, "8M20N8M")],
        [("split", 100, "10M1P10M")],
    )
    _rewrite(split_output, {"channel_mask_counts": "[[160,1]]", "overlapping_deletions": 1})
    _assert_rejected_api_and_cli(split_output, "BODY records")

    both_output, _ = _case(
        tmp_path / "both",
        [("positive", 92, "8M20N8M")],
        [("split", 100, "10M1P10M")],
    )
    _rewrite(
        both_output,
        {
            "channel_mask_counts": "[[140,1]]",
            "left_crossings": 1,
            "right_crossings": 1,
            "either_crossing": 1,
            "both_crossings": 1,
            "informative_records": 1,
        },
    )
    _assert_rejected_api_and_cli(both_output, "Overlapping crossing anchors")


def test_contig_partition_mismatch_rejected(tmp_path: Path) -> None:
    root = tmp_path / "mismatch"
    _case(
        root,
        [("alpha-positive", 92, "8M20N8M")],
        [("alpha-body", 108, "5M")],
    )
    plan = MeasurementPlan.model_validate_json((root / "out.json").read_bytes())
    beta = scan.Family("beta-family", "beta", 100, 120)
    alpha = plan.reference.contigs[0]
    geometry = scan.RecordGeometry(((108, 113),), (), ())
    with pytest.raises(ValueError, match="contig disagreement"):
        scan._sweep_contig(geometry, 108, 113, alpha, [beta], {}, 0, plan, "measurement", [], [])
    active = {beta.family_id: scan.FamilyAccumulator(beta)}
    with pytest.raises(ValueError, match="contig disagreement"):
        scan._sweep_contig(geometry, 108, 113, alpha, [], active, 0, plan, "measurement", [], [])


def test_true_deletion_span_and_touching_split_positives(tmp_path: Path) -> None:
    deletion_output, deletion = _case(
        tmp_path / "deletion",
        [("positive", 92, "8M20N8M")],
        [("deletion", 100, "10M1D9M")],
    )
    assert (deletion["aligned_read_bases"], deletion["overlapping_deletions"]) == (19, 1)

    span_output, span = _case(
        tmp_path / "span",
        [("positive", 92, "8M20N8M")],
        [("span", 88, "44M")],
    )
    assert (span["complete_spans"], span["aligned_read_bases"]) == (1, 20)

    equality_output, equality = _case(
        tmp_path / "equality",
        [("wide", 92, "8M24N8M")],
        [("touching", 88, "24M1P24M")],
    )
    assert (
        equality["left_crossings"],
        equality["right_crossings"],
        equality["complete_spans"],
    ) == (1, 1, 0)
    read_measurements(deletion_output)
    read_measurements(span_output)
    read_measurements(equality_output)
