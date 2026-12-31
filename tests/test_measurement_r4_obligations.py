"""R4 mask-obligation and deletion-capacity controls."""

from __future__ import annotations

from pathlib import Path

import polars as pl

from iDiffIR.measurement_contract import Row
from tests.test_measurement_r1_reader import _assert_rejected_api_and_cli, _reseal, _table
from tests.test_measurement_r3_geometry import _case


def _mutate(output: Path, updates: Row) -> None:
    evidence = _table(output, "evidence").to_dicts()[0]
    family: object = evidence["family_id"]
    assert isinstance(family, str)
    evidence.update(updates)
    assessments = _table(output, "assessments").to_dicts()
    for assessment in assessments:
        if assessment["family_id"] == family:
            for key in ("support", "adequacy", "reason"):
                if key in updates:
                    assessment[key] = updates[key]
    _reseal(
        output,
        {
            "evidence": pl.DataFrame([evidence], schema=_table(output, "evidence").schema),
            "assessments": pl.DataFrame(assessments, schema=_table(output, "assessments").schema),
        },
    )


def test_left_crossing_requires_mandatory_body_coverage(tmp_path: Path) -> None:
    output, source = _case(
        tmp_path / "left",
        [("positive", 92, "8M20N8M")],
        [("first", 100, "6M"), ("second", 106, "6M")],
    )
    assert source["channel_mask_counts"] == "[[128,2]]"
    assert source["aligned_read_bases"] == 12
    _mutate(
        output,
        {
            "channel_mask_counts": "[[128,1],[132,1]]",
            "left_crossings": 1,
            "either_crossing": 1,
            "informative_records": 1,
            "covered_bases": 12,
            "mean_depth": 0.6,
            "support": "sufficient",
            "adequacy": "sufficient",
            "reason": "adequate",
        },
    )
    _assert_rejected_api_and_cli(output, "mandatory mask intervals")


def test_deletion_capacity_cannot_hide_behind_other_records(tmp_path: Path) -> None:
    output, source = _case(
        tmp_path / "capacity",
        [("positive", 92, "8M20N8M")],
        [("split", 88, "24M1P8M"), ("right", 112, "8M")],
    )
    assert source["channel_mask_counts"] == "[[128,1],[132,1]]"
    _mutate(
        output,
        {
            "channel_mask_counts": "[[128,1],[164,1]]",
            "overlapping_deletions": 1,
            "mixed_evidence": 1,
        },
    )
    _assert_rejected_api_and_cli(output, "capacity for overlapping deletions")


def test_one_base_body_requires_span(tmp_path: Path) -> None:
    output, source = _case(
        tmp_path / "single-span",
        [("positive", 92, "8M1N8M")],
        [("single", 100, "1M")],
    )
    assert source["channel_mask_counts"] == "[[144,1]]"
    _mutate(
        output,
        {
            "channel_mask_counts": "[[128,1]]",
            "complete_spans": 0,
            "informative_records": 0,
            "support": "insufficient",
            "adequacy": "insufficient",
            "reason": "below_min_informative_records",
        },
    )
    _assert_rejected_api_and_cli(output, "One-base BODY requires SPAN")


def test_one_base_overlapping_deletion_requires_complete(tmp_path: Path) -> None:
    output, source = _case(
        tmp_path / "single-deletion",
        [("positive", 92, "8M1N8M")],
        [("deletion", 92, "8M1D8M")],
    )
    assert source["channel_mask_counts"] == "[[96,1]]"
    _mutate(
        output,
        {
            "channel_mask_counts": "[[32,1]]",
            "complete_deletions": 0,
        },
    )
    _assert_rejected_api_and_cli(output, "One-base overlapping deletion")
