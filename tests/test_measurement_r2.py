"""R2 controls for terminal clipping, aggregate feasibility, and source inventory."""

from __future__ import annotations

import json
from pathlib import Path
from typing import NotRequired, TypedDict

import polars as pl
import pytest

from iDiffIR.discovery_contract import canonical_hash
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import MeasurementManifest, Row
from tests.helpers.measurement_fixtures import frozen_catalog, measurement_plan
from tests.test_measurement_contract import _build
from tests.test_measurement_evidence import _records_bam
from tests.test_measurement_r1_contig_cigar import _two_contig_case
from tests.test_measurement_r1_reader import (
    _assert_rejected_api_and_cli,
    _golden,
    _reseal,
    _table,
)


class RecordFixture(TypedDict):
    name: str
    start: int
    cigar: str
    mapq: NotRequired[int]
    flag: NotRequired[int]


def _measure_records(
    root: Path, records: list[RecordFixture], name: str
) -> tuple[Path, MeasurementManifest]:
    case = root / name
    case.mkdir(parents=True)
    catalog, catalog_id = frozen_catalog(case)
    plan = measurement_plan(case, catalog_id)
    plan["samples"] = [_records_bam(case, [dict(record) for record in records])]
    return _build(case, catalog, catalog_id, plan, name)


@pytest.mark.parametrize(
    ("cigar", "expected"),
    [
        ("5H2S36M", (20, 1, 1, 1, 1)),
        ("36M3S4H", (20, 1, 1, 1, 1)),
        ("5H2S36M3S4H", (20, 1, 1, 1, 1)),
        ("2S36M3S", (20, 1, 1, 1, 1)),
        ("5H36M4H", (20, 1, 1, 1, 1)),
    ],
)
def test_terminal_soft_clipping_inside_hard_clipping(
    tmp_path: Path, cigar: str, expected: tuple[int, int, int, int, int]
) -> None:
    output, _ = _measure_records(tmp_path, [{"name": "clip", "start": 92, "cigar": cigar}], "valid")
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (
        row["aligned_read_bases"],
        row["left_crossings"],
        row["right_crossings"],
        row["complete_spans"],
        row["informative_records"],
    ) == expected


def test_terminal_clipping_on_exact_skip(tmp_path: Path) -> None:
    output, _ = _measure_records(
        tmp_path,
        [{"name": "junction", "start": 92, "cigar": "5H2S8M20N8M3S4H"}],
        "junction",
    )
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (row["raw_skips"], row["passing_skips"], row["aligned_read_bases"]) == (1, 1, 0)


@pytest.mark.parametrize(
    ("start", "cigar"),
    [(5, "5M0D5M"), (105, "5M0D5M"), (92, "18M1S18M"), (92, "18M1H18M")],
)
def test_invalid_internal_clipping_and_zero_length_operations(
    tmp_path: Path, start: int, cigar: str
) -> None:
    with pytest.raises(ValueError, match="CIGAR|operation|clipping"):
        _measure_records(tmp_path, [{"name": "bad", "start": start, "cigar": cigar}], "bad")


def test_malformed_record_is_validated_before_eligibility(tmp_path: Path) -> None:
    cases: tuple[tuple[str, RecordFixture], ...] = (
        ("low", {"name": "low", "start": 92, "cigar": "5M0D5M", "mapq": 5}),
        ("dup", {"name": "dup", "start": 92, "cigar": "18M1S18M", "flag": 1024}),
    )
    for name, record in cases:
        with pytest.raises(ValueError, match="CIGAR|operation|clipping"):
            _measure_records(tmp_path, [record], name)


def test_valid_excluded_records_only_contribute_exclusions(tmp_path: Path) -> None:
    cases: tuple[tuple[str, RecordFixture, str], ...] = (
        ("low", {"name": "low", "start": 92, "cigar": "36M", "mapq": 5}, "mapping_quality"),
        ("dup", {"name": "dup", "start": 92, "cigar": "36M", "flag": 1024}, "duplicate"),
    )
    for name, record, reason in cases:
        output, _ = _measure_records(tmp_path, [record], name)
        _, tables = read_measurements(output)
        (audit,) = tables["audit"].to_dicts()
        assert audit[reason] == 1 and audit["eligible"] == 0
        assert tables["evidence"].select("raw_skips", "complete_spans").rows() == [(0, 0)]


def _alpha_bundle(base: Path) -> Path:
    base.mkdir(parents=True, exist_ok=True)
    catalog, plan = _two_contig_case(base)
    output, _ = _build(base, catalog, str(plan["expected_catalog_id"]), plan)
    return output


def _alpha_rows(output: Path) -> tuple[Path, Row, Row]:
    evidence: Row = next(
        row for row in _table(output, "evidence").to_dicts() if row["contig"] == "alpha"
    )
    family = evidence["family_id"]
    assert isinstance(family, str)
    assessment: Row = next(
        row for row in _table(output, "assessments").to_dicts() if row["family_id"] == family
    )
    return output, evidence, assessment


def test_impossible_left_and_right_crossing_sufficiency(tmp_path: Path) -> None:
    for name, mask, field in (("left", 132, "left_crossings"), ("right", 136, "right_crossings")):
        base = tmp_path / name
        output = _alpha_bundle(base)
        output, evidence, assessment = _alpha_rows(output)
        event_id = assessment["event_id"]
        assert isinstance(event_id, str)
        updates: Row = {
            "channel_mask_counts": f"[[{mask},1]]",
            field: 1,
            "either_crossing": 1,
            "informative_records": 1,
            "support": "sufficient",
            "adequacy": "sufficient",
            "reason": "adequate",
        }
        for key, value in updates.items():
            evidence[key] = value
            assessment[key] = value
        frames = {
            "evidence": pl.DataFrame(
                [
                    evidence if row["contig"] == "alpha" else row
                    for row in _table(output, "evidence").to_dicts()
                ],
                schema=_table(output, "evidence").schema,
            ),
            "assessments": pl.DataFrame(
                [
                    assessment if row["event_id"] == event_id else row
                    for row in _table(output, "assessments").to_dicts()
                ],
                schema=_table(output, "assessments").schema,
            ),
        }
        _reseal(output, frames)
        _assert_rejected_api_and_cli(output, "Crossing anchor")


def test_body_record_minimum_rejected(tmp_path: Path) -> None:
    cases = [
        (
            "three-body-one-base",
            {
                "channel_mask_counts": "[[128,3]]",
                "raw_skips": 0,
                "passing_skips": 0,
                "failed_anchor_skips": 0,
                "left_crossings": 0,
                "right_crossings": 0,
                "either_crossing": 0,
                "both_crossings": 0,
                "complete_spans": 0,
                "overlapping_deletions": 0,
                "complete_deletions": 0,
                "informative_records": 0,
                "mixed_evidence": 0,
                "aligned_read_bases": 1,
                "covered_bases": 1,
                "mean_depth": 0.05,
            },
            [(100, 101, 1), (101, 120, 0)],
        ),
        (
            "two-spans-plus-body",
            {
                "channel_mask_counts": "[[128,1],[144,2]]",
                "raw_skips": 0,
                "passing_skips": 0,
                "failed_anchor_skips": 0,
                "left_crossings": 0,
                "right_crossings": 0,
                "either_crossing": 0,
                "both_crossings": 0,
                "complete_spans": 2,
                "overlapping_deletions": 0,
                "complete_deletions": 0,
                "informative_records": 2,
                "mixed_evidence": 0,
                "aligned_read_bases": 40,
                "covered_bases": 20,
                "mean_depth": 2.0,
            },
            [(100, 120, 2)],
        ),
    ]
    for name, updates, runs in cases:
        folder = tmp_path / name
        folder.mkdir()
        output, _ = _golden(folder)
        evidence = _table(output, "evidence").to_dicts()[0]
        evidence.update(updates)
        evidence_frame = pl.DataFrame([evidence], schema=_table(output, "evidence").schema)
        coverage = _table(output, "coverage")
        family = evidence["family_id"]
        rows = [
            {
                "family_id": family,
                "sample_id": "golden",
                "start0": start,
                "end0": end,
                "depth": depth,
            }
            for start, end, depth in runs
        ]
        _reseal(
            output,
            {
                "evidence": evidence_frame,
                "coverage": pl.DataFrame(rows, schema=coverage.schema),
            },
        )
        _assert_rejected_api_and_cli(output, "BODY records")


def test_two_spans_one_interior_base_positive_control(tmp_path: Path) -> None:
    output, _ = _golden(tmp_path)
    evidence = _table(output, "evidence").to_dicts()[0]
    evidence.update(
        channel_mask_counts="[[128,1],[144,2]]",
        raw_skips=0,
        passing_skips=0,
        failed_anchor_skips=0,
        left_crossings=0,
        right_crossings=0,
        either_crossing=0,
        both_crossings=0,
        complete_spans=2,
        overlapping_deletions=0,
        complete_deletions=0,
        informative_records=2,
        mixed_evidence=0,
        aligned_read_bases=41,
        covered_bases=20,
        mean_depth=2.05,
    )
    evidence_frame = pl.DataFrame([evidence], schema=_table(output, "evidence").schema)
    coverage = _table(output, "coverage")
    family = evidence["family_id"]
    rows = [
        {"family_id": family, "sample_id": "golden", "start0": 100, "end0": 101, "depth": 3},
        {"family_id": family, "sample_id": "golden", "start0": 101, "end0": 120, "depth": 2},
    ]
    _reseal(
        output, {"evidence": evidence_frame, "coverage": pl.DataFrame(rows, schema=coverage.schema)}
    )
    read_measurements(output)


def test_duplicate_and_nonscalar_metadata_and_null_coverage(tmp_path: Path) -> None:
    cases = [
        (
            "duplicate",
            "samples",
            "bam_contig_names_json",
            '{"toy":"no_such_alias","toy":"toy"}',
            "Duplicate JSON key",
        ),
        (
            "nonscalar",
            "samples",
            "contig_evidence_json",
            '{"toy":["name_and_length"]}',
            "nonscalar",
        ),
        ("null-depth", "coverage", "depth", None, "noninteger"),
        ("null-end", "coverage", "end0", None, "noninteger"),
    ]
    for name, table_name, field, value, reason in cases:
        base = tmp_path / name
        output = _alpha_bundle(base)
        frame = _table(output, table_name)
        changed = frame.with_columns(pl.lit(value, dtype=frame.schema[field]).alias(field))
        _reseal(output, {table_name: changed})
        _assert_rejected_api_and_cli(output, reason)


def _inventory_case(tmp_path: Path, name: str, sources: list[dict[str, str]]) -> None:
    output = _alpha_bundle(tmp_path / name)
    values = json.loads((output / "manifest.json").read_bytes())
    values["executable"]["sources"] = sources
    values["executable"]["source_sha256"] = canonical_hash(
        [(source["path"], source["sha256"]) for source in sources]
    )
    (output / "manifest.json").write_text(json.dumps(values))
    _reseal(output)
    _assert_rejected_api_and_cli(output, "source inventory")


def test_required_executable_source_inventory(tmp_path: Path) -> None:
    output = _alpha_bundle(tmp_path / "base")
    values = json.loads((output / "manifest.json").read_bytes())
    sources = values["executable"]["sources"]
    for name in ("BamfileIO.py", "annotation.py"):
        _inventory_case(
            tmp_path,
            f"omit-{name}",
            [source for source in sources if not source["path"].endswith(name)],
        )
    _inventory_case(tmp_path, "empty-path", [{"path": "", "sha256": "0" * 64}])
    _inventory_case(tmp_path, "duplicate", [sources[0], sources[0], *sources[1:]])
    for name, path in (
        ("whole-path-dot", "."),
        ("embedded-nul", "src/abc\x00.py"),
        ("parent-traversal", "extra/../extra.py"),
    ):
        _inventory_case(
            tmp_path,
            name,
            sorted([{"path": path, "sha256": "a" * 64}, *sources], key=lambda item: item["path"]),
        )

    output = _alpha_bundle(tmp_path / "aggregate")
    values = json.loads((output / "manifest.json").read_bytes())
    values["executable"]["source_sha256"] = "0" * 64
    (output / "manifest.json").write_text(json.dumps(values))
    _reseal(output)
    _assert_rejected_api_and_cli(output, "source inventory")
