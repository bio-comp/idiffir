"""Discriminating CIGAR, flag, record-identity, and family-sweep controls."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pysam

from iDiffIR.measurement_bundle import read_measurements
from tests.helpers.measurement_fixtures import (
    digest,
    frozen_catalog,
    measurement_plan,
    write_bam,
)
from tests.test_measurement_contract import _build, _custom_catalog


def _records_bam(root: Path, records: list[dict[str, Any]]) -> dict[str, Any]:
    path = root / "records.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "toy", "LN": 300}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as stream:
        for values in sorted(records, key=lambda item: (item.get("start", -1), item["name"])):
            read = pysam.AlignedSegment(stream.header)
            read.query_name = values["name"]
            read.reference_id = values.get("reference_id", 0)
            read.reference_start = values.get("start", 92)
            read.flag = values.get("flag", 0)
            read.mapping_quality = values.get("mapq", 60)
            read.cigarstring = values.get("cigar", "8M20N8M")
            read.set_tags(values.get("tags", [("NH", 1, "i")]))
            stream.write(read)
    pysam.index(str(path))
    index = Path(str(path) + ".bai")
    return {
        "sample_id": "records",
        "specimen_id": "records-specimen",
        "library_id": "records-library",
        "role": "held_out",
        "bam": path.name,
        "bam_sha256": digest(path.read_bytes()),
        "index": index.name,
        "index_sha256": digest(index.read_bytes()),
        "aligner": "literal-flags",
        "alignment_provenance": "explicit independent record controls",
    }


def test_all_eligibility_reasons_reconcile_and_xs_reverse_are_ignored(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    records: list[dict[str, Any]] = [
        {"name": "eligible-tagged-reverse", "flag": 16, "tags": [("NH", 1, "i"), ("XS", "-", "A")]},
        {"name": "unmapped", "flag": 4, "reference_id": -1, "start": -1},
        {"name": "secondary", "flag": 256},
        {"name": "supplementary", "flag": 2048},
        {"name": "duplicate", "flag": 1024},
        {"name": "qc-failed", "flag": 512},
        {"name": "mapq255", "mapq": 255},
        {"name": "low-mapq", "mapq": 19},
        {"name": "missing-nh", "tags": []},
        {"name": "nh2", "tags": [("NH", 2, "i")]},
        {"name": "string-nh", "tags": [("NH", "1", "Z")]},
        {"name": "duplicate-nh", "tags": [("NH", 1, "i"), ("NH", 1, "i")]},
    ]
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [_records_bam(tmp_path, records)]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (audit,) = tables["audit"].to_dicts()
    expected = {
        "total_records": 12,
        "eligible": 1,
        "unmapped": 1,
        "secondary": 1,
        "supplementary": 1,
        "duplicate": 1,
        "qc_failed": 1,
        "mapping_quality": 2,
        "unverified_unique": 4,
        "sequential_records": 12,
        "indexed_records": 11,
    }
    assert {key: audit[key] for key in expected} == expected
    assert tables["evidence"]["raw_skips"].to_list() == [1]
    assert json.loads(audit["contig_record_counts"]) == [["toy", 11]]
    assert json.loads(audit["contig_eligible_counts"]) == [["toy", 1]]


def test_repeated_qnames_and_mates_remain_alignment_records(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [
        _records_bam(
            tmp_path,
            [
                {"name": "shared", "flag": 1 | 64},
                {"name": "shared", "flag": 1 | 128},
            ],
        )
    ]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert row["raw_skips"] == row["passing_skips"] == row["informative_records"] == 2


def test_multi_n_mixed_match_operations_and_clipping(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [
        _records_bam(
            tmp_path,
            [
                {"name": "multi-n", "cigar": "8M20N5M10N5M"},
                {"name": "mixed", "cigar": "3M2=3X20N3M2=3X"},
                {"name": "clipped", "cigar": "2S8M20N8M2S"},
            ],
        )
    ]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert row["raw_skips"] == 3
    assert row["passing_skips"] == 2
    assert row["failed_anchor_skips"] == 1
    assert row["aligned_read_bases"] == 0  # all three records split at the exact N
    assert row["informative_records"] == 3


def test_adjacent_families_flush_at_batch_edges(tmp_path: Path) -> None:
    discovery_rows = [("first", 92, "8M20N8M"), ("second", 112, "8M20N8M")]
    catalog, catalog_id = _custom_catalog(tmp_path, discovery_rows=discovery_rows)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [write_bam(tmp_path, "batch", [("span-both", 100, "40M")])]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    assert tables["evidence"].height == 2
    assert tables["evidence"].sort("start0").select(
        "start0", "complete_spans", "informative_records"
    ).rows() == [(100, 1, 1), (120, 1, 1)]
    assert tables["coverage"].sort("start0").select("start0", "end0", "depth").rows() == [
        (100, 120, 1),
        (120, 140, 1),
    ]


def test_one_base_shift_is_not_an_exact_skip(tmp_path: Path) -> None:
    catalog, catalog_id = _custom_catalog(tmp_path, discovery_rows=[("shifted", 93, "8M20N8M")])
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [write_bam(tmp_path, "shifted-truth", [("span", 100, "21M")])]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert row["start0"] == 101
    assert row["raw_skips"] == 0
    assert row["complete_spans"] == row["informative_records"] == 1
    assert tables["coverage"].select("start0", "end0", "depth").rows() == [(101, 121, 1)]


def test_partial_deletion_depth_gap_and_mixed_span_deletion(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [
        _records_bam(
            tmp_path,
            [
                {"name": "partial-deletion", "start": 100, "cigar": "5M5D10M"},
                {"name": "mixed-right-deletion", "start": 95, "cigar": "5M5D40M"},
                {"name": "complete-deletion", "start": 80, "cigar": "20M20D20M"},
            ],
        )
    ]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (row["overlapping_deletions"], row["complete_deletions"]) == (3, 1)
    assert (row["right_crossings"], row["mixed_evidence"]) == (1, 1)
    assert row["complete_spans"] == 0
    assert (row["aligned_read_bases"], row["effective_bases"]) == (30, 20)
    assert tables["coverage"].select("start0", "end0", "depth").rows() == [
        (100, 110, 1),
        (110, 120, 2),
    ]


def test_terminal_contig_edge_cannot_fabricate_right_crossing(tmp_path: Path) -> None:
    catalog, catalog_id = _custom_catalog(tmp_path, discovery_rows=[], terminal_annotation=True)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [write_bam(tmp_path, "terminal-truth", [("terminal", 272, "8M19N")])]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (row["start0"], row["end0"]) == (280, 299)
    assert (row["raw_skips"], row["passing_skips"]) == (1, 0)
    assert (row["left_crossings"], row["right_crossings"]) == (0, 0)
    assert row["complete_spans"] == 0
