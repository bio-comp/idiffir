"""Subprocess-isolated scaling fixture generation and serial/producer comparison."""

from __future__ import annotations

import argparse
import json
import resource
import time
from pathlib import Path
from typing import Any

import pysam

from iDiffIR.discovery import build_catalog
from iDiffIR.measurement import (
    HISTORICAL_READ_ELIGIBILITY_POLICY,
    measure_sample_intron_evidence,
)
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_producer import build_measurements
from tests.helpers.measurement_fixtures import digest


def _bam(
    root: Path, name: str, starts: list[int], length: int, *, body: int = 20
) -> dict[str, Any]:
    path = root / f"{name}.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "toy", "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as stream:
        for index, start in enumerate(starts):
            read = pysam.AlignedSegment(stream.header)
            read.query_name = f"{name}-{index}"
            read.reference_id = 0
            read.reference_start = start - 8
            read.cigarstring = f"8M{body}N8M"
            read.mapping_quality = 60
            read.set_tag("NH", 1)
            stream.write(read)
    pysam.index(str(path))
    bai = Path(str(path) + ".bai")
    return {
        "sample_id": name,
        "specimen_id": f"specimen-{name}",
        "library_id": f"library-{name}",
        "role": "held_out",
        "bam": path.name,
        "bam_sha256": digest(path.read_bytes()),
        "index": bai.name,
        "index_sha256": digest(bai.read_bytes()),
        "aligner": "scaling-fixture",
        "alignment_provenance": "fixed-density literal records",
    }


def prepare(root: Path, events: int, *, dense: bool) -> None:
    root.mkdir(parents=True)
    body = 40 if dense else 20
    starts = (
        [100 + index for index in range(events)]
        if dense
        else [100 + 200 * index for index in range(events)]
    )
    length = max(starts) + body + 100
    fasta = root / "reference.fa"
    fasta.write_text(">toy\n" + "A" * length + "\n", encoding="utf-8")
    ref = {
        "assembly": "fixture:scaling-v1",
        "fasta": fasta.name,
        "fasta_sha256": digest(fasta.read_bytes()),
        "contigs": [{"id": "toy", "length": length, "sha256": digest(b"A" * length)}],
    }
    discovery = _bam(root, "discovery", starts, length, body=body)
    discovery["role"] = "discovery"
    request = {
        "schema_version": "1.0.0",
        "reference": ref,
        "samples": [discovery],
        "policy": {
            "strand": "unstranded",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_anchor": 8,
            "min_observations": 1,
            "min_specimens": 1,
        },
    }
    request_path = root / "discovery.json"
    request_path.write_text(json.dumps(request), encoding="utf-8")
    catalog = build_catalog(request_path, root / "catalog")
    samples = [_bam(root, f"sample-{index}", starts, length, body=body) for index in (1, 2)]
    plan = {
        "schema_version": "1.0.0",
        "expected_catalog_id": catalog.catalog_id,
        "reference": ref,
        "samples": samples,
        "policy": {
            "strand": "unstranded",
            "count_unit": "alignment_record",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_skip_anchor": 8,
            "min_boundary_anchor": 1,
            "min_informative_records": 1,
        },
    }
    (root / "samples.json").write_text(json.dumps(plan), encoding="utf-8")


def _receipt(elapsed: float) -> dict[str, Any]:
    return {
        "elapsed_seconds": elapsed,
        "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }


def producer(root: Path) -> dict[str, Any]:
    before = time.perf_counter()
    manifest = build_measurements(root / "samples.json", root / "catalog", root / "measurements")
    elapsed = time.perf_counter() - before
    _, tables = read_measurements(root / "measurements")
    audit = tables["audit"].to_dicts()
    return {
        "measurement_id": manifest.measurement_id,
        "whole_file_hashes": sum(row["whole_file_hashes"] for row in audit),
        "file_opens": sum(row["file_opens"] for row in audit),
        "sequential_records": sum(row["sequential_records"] for row in audit),
        "indexed_records": sum(row["indexed_records"] for row in audit),
        **_receipt(elapsed),
    }


def _runs(depths: tuple[int, ...], start: int) -> list[tuple[int, int, int]]:
    result: list[tuple[int, int, int]] = []
    run_start = 0
    for index in range(1, len(depths) + 1):
        if index == len(depths) or depths[index] != depths[run_start]:
            result.append((start + run_start, start + index, depths[run_start]))
            run_start = index
    return result


def oracle(root: Path) -> dict[str, Any]:
    before = time.perf_counter()
    _, tables = read_measurements(root / "measurements")
    samples = [f"sample-{index}" for index in (1, 2)]
    evidence = {(row["family_id"], row["sample_id"]): row for row in tables["evidence"].to_dicts()}
    coverage = tables["coverage"].to_dicts()
    compared = 0
    for family in tables["evidence"].unique(subset=["family_id"]).sort("start0").to_dicts():
        start, end = family["start0"], family["end0"]
        for sample in samples:
            scalar = measure_sample_intron_evidence(
                root / f"{sample}.bam",
                sample_id=sample,
                chrom="toy",
                intron_start=start + 1,
                intron_end=end,
                strand=".",
                policy=HISTORICAL_READ_ELIGIBILITY_POLICY,
                min_boundary_anchor=1,
                min_informative_reads=1,
            )
            row = evidence[(family["family_id"], sample)]
            actual = (
                scalar.excision_junction_reads,
                scalar.left_boundary_reads,
                scalar.right_boundary_reads,
                scalar.exon_intron_boundary_reads,
                scalar.complete_intron_spanning_reads,
                scalar.intronic_deletion_reads,
                scalar.complete_intron_deletion_reads,
                scalar.informative_observations,
            )
            expected = (
                row["raw_skips"],
                row["left_crossings"],
                row["right_crossings"],
                row["either_crossing"],
                row["complete_spans"],
                row["overlapping_deletions"],
                row["complete_deletions"],
                row["informative_records"],
            )
            if actual != expected:
                raise AssertionError((family["family_id"], sample, actual, expected))
            if scalar.intronic_body_depths is None:
                raise AssertionError("Present scalar cell lacks depth")
            expected_runs = _runs(scalar.intronic_body_depths, start)
            actual_runs = [
                (run["start0"], run["end0"], run["depth"])
                for run in coverage
                if run["family_id"] == family["family_id"] and run["sample_id"] == sample
            ]
            if actual_runs != expected_runs:
                raise AssertionError((family["family_id"], sample, actual_runs, expected_runs))
            compared += 1
    elapsed = time.perf_counter() - before
    return {
        "full_cell_equality": True,
        "compared_cells": compared,
        "serial_file_opens": compared,
        "serial_whole_file_hashes": compared,
        "serial_records_visited": compared,
        **_receipt(elapsed),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["prepare", "producer", "oracle"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--events", type=int)
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    if args.mode == "prepare":
        if args.events is None:
            parser.error("prepare requires --events")
        prepare(args.root, args.events, dense=args.dense)
        result: dict[str, Any] = {"prepared": args.events, "dense": args.dense}
    else:
        result = producer(args.root) if args.mode == "producer" else oracle(args.root)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
