"""Literal synthetic catalogs and BAM observations for cohort measurement tests."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import pysam

from iDiffIR.discovery import build_catalog

GOLDEN_ROWS = [
    ("weak-left", 90, "10M20N2M"),
    ("positive", 92, "8M20N8M"),
    ("span", 92, "36M"),
    ("deletion", 92, "8M20D8M"),
    ("weak-right", 98, "2M20N10M"),
    ("span-without-crossing", 100, "20M"),
    ("body-only", 108, "5M"),
]
DOT_EVENT = "3dbfee2e656bba9c5112f63ccc5ca93d839b9b987087c75db61216a2bf28c17a"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_bam(
    root: Path,
    name: str,
    rows: list[tuple[str, int, str]],
    *,
    contig: str = "toy",
    length: int = 300,
    index_kind: str = "bai",
    note: str | None = None,
) -> dict[str, Any]:
    path = root / f"{name}.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    if note is not None:
        header["CO"] = [note]
    with pysam.AlignmentFile(str(path), "wb", header=header) as stream:
        for read_name, start, cigar in sorted(rows, key=lambda row: (row[1], row[0])):
            read = pysam.AlignedSegment(stream.header)
            read.query_name = read_name
            read.reference_id = 0
            read.reference_start = start
            read.cigarstring = cigar
            read.mapping_quality = 60
            read.set_tag("NH", 1)
            stream.write(read)
    if index_kind == "csi":
        pysam.index(str(path), "-c")
        index = Path(str(path) + ".csi")
    else:
        pysam.index(str(path))
        index = Path(str(path) + ".bai")
    return {
        "sample_id": name,
        "specimen_id": f"specimen-{name}",
        "library_id": f"library-{name}",
        "role": "held_out",
        "bam": path.name,
        "bam_sha256": digest(path.read_bytes()),
        "index": index.name,
        "index_sha256": digest(index.read_bytes()),
        "aligner": "literal-fixture",
        "alignment_provenance": "hand-authored coordinate records",
    }


def reference(root: Path) -> dict[str, Any]:
    fasta = root / "reference.fa"
    fasta.write_text(">toy\n" + "A" * 300 + "\n", encoding="utf-8")
    return {
        "assembly": "fixture:toy-v1",
        "fasta": fasta.name,
        "fasta_sha256": digest(fasta.read_bytes()),
        "contigs": [{"id": "toy", "length": 300, "sha256": digest(b"A" * 300)}],
    }


def frozen_catalog(root: Path) -> tuple[Path, str]:
    discovery = write_bam(root, "discovery", [("discovery-positive", 92, "8M20N8M")])
    discovery["role"] = "discovery"
    request: dict[str, Any] = {
        "schema_version": "1.0.0",
        "reference": reference(root),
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
    path = root / "discovery.json"
    path.write_text(json.dumps(request), encoding="utf-8")
    output = root / "frozen"
    manifest = build_catalog(path, output)
    return output, manifest.catalog_id


def measurement_plan(root: Path, catalog_id: str) -> dict[str, Any]:
    plan: dict[str, Any] = {
        "schema_version": "1.0.0",
        "expected_catalog_id": catalog_id,
        "reference": reference(root),
        "samples": [write_bam(root, "golden", GOLDEN_ROWS)],
        "policy": {
            "strand": "unstranded",
            "count_unit": "alignment_record",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_skip_anchor": 8,
            "min_boundary_anchor": 1,
            "min_informative_records": 6,
        },
    }
    return plan


def write_plan(root: Path, plan: dict[str, Any]) -> Path:
    path = root / "samples.json"
    path.write_text(json.dumps(plan), encoding="utf-8")
    return path
