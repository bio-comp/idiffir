"""Tests for versioned Parquet/Pydantic result artifacts and GenomeSpy 1.3.0 specs."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import polars as pl
import pysam
import pytest

from iDiffIR.genomespy import (
    GENOMESPY_SCHEMA_VERSION,
    build_locus_genomespy_spec,
    to_genomespy_interval,
    write_locus_genomespy_spec,
)
from iDiffIR.results import EventStatus, load_result_manifest

ROOT = Path(__file__).resolve().parents[1]
HEADER = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2500}]}


def _write_bam(path: Path, records: list[tuple[int, list[tuple[int, int]]]]) -> Path:
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as out:
        for idx, (start, cigar) in enumerate(sorted(records, key=lambda item: item[0])):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"r{idx}"
            qlen = sum(length for op, length in cigar if op in (0, 1, 4, 7, 8))
            seg.query_sequence = "A" * qlen
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = 60
            seg.cigartuples = cigar
            seg.query_qualities = pysam.qualitystring_to_array("I" * qlen)
            out.write(seg)
    pysam.index(str(path))
    return path


def _build_three_status_fixture(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Build 4 genes spanning tested (G1, G2), untested (G3), and unassessable (G4)."""
    gff = tmp_path / "population.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\tgene\t1\t300\t.\t+\t.\tID=G1;Name=G1\n"
        "chr1\tsynth\tmRNA\t1\t300\t.\t+\t.\tID=G1.1;Parent=G1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=G1.e1;Parent=G1.1\n"
        "chr1\tsynth\texon\t201\t300\t.\t+\t.\tID=G1.e2;Parent=G1.1\n"
        "chr1\tsynth\tgene\t401\t700\t.\t+\t.\tID=G2;Name=G2\n"
        "chr1\tsynth\tmRNA\t401\t700\t.\t+\t.\tID=G2.1;Parent=G2\n"
        "chr1\tsynth\texon\t401\t500\t.\t+\t.\tID=G2.e1;Parent=G2.1\n"
        "chr1\tsynth\texon\t601\t700\t.\t+\t.\tID=G2.e2;Parent=G2.1\n"
        "chr1\tsynth\tgene\t801\t1100\t.\t+\t.\tID=G3;Name=G3\n"
        "chr1\tsynth\tmRNA\t801\t1100\t.\t+\t.\tID=G3.1;Parent=G3\n"
        "chr1\tsynth\texon\t801\t900\t.\t+\t.\tID=G3.e1;Parent=G3.1\n"
        "chr1\tsynth\texon\t1001\t1100\t.\t+\t.\tID=G3.e2;Parent=G3.1\n"
        "chr1\tsynth\tgene\t1201\t1500\t.\t+\t.\tID=G4;Name=G4\n"
        "chr1\tsynth\tmRNA\t1201\t1500\t.\t+\t.\tID=G4.1;Parent=G4\n"
        "chr1\tsynth\texon\t1201\t1300\t.\t+\t.\tID=G4.e1;Parent=G4.1\n"
        "chr1\tsynth\texon\t1401\t1500\t.\t+\t.\tID=G4.e2;Parent=G4.1\n",
        encoding="utf-8",
    )

    def _recs(g1_ir: int) -> list[tuple[int, list[tuple[int, int]]]]:
        recs: list[tuple[int, list[tuple[int, int]]]] = []
        for _ in range(20):
            # G1 exons + G2 exons + G3 exons (no intron coverage in G3)
            recs.extend(
                [
                    (0, [(0, 100)]),
                    (200, [(0, 100)]),
                    (400, [(0, 100)]),
                    (600, [(0, 100)]),
                    (800, [(0, 100)]),
                    (1000, [(0, 100)]),
                ]
            )
        recs.extend([(90, [(0, 120)])] * g1_ir)
        recs.extend([(490, [(0, 120)])] * 5)
        recs.extend([(80, [(0, 20), (3, 100), (0, 20)])] * 25)
        recs.extend([(480, [(0, 20), (3, 100), (0, 20)])] * 25)
        # G4 intentionally has zero mapped reads (unassessable)
        return recs

    b1 = _write_bam(tmp_path / "f1.bam", _recs(g1_ir=18))
    b2 = _write_bam(tmp_path / "f2.bam", _recs(g1_ir=2))
    return gff, b1, b2


@pytest.mark.unit
def test_to_genomespy_interval_conversion_and_validation() -> None:
    assert to_genomespy_interval(1, 100) == (0, 100)
    assert to_genomespy_interval(101, 200) == (100, 200)
    with pytest.raises(ValueError, match="Invalid 1-based closed interval"):
        to_genomespy_interval(0, 10)
    with pytest.raises(ValueError, match="Invalid 1-based closed interval"):
        to_genomespy_interval(50, 40)


@pytest.mark.integration
def test_versioned_artifacts_preserve_full_population_and_genomespy_spec(tmp_path: Path) -> None:
    gff, b1, b2 = _build_three_status_fixture(tmp_path)
    out_dir = tmp_path / "run_out"

    cp = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            str(gff),
            str(b1),
            str(b2),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_tair10",
            "--genomespy-spec",
            "-o",
            str(out_dir),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp.returncode == 0, cp.stdout + cp.stderr

    manifest_path = out_dir / "artifacts" / "manifest.json"
    manifest = load_result_manifest(manifest_path, verify_hashes=True)
    assert manifest.schema_version == "1.0.0"
    assert manifest.reference.assembly == "synth_tair10"
    assert manifest.population.total_events == 4
    assert manifest.population.tested == 2
    assert manifest.population.untested == 1
    assert manifest.population.unassessable == 1

    events_df = pl.read_parquet(out_dir / "artifacts" / "events.parquet")
    by_gene = {row["gene_id"]: row for row in events_df.to_dicts()}
    assert by_gene["G1"]["status"] == EventStatus.TESTED.value
    assert by_gene["G2"]["status"] == EventStatus.TESTED.value
    assert by_gene["G3"]["status"] == EventStatus.UNTESTED.value
    assert by_gene["G3"]["status_reason"] == "below_coverage_threshold"
    assert by_gene["G4"]["status"] == EventStatus.UNASSESSABLE.value
    assert by_gene["G4"]["status_reason"] == "zero_condition_expression"

    # Verify GenomeSpy 1.3.0 spec emitted for G1
    spec_path = out_dir / "genomespy" / "G1.genomespy.json"
    assert spec_path.is_file()
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    assert spec["assembly"] == "synth_tair10"
    assert "synth_tair10" in spec["genomes"]
    assert spec["resolve"] == {"scale": {"x": "shared"}}
    assert f"genomespy_schema={GENOMESPY_SCHEMA_VERSION}" in spec["description"]

    tracks = spec["vconcat"]
    track_names = [t["name"] for t in tracks]
    assert track_names[0] == "G1_transcripts"
    assert track_names[1] == "G1_events"
    assert "coverage_factor1_rep1" in track_names
    assert "coverage_factor2_rep1" in track_names
    assert track_names[-1] == "G1_junctions"

    # Exact 1-based closed [101, 200] -> GenomeSpy 0-based half-open [100, 200)
    event_vals = tracks[1]["data"]["values"]
    assert len(event_vals) == 1
    assert event_vals[0]["event_id"] == "G1:IR:101-200"
    assert (event_vals[0]["start"], event_vals[0]["end"]) == (100, 200)

    # Standalone CLI export works and fails closed on assembly mismatch or missing gene
    cli_spec = tmp_path / "cli_g2.genomespy.json"
    cp_gs = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "export_genomespy_spec.py"),
            "--manifest",
            str(manifest_path),
            "--gene",
            "G2",
            "--assembly",
            "synth_tair10",
            "-o",
            str(cli_spec),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_gs.returncode == 0, cp_gs.stdout + cp_gs.stderr
    assert cli_spec.is_file()

    with pytest.raises(ValueError, match="Reference assembly mismatch"):
        build_locus_genomespy_spec(manifest_path, gene_id="G1", expected_assembly="wrong_asm")
    with pytest.raises(ValueError, match="not found"):
        build_locus_genomespy_spec(manifest_path, gene_id="NONEXISTENT")

    # Direct write_locus_genomespy_spec with hash verification enabled
    write_locus_genomespy_spec(
        manifest_path,
        gene_id="G1",
        output_path=tmp_path / "direct.json",
        verify_hashes=True,
    )
    assert (tmp_path / "direct.json").is_file()

    # Tampered Parquet table must fail SHA-256 verification
    events_path = out_dir / "artifacts" / "events.parquet"
    events_path.write_bytes(events_path.read_bytes() + b"corrupt")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        load_result_manifest(manifest_path, verify_hashes=True)
