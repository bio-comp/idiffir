"""Tests for consolidated pysam SAM/BAM/CRAM depth and splice-junction extraction."""

from __future__ import annotations

from pathlib import Path

import pytest

from iDiffIR.BamfileIO import SpliceJunctionRecord, collect_alignment_evidence
from tests.helpers.alignment_fixture_builder import build_alignment_fixture


def _junction_signature(
    junctions_by_chrom: dict[str, list[SpliceJunctionRecord]],
) -> dict[str, list[tuple[int, int, str, int]]]:
    return {
        chrom: sorted((j.donor, j.acceptor, j.strand, j.count) for j in records)
        for chrom, records in junctions_by_chrom.items()
    }


@pytest.mark.integration
def test_collect_alignment_evidence_matches_between_sam_and_bam(tmp_path: Path) -> None:
    fixture = build_alignment_fixture(tmp_path, repeat_scale=24)

    sam_depths, sam_junctions = collect_alignment_evidence(fixture.sam)
    bam_depths, bam_junctions = collect_alignment_evidence(fixture.bam)

    assert sam_depths.keys() == bam_depths.keys()
    assert sam_depths[fixture.chrom] == bam_depths[fixture.chrom]
    assert _junction_signature(sam_junctions) == _junction_signature(bam_junctions)


@pytest.mark.integration
def test_collect_alignment_evidence_supports_cram_with_reference(tmp_path: Path) -> None:
    fixture = build_alignment_fixture(tmp_path, repeat_scale=24)

    bam_depths, bam_junctions = collect_alignment_evidence(fixture.bam)
    cram_depths, cram_junctions = collect_alignment_evidence(
        fixture.cram,
        reference_fasta=fixture.reference_fasta,
    )

    assert cram_depths[fixture.chrom] == bam_depths[fixture.chrom]
    assert _junction_signature(cram_junctions) == _junction_signature(bam_junctions)


@pytest.mark.integration
def test_collect_alignment_evidence_rejects_missing_cram_reference(tmp_path: Path) -> None:
    fixture = build_alignment_fixture(tmp_path, repeat_scale=8)
    bad_reference = tmp_path / "missing.fa"

    with pytest.raises(FileNotFoundError, match="reference"):
        collect_alignment_evidence(fixture.cram, reference_fasta=bad_reference)


@pytest.mark.integration
def test_collect_alignment_evidence_respects_chromosome_and_count_filters(tmp_path: Path) -> None:
    fixture = build_alignment_fixture(tmp_path, repeat_scale=16)

    depths, junctions = collect_alignment_evidence(
        fixture.bam,
        chromosomes=[fixture.chrom],
        min_junction_count=1,
        min_anchor=1,
    )
    assert set(depths.keys()) == {fixture.chrom}
    assert set(junctions.keys()) == {fixture.chrom}
    assert junctions[fixture.chrom]
    assert all(j.min_anchor >= 1 for j in junctions[fixture.chrom])
