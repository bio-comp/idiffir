"""R1 regressions for contig isolation, CIGAR validation, and context fields."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pysam
import pytest
from pydantic import ValidationError

from iDiffIR.discovery import build_catalog
from iDiffIR.discovery_catalog import read_catalog
from iDiffIR.measurement import (
    HISTORICAL_READ_ELIGIBILITY_POLICY,
    measure_sample_intron_evidence,
)
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_producer import build_measurements
from tests.helpers.measurement_fixtures import digest, frozen_catalog, measurement_plan
from tests.test_measurement_contract import _build, _custom_catalog
from tests.test_measurement_evidence import _records_bam


def _reference(root: Path, contigs: tuple[str, ...]) -> dict[str, Any]:
    fasta = root / "reference.fa"
    fasta.write_text("".join(f">{name}\n{'A' * 300}\n" for name in contigs), encoding="utf-8")
    return {
        "assembly": "fixture:r1-two-contigs",
        "fasta": fasta.name,
        "fasta_sha256": digest(fasta.read_bytes()),
        "contigs": [{"id": name, "length": 300, "sha256": digest(b"A" * 300)} for name in contigs],
    }


def _bam(
    root: Path,
    name: str,
    contigs: tuple[str, ...],
    rows: list[tuple[str, int, str, str]],
) -> dict[str, Any]:
    path = root / f"{name}.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": contig, "LN": 300} for contig in contigs],
    }
    order = {contig: index for index, contig in enumerate(contigs)}
    with pysam.AlignmentFile(str(path), "wb", header=header) as stream:
        for contig, start, cigar, read_name in sorted(
            rows, key=lambda row: (order[row[0]], row[1], row[3])
        ):
            read = pysam.AlignedSegment(stream.header)
            read.query_name = read_name
            read.reference_id = order[contig]
            read.reference_start = start
            read.cigarstring = cigar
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
        "aligner": "r1-literal",
        "alignment_provenance": "independent contig controls",
    }


def _two_contig_case(
    root: Path,
    *,
    reverse: bool = False,
    include_beta_event: bool = True,
    alpha_rows: list[tuple[str, int, str, str]] | None = None,
    beta_rows: list[tuple[str, int, str, str]] | None = None,
    minimum: int = 1,
) -> tuple[Path, dict[str, Any]]:
    contigs = ("alpha", "beta")
    reference = _reference(root, contigs)
    discovery_samples = []
    for contig in contigs:
        if contig == "beta" and not include_beta_event:
            continue
        sample = _bam(root, f"discovery-{contig}", contigs, [(contig, 92, "8M20N8M", "positive")])
        sample["role"] = "discovery"
        discovery_samples.append(sample)
    request = {
        "schema_version": "1.0.0",
        "reference": reference,
        "samples": discovery_samples,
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
    catalog = root / "catalog"
    catalog_manifest = build_catalog(request_path, catalog)
    sample_contigs = tuple(reversed(contigs)) if reverse else contigs
    alpha = alpha_rows or [("alpha", 108, "5M", "alpha-body")]
    beta = beta_rows or [("beta", 92, "8M20N8M", "beta-skip")]
    sample = _bam(root, "measurement", sample_contigs, [*alpha, *beta])
    plan = {
        "schema_version": "1.0.0",
        "expected_catalog_id": catalog_manifest.catalog_id,
        "reference": reference,
        "samples": [sample],
        "policy": {
            "strand": "unstranded",
            "count_unit": "alignment_record",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_skip_anchor": 8,
            "min_boundary_anchor": 1,
            "min_informative_records": minimum,
        },
    }
    return catalog, plan


@pytest.mark.parametrize("reverse", [False, True])
def test_contig_transition_isolated_with_header_order_reversed(
    tmp_path: Path, reverse: bool
) -> None:
    catalog, plan = _two_contig_case(tmp_path, reverse=reverse)
    output, _ = _build(tmp_path, catalog, str(plan["expected_catalog_id"]), plan)
    _, tables = read_measurements(output)
    rows = {row["contig"]: row for row in tables["evidence"].to_dicts()}
    alpha, beta = rows["alpha"], rows["beta"]
    assert (alpha["raw_skips"], alpha["passing_skips"], alpha["aligned_read_bases"]) == (0, 0, 5)
    assert (alpha["informative_records"], alpha["support"], alpha["adequacy"]) == (
        0,
        "insufficient",
        "insufficient",
    )
    assert alpha["covered_bases"] == 5 and alpha["effective_bases"] == 20
    assert alpha["mean_depth"] == pytest.approx(1 / 4)
    assert alpha["channel_mask_counts"] == "[[128,1]]"
    assert (beta["raw_skips"], beta["passing_skips"], beta["aligned_read_bases"]) == (1, 1, 0)
    assert (beta["informative_records"], beta["support"], beta["adequacy"]) == (
        1,
        "sufficient",
        "sufficient",
    )
    assert beta["channel_mask_counts"] == "[[3,1]]"
    assert tables["coverage"].height == 4  # three alpha runs plus beta's zero run
    scalar = measure_sample_intron_evidence(
        tmp_path / "measurement.bam",
        sample_id="measurement",
        chrom="alpha",
        intron_start=101,
        intron_end=120,
        strand=".",
        policy=HISTORICAL_READ_ELIGIBILITY_POLICY,
        min_boundary_anchor=1,
        min_informative_reads=1,
    )
    assert scalar.excision_junction_reads == alpha["raw_skips"]
    assert scalar.intronic_body_depths is not None
    assert sum(scalar.intronic_body_depths) == alpha["aligned_read_bases"]


def test_removed_target_contig_does_not_change_alpha(tmp_path: Path) -> None:
    catalog, plan = _two_contig_case(tmp_path, include_beta_event=False)
    output, _ = _build(tmp_path, catalog, str(plan["expected_catalog_id"]), plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert row["contig"] == "alpha"
    assert (row["raw_skips"], row["aligned_read_bases"], row["informative_records"]) == (0, 5, 0)


def test_cross_contig_support_cannot_make_either_family_sufficient(tmp_path: Path) -> None:
    catalog, plan = _two_contig_case(
        tmp_path,
        alpha_rows=[("alpha", 92, "8M20N8M", "alpha-skip")],
        beta_rows=[("beta", 100, "20M", "beta-span")],
        minimum=2,
    )
    output, _ = _build(tmp_path, catalog, str(plan["expected_catalog_id"]), plan)
    _, tables = read_measurements(output)
    assert set(tables["evidence"]["adequacy"]) == {"insufficient"}
    assert tables["evidence"].sort("contig").select(
        "raw_skips", "complete_spans", "informative_records"
    ).rows() == [(1, 0, 1), (0, 1, 1)]


def test_cigar_structure_validated_before_target_overlap(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    for name, start, cigar in (
        ("zero-outside", 5, "5M0D5M"),
        ("zero-inside", 105, "5M0D5M"),
        ("internal-clip", 92, "18M1S18M"),
    ):
        plan = measurement_plan(tmp_path, catalog_id)
        plan["samples"] = [_records_bam(tmp_path, [{"name": name, "start": start, "cigar": cigar}])]
        output = tmp_path / name
        request = tmp_path / f"{name}.json"
        request.write_text(json.dumps(plan), encoding="utf-8")
        with pytest.raises(ValueError, match="CIGAR|operation|clipping"):
            build_measurements(request, catalog, output)
        assert not output.exists()


def test_padding_bridges_reference_but_insertion_bridges_span(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [
        _records_bam(
            tmp_path,
            [
                {"name": "padding", "start": 92, "cigar": "18M1P18M"},
                {"name": "insertion", "start": 92, "cigar": "18M1I18M"},
                {"name": "terminal-clip", "start": 92, "cigar": "2S18M1P18M2S"},
            ],
        )
    ]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (row["left_crossings"], row["right_crossings"]) == (3, 3)
    assert (row["complete_spans"], row["aligned_read_bases"]) == (1, 60)
    assert row["both_crossings"] == 3


def test_shared_edges_use_coordinates_and_canonical_contigs(tmp_path: Path) -> None:
    reference = _reference(tmp_path, ("alpha", "beta"))
    intervals = [
        ("alpha", 100, 120),
        ("alpha", 100, 130),
        ("alpha", 120, 140),
        ("alpha", 100, 140),
        ("alpha", 200, 220),
        ("beta", 100, 120),
    ]
    samples = []
    for contig in ("alpha", "beta"):
        rows = [
            (contig, start - 8, f"8M{end - start}N8M", f"{contig}-{start}-{end}")
            for contig_name, start, end in intervals
            if contig_name == contig
        ]
        sample = _bam(tmp_path, f"discovery-{contig}", ("alpha", "beta"), rows)
        sample["role"] = "discovery"
        samples.append(sample)
    request = {
        "schema_version": "1.0.0",
        "reference": reference,
        "samples": samples,
        "policy": {
            "strand": "unstranded",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_anchor": 8,
            "min_observations": 1,
            "min_specimens": 1,
        },
    }
    request_path = tmp_path / "discovery.json"
    request_path.write_text(json.dumps(request), encoding="utf-8")
    catalog_manifest = build_catalog(request_path, tmp_path / "catalog")
    sample = _bam(tmp_path, "measurement", ("alpha", "beta"), [])
    plan = {
        "schema_version": "1.0.0",
        "expected_catalog_id": catalog_manifest.catalog_id,
        "reference": reference,
        "samples": [sample],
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
    output, _ = _build(tmp_path, tmp_path / "catalog", catalog_manifest.catalog_id, plan)
    _, tables = read_measurements(output)
    event_loci = {
        event["event_id"]: (event["contig"], event["start0"], event["end0"])
        for event in read_catalog(output / "catalog")[1]["events"].to_dicts()
    }
    shared = {
        event_loci[row["event_id"]]: row["shared_endpoints"]
        for row in tables["assessments"].to_dicts()
    }
    assert shared == {
        ("alpha", 100, 120): True,
        ("alpha", 100, 130): True,
        ("alpha", 120, 140): True,
        ("alpha", 100, 140): True,
        ("alpha", 200, 220): False,
        ("beta", 100, 120): False,
    }


def test_shared_edges_strand_hypotheses_and_zero_adequacy(tmp_path: Path) -> None:
    catalog, catalog_id = _custom_catalog(tmp_path, strands=("+",), discovery_rows=[])
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = []
    with pytest.raises(ValidationError, match="samples"):
        _build(tmp_path, catalog, catalog_id, plan, "empty-samples")
    plan = measurement_plan(tmp_path, catalog_id)
    from tests.helpers.measurement_fixtures import write_bam

    plan["samples"] = [write_bam(tmp_path, "zero-r1", [], note="zero-r1")]
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    (assessment,) = tables["assessments"].to_dicts()
    assert not assessment["opposite_strand_ambiguity"]
    (evidence,) = tables["evidence"].to_dicts()
    assert (evidence["support"], evidence["adequacy"]) == ("observed_zero", "insufficient")
    assert (evidence["effective_bases"], evidence["covered_bases"]) == (20, 0)
    assert evidence["mean_depth"] == 0

    catalog, catalog_id = _custom_catalog(tmp_path, strands=("+", "-"), discovery_rows=[])
    plan = measurement_plan(tmp_path, catalog_id)
    output, _ = _build(tmp_path, catalog, catalog_id, plan, "opposite-no-dot")
    _, tables = read_measurements(output)
    assert set(tables["assessments"]["opposite_strand_ambiguity"]) == {True}
    assert tables["evidence"].height == 1
    assert set(tables["assessments"]["strand_specific_channels"]) == {None}
