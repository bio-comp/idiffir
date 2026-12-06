from __future__ import annotations

from pathlib import Path

import pytest

from iDiffIR.splice_core.events import (
    AlternativeSpliceSiteType,
    detect_alternative_splice_sites,
    detect_exon_skipping,
    detect_intron_retention,
)
from iDiffIR.splice_core.graph import build_splice_graph
from tests.helpers.splice_graph_fixture_builder import build_splice_graph_fixture


def test_build_splice_graph_detects_ir_es_and_alt_acceptor_events(tmp_path: Path) -> None:
    fixture = build_splice_graph_fixture(tmp_path)
    context = build_splice_graph(
        annotation_path=fixture.gtf_path,
        alignment_path=fixture.bam_path,
    )

    intron_retention_events = detect_intron_retention(context)
    assert intron_retention_events, "expected at least one intron-retention event"
    first_ir = intron_retention_events[0]
    assert first_ir.gene_id == fixture.gene_id
    assert first_ir.retained_support >= 1
    assert first_ir.spliced_support >= 1
    assert first_ir.retained_ratio > 0.0

    exon_skipping_events = detect_exon_skipping(context)
    assert exon_skipping_events, "expected at least one exon-skipping event"
    assert any(
        event.skipped_exon_start == 200 and event.skipped_exon_end == 249
        for event in exon_skipping_events
    )

    alt_events = detect_alternative_splice_sites(context)
    assert alt_events, "expected at least one alternative splice-site event"
    assert any(event.site_type == AlternativeSpliceSiteType.ALT3 for event in alt_events)


def test_build_splice_graph_supports_sam_input(tmp_path: Path) -> None:
    fixture = build_splice_graph_fixture(tmp_path)
    context = build_splice_graph(
        annotation_path=fixture.gtf_path,
        alignment_path=fixture.sam_path,
    )

    intron_retention_events = detect_intron_retention(context)
    assert intron_retention_events


def test_build_splice_graph_is_deterministic(tmp_path: Path) -> None:
    fixture = build_splice_graph_fixture(tmp_path)
    context_one = build_splice_graph(
        annotation_path=fixture.gtf_path,
        alignment_path=fixture.bam_path,
    )
    context_two = build_splice_graph(
        annotation_path=fixture.gtf_path,
        alignment_path=fixture.bam_path,
    )

    signature_one = [
        (
            event.gene_id,
            event.intron_start,
            event.intron_end,
            event.retained_support,
            event.spliced_support,
        )
        for event in detect_intron_retention(context_one)
    ]
    signature_two = [
        (
            event.gene_id,
            event.intron_start,
            event.intron_end,
            event.retained_support,
            event.spliced_support,
        )
        for event in detect_intron_retention(context_two)
    ]
    assert signature_one == signature_two


@pytest.mark.unit
def test_minus_strand_overlap_known_ir_and_short_intron_merge(tmp_path: Path) -> None:
    """Minus-strand models, antisense overlap clusters, known IR, and short-intron merges."""
    from iDiffIR.annotation import load_annotations
    from iDiffIR.IntronModel import makeModels
    from iDiffIR.splice_core.graph import build_gene_splice_graph

    gff = tmp_path / "complex.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                # Minus-strand 3-exon gene with cassette exon (SE triplet) and known IR
                "chr1\tsrc\tgene\t100\t700\t.\t-\t.\tID=G_MINUS;Name=G_MINUS",
                "chr1\tsrc\tmRNA\t100\t700\t.\t-\t.\tID=TM1;Parent=G_MINUS",
                "chr1\tsrc\texon\t100\t200\t.\t-\t.\tID=EM1;Parent=TM1",
                "chr1\tsrc\texon\t301\t400\t.\t-\t.\tID=EM2;Parent=TM1",
                "chr1\tsrc\texon\t501\t700\t.\t-\t.\tID=EM3;Parent=TM1",
                "chr1\tsrc\tmRNA\t100\t700\t.\t-\t.\tID=TM2;Parent=G_MINUS",
                "chr1\tsrc\texon\t100\t200\t.\t-\t.\tID=EM1b;Parent=TM2",
                "chr1\tsrc\texon\t501\t700\t.\t-\t.\tID=EM3b;Parent=TM2",
                "chr1\tsrc\tmRNA\t100\t700\t.\t-\t.\tID=TM3;Parent=G_MINUS",
                "chr1\tsrc\texon\t100\t400\t.\t-\t.\tID=EM_IR;Parent=TM3",
                "chr1\tsrc\texon\t501\t700\t.\t-\t.\tID=EM3c;Parent=TM3",
                # Overlapping plus-strand gene on chr1 to trigger overlap-interval exclusion
                "chr1\tsrc\tgene\t550\t950\t.\t+\t.\tID=G_OVERLAP;Name=G_OVERLAP",
                "chr1\tsrc\tmRNA\t550\t950\t.\t+\t.\tID=TO1;Parent=G_OVERLAP",
                "chr1\tsrc\texon\t550\t650\t.\t+\t.\tID=EO1;Parent=TO1",
                "chr1\tsrc\texon\t801\t950\t.\t+\t.\tID=EO2;Parent=TO1",
                # Gene with a 2 bp micro-intron that should be merged by min_intron=5
                "chr1\tsrc\tgene\t1200\t1600\t.\t+\t.\tID=G_MICRO;Name=G_MICRO",
                "chr1\tsrc\tmRNA\t1200\t1600\t.\t+\t.\tID=TMIC1;Parent=G_MICRO",
                "chr1\tsrc\texon\t1200\t1300\t.\t+\t.\tID=EMIC1;Parent=TMIC1",
                "chr1\tsrc\texon\t1303\t1400\t.\t+\t.\tID=EMIC2;Parent=TMIC1",
                "chr1\tsrc\texon\t1501\t1600\t.\t+\t.\tID=EMIC3;Parent=TMIC1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    catalog = load_annotations(gff)
    g_minus = catalog.gene_by_id("G_MINUS")
    assert g_minus is not None
    graph_minus = build_gene_splice_graph(g_minus)
    triplets = graph_minus.skipped_exon_triplets()
    assert len(triplets) == 1
    assert triplets[0][1] == (301, 400)

    g_micro = catalog.gene_by_id("G_MICRO")
    assert g_micro is not None
    graph_micro = build_gene_splice_graph(g_micro, min_intron=5)
    # The 2 bp gap between 1300 and 1303 merges into a single node (1200, 1400)
    assert (1200, 1400) in graph_micro.nodes()

    out_dir = tmp_path / "models_out"
    out_dir.mkdir()
    models = makeModels(catalog, out_dir, exonic=False)
    by_name = {m.gid: m for m in models}
    assert "G_MINUS" in by_name
    assert "G_OVERLAP" in by_name
    assert by_name["G_MINUS"].strand == "-"
    # Overlapping genes must record non-empty overlap intervals and cluster log
    assert (out_dir / "lists" / "geneClusters.txt").is_file()
    assert len(by_name["G_MINUS"].exonsI) > 0
    assert any(by_name["G_MINUS"].retained)

    se_models = makeModels(catalog, out_dir, exonic=True)
    se_by_name = {m.gid: m for m in se_models}
    assert "G_MINUS" in se_by_name
    assert len(se_by_name["G_MINUS"].intronsR) == 2
    assert len(se_by_name["G_MINUS"].exonsR) >= 1
