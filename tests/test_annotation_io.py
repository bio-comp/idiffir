"""Tests for native GFF3/GTF annotation loading, coordinate invariants, and indexed FASTA."""

from __future__ import annotations

import warnings
from pathlib import Path

import pysam
import pytest

from iDiffIR.annotation import (
    CoordinateSystem,
    Exon,
    Gene,
    ReferenceSequenceStore,
    Strand,
    Transcript,
    load_annotations,
)
from iDiffIR.splice_core.graph import build_gene_splice_graph
from tests.helpers.idiffir_fixture_builder import build_fixture


@pytest.mark.integration
def test_load_annotations_reads_gff3_and_gtf(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    gff3_catalog = load_annotations(fixture.gff3, reference_assembly="synth_v1")
    gtf_catalog = load_annotations(fixture.gtf, reference_assembly="synth_v1")

    assert gff3_catalog.coordinate_system is CoordinateSystem.ONE_BASED_CLOSED
    assert gff3_catalog.reference_assembly == "synth_v1"
    assert gff3_catalog.source_sha256 is not None and len(gff3_catalog.source_sha256) == 64
    assert {gene.gene_id for gene in gff3_catalog.all_genes()} == {"gene1", "gene2"}
    assert {gene.gene_id for gene in gtf_catalog.all_genes()} == {"gene_gtf"}

    ref_id = gff3_catalog.reference_identity()
    assert ref_id.assembly == "synth_v1"
    assert ref_id.contigs == {}
    assert "chr1" in gff3_catalog.observed_contig_extents


@pytest.mark.integration
def test_load_annotations_writes_zero_based_bed_intron_cache(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    out_dir = tmp_path / "out"
    catalog = load_annotations(fixture.gff3, outdir=out_dir)

    cache_path = out_dir / ".idiffir_cache" / "idiffir_introns.bed"
    assert catalog.all_genes()
    assert cache_path.exists()

    rows = [
        line.strip().split("\t")
        for line in cache_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert rows
    assert all(len(row) == 7 for row in rows)
    assert {row[3] for row in rows} == {"gene1", "gene2"}
    # Independently check 1-based closed intron [101, 200] -> 0-based half-open BED [100, 200)
    g1_row = next(row for row in rows if row[3] == "gene1")
    assert (int(g1_row[1]), int(g1_row[2])) == (100, 200)


@pytest.mark.unit
def test_annotation_closes_sqlite_connection_without_resource_warning(tmp_path: Path) -> None:
    gff = tmp_path / "single.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\tgene\t1\t300\t.\t+\t.\tID=G1;Name=G1\n"
        "chr1\tsynth\tmRNA\t1\t300\t.\t+\t.\tID=G1.1;Parent=G1\n"
        "chr1\tsynth\texon\t1\t100\t.\t+\t.\tID=G1.e1;Parent=G1.1\n"
        "chr1\tsynth\texon\t201\t300\t.\t+\t.\tID=G1.e2;Parent=G1.1\n",
        encoding="utf-8",
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ResourceWarning)
        catalog = load_annotations(gff)
        assert len(catalog.all_genes()) == 1
    sqlite_warnings = [
        w
        for w in caught
        if issubclass(w.category, ResourceWarning) and "unclosed database" in str(w.message)
    ]
    assert not sqlite_warnings


@pytest.mark.unit
def test_annotation_handles_cds_only_minus_strand_and_rejects_malformed(tmp_path: Path) -> None:
    minus_gff = tmp_path / "minus_cds.gff3"
    minus_gff.write_text(
        "##gff-version 3\n"
        "chr2\tsynth\tgene\t50\t350\t.\t-\t.\tID=GM1;Name=GM1\n"
        "chr2\tsynth\tmRNA\t50\t350\t.\t-\t.\tID=GM1.1;Parent=GM1\n"
        "chr2\tsynth\tCDS\t50\t120\t.\t-\t0\tID=GM1.c1;Parent=GM1.1\n"
        "chr2\tsynth\tCDS\t250\t350\t.\t-\t0\tID=GM1.c2;Parent=GM1.1\n",
        encoding="utf-8",
    )
    catalog = load_annotations(minus_gff)
    assert catalog.gene_by_id("gm1") is None
    gene = catalog.gene_by_id("GM1")
    assert gene is not None
    assert gene.strand is Strand.MINUS
    graph = build_gene_splice_graph(gene)
    assert graph.nodes() == ((50, 120), (250, 350))
    assert graph.edge_spans() == ((120, 250),)

    # Missing, empty, and malformed inputs must fail explicitly
    with pytest.raises(FileNotFoundError):
        load_annotations(tmp_path / "missing.gff3")

    empty_gff = tmp_path / "empty.gff3"
    empty_gff.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="No valid genes"):
        load_annotations(empty_gff)

    ambiguous_gff = tmp_path / "ambiguous_chrom.gff3"
    ambiguous_gff.write_text(
        "##gff-version 3\n"
        "chr1\tsynth\texon\t1\t50\t.\t+\t.\tID=e1;Parent=T1;gene_id=G_AMB\n"
        "chr2\tsynth\texon\t1\t50\t.\t+\t.\tID=e2;Parent=T2;gene_id=G_AMB\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Conflicting chromosome"):
        load_annotations(ambiguous_gff)

    with pytest.raises(ValueError, match="Invalid 1-based closed exon interval"):
        Exon(start=100, end=50, chrom="chr1", strand=Strand.PLUS)


@pytest.mark.unit
def test_gene_splice_graph_sorts_exon_nodes_deterministically() -> None:
    ex1 = Exon(start=101, end=150, chrom="chr1", strand=Strand.PLUS)
    ex2 = Exon(start=11, end=60, chrom="chr1", strand=Strand.PLUS)
    transcript = Transcript(
        transcript_id="GENE_A.1",
        gene_id="GENE_A",
        chrom="chr1",
        strand=Strand.PLUS,
        exons=(ex1, ex2),
    )
    gene = Gene(
        gene_id="GENE_A",
        name="GENE_A",
        chrom="chr1",
        strand=Strand.PLUS,
        start=1,
        end=200,
        transcripts={"GENE_A.1": transcript},
    )
    graph = build_gene_splice_graph(gene)
    assert graph.nodes() == ((11, 60), (101, 150))
    assert graph.edge_spans() == ((60, 101),)


@pytest.mark.integration
def test_reference_sequence_store_coordinates_strand_and_errors(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">Chr1\nACGTTTGCAACCGG\n", encoding="utf-8")
    pysam.faidx(str(fasta))

    with ReferenceSequenceStore(fasta, assembly="test_asm") as store:
        assert store.contigs() == {"Chr1": 14}
        ident = store.reference_identity()
        assert ident.assembly == "test_asm"
        assert ident.sequence_sha256 is not None and len(ident.sequence_sha256) == 64

        # 1-based closed [1, 4] == 0-based half-open [0, 4) == "ACGT"
        with pytest.raises(KeyError):
            store.fetch_one_based_closed("chr1", 1, 4, strand=Strand.PLUS)
        assert (
            store.fetch_one_based_closed("chr1", 1, 4, strand=Strand.PLUS, allow_case_alias=True)
            == "ACGT"
        )
        assert store.fetch_zero_based_half_open("Chr1", 0, 4, strand=Strand.PLUS) == "ACGT"
        # Minus strand reverse complement of "ACGT" is "ACGT"; of "TTGC" ([5,8]) is "GCAA"
        assert store.fetch_one_based_closed("Chr1", 5, 8, strand=Strand.PLUS) == "TTGC"
        assert store.fetch_one_based_closed("Chr1", 5, 8, strand=Strand.MINUS) == "GCAA"

        with pytest.raises(KeyError, match="not found"):
            store.fetch_one_based_closed("chr_missing", 1, 4)
        with pytest.raises(ValueError, match="Invalid 1-based closed interval"):
            store.fetch_one_based_closed("Chr1", 1, 99)

    with pytest.raises(FileNotFoundError):
        ReferenceSequenceStore(tmp_path / "missing.fa")
