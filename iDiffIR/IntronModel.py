# Copyright (C) 2013 by Colorado State University
# Contact: Michael Hamilton <hamiltom@cs.colostate.edu>
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 3 of the License, or (at
# your option) any later version.
"""Native intron- and exon-centric reduced gene models for iDiffIR.

Builds reduced constitutive exon and intron intervals directly from
:class:`iDiffIR.annotation.AnnotationCatalog` and
:class:`iDiffIR.splice_core.graph.GeneSpliceGraph` with no SpliceGrapher
dependency.
"""

from __future__ import annotations

import io
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import TextIO

from iDiffIR.annotation import (
    AnnotationCatalog,
    Exon,
    Gene,
    Strand,
    Transcript,
    ensure_safe_output_target,
    safe_write_text,
)
from iDiffIR.config import AssessmentReason
from iDiffIR.splice_core.graph import GeneSpliceGraph, Span, build_gene_splice_graph

SETriplet = tuple[Span, Span, Span]


@dataclass
class IntronModel:
    """Container for a reduced intron-centric gene model and statistical outputs."""

    gene: Gene
    graph: GeneSpliceGraph
    ogene: Gene
    origGraph: GeneSpliceGraph
    exonsI_genomic: list[Span]
    retained: list[bool] = field(default_factory=list)
    predicted: bool = False

    gid: str = field(init=False)
    intronsR: list[Span] = field(init=False)
    exonsR: list[Span] = field(init=False)
    strand: str = field(init=False)
    chrom: str = field(init=False)
    minpos: int = field(init=False)
    maxpos: int = field(init=False)
    overlap: set[Span] = field(default_factory=set)
    introns: list[Span] = field(init=False)
    exons: list[Span] = field(init=False)
    exonsI: list[Span] = field(init=False)

    # Populated by iDiffIR.Stat during differential testing
    serr: float = 0.0
    f1Norm: float = 1.0
    f2Norm: float = 1.0
    f1exp: float = 0.0
    f2exp: float = 0.0
    geneExp: float = 0.0
    minGene: float = 1.0
    IRGTested: bool = False
    ir_gene_status_reason: str = AssessmentReason.NOT_RUN
    ir_event_status_reasons: list[str] = field(default_factory=list)
    IRexp: list[float | None] = field(default_factory=list)
    IRfc: list[float | None] = field(default_factory=list)
    IRTested: list[bool] = field(default_factory=list)
    IRstat: list[list[float] | None] = field(default_factory=list)
    IRArat1: list[float | None] = field(default_factory=list)
    IRArat2: list[float | None] = field(default_factory=list)
    IRRrat1: list[float | None] = field(default_factory=list)
    IRRrat2: list[float | None] = field(default_factory=list)
    IRZ: list[list[float]] = field(default_factory=list)
    IRPvals: list[list[float]] = field(default_factory=list)
    IRQvals: list[list[float]] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.gid = self.gene.gene_id
        self.intronsR = sorted({(s + 1, e) for s, e in self.graph.edge_spans()})
        self.exonsR = sorted(self.graph.nodes())
        if not self.retained:
            self.retained = [False] * len(self.intronsR)
        self.strand = self.gene.strand.value
        self.chrom = self.gene.chrom
        self.minpos = self.graph.minpos
        self.maxpos = self.graph.maxpos
        self.introns = [(s - self.minpos, e - self.minpos) for s, e in self.intronsR]
        self.exons = [(s - self.minpos, e - self.minpos) for s, e in self.exonsR]
        self.exonsI = [(s - self.minpos, e - self.minpos) for s, e in self.exonsI_genomic]

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, IntronModel):
            return NotImplemented
        return self.gid == other.gid

    def __lt__(self, other: IntronModel) -> bool:
        return self.minpos < other.minpos

    def __le__(self, other: IntronModel) -> bool:
        return self.minpos <= other.minpos


@dataclass
class ExonModel(IntronModel):
    """Container for exon-centric alternative-splicing (exon-skipping) analysis."""

    flavorDict: dict[str, list[SETriplet]] = field(default_factory=dict)
    SEGTested: bool = False
    se_gene_status_reason: str = AssessmentReason.NOT_RUN
    se_event_status_reasons: list[str] = field(default_factory=list)
    SEexp: list[float | None] = field(default_factory=list)
    SEfc: list[float | None] = field(default_factory=list)
    SETested: list[bool] = field(default_factory=list)
    SEstat: list[list[float] | None] = field(default_factory=list)
    SEZ: list[list[float]] = field(default_factory=list)
    SEPvals: list[list[float]] = field(default_factory=list)
    SEQvals: list[list[float]] = field(default_factory=list)


def decorateNodes(
    graph: GeneSpliceGraph,
    *,
    historical_flank_selection: bool = False,
) -> dict[str, list[SETriplet]]:
    """Return relative-coordinate skipped-exon triplets ``{'SE': [...]}`` for ``graph``."""
    offset = graph.minpos
    triplets = [
        (
            (left[0] - offset, left[1] - offset),
            (skipped[0] - offset, skipped[1] - offset),
            (right[0] - offset, right[1] - offset),
        )
        for left, skipped, right in graph.skipped_exon_triplets(
            min_exon_span=5,
            historical_flank_selection=historical_flank_selection,
        )
    ]
    return {"SE": triplets}


def _boundary_edges(gene: Gene, graph: GeneSpliceGraph) -> set[Span]:
    """Add synthetic boundary edges for alternative transcription starts/ends."""
    min_gene = graph.minpos
    max_gene = graph.maxpos
    edges: set[Span] = set(graph.edge_spans())
    roots = set(graph.roots())
    leaves = set(graph.leaves())
    if gene.strand != Strand.MINUS:
        leaf_end = min(end for _, end in leaves)
        for start, _ in roots:
            if start > leaf_end:
                edges.add((leaf_end, start))
            elif start > min_gene:
                edges.add((min_gene, start))
        for _, end in leaves:
            if end < max_gene:
                edges.add((end, max_gene))
    else:
        leaf_end = max(start for start, _ in leaves)
        for _, end in roots:
            if end < leaf_end:
                edges.add((end, leaf_end))
            elif end < max_gene:
                edges.add((end, max_gene))
        for start, _ in leaves:
            if start > min_gene:
                edges.add((min_gene, start))
    return edges


def makeReducedExonModel(gene: Gene, graph: GeneSpliceGraph) -> list[Span]:
    """Identify constitutive exonic spans shared across isoforms in ``graph``."""
    nodes_r: set[Span] = set(graph.nodes())
    edges = _boundary_edges(gene, graph)
    ordered_edges = sorted(edges, key=lambda span: span[1] - span[0] + 1, reverse=True)
    exons: set[Span] = set()
    while nodes_r:
        start, end = nodes_r.pop()
        for edge_start, edge_end in ordered_edges:
            if start >= edge_start and end <= edge_end:
                break
            if edge_start > start and edge_end < end:
                nodes_r.add((edge_start, start))
                nodes_r.add((edge_end, end))
                break
            if edge_start <= start and edge_end > start:
                nodes_r.add((edge_end, end))
                break
            if edge_start < end and edge_end >= end:
                nodes_r.add((edge_start, end))
                break
        else:
            exons.add((start, end))

    if not exons:
        exons = set(graph.nodes())
    return sorted(exons)


def makeReducedModel(gene: Gene, graph: GeneSpliceGraph) -> tuple[list[Span], list[bool]]:
    """Extract reduced constitutive exon spans and known-IR flags from ``graph``."""
    del gene
    min_gene = graph.minpos
    max_gene = graph.maxpos

    introns_pending: set[Span] = set(graph.edge_spans())
    nodes: set[Span] = set(graph.nodes())
    introns_clean: set[Span] = set()

    while introns_pending:
        start, end = introns_pending.pop()
        for n_start, n_end in nodes:
            if n_start <= start and start < n_end < end:
                introns_pending.add((n_end, end))
                break
            if start < n_start < end and n_end >= end:
                introns_pending.add((start, n_start))
                break
            if n_start > start and n_end < end:
                introns_pending.add((start, n_start))
                introns_pending.add((n_end, end))
                break
            if abs(start - n_start) < 3 or abs(end - n_end) < 3:
                break
        else:
            introns_clean.add((start, end))

    ordered_introns = sorted(introns_clean)
    irs: list[bool] = []
    exons: list[Span] = []
    cursor = min_gene
    for start, end in ordered_introns:
        exons.append((cursor, start))
        cursor = end
        is_known_ir = any(start > n_start - 2 and end < n_end - 2 for n_start, n_end in nodes)
        irs.append(is_known_ir)

    if cursor > min_gene:
        exons.append((cursor, max_gene))
    if not ordered_introns:
        return [(min_gene, max_gene)], []
    return exons, irs


def makeReducedGraph(
    gene: Gene, graph: GeneSpliceGraph
) -> tuple[GeneSpliceGraph, list[bool], Gene]:
    """Construct the reduced single-isoform splice graph and gene wrapper."""
    exon_ranges, irs = makeReducedModel(gene, graph)
    reduced_gene_id = f"{gene.gene_id}_RM"
    iso_id = f"{reduced_gene_id}I"
    exons = tuple(
        Exon(start=start, end=end, chrom=gene.chrom, strand=gene.strand)
        for start, end in exon_ranges
    )
    transcript = Transcript(
        transcript_id=iso_id,
        gene_id=reduced_gene_id,
        chrom=gene.chrom,
        strand=gene.strand,
        exons=exons,
    )
    new_gene = Gene(
        gene_id=reduced_gene_id,
        name=reduced_gene_id,
        chrom=gene.chrom,
        strand=gene.strand,
        start=graph.minpos,
        end=graph.maxpos,
        transcripts={iso_id: transcript},
        note=gene.note,
    )
    new_graph = build_gene_splice_graph(new_gene, min_intron=0)
    return new_graph, irs, new_gene


def geneClusters(
    catalog: AnnotationCatalog,
    *,
    exonic: bool = False,
) -> Iterator[tuple[list[Gene], bool]]:
    """Yield overlapping genomic clusters of genes per chromosome in O(n log n)."""
    for chrom in catalog.chromosomes:
        genes = sorted(catalog.genes_for_chrom(chrom), key=lambda item: item.start)
        if not genes:
            continue
        cluster: list[Gene] = [genes[0]]
        max_clust = genes[0].end
        for gene in genes[1:]:
            if gene.start >= max_clust:
                yield cluster, exonic
                cluster = [gene]
                max_clust = gene.end
            else:
                cluster.append(gene)
                max_clust = max(gene.end, max_clust)
        yield cluster, exonic


def _compute_overlap_intervals(
    gene: Gene,
    model: IntronModel,
    gene_cluster: Sequence[Gene],
    cluster_handle: TextIO,
) -> set[Span]:
    overlap_intervals: set[Span] = set()
    cluster_handle.write(f"{gene.gene_id}")
    for other in gene_cluster:
        if (
            len(gene_cluster) == 1
            or (
                abs(other.start - model.minpos) < 50
                and abs(other.end - model.maxpos) < 50
                and other.strand.value == model.strand
            )
            or gene.gene_id == other.gene_id
        ):
            continue
        ov_start = max(model.minpos, other.start)
        ov_end = min(model.maxpos, other.end)
        if ov_end > ov_start:
            overlap_intervals.add((ov_start, ov_end))
            cluster_handle.write(f"\t{other.gene_id}:({ov_start},{ov_end})")
    cluster_handle.write("\n")
    return overlap_intervals


def procCluster(
    gene_cluster: Sequence[Gene],
    *,
    exonic: bool,
    cluster_file_handle: TextIO,
    historical_se_flanks: bool = False,
) -> list[IntronModel]:
    """Build reduced models and overlap intervals for one cluster of overlapping genes."""
    models: list[IntronModel] = []
    for gene in gene_cluster:
        graph = build_gene_splice_graph(gene)
        reduced_graph, irs, new_gene = makeReducedGraph(gene, graph)
        exons_i = makeReducedExonModel(gene, graph)
        if exonic:
            flavor_dict = decorateNodes(
                graph,
                historical_flank_selection=historical_se_flanks,
            )
            model: IntronModel = ExonModel(
                gene=gene,
                graph=reduced_graph,
                ogene=new_gene,
                origGraph=graph,
                exonsI_genomic=exons_i,
                retained=irs,
                predicted=False,
                flavorDict=flavor_dict,
            )
        else:
            model = IntronModel(
                gene=gene,
                graph=reduced_graph,
                ogene=new_gene,
                origGraph=graph,
                exonsI_genomic=exons_i,
                retained=irs,
                predicted=False,
            )
        model.overlap = _compute_overlap_intervals(gene, model, gene_cluster, cluster_file_handle)
        models.append(model)
    return models


def makeModels(
    catalog: AnnotationCatalog,
    outdir: str | Path | None,
    *,
    verbose: bool = False,
    exonic: bool = False,
    procs: int = 1,
    historical_se_flanks: bool = False,
) -> list[IntronModel]:
    """Build reduced intron or exon models for all genes in ``catalog``."""
    del verbose, procs
    models: list[IntronModel] = []
    out_base: Path | None = None
    cluster_path: Path | None = None
    if outdir is not None:
        out_base = Path(outdir)
        cluster_path = out_base / "lists" / "geneClusters.txt"
        ensure_safe_output_target(cluster_path, base_dir=out_base)

    cluster_buffer = io.StringIO()
    for cluster, is_exonic in geneClusters(catalog, exonic=exonic):
        models.extend(
            procCluster(
                cluster,
                exonic=is_exonic,
                cluster_file_handle=cluster_buffer,
                historical_se_flanks=historical_se_flanks,
            )
        )

    if cluster_path is not None and out_base is not None:
        safe_write_text(cluster_path, cluster_buffer.getvalue(), base_dir=out_base)
    return models
