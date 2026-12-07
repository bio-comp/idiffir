"""Native NetworkX splice DAG construction for annotations and alignment support.

This module replaces all legacy SpliceGrapher graph and converter objects with
deterministic NetworkX directed acyclic graphs backed by :mod:`iDiffIR.annotation`
and :mod:`pysam`.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from enum import IntEnum
from pathlib import Path

import networkx as nx
import pysam

from iDiffIR.annotation import (
    AnnotationCatalog,
    EvidenceAvailability,
    Gene,
    ReferenceCompatibilityReport,
    Strand,
    load_annotations,
    validate_reference_compatibility,
)
from iDiffIR.BamfileIO import extract_alignment_contig_metadata


class CigarOperation(IntEnum):
    """SAM/BAM CIGAR operations encoded by pysam."""

    MATCH = 0
    INSERTION = 1
    DELETION = 2
    REFERENCE_SKIP = 3
    SOFT_CLIP = 4
    HARD_CLIP = 5
    PADDING = 6
    SEQUENCE_MATCH = 7
    SEQUENCE_MISMATCH = 8


REFERENCE_ADVANCING_OPS = frozenset(
    {
        CigarOperation.MATCH,
        CigarOperation.DELETION,
        CigarOperation.REFERENCE_SKIP,
        CigarOperation.SEQUENCE_MATCH,
        CigarOperation.SEQUENCE_MISMATCH,
    }
)

NodeKey = tuple[str, int, int, str]
IntronKey = tuple[str, str, str, int, int]
Span = tuple[int, int]


@dataclass
class IntronSupport:
    """Support metrics for one candidate intron span.

    ``gene_id`` and ``source`` are structured so future annotation-independent
    candidate discovery can attach alignment-derived introns alongside annotated
    ones without changing this container shape.
    """

    chrom: str
    gene_id: str
    strand: str
    intron_start: int
    intron_end: int
    donor_position: int
    acceptor_position: int
    annotation_support: int = 0
    junction_support: int | None = None
    retained_support: int | None = None
    evidence_availability: EvidenceAvailability = EvidenceAvailability.NO_ALIGNMENT_PROVIDED
    source: str = "annotated"


@dataclass(frozen=True)
class SpliceGraphContext:
    """Container for a splice DAG, per-intron support metrics, and reference assessability."""

    graph: nx.DiGraph
    introns: tuple[IntronSupport, ...]
    reference_compatibility: ReferenceCompatibilityReport | None = None


@dataclass(frozen=True)
class GeneSpliceGraph:
    """Per-gene NetworkX splice DAG with explicit exon nodes and intron edges.

    Exon nodes are 1-based closed genomic intervals ``(start, end)``. Directed
    edges follow transcription direction (increasing genomic order on ``+`` and
    decreasing genomic order on ``-``).
    """

    gene_id: str
    chrom: str
    strand: Strand
    graph: nx.DiGraph

    @property
    def minpos(self) -> int:
        """Return minimum 1-based exon coordinate across the graph."""
        nodes = self.nodes()
        if not nodes:
            raise ValueError(f"Splice graph for '{self.gene_id}' has no exon nodes.")
        return min(start for start, _ in nodes)

    @property
    def maxpos(self) -> int:
        """Return maximum 1-based exon coordinate across the graph."""
        nodes = self.nodes()
        if not nodes:
            raise ValueError(f"Splice graph for '{self.gene_id}' has no exon nodes.")
        return max(end for _, end in nodes)

    def nodes(self) -> tuple[Span, ...]:
        """Return sorted 1-based closed exon spans."""
        spans: list[Span] = [(int(n[0]), int(n[1])) for n in self.graph.nodes]
        spans.sort()
        return tuple(spans)

    def edge_spans(self) -> tuple[Span, ...]:
        """Return sorted unique intron boundary pairs ``(left_exon_end, right_exon_start)``.

        This matches the historical SpliceGraph ``Edge(parent, child)`` boundary
        convention used by :mod:`iDiffIR.IntronModel`.
        """
        spans: set[Span] = set()
        for u_node, v_node in self.graph.edges:
            coords = sorted((int(u_node[0]), int(u_node[1]), int(v_node[0]), int(v_node[1])))
            spans.add((coords[1], coords[2]))
        return tuple(sorted(spans))

    def roots(self) -> tuple[Span, ...]:
        """Return exon nodes with zero incoming splice edges."""
        return tuple(
            sorted((int(n[0]), int(n[1])) for n in self.graph.nodes if self.graph.in_degree(n) == 0)
        )

    def leaves(self) -> tuple[Span, ...]:
        """Return exon nodes with zero outgoing splice edges."""
        return tuple(
            sorted(
                (int(n[0]), int(n[1])) for n in self.graph.nodes if self.graph.out_degree(n) == 0
            )
        )

    def skipped_exon_triplets(
        self,
        *,
        min_exon_span: int = 5,
        historical_flank_selection: bool = False,
    ) -> tuple[tuple[Span, Span, Span], ...]:
        """Return coherent ``(left_exon, skipped_exon, right_exon)`` genomic triplets.

        By default (``historical_flank_selection=False``), every returned triplet
        corresponds to an actual supported inclusion/skipping topology in the
        splice DAG: ``pred -> node``, ``node -> succ``, AND ``pred -> succ`` all
        exist in ``self.graph``, with strict genomic ordering
        ``left[1] < node[0] <= node[1] < right[0]``. Unrelated longer flanking
        exons lacking a skipping edge are excluded, while distinct valid
        alternative flanking contexts are preserved.

        Setting ``historical_flank_selection=True`` reproduces the legacy
        SpliceGrapher heuristic (longest predecessor and longest successor
        selected independently) for explicit historical comparison only.
        """
        results: list[tuple[Span, Span, Span]] = []
        seen: set[tuple[Span, Span, Span]] = set()
        for node in self.nodes():
            if node[1] - node[0] < min_exon_span:
                continue
            preds = [(int(n[0]), int(n[1])) for n in self.graph.predecessors(node)]
            succs = [(int(n[0]), int(n[1])) for n in self.graph.successors(node)]
            if not preds or not succs:
                continue
            supported_pairs = [(p, s) for p in preds for s in succs if self.graph.has_edge(p, s)]
            if not supported_pairs:
                continue

            if historical_flank_selection:
                if self.strand == Strand.MINUS:
                    left_candidates = sorted(
                        set(succs),
                        key=lambda item: (item[1] - item[0], -item[0]),
                        reverse=True,
                    )
                    right_candidates = sorted(
                        set(preds),
                        key=lambda item: (item[1] - item[0], -item[0]),
                        reverse=True,
                    )
                else:
                    left_candidates = sorted(
                        set(preds),
                        key=lambda item: (item[1] - item[0], -item[0]),
                        reverse=True,
                    )
                    right_candidates = sorted(
                        set(succs),
                        key=lambda item: (item[1] - item[0], -item[0]),
                        reverse=True,
                    )
                triplet = (left_candidates[0], node, right_candidates[0])
                if triplet not in seen:
                    seen.add(triplet)
                    results.append(triplet)
                continue

            for pred, succ in supported_pairs:
                left, right = (succ, pred) if self.strand == Strand.MINUS else (pred, succ)
                if not (left[1] < node[0] and node[1] < right[0]):
                    continue
                triplet = (left, node, right)
                if triplet not in seen:
                    seen.add(triplet)
                    results.append(triplet)

        results.sort(
            key=lambda triplet: (
                triplet[1][0],
                triplet[1][1],
                triplet[0][0],
                triplet[0][1],
                triplet[2][0],
                triplet[2][1],
            )
        )
        return tuple(results)


def _merge_short_introns(graph: nx.DiGraph, *, min_intron: int) -> nx.DiGraph:
    """Merge adjacent exon nodes separated by an intron span <= ``min_intron``."""
    working = graph.copy()
    while True:
        merge_pair: tuple[Span, Span] | None = None
        for u_node, v_node in sorted(working.edges):
            coords = sorted((int(u_node[0]), int(u_node[1]), int(v_node[0]), int(v_node[1])))
            gap = coords[2] - coords[1]
            if gap <= min_intron:
                merge_pair = ((int(u_node[0]), int(u_node[1])), (int(v_node[0]), int(v_node[1])))
                break
        if merge_pair is None:
            break
        u_span, v_span = merge_pair
        merged: Span = (min(u_span[0], v_span[0]), max(u_span[1], v_span[1]))
        preds = set(working.predecessors(u_span)) | set(working.predecessors(v_span))
        succs = set(working.successors(u_span)) | set(working.successors(v_span))
        preds.discard(u_span)
        preds.discard(v_span)
        succs.discard(u_span)
        succs.discard(v_span)
        working.remove_node(u_span)
        if v_span in working:
            working.remove_node(v_span)
        working.add_node(merged)
        for pred in preds:
            if pred != merged:
                working.add_edge(pred, merged)
        for succ in succs:
            if succ != merged:
                working.add_edge(merged, succ)
    return working


def build_gene_splice_graph(
    gene: Gene,
    *,
    min_exon: int = 1,
    min_intron: int = 4,
) -> GeneSpliceGraph:
    """Build a deterministic per-gene NetworkX splice DAG from exon or CDS transcripts."""
    use_cds = not any(transcript.exons for transcript in gene.transcripts.values())
    graph = nx.DiGraph()

    valid_transcripts = 0
    for transcript_id in sorted(gene.transcripts):
        transcript = gene.transcripts[transcript_id]
        raw_exons = transcript.sorted_exons(use_cds=use_cds)
        if not raw_exons or any(len(exon) < min_exon for exon in raw_exons):
            continue
        valid_transcripts += 1
        ordered = tuple(reversed(raw_exons)) if gene.strand == Strand.MINUS else raw_exons
        spans = [(exon.start, exon.end) for exon in ordered]
        for span in spans:
            graph.add_node(span)
        for upstream, downstream in zip(spans[:-1], spans[1:], strict=True):
            if upstream != downstream:
                graph.add_edge(upstream, downstream)

    if valid_transcripts == 0 or graph.number_of_nodes() == 0:
        raise ValueError(f"Gene '{gene.gene_id}' has no valid exon/CDS records for splice graph.")

    if graph.number_of_edges() > 0:
        graph = _merge_short_introns(graph, min_intron=min_intron)

    return GeneSpliceGraph(
        gene_id=gene.gene_id,
        chrom=gene.chrom,
        strand=gene.strand,
        graph=graph,
    )


def build_splice_graph(
    *,
    annotation_path: str | Path,
    alignment_path: str | Path | None = None,
) -> SpliceGraphContext:
    """Construct a deterministic splice DAG from annotation and optional alignment evidence."""
    catalog = load_annotations(Path(annotation_path))
    graph = nx.DiGraph()
    intron_by_key: dict[IntronKey, IntronSupport] = {}
    intron_to_edges: dict[IntronKey, list[tuple[NodeKey, NodeKey]]] = defaultdict(list)

    for gene in catalog.all_genes():
        strand = gene.strand.value
        for transcript_id in sorted(gene.transcripts):
            transcript = gene.transcripts[transcript_id]
            use_cds = not transcript.exons and bool(transcript.cds)
            ordered = transcript.sorted_exons(use_cds=use_cds)
            exons = tuple(reversed(ordered)) if gene.strand == Strand.MINUS else ordered
            if len(exons) < 2:
                continue
            for exon in exons:
                node_key = _node_key(gene.gene_id, exon.start, exon.end, strand)
                if node_key not in graph:
                    graph.add_node(
                        node_key,
                        chrom=gene.chrom,
                        gene_id=gene.gene_id,
                        strand=strand,
                        start=exon.start,
                        end=exon.end,
                        transcript_ids={transcript_id},
                    )
                else:
                    graph.nodes[node_key]["transcript_ids"].add(transcript_id)

            for upstream, downstream in zip(exons[:-1], exons[1:], strict=True):
                upstream_key = _node_key(gene.gene_id, upstream.start, upstream.end, strand)
                downstream_key = _node_key(gene.gene_id, downstream.start, downstream.end, strand)
                intron_start = min(upstream.end, downstream.end) + 1
                intron_end = max(upstream.start, downstream.start) - 1
                if intron_start > intron_end:
                    continue

                donor_position, acceptor_position = _splice_boundaries(
                    strand=strand,
                    intron_start=intron_start,
                    intron_end=intron_end,
                )
                intron_key = _intron_key(
                    chrom=gene.chrom,
                    gene_id=gene.gene_id,
                    strand=strand,
                    intron_start=intron_start,
                    intron_end=intron_end,
                )
                intron = intron_by_key.get(intron_key)
                if intron is None:
                    intron = IntronSupport(
                        chrom=gene.chrom,
                        gene_id=gene.gene_id,
                        strand=strand,
                        intron_start=intron_start,
                        intron_end=intron_end,
                        donor_position=donor_position,
                        acceptor_position=acceptor_position,
                    )
                    intron_by_key[intron_key] = intron
                intron.annotation_support += 1
                intron_to_edges[intron_key].append((upstream_key, downstream_key))

                if graph.has_edge(upstream_key, downstream_key):
                    edge = graph[upstream_key][downstream_key]
                    edge["annotation_support"] += 1
                    edge["transcript_ids"].add(transcript_id)
                else:
                    graph.add_edge(
                        upstream_key,
                        downstream_key,
                        intron_start=intron_start,
                        intron_end=intron_end,
                        intron_key=intron_key,
                        annotation_support=1,
                        junction_support=None,
                        retained_support=None,
                        evidence_availability=EvidenceAvailability.NO_ALIGNMENT_PROVIDED.value,
                        transcript_ids={transcript_id},
                    )

    reference_compatibility: ReferenceCompatibilityReport | None = None
    if alignment_path is not None:
        reference_compatibility = _apply_alignment_support(
            alignment_path=Path(alignment_path),
            catalog=catalog,
            intron_by_key=intron_by_key,
            intron_to_edges=intron_to_edges,
            graph=graph,
        )

    if not nx.is_directed_acyclic_graph(graph):
        raise ValueError("Splice graph must be acyclic after annotation/alignment ingest.")

    introns = tuple(
        sorted(
            intron_by_key.values(),
            key=lambda item: (item.chrom, item.gene_id, item.intron_start, item.intron_end),
        )
    )
    return SpliceGraphContext(
        graph=graph,
        introns=introns,
        reference_compatibility=reference_compatibility,
    )


def _apply_alignment_support(
    *,
    alignment_path: Path,
    catalog: AnnotationCatalog | None = None,
    intron_by_key: dict[IntronKey, IntronSupport],
    intron_to_edges: dict[IntronKey, list[tuple[NodeKey, NodeKey]]],
    graph: nx.DiGraph,
) -> ReferenceCompatibilityReport:
    """Populate junction and retained-read support from one SAM/BAM/CRAM file.

    Introns on contigs present in the alignment reference dictionary are marked
    :attr:`EvidenceAvailability.ASSESSED` and initialized to measured zero
    before accumulating reads. Introns on contigs absent from the alignment
    reference dictionary are marked
    :attr:`EvidenceAvailability.MISSING_REFERENCE_CONTIG` with ``None`` support
    counts so missing evidence is never conflated with measured zero.
    """
    with pysam.AlignmentFile(
        str(alignment_path),
        _alignment_mode(alignment_path),
    ) as alignment_stream:
        aln_meta = (
            extract_alignment_contig_metadata(alignment_stream, source_label=str(alignment_path))
            if alignment_stream.references
            else {}
        )
        ref_lengths = {name: meta.length for name, meta in aln_meta.items()}
        if catalog is not None:
            compat_report = validate_reference_compatibility(
                catalog=catalog,
                reference_contigs=ref_lengths,
                source_label=str(alignment_path),
            )
            assessable_contigs = compat_report.assessable_contigs
        else:
            ref_set = frozenset(ref_lengths.keys())
            ann_chroms = frozenset(intron.chrom for intron in intron_by_key.values())
            assessable_contigs = ann_chroms & ref_set
            compat_report = ReferenceCompatibilityReport(
                assessable_contigs=assessable_contigs,
                missing_annotation_contigs=ann_chroms - ref_set,
                unannotated_reference_contigs=ref_set - ann_chroms,
                reference_contigs=ref_lengths,
            )

        introns_by_chrom: dict[str, list[IntronSupport]] = defaultdict(list)
        introns_by_span: dict[tuple[str, int, int], list[IntronKey]] = defaultdict(list)
        for intron_key, intron in intron_by_key.items():
            if intron.chrom in assessable_contigs:
                intron.evidence_availability = EvidenceAvailability.ASSESSED
                intron.junction_support = 0
                intron.retained_support = 0
                introns_by_chrom[intron.chrom].append(intron)
                introns_by_span[(intron.chrom, intron.intron_start, intron.intron_end)].append(
                    intron_key
                )
            else:
                intron.evidence_availability = EvidenceAvailability.MISSING_REFERENCE_CONTIG
                intron.junction_support = None
                intron.retained_support = None

        for chrom in introns_by_chrom:
            introns_by_chrom[chrom].sort(key=lambda item: (item.intron_start, item.intron_end))

        if introns_by_chrom:
            for read in alignment_stream.fetch(until_eof=True):
                if read.is_unmapped or read.reference_id < 0:
                    continue
                chrom = str(alignment_stream.get_reference_name(read.reference_id))
                introns = introns_by_chrom.get(chrom)
                if not introns:
                    continue
                _update_junction_support(
                    read=read,
                    chrom=chrom,
                    introns_by_span=introns_by_span,
                    intron_by_key=intron_by_key,
                )
                _update_retained_support(read=read, introns=introns)

    for intron_key, intron in intron_by_key.items():
        for upstream_key, downstream_key in intron_to_edges[intron_key]:
            edge = graph[upstream_key][downstream_key]
            edge["junction_support"] = intron.junction_support
            edge["retained_support"] = intron.retained_support
            edge["evidence_availability"] = intron.evidence_availability.value
    return compat_report


def _update_junction_support(
    *,
    read: pysam.AlignedSegment,
    chrom: str,
    introns_by_span: dict[tuple[str, int, int], list[IntronKey]],
    intron_by_key: dict[IntronKey, IntronSupport],
) -> None:
    if not read.cigartuples:
        return
    ref_pos = read.reference_start + 1
    for op_code, op_length in read.cigartuples:
        cigar_op = CigarOperation(op_code)
        if cigar_op == CigarOperation.REFERENCE_SKIP:
            intron_start = ref_pos
            intron_end = ref_pos + op_length - 1
            for intron_key in introns_by_span.get((chrom, intron_start, intron_end), ()):
                target = intron_by_key[intron_key]
                if target.junction_support is not None:
                    target.junction_support += 1
            ref_pos += op_length
            continue
        if cigar_op in REFERENCE_ADVANCING_OPS:
            ref_pos += op_length


def _update_retained_support(*, read: pysam.AlignedSegment, introns: list[IntronSupport]) -> None:
    blocks = read.get_blocks()
    if not blocks:
        return
    block_ranges = [(block_start + 1, block_end) for block_start, block_end in blocks]
    read_start = block_ranges[0][0]
    read_end = block_ranges[-1][1]

    for intron in introns:
        if intron.intron_start < read_start:
            continue
        if intron.intron_start > read_end:
            break
        if intron.intron_end > read_end:
            continue
        if _spans_intron(
            block_ranges=block_ranges,
            intron_start=intron.intron_start,
            intron_end=intron.intron_end,
        ):
            if intron.retained_support is not None:
                intron.retained_support += 1


def _spans_intron(
    *,
    block_ranges: list[tuple[int, int]],
    intron_start: int,
    intron_end: int,
) -> bool:
    for block_start, block_end in block_ranges:
        if block_start <= intron_start and block_end >= intron_end:
            return True
    return False


def _alignment_mode(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix == ".sam":
        return "r"
    if suffix == ".cram":
        return "rc"
    return "rb"


def _node_key(gene_id: str, start: int, end: int, strand: str) -> NodeKey:
    return gene_id, start, end, strand


def _intron_key(
    chrom: str,
    gene_id: str,
    strand: str,
    intron_start: int,
    intron_end: int,
) -> IntronKey:
    return chrom, gene_id, strand, intron_start, intron_end


def _splice_boundaries(*, strand: str, intron_start: int, intron_end: int) -> tuple[int, int]:
    if strand == "-":
        return intron_end + 1, intron_start - 1
    return intron_start - 1, intron_end + 1
