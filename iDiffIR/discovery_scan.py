"""Discover exactly bounded excisions and annotated introns on a pinned reference."""

from __future__ import annotations

import hashlib
from collections import Counter
from collections.abc import Generator, Iterator, Sequence
from contextlib import closing
from dataclasses import dataclass, field
from pathlib import Path
from typing import cast

import gffutils
import pysam

from iDiffIR.annotation import (
    _EXON_FEATURE_TYPES,
    _GENE_FEATURE_TYPES,
    _TRANSCRIPT_FEATURE_TYPES,
    _extract_parent_ids,
    _validate_feature_bounds,
)
from iDiffIR.BamfileIO import REFERENCE_MATCH_OPS, STRAND_TAG, CigarOp
from iDiffIR.discovery_contract import (
    Contig,
    DiscoveryPlan,
    Library,
    Policy,
    Reference,
    Strand,
    verified_input,
)

type Locus = tuple[str, int, int, Strand]
type Link = tuple[Locus, str | None, str]
type Tally = Counter[str]
CONSUMES_REFERENCE = frozenset(op for op in CigarOp if op.consumes_reference)
INTEGER_TAGS = {"c", "C", "s", "S", "i", "I"}


@dataclass
class Observations:
    # Sparse sample × observed junctions. Counts precede specimen admission.
    support: dict[tuple[Locus, str], list[int]] = field(default_factory=dict)
    links: set[Link] = field(default_factory=set)
    record_audit: dict[str, Tally] = field(default_factory=dict)
    annotation_audit: Tally = field(default_factory=Counter)
    annotation_contigs: dict[str, str] = field(default_factory=dict)
    bam_names: dict[str, dict[str, str]] = field(default_factory=dict)
    scanned: dict[str, dict[str, str]] = field(default_factory=dict)


def verify_fasta(reference: Reference, root: Path) -> dict[str, str]:
    """Hash the actual uppercase contig bytes independently of the BAM dictionary."""
    path = verified_input(root, reference.fasta, reference.fasta_sha256)
    contigs = {c.id: c for c in reference.contigs}
    md5s: dict[str, str] = {}
    with pysam.FastxFile(str(path)) as records:
        for rec in records:
            name = rec.name
            if (
                rec.sequence is None
                or rec.quality is not None
                or name in md5s
                or name not in contigs
            ):
                raise ValueError(f"Unexpected FASTA record: {name}")
            seq = rec.sequence.upper().encode("ascii")
            if (len(seq), hashlib.sha256(seq).hexdigest()) != (
                contigs[name].length,
                contigs[name].sha256,
            ):
                raise ValueError(f"FASTA sequence identity mismatch: {name}")
            md5s[name] = hashlib.md5(seq, usedforsecurity=False).hexdigest()
    if md5s.keys() != contigs.keys():
        raise ValueError("FASTA/manifest contig sets differ")
    return md5s


def _header(
    stream: pysam.AlignmentFile, reference: Reference, md5s: dict[str, str]
) -> dict[str, tuple[Contig, str]]:
    header = stream.header.to_dict()
    if header.get("HD", {}).get("SO") != "coordinate":
        raise ValueError("Require coordinate-sorted BAM")
    aliases = reference.aliases()
    mapping: dict[str, tuple[Contig, str]] = {}
    canonical: set[str] = set()
    for sq in header.get("SQ", []):
        name = sq["SN"]
        contig = aliases.get(name)
        if not contig or contig.id in canonical or sq["LN"] != contig.length:
            raise ValueError(f"Unknown, ambiguous or conflicting BAM contig: {name}")
        if "AS" in sq and sq["AS"] != reference.assembly:
            raise ValueError(f"BAM assembly mismatch: {name}")
        if "M5" in sq and sq["M5"].lower() != md5s[contig.id]:
            raise ValueError(f"BAM/FASTA sequence mismatch: {name}")
        canonical.add(contig.id)
        mapping[name] = (contig, "verified_m5" if "M5" in sq else "name_and_length")
    return mapping


def _anchor(cigar: Sequence[tuple[int, int]], idx: int, direction: int) -> int:
    total = 0
    while 0 <= idx < len(cigar) and cigar[idx][0] in REFERENCE_MATCH_OPS:
        total += cigar[idx][1]
        idx += direction
    return total


def skips(start: int, cigar: Sequence[tuple[int, int]]) -> Iterator[tuple[int, int, int]]:
    """Yield (start0, end0, bilateral anchor) for each N in reference order."""
    pos = start
    for i, (op, length) in enumerate(cigar):
        if CigarOp.from_code(op) is None or length < 1:
            raise ValueError(f"Invalid CIGAR operation {op}, length {length}")
        if op == CigarOp.GAP:
            yield pos, pos + length, min(_anchor(cigar, i - 1, -1), _anchor(cigar, i + 1, 1))
        if op in CONSUMES_REFERENCE:
            pos += length


def eligibility(read: pysam.AlignedSegment, policy: Policy) -> tuple[str, Strand]:
    for flag, reason in [
        (4, "unmapped"),
        (256, "secondary"),
        (2048, "supplementary"),
        (1024, "duplicate"),
        (512, "qc_failed"),
    ]:
        if read.flag & flag:
            return reason, "."
    if read.mapping_quality == 255 or read.mapping_quality < policy.min_mapq:
        return "mapping_quality", "."
    tags = read.get_tags(with_value_type=True)
    nh = [(value, kind) for tag, value, kind in tags if tag == "NH"]
    if len(nh) != 1 or nh[0][1] not in INTEGER_TAGS or nh[0][0] != 1:
        return "unverified_unique", "."
    if policy.strand == "unstranded":
        return "eligible", "."
    xs = [(value, kind) for tag, value, kind in tags if tag == STRAND_TAG]
    if xs == [("+", "A")]:
        return "eligible", "+"
    if xs == [("-", "A")]:
        return "eligible", "-"
    return "invalid_xs", "."


def _scan_read(
    read: pysam.AlignedSegment,
    mapping: dict[str, tuple[Contig, str]],
    sample: Library,
    policy: Policy,
    result: Observations,
) -> None:
    tally = result.record_audit[sample.sample_id]
    reason, strand = eligibility(read, policy)
    tally[reason] += 1
    if reason != "eligible":
        return
    if read.reference_name is None:
        raise ValueError("Mapped record lacks contig identity")
    contig, _ = mapping[read.reference_name]
    cigar = read.cigartuples
    if not cigar or read.reference_end is None or read.reference_end > contig.length:
        raise ValueError("Invalid aligned CIGAR/reference bounds")
    for start, end, anchor in skips(read.reference_start, cigar):
        key: tuple[Locus, str] = ((contig.id, start, end, strand), sample.sample_id)
        counts = result.support.setdefault(key, [0, 0])
        counts[0] += 1
        if anchor >= policy.min_anchor:
            counts[1] += 1


def scan_library(
    plan: DiscoveryPlan, sample: Library, root: Path, md5s: dict[str, str], result: Observations
) -> None:
    bam = verified_input(root, sample.bam, sample.bam_sha256)
    bai = verified_input(root, sample.index, sample.index_sha256)
    result.record_audit[sample.sample_id] = Counter()
    with pysam.AlignmentFile(str(bam), "rb", index_filename=str(bai), require_index=True) as stream:
        if not stream.is_bam or not stream.check_index():
            raise ValueError("Expected indexed BAM")
        mapping = _header(stream, plan.reference, md5s)
        result.scanned[sample.sample_id] = {c.id: level for c, level in mapping.values()}
        result.bam_names[sample.sample_id] = {c.id: name for name, (c, _) in mapping.items()}
        _scan_indexed(stream, mapping, sample, plan.policy, result)


def _scan_indexed(
    stream: pysam.AlignmentFile,
    mapping: dict[str, tuple[Contig, str]],
    sample: Library,
    policy: Policy,
    result: Observations,
) -> None:
    # Virtual offsets identify actual records in these already hash-pinned BAM bytes.
    fingerprints = {name: hashlib.sha256() for name in mapping}
    previous = (-1, -1)
    unplaced = False
    for read in stream.fetch(until_eof=True):
        if read.reference_id < 0:
            unplaced = True
        else:
            position = (read.reference_id, read.reference_start)
            if unplaced or read.reference_start < 0 or position < previous:
                raise ValueError("BAM records out of coordinate order")
            previous = position
            if not read.is_unmapped:
                name = stream.get_reference_name(read.reference_id)
                fingerprints[name].update(stream.tell().to_bytes(8, "big"))
        _scan_read(read, mapping, sample, policy, result)

    # Check the supplied index against the operative BAM. Indexed queries must
    # recover exactly the ordered mapped records observed on each contig.
    for name, expected in fingerprints.items():
        retrieved = hashlib.sha256()
        for read in stream.fetch(name):
            if not read.is_unmapped:
                retrieved.update(stream.tell().to_bytes(8, "big"))
        if retrieved.digest() != expected.digest():
            raise ValueError(f"BAM/index record mismatch: {name}")


def _annotate_transcript(
    chrom: Contig,
    strand: Strand,
    exons: list[tuple[int, int]],
    gene: str | None,
    tx: str,
    result: Observations,
) -> None:
    # Duplicate feature lines represent one exon. Overlapping distinct exons make
    # the adjacency interpretation ambiguous, so reject the whole transcript.
    spans = sorted(set(exons))
    if any(a < 1 or b > chrom.length for a, b in spans):
        raise ValueError("Annotation exon exceeds reference bounds")
    if len(spans) < 2:
        result.annotation_audit["fewer_than_two_exons"] += 1
        return
    pairs = list(zip(spans, spans[1:], strict=False))
    if any(right[0] <= left[1] for left, right in pairs):
        result.annotation_audit["overlapping_exons"] += 1
        return
    result.annotation_audit["eligible_transcript"] += 1
    for left, right in pairs:
        start, end = left[1], right[0] - 1
        if start < end:
            result.links.add(((chrom.id, start, end, strand), gene, tx))


@dataclass
class _Transcript:
    contig: Contig
    strand: Strand
    gene_ids: set[str] = field(default_factory=set)
    parent_ids: set[str] = field(default_factory=set)
    exons: list[tuple[int, int]] = field(default_factory=list)


def _identity(feature: gffutils.Feature, key: str) -> str | None:
    ids = set(feature.attributes.get(key, ()))
    if not ids:
        return None
    if len(ids) != 1:
        raise ValueError(f"Ambiguous {key} in {feature.featuretype}")
    value = str(ids.pop())
    if not value.strip() or value != value.strip():
        raise ValueError(f"Invalid {key} in {feature.featuretype}")
    return value


def _merge_transcript(
    models: dict[str, _Transcript], tx: str, contig: Contig, strand: Strand
) -> _Transcript:
    model = models.setdefault(tx, _Transcript(contig, strand))
    if model.contig.id != contig.id or strand != "." and model.strand not in (strand, "."):
        raise ValueError(f"Conflicting annotation locus for transcript {tx}")
    if strand != ".":
        model.strand = strand
    return model


def _locate(feature: gffutils.Feature, aliases: dict[str, Contig]) -> tuple[Contig, Strand]:
    contig = aliases.get(str(feature.seqid))
    start, end = _validate_feature_bounds(feature)
    if contig is None or end > contig.length:
        raise ValueError(f"Annotation contig or extent mismatch: {feature.seqid}:{start}-{end}")
    strand = feature.strand
    if strand not in {"+", "-", ".", "?"}:
        raise ValueError("Unknown annotation strand encoding")
    return contig, "+" if strand == "+" else "-" if strand == "-" else "."


def _declare(
    feature: gffutils.Feature,
    chrom: Contig,
    strand: Strand,
    genes: dict[str, tuple[str, Strand]],
    models: dict[str, _Transcript],
) -> None:
    kind = str(feature.featuretype).lower()
    gtf = feature.dialect["fmt"] == "gtf"
    if kind in _GENE_FEATURE_TYPES:
        gene = _identity(feature, "gene_id" if gtf else "ID")
        if gene and genes.setdefault(gene, (chrom.id, strand)) != (chrom.id, strand):
            raise ValueError(f"Conflicting annotation gene loci for {gene}")
    elif kind in _TRANSCRIPT_FEATURE_TYPES:
        tx = _identity(feature, "transcript_id" if gtf else "ID")
        if tx:
            model = _merge_transcript(models, tx, chrom, strand)
            if gtf:
                gene = _identity(feature, "gene_id")
                if gene:
                    model.gene_ids.add(gene)
            else:
                model.parent_ids.update(_extract_parent_ids(feature, context=tx) or ())


def _add_exon(
    exon: gffutils.Feature,
    chrom: Contig,
    strand: Strand,
    models: dict[str, _Transcript],
    audit: Tally,
) -> None:
    # In GTF an exon explicitly supplies its transcript_id. A GFF3 Parent
    # supplies an arbitrary feature ID and must resolve to a transcript feature.
    gtf = exon.dialect["fmt"] == "gtf"
    parents: tuple[str, ...]

    if gtf:
        tx = _identity(exon, "transcript_id")
        parents = (tx,) if tx else ()
    else:
        parents = _extract_parent_ids(exon, context="exon") or ()
    if not parents:
        audit["exon_without_transcript"] += 1
    for tx_id in parents:
        if not gtf and tx_id not in models:
            audit["exon_without_transcript"] += 1
            continue
        model = _merge_transcript(models, tx_id, chrom, strand)
        model.exons.append((int(exon.start), int(exon.end)))
        gene = _identity(exon, "gene_id") if gtf else None
        if gene:
            model.gene_ids.add(gene)


def _associate(
    tx: str, model: _Transcript, genes: dict[str, tuple[str, Strand]], result: Observations
) -> None:
    missing = model.parent_ids - genes.keys()
    if missing:
        result.annotation_audit["unresolved_gene_parent"] += 1
    explicit = model.gene_ids | (model.parent_ids & genes.keys())
    if len(explicit) > 1:
        raise ValueError(f"Ambiguous gene assignment for transcript {tx}")
    gene = next(iter(explicit), None)
    if gene is not None and gene in genes:
        chrom, strand = genes[gene]
        if chrom != model.contig.id or strand != "." and model.strand not in (strand, "."):
            raise ValueError(f"Conflicting gene/transcript loci for {tx}")
    _annotate_transcript(model.contig, model.strand, model.exons, gene, tx, result)


def annotate(plan: DiscoveryPlan, root: Path, result: Observations) -> None:
    annotation = plan.annotation
    if annotation is None:
        return
    path = verified_input(root, annotation.path, annotation.sha256)
    # The native parser detects GTF/GFF3 dialects, decompresses gzip and stops
    # at embedded FASTA. Each iteration streams the immutable snapshot anew.
    source = gffutils.iterators.DataIterator(str(path))
    aliases = plan.reference.aliases()
    genes: dict[str, tuple[str, Strand]] = {}
    models: dict[str, _Transcript] = {}
    with closing(cast(Generator[gffutils.Feature], iter(source))) as declarations:
        for feature in declarations:
            contig, strand = _locate(feature, aliases)
            result.annotation_contigs[str(feature.seqid)] = contig.id
            _declare(feature, contig, strand, genes, models)
    if not result.annotation_contigs:
        return
    with closing(cast(Generator[gffutils.Feature], iter(source))) as segments:
        for feature in segments:
            if str(feature.featuretype).lower() in _EXON_FEATURE_TYPES:
                contig, strand = _locate(feature, aliases)
                _add_exon(feature, contig, strand, models, result.annotation_audit)
    for tx, model in models.items():
        _associate(tx, model, genes, result)
