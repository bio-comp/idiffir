"""Consolidated pysam-backed SAM/BAM/CRAM alignment I/O for iDiffIR.

This module owns all alignment depth counting, splice-junction extraction,
and BAM preflight validation without any legacy manual parser or SpliceGrapher
dependency.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from enum import IntEnum
from pathlib import Path
from typing import Protocol

import numpy
import numpy.typing as npt
import pysam

from iDiffIR.annotation import (
    ContigReferenceMetadata,
    ReferenceIdentityEvidenceLevel,
    compute_file_sha256,
    reconcile_contig_dictionaries,
    resolve_identifier,
)
from iDiffIR.observability import emit_event, emit_exception


class CigarOp(IntEnum):
    """Pysam CIGAR operation codes with symbol and consumption metadata."""

    MATCH = 0
    INSERT = 1
    DELETE = 2
    GAP = 3
    SOFT_CLIP = 4
    HARD_CLIP = 5
    PAD = 6
    EQUAL = 7
    DIFF = 8

    @property
    def symbol(self) -> str:
        """Return the canonical SAM CIGAR symbol for this op."""
        return {
            CigarOp.MATCH: "M",
            CigarOp.INSERT: "I",
            CigarOp.DELETE: "D",
            CigarOp.GAP: "N",
            CigarOp.SOFT_CLIP: "S",
            CigarOp.HARD_CLIP: "H",
            CigarOp.PAD: "P",
            CigarOp.EQUAL: "=",
            CigarOp.DIFF: "X",
        }[self]

    @property
    def consumes_query(self) -> bool:
        """Return whether this CIGAR operation consumes query sequence."""
        return self in {
            CigarOp.MATCH,
            CigarOp.INSERT,
            CigarOp.SOFT_CLIP,
            CigarOp.EQUAL,
            CigarOp.DIFF,
        }

    @property
    def consumes_reference(self) -> bool:
        """Return whether this CIGAR operation consumes reference coordinates."""
        return self in {
            CigarOp.MATCH,
            CigarOp.DELETE,
            CigarOp.GAP,
            CigarOp.EQUAL,
            CigarOp.DIFF,
        }

    @classmethod
    def from_code(cls, code: int) -> CigarOp | None:
        """Resolve a raw pysam CIGAR opcode to an enum value."""
        try:
            return cls(code)
        except ValueError:
            return None


REFERENCE_MATCH_OPS = frozenset({CigarOp.MATCH, CigarOp.EQUAL, CigarOp.DIFF})
QUERY_ONLY_OR_PAD_OPS = frozenset(
    {CigarOp.INSERT, CigarOp.SOFT_CLIP, CigarOp.HARD_CLIP, CigarOp.PAD}
)
STRAND_TAG = "XS"

JunctionCounts = dict[tuple[int, int], int]
DepthArray = npt.NDArray[numpy.int_]
DepthsAndJunctions = tuple[DepthArray, JunctionCounts]
ReplicateDepthsAndJunctions = tuple[
    DepthArray,
    DepthArray,
    list[JunctionCounts],
    list[JunctionCounts],
]


class GeneBounds(Protocol):
    """Minimal read-only shape required for depth extraction from gene-like records."""

    @property
    def chrom(self) -> str | bytes: ...

    @property
    def minpos(self) -> int: ...

    @property
    def maxpos(self) -> int: ...


@dataclass(frozen=True)
class SpliceJunctionRecord:
    """One aggregated 1-based splice junction observed in alignment data.

    ``donor`` is the last 1-based exonic base before the ``N`` skip and
    ``acceptor`` is the first 1-based exonic base after the skip.
    """

    chrom: str
    donor: int
    acceptor: int
    strand: str
    count: int
    left_anchor: int
    right_anchor: int

    @property
    def min_anchor(self) -> int:
        """Return the minimum flanking match anchor length."""
        return min(self.left_anchor, self.right_anchor)


@dataclass(frozen=True)
class SampleBamPreflight:
    """Validated metadata for one indexed BAM input sample."""

    path: Path
    sha256: str
    mapped_reads: int
    contigs: dict[str, int]
    contig_metadata: dict[str, ContigReferenceMetadata]


@dataclass(frozen=True)
class BamPreflightSummary:
    """Validated preflight result across both experimental factors."""

    valid_chroms: frozenset[str]
    factor1_norm_factors: tuple[float, ...]
    factor2_norm_factors: tuple[float, ...]
    factor1_samples: tuple[SampleBamPreflight, ...]
    factor2_samples: tuple[SampleBamPreflight, ...]
    contig_lengths: dict[str, int]
    contig_metadata: dict[str, ContigReferenceMetadata]
    identity_evidence: ReferenceIdentityEvidenceLevel
    header_assembly: str | None


def _decode_reference_name(name: str | bytes) -> str:
    if isinstance(name, bytes):
        return name.decode("utf-8")
    return str(name)


def open_alignment_file(
    path: Path | str,
    *,
    reference_fasta: Path | str | None = None,
) -> pysam.AlignmentFile:
    """Open a SAM, BAM, or CRAM alignment file with actionable CRAM reference errors."""
    alignment_path = Path(path)
    if not alignment_path.is_file():
        raise FileNotFoundError(f"Alignment file not found: {alignment_path}")
    suffix = alignment_path.suffix.lower()
    if suffix == ".bam":
        return pysam.AlignmentFile(str(alignment_path), "rb")
    if suffix == ".cram":
        ref_str = str(reference_fasta) if reference_fasta is not None else None
        if ref_str is not None and not Path(ref_str).is_file():
            raise FileNotFoundError(
                f"CRAM reference FASTA file not found: '{ref_str}'. "
                "Provide a valid reference_fasta path."
            )
        try:
            if ref_str is not None:
                return pysam.AlignmentFile(str(alignment_path), "rc", reference_filename=ref_str)
            return pysam.AlignmentFile(str(alignment_path), "rc")
        except ValueError as exc:
            if "reference" in str(exc).lower():
                raise ValueError(
                    "Unable to decode CRAM without matching reference FASTA. "
                    "Re-run with reference_fasta=<path-to-fasta>."
                ) from exc
            raise
    return pysam.AlignmentFile(str(alignment_path), "r")


def processRead(
    read: pysam.AlignedSegment,
    depths: DepthArray,
    junctions: JunctionCounts,
    min_idx: int,
    max_idx: int,
) -> None:
    """Accumulate per-base depths and relative splice-junction counts from one read.

    Preserves the historical coordinate and deletion-counting semantics tested
    against the Issue #41 parity oracle.
    """
    del max_idx
    if read.cigartuples is None:
        return

    pos = read.reference_start
    for op_code, op_length in read.cigartuples:
        cigar_op = CigarOp.from_code(op_code)
        if cigar_op is None:
            continue

        if cigar_op in REFERENCE_MATCH_OPS:
            start = max(0, pos - min_idx)
            end = min(len(depths), max(0, (pos + op_length) - min_idx))
            depths[start:end] += 1
            pos += op_length
        elif cigar_op in QUERY_ONLY_OR_PAD_OPS:
            pass
        elif cigar_op == CigarOp.DELETE:
            adj_position = pos - min_idx
            if 0 <= adj_position < len(depths):
                depths[adj_position] += 1
            pos += op_length
        elif cigar_op == CigarOp.GAP:
            jct = (pos - min_idx, (pos + op_length) - min_idx)
            junctions[jct] += 1
            pos += op_length


def getDepthsFromBam(
    bamfile: str | Path,
    chrom: str | bytes,
    start: int,
    end: int,
    *,
    allow_case_alias: bool = False,
) -> DepthsAndJunctions:
    """Return 1-based inclusive region depth vector and relative junction counts.

    Uses exact reference contig identity by default; if ``allow_case_alias=True``,
    requires a unique one-to-one case match and always rejects ambiguous contigs.
    """
    if start < 1:
        raise ValueError("start must be >= 1 (1-based inclusive coordinates)")
    if start > end:
        raise ValueError("start must be <= end")

    chrom_display = _decode_reference_name(chrom)
    with pysam.AlignmentFile(str(bamfile), "rb") as bam_stream:
        try:
            resolved_chrom = resolve_identifier(
                chrom_display,
                bam_stream.references,
                allow_case_alias=allow_case_alias,
                kind="contig",
            )
        except KeyError:
            sys.stderr.write(f"Chromosome {chrom_display} not found in bamfile\n")
            return numpy.empty(0, dtype=int), {}

        contig_len = int(bam_stream.get_reference_length(resolved_chrom))
        if end > contig_len:
            raise ValueError(
                f"Requested region [{start}, {end}] on contig '{resolved_chrom}' "
                f"exceeds BAM contig length {contig_len}."
            )

        depths: DepthArray = numpy.zeros(end - start + 1, dtype=int)
        junctions: defaultdict[tuple[int, int], int] = defaultdict(int)
        for read in bam_stream.fetch(resolved_chrom, start - 1, end):
            processRead(read, depths, junctions, start - 1, end)
    return depths, dict(junctions)


def getDepthsFromBamfiles(
    gene: GeneBounds,
    f1files: Sequence[str | Path],
    f2files: Sequence[str | Path],
) -> ReplicateDepthsAndJunctions:
    """Fetch per-replicate depth arrays and junction count maps across both factors."""
    factor1djs = [
        getDepthsFromBam(bamfile, gene.chrom, gene.minpos, gene.maxpos) for bamfile in f1files
    ]
    factor2djs = [
        getDepthsFromBam(bamfile, gene.chrom, gene.minpos, gene.maxpos) for bamfile in f2files
    ]
    factor1depths = numpy.array([entry[0] for entry in factor1djs])
    factor2depths = numpy.array([entry[0] for entry in factor2djs])

    factor1juncs = [entry[1] for entry in factor1djs]
    factor2juncs = [entry[1] for entry in factor2djs]

    return factor1depths, factor2depths, factor1juncs, factor2juncs


def _next_match_anchor(cigar_tuples: Sequence[tuple[int, int]], start_idx: int) -> int:
    anchor = 0
    for op_code, size in cigar_tuples[start_idx:]:
        op = CigarOp.from_code(op_code)
        if op in REFERENCE_MATCH_OPS:
            anchor += size
            continue
        if op in QUERY_ONLY_OR_PAD_OPS:
            continue
        break
    return anchor


def _extract_read_junctions(
    chrom: str,
    start_pos_1based: int,
    cigar_tuples: Sequence[tuple[int, int]],
    strand: str,
) -> list[SpliceJunctionRecord]:
    junctions: list[SpliceJunctionRecord] = []
    ref_pos = start_pos_1based
    left_anchor = 0

    for idx, (op_code, size) in enumerate(cigar_tuples):
        op = CigarOp.from_code(op_code)
        if op in REFERENCE_MATCH_OPS:
            left_anchor += size
            ref_pos += size
            continue
        if op in QUERY_ONLY_OR_PAD_OPS:
            continue
        if op == CigarOp.DELETE:
            ref_pos += size
            left_anchor = 0
            continue
        if op != CigarOp.GAP:
            continue

        donor = ref_pos - 1
        ref_pos += size
        acceptor = ref_pos
        right_anchor = _next_match_anchor(cigar_tuples, idx + 1)
        if left_anchor > 0 and right_anchor > 0:
            junctions.append(
                SpliceJunctionRecord(
                    chrom=chrom,
                    donor=donor,
                    acceptor=acceptor,
                    strand=strand,
                    count=1,
                    left_anchor=left_anchor,
                    right_anchor=right_anchor,
                )
            )
        left_anchor = 0
    return junctions


def _accumulate_read_depth(
    depths: list[int],
    start_pos_1based: int,
    cigar_tuples: Sequence[tuple[int, int]],
) -> int:
    cur_pos = start_pos_1based
    for op_code, size in cigar_tuples:
        op = CigarOp.from_code(op_code)
        if op in REFERENCE_MATCH_OPS:
            nxt_pos = cur_pos + size
            while nxt_pos + 1 > len(depths):
                depths.extend([0] * len(depths))
            for idx in range(cur_pos, nxt_pos):
                depths[idx] += 1
            cur_pos = nxt_pos
        elif op in {CigarOp.DELETE, CigarOp.GAP}:
            cur_pos += size
    return cur_pos + 1


def _aggregate_junctions(
    jct_agg: dict[tuple[str, str, int, int], list[int]],
    chroms: Iterable[str],
    *,
    min_anchor: int,
    min_junction_count: int,
) -> dict[str, list[SpliceJunctionRecord]]:
    junctions_by_chrom: dict[str, list[SpliceJunctionRecord]] = {chrom: [] for chrom in chroms}
    for (chrom, strand, donor, acceptor), (count, left_a, right_a) in sorted(jct_agg.items()):
        if count >= min_junction_count and min(left_a, right_a) >= min_anchor:
            junctions_by_chrom.setdefault(chrom, []).append(
                SpliceJunctionRecord(
                    chrom=chrom,
                    donor=donor,
                    acceptor=acceptor,
                    strand=strand,
                    count=count,
                    left_anchor=left_a,
                    right_anchor=right_a,
                )
            )
    return junctions_by_chrom


def _resolve_chrom_filter(
    chromosomes: Iterable[str] | None,
    references: Sequence[str],
    *,
    allow_case_alias: bool,
) -> set[str] | None:
    if chromosomes is None:
        return None
    resolved_set: set[str] = set()
    for req in chromosomes:
        try:
            resolved_set.add(
                resolve_identifier(
                    req,
                    references,
                    allow_case_alias=allow_case_alias,
                    kind="contig",
                )
            )
        except KeyError:
            continue
    return resolved_set


def collect_alignment_evidence(
    path: Path | str,
    *,
    chromosomes: Iterable[str] | None = None,
    reference_fasta: Path | str | None = None,
    min_anchor: int = 0,
    min_junction_count: int = 1,
    max_pos: int | None = None,
    allow_case_alias: bool = False,
) -> tuple[dict[str, list[int]], dict[str, list[SpliceJunctionRecord]]]:
    """Collect per-chromosome 1-based depth arrays and aggregated splice junctions.

    Supports SAM, BAM, and CRAM inputs through ``pysam.AlignmentFile`` while
    preserving exact reference contig identities.
    Index ``depths[chrom][pos]`` corresponds to 1-based genomic position ``pos``.
    """
    depths: dict[str, list[int]] = {}
    limits: dict[str, int] = {}
    jct_agg: dict[tuple[str, str, int, int], list[int]] = {}

    with open_alignment_file(path, reference_fasta=reference_fasta) as stream:
        chrom_filter = _resolve_chrom_filter(
            chromosomes,
            stream.references,
            allow_case_alias=allow_case_alias,
        )

        for read in stream.fetch(until_eof=True):
            if read.is_unmapped or read.reference_id < 0 or not read.cigartuples:
                continue
            chrom = str(stream.get_reference_name(read.reference_id))
            if chrom_filter is not None and chrom not in chrom_filter:
                continue

            start_pos = read.reference_start + 1
            if max_pos is not None and start_pos > max_pos:
                continue

            if chrom not in depths:
                depths[chrom] = [0] * (max_pos + 1) if max_pos is not None else [0]
                limits[chrom] = 0

            end_limit = _accumulate_read_depth(depths[chrom], start_pos, read.cigartuples)
            limits[chrom] = max(limits[chrom], end_limit)

            strand = (
                str(read.get_tag(STRAND_TAG))
                if read.has_tag(STRAND_TAG)
                else ("-" if read.is_reverse else "+")
            )
            for jct in _extract_read_junctions(chrom, start_pos, read.cigartuples, strand):
                key = (chrom, jct.strand, jct.donor, jct.acceptor)
                entry = jct_agg.get(key)
                if entry is None:
                    jct_agg[key] = [jct.count, jct.left_anchor, jct.right_anchor]
                else:
                    entry[0] += jct.count
                    entry[1] = max(entry[1], jct.left_anchor)
                    entry[2] = max(entry[2], jct.right_anchor)

    for chrom, depth_vec in depths.items():
        trim_to = max(max_pos, limits[chrom]) if max_pos is not None else limits[chrom]
        if trim_to < len(depth_vec):
            depths[chrom] = depth_vec[:trim_to]

    junctions_by_chrom = _aggregate_junctions(
        jct_agg,
        depths.keys(),
        min_anchor=min_anchor,
        min_junction_count=min_junction_count,
    )
    return depths, junctions_by_chrom


def extract_alignment_contig_metadata(
    stream: pysam.AlignmentFile,
    *,
    source_label: str,
) -> dict[str, ContigReferenceMetadata]:
    """Extract exact SAMv1 ``@SQ`` contig metadata (``SN``, ``LN``, ``M5``, ``AS``)."""
    header_dict = stream.header.to_dict() if stream.header is not None else {}
    sq_entries = header_dict.get("SQ", [])
    metadata: dict[str, ContigReferenceMetadata] = {}
    if sq_entries:
        for entry in sq_entries:
            ref_name = str(entry["SN"])
            if ref_name in metadata:
                raise ValueError(
                    f"Duplicate contig '{ref_name}' in alignment header for '{source_label}'."
                )
            raw_m5 = entry.get("M5")
            raw_as = entry.get("AS")
            metadata[ref_name] = ContigReferenceMetadata(
                length=int(entry["LN"]),
                md5=str(raw_m5) if raw_m5 is not None else None,
                assembly=str(raw_as) if raw_as is not None else None,
            )
        return metadata

    for ref, length in zip(stream.references, stream.lengths, strict=True):
        ref_name = str(ref)
        if ref_name in metadata:
            raise ValueError(
                f"Duplicate contig '{ref_name}' in alignment header for '{source_label}'."
            )
        metadata[ref_name] = ContigReferenceMetadata(length=int(length))
    return metadata


def _inspect_single_bam(path: Path) -> SampleBamPreflight:
    with pysam.AlignmentFile(str(path), "rb") as bamfile:
        if not bamfile.has_index():
            emit_event("idiffir_unindexed_bam", level="error", bam_path=str(path))
            raise ValueError(f"BAM file '{path}' is not indexed. Make sure bamfiles are indexed.")
        mapped = int(bamfile.mapped)
        if mapped <= 0:
            err = ValueError(
                f"BAM file '{path}' contains zero mapped reads; "
                "cannot compute library normalization factors."
            )
            emit_exception("idiffir_invalid_bam_input", err, bam_path=str(path))
            raise err
        contig_meta = extract_alignment_contig_metadata(bamfile, source_label=str(path))
    contigs = {name: meta.length for name, meta in contig_meta.items()}
    return SampleBamPreflight(
        path=path,
        sha256=compute_file_sha256(path),
        mapped_reads=mapped,
        contigs=contigs,
        contig_metadata=contig_meta,
    )


def validate_bam_inputs(
    factor1_bams: Sequence[Path],
    factor2_bams: Sequence[Path],
) -> BamPreflightSummary:
    """Validate BAM indexes, mapped counts, and reconciled reference identity across factors."""
    if not factor1_bams or not factor2_bams:
        raise ValueError("Both factor1 and factor2 must provide at least one BAM file.")

    f1_samples = tuple(_inspect_single_bam(Path(p)) for p in factor1_bams)
    f2_samples = tuple(_inspect_single_bam(Path(p)) for p in factor2_bams)

    chrom_sets = [set(sample.contigs.keys()) for sample in (*f1_samples, *f2_samples)]
    valid_chroms = frozenset(set.intersection(*chrom_sets)) if chrom_sets else frozenset()
    if not valid_chroms:
        raise ValueError("No common reference chromosomes found across factor BAM files.")

    all_samples = (*f1_samples, *f2_samples)
    reconciled_meta, identity_evidence, header_assembly = reconcile_contig_dictionaries(
        [(str(sample.path), sample.contig_metadata) for sample in all_samples],
        target_contigs=sorted(valid_chroms),
    )
    contig_lengths = {name: meta.length for name, meta in reconciled_meta.items()}

    all_mapped = [sample.mapped_reads for sample in all_samples]
    max_mapped = float(max(all_mapped))
    f1_norm = tuple(max_mapped / float(sample.mapped_reads) for sample in f1_samples)
    f2_norm = tuple(max_mapped / float(sample.mapped_reads) for sample in f2_samples)

    return BamPreflightSummary(
        valid_chroms=valid_chroms,
        factor1_norm_factors=f1_norm,
        factor2_norm_factors=f2_norm,
        factor1_samples=f1_samples,
        factor2_samples=f2_samples,
        contig_lengths=contig_lengths,
        contig_metadata=reconciled_meta,
        identity_evidence=identity_evidence,
        header_assembly=header_assembly,
    )
