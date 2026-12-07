"""Verified coordinate-exact, sample-specific intron measurement and evidence classes.

This module is intentionally separate from the preserved historical estimator in
:mod:`iDiffIR.Stat`. It provides:

- Exact 1-based closed ``[start, end]`` -> 0-based half-open ``[start - 1, end)``
  coordinate conversion (measuring all ``end - start + 1`` intronic bases without
  the historical ``[(s + 1) : e]`` 1-bp truncation).
- Sample-specific raw evidence extraction without cross-replicate junction-set
  intersection, explicitly distinguishing ``measured``, ``measured_zero``,
  ``missing_evidence``, and ``insufficient_evidence``.
- Four explicitly separated evidence classes:
  1. ``intronic_body_depths`` / ``intronic_body_mean``
  2. ``exon_intron_boundary_reads`` (plus left/right and strand-oriented donor/acceptor)
  3. ``complete_intron_spanning_reads``
  4. ``excision_junction_reads``
- Explicit read-eligibility telemetry and candidate assay-strandedness /
  paired-fragment / overlapping-transcription policy contracts without silently
  mutating historical filtering.
"""

from __future__ import annotations

from collections.abc import Sequence
from enum import StrEnum
from pathlib import Path
from typing import Literal

import pysam
from pydantic import BaseModel, ConfigDict, Field

from iDiffIR.BamfileIO import REFERENCE_MATCH_OPS, STRAND_TAG, CigarOp, open_alignment_file


class MeasurementEvidenceState(StrEnum):
    """Explicit sample-level evidence state separating zero, absent, and low-depth data."""

    MEASURED = "measured"
    MEASURED_ZERO = "measured_zero"
    MISSING_EVIDENCE = "missing_evidence"
    INSUFFICIENT_EVIDENCE = "insufficient_evidence"


class AssayStrandedness(StrEnum):
    """Assay library strandedness contract for candidate read-eligibility filtering."""

    UNSTRANDED = "unstranded"
    RF_FIRST_STRAND = "rf_first_strand"
    FR_SECOND_STRAND = "fr_second_strand"
    XS_TAG_REQUIRED = "xs_tag_required"


class PairedFragmentPolicy(StrEnum):
    """Counting unit policy for paired-end alignments."""

    READ_LEVEL_HISTORICAL = "read_level_historical"
    FRAGMENT_DEDUPLICATED_BY_QNAME = "fragment_deduplicated_by_qname"


class OverlapTranscriptionPolicy(StrEnum):
    """Handling policy for overlapping same-strand or antisense transcription."""

    ALLOW_ALL_HISTORICAL = "allow_all_historical"
    SENSE_ONLY_EXCLUDE_OVERLAP_AMBIGUOUS = "sense_only_exclude_overlap_ambiguous"


class ReadEligibilityPolicy(BaseModel):
    """Explicit, inspectable read-eligibility and assay-geometry specification."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    policy_name: str = Field(min_length=1)
    exclude_unmapped: bool = True
    exclude_secondary: bool = False
    exclude_supplementary: bool = False
    exclude_duplicates: bool = False
    exclude_qc_fail: bool = False
    min_mapq: int = Field(default=0, ge=0)
    strandedness: AssayStrandedness = AssayStrandedness.UNSTRANDED
    paired_fragment_policy: PairedFragmentPolicy = PairedFragmentPolicy.READ_LEVEL_HISTORICAL
    overlap_policy: OverlapTranscriptionPolicy = OverlapTranscriptionPolicy.ALLOW_ALL_HISTORICAL


HISTORICAL_READ_ELIGIBILITY_POLICY = ReadEligibilityPolicy(
    policy_name="historical_bamfileio_v0.4",
    exclude_unmapped=True,
    exclude_secondary=False,
    exclude_supplementary=False,
    exclude_duplicates=False,
    exclude_qc_fail=False,
    min_mapq=0,
    strandedness=AssayStrandedness.UNSTRANDED,
    paired_fragment_policy=PairedFragmentPolicy.READ_LEVEL_HISTORICAL,
    overlap_policy=OverlapTranscriptionPolicy.ALLOW_ALL_HISTORICAL,
)

CANDIDATE_STRICT_READ_ELIGIBILITY_POLICY = ReadEligibilityPolicy(
    policy_name="candidate_strict_unapproved_default",
    exclude_unmapped=True,
    exclude_secondary=True,
    exclude_supplementary=True,
    exclude_duplicates=True,
    exclude_qc_fail=True,
    min_mapq=1,
    strandedness=AssayStrandedness.UNSTRANDED,
    paired_fragment_policy=PairedFragmentPolicy.FRAGMENT_DEDUPLICATED_BY_QNAME,
    overlap_policy=OverlapTranscriptionPolicy.SENSE_ONLY_EXCLUDE_OVERLAP_AMBIGUOUS,
)


class SampleReadFlagSummary(BaseModel):
    """Exact SAM flag and eligibility tally observed in the fetched intron locus."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    total_records: int = Field(default=0, ge=0)
    primary_records: int = Field(default=0, ge=0)
    secondary_records: int = Field(default=0, ge=0)
    supplementary_records: int = Field(default=0, ge=0)
    duplicate_records: int = Field(default=0, ge=0)
    unmapped_records: int = Field(default=0, ge=0)
    qc_fail_records: int = Field(default=0, ge=0)
    reverse_strand_records: int = Field(default=0, ge=0)
    forward_strand_records: int = Field(default=0, ge=0)
    mapq_zero_records: int = Field(default=0, ge=0)
    paired_records: int = Field(default=0, ge=0)
    proper_pair_records: int = Field(default=0, ge=0)
    eligible_records: int = Field(default=0, ge=0)
    excluded_records: int = Field(default=0, ge=0)


class SampleIntronEvidence(BaseModel):
    """Sample-specific, coordinate-exact evidence for one annotated 1-based closed intron.

    The four evidence classes are intentionally separated and are NOT claimed to
    be interchangeable or calibrated molecule-fraction measurements.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    sample_id: str = Field(min_length=1)
    chrom: str = Field(min_length=1)
    intron_start: int = Field(ge=1)
    intron_end: int = Field(ge=1)
    strand: Literal["+", "-", "."]
    intron_length: int = Field(ge=1)
    coordinate_system: Literal["1-based-closed"] = "1-based-closed"
    evidence_state: MeasurementEvidenceState
    excision_state: MeasurementEvidenceState
    intronic_body_depths: tuple[int, ...] | None
    intronic_body_mean: float | None
    left_boundary_reads: int | None
    right_boundary_reads: int | None
    exon_intron_boundary_reads: int | None
    donor_boundary_reads: int | None
    acceptor_boundary_reads: int | None
    complete_intron_spanning_reads: int | None
    excision_junction_reads: int | None
    flag_summary: SampleReadFlagSummary
    policy: ReadEligibilityPolicy


class CohortIntronEvidence(BaseModel):
    """Collection of independent per-sample intron evidence without cross-sample intersection."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    chrom: str = Field(min_length=1)
    intron_start: int = Field(ge=1)
    intron_end: int = Field(ge=1)
    strand: Literal["+", "-", "."]
    policy: ReadEligibilityPolicy
    samples: tuple[SampleIntronEvidence, ...]


def to_zero_based_half_open(start_1b: int, end_1b: int) -> tuple[int, int]:
    """Convert an exact 1-based closed interval ``[start_1b, end_1b]`` to 0-based ``[s0, e0)``."""
    if start_1b < 1 or end_1b < start_1b:
        raise ValueError(
            f"Invalid 1-based closed interval [{start_1b}, {end_1b}]: require 1 <= start <= end."
        )
    return start_1b - 1, end_1b


def _read_matches_strandedness(
    read: pysam.AlignedSegment,
    *,
    target_strand: Literal["+", "-", "."],
    strandedness: AssayStrandedness,
) -> bool:
    if strandedness == AssayStrandedness.UNSTRANDED or target_strand == ".":
        return True
    if strandedness == AssayStrandedness.XS_TAG_REQUIRED:
        if not read.has_tag(STRAND_TAG):
            return False
        return str(read.get_tag(STRAND_TAG)) == target_strand
    is_read2 = bool(read.is_paired and read.is_read2)
    if strandedness == AssayStrandedness.RF_FIRST_STRAND:
        inferred = (
            ("+" if read.is_reverse else "-") if not is_read2 else ("-" if read.is_reverse else "+")
        )
        return inferred == target_strand
    inferred = (
        ("-" if read.is_reverse else "+") if not is_read2 else ("+" if read.is_reverse else "-")
    )
    return inferred == target_strand


def _is_read_eligible(
    read: pysam.AlignedSegment,
    *,
    target_strand: Literal["+", "-", "."],
    policy: ReadEligibilityPolicy,
) -> bool:
    if policy.exclude_unmapped and read.is_unmapped:
        return False
    if policy.exclude_secondary and read.is_secondary:
        return False
    if policy.exclude_supplementary and read.is_supplementary:
        return False
    if policy.exclude_duplicates and read.is_duplicate:
        return False
    if policy.exclude_qc_fail and read.is_qcfail:
        return False
    if int(read.mapping_quality) < policy.min_mapq:
        return False
    return _read_matches_strandedness(
        read,
        target_strand=target_strand,
        strandedness=policy.strandedness,
    )


def _extract_cigar_blocks_and_skips(
    read: pysam.AlignedSegment,
) -> tuple[list[tuple[int, int]], list[tuple[int, int]], list[tuple[int, int]]]:
    """Return ``(match_segments_0b, contiguous_blocks_0b, n_skips_0b)`` for one read.

    - ``match_segments_0b`` contains exact ``M``/``=``/``X`` 0-based half-open
      reference intervals (deletions ``D`` advance reference without adding depth).
    - ``contiguous_blocks_0b`` merges adjacent reference-consuming operations
      within one ungapped/indel-bearing exon block and splits ONLY on ``N``.
    - ``n_skips_0b`` contains exact ``N`` reference-skip 0-based half-open intervals.
    """
    if not read.cigartuples:
        return [], [], []

    match_segments: list[tuple[int, int]] = []
    contiguous_blocks: list[tuple[int, int]] = []
    n_skips: list[tuple[int, int]] = []

    ref_pos = int(read.reference_start)
    block_start: int | None = None
    block_end: int | None = None

    for op_code, op_len in read.cigartuples:
        op = CigarOp.from_code(op_code)
        if op is None or op_len <= 0:
            continue
        if op in REFERENCE_MATCH_OPS:
            seg_end = ref_pos + op_len
            match_segments.append((ref_pos, seg_end))
            if block_start is None:
                block_start = ref_pos
            block_end = seg_end
            ref_pos = seg_end
        elif op == CigarOp.DELETE:
            seg_end = ref_pos + op_len
            if block_start is None:
                block_start = ref_pos
            block_end = seg_end
            ref_pos = seg_end
        elif op == CigarOp.GAP:
            if block_start is not None and block_end is not None:
                contiguous_blocks.append((block_start, block_end))
                block_start = None
                block_end = None
            n_skips.append((ref_pos, ref_pos + op_len))
            ref_pos += op_len

    if block_start is not None and block_end is not None:
        contiguous_blocks.append((block_start, block_end))
    return match_segments, contiguous_blocks, n_skips


def _record_read_flags(read: pysam.AlignedSegment, counts: dict[str, int]) -> None:
    counts["total"] += 1
    if read.is_unmapped:
        counts["unmapped"] += 1
    if read.is_secondary:
        counts["secondary"] += 1
    elif read.is_supplementary:
        counts["supplementary"] += 1
    else:
        counts["primary"] += 1
    if read.is_duplicate:
        counts["duplicate"] += 1
    if read.is_qcfail:
        counts["qc_fail"] += 1
    counts["reverse" if read.is_reverse else "forward"] += 1
    if int(read.mapping_quality) == 0:
        counts["mapq0"] += 1
    if read.is_paired:
        counts["paired"] += 1
        if read.is_proper_pair:
            counts["proper_pair"] += 1


def _missing_sample_evidence(
    *,
    sample_id: str,
    chrom: str,
    intron_start: int,
    intron_end: int,
    strand: Literal["+", "-", "."],
    intron_len: int,
    policy: ReadEligibilityPolicy,
) -> SampleIntronEvidence:
    return SampleIntronEvidence(
        sample_id=sample_id,
        chrom=chrom,
        intron_start=intron_start,
        intron_end=intron_end,
        strand=strand,
        intron_length=intron_len,
        evidence_state=MeasurementEvidenceState.MISSING_EVIDENCE,
        excision_state=MeasurementEvidenceState.MISSING_EVIDENCE,
        intronic_body_depths=None,
        intronic_body_mean=None,
        left_boundary_reads=None,
        right_boundary_reads=None,
        exon_intron_boundary_reads=None,
        donor_boundary_reads=None,
        acceptor_boundary_reads=None,
        complete_intron_spanning_reads=None,
        excision_junction_reads=None,
        flag_summary=SampleReadFlagSummary(),
        policy=policy,
    )


def _increment_evidence_bucket(
    *,
    matched: bool,
    dedup: bool,
    qname: str,
    seen: set[str],
    current: int,
) -> int:
    if not matched:
        return current
    if dedup and qname in seen:
        return current
    seen.add(qname)
    return current + 1


def _accumulate_eligible_read(
    read: pysam.AlignedSegment,
    *,
    win_start0: int,
    win_end0: int,
    contig_len: int,
    min_boundary_anchor: int,
    dedup: bool,
    depths: list[int],
    seen: dict[str, set[str]],
    ev_counts: dict[str, int],
) -> None:
    match_segs, blocks, skips = _extract_cigar_blocks_and_skips(read)
    for seg_s, seg_e in match_segs:
        ov_s = max(seg_s, win_start0)
        ov_e = min(seg_e, win_end0)
        if ov_e > ov_s:
            for pos in range(ov_s - win_start0, ov_e - win_start0):
                depths[pos] += 1

    qname = str(read.query_name or "")
    has_excision = any(skip_s == win_start0 and skip_e == win_end0 for skip_s, skip_e in skips)
    ev_counts["excision"] = _increment_evidence_bucket(
        matched=has_excision,
        dedup=dedup,
        qname=qname,
        seen=seen["excision"],
        current=ev_counts["excision"],
    )
    crosses_left = win_start0 >= min_boundary_anchor and any(
        b_s <= win_start0 - min_boundary_anchor and b_e >= win_start0 + min_boundary_anchor
        for b_s, b_e in blocks
    )
    ev_counts["left"] = _increment_evidence_bucket(
        matched=crosses_left,
        dedup=dedup,
        qname=qname,
        seen=seen["left"],
        current=ev_counts["left"],
    )
    crosses_right = (win_end0 + min_boundary_anchor) <= contig_len and any(
        b_s <= win_end0 - min_boundary_anchor and b_e >= win_end0 + min_boundary_anchor
        for b_s, b_e in blocks
    )
    ev_counts["right"] = _increment_evidence_bucket(
        matched=crosses_right,
        dedup=dedup,
        qname=qname,
        seen=seen["right"],
        current=ev_counts["right"],
    )
    spans_complete = any(b_s <= win_start0 and b_e >= win_end0 for b_s, b_e in blocks)
    ev_counts["spanning"] = _increment_evidence_bucket(
        matched=spans_complete,
        dedup=dedup,
        qname=qname,
        seen=seen["spanning"],
        current=ev_counts["spanning"],
    )


def measure_sample_intron_evidence(
    alignment_path: Path | str,
    *,
    sample_id: str,
    chrom: str,
    intron_start: int,
    intron_end: int,
    strand: Literal["+", "-", "."] = "+",
    policy: ReadEligibilityPolicy = HISTORICAL_READ_ELIGIBILITY_POLICY,
    min_boundary_anchor: int = 1,
    min_informative_reads: int = 1,
    reference_fasta: Path | str | None = None,
) -> SampleIntronEvidence:
    """Measure exact, separated intron evidence classes for one sample alignment file."""
    if min_boundary_anchor < 1:
        raise ValueError("min_boundary_anchor must be >= 1.")
    if min_informative_reads < 0:
        raise ValueError("min_informative_reads must be >= 0.")

    win_start0, win_end0 = to_zero_based_half_open(intron_start, intron_end)
    intron_len = win_end0 - win_start0

    with open_alignment_file(alignment_path, reference_fasta=reference_fasta) as stream:
        ref_lengths = {
            str(ref): int(length)
            for ref, length in zip(stream.references, stream.lengths, strict=True)
        }
        if chrom not in ref_lengths:
            return _missing_sample_evidence(
                sample_id=sample_id,
                chrom=chrom,
                intron_start=intron_start,
                intron_end=intron_end,
                strand=strand,
                intron_len=intron_len,
                policy=policy,
            )

        contig_len = ref_lengths[chrom]
        if intron_end > contig_len:
            raise ValueError(
                f"Intron [{intron_start}, {intron_end}] on '{chrom}' exceeds reference "
                f"contig length {contig_len} in '{alignment_path}'."
            )

        depths = [0] * intron_len
        ev_counts = {"left": 0, "right": 0, "spanning": 0, "excision": 0}
        seen: dict[str, set[str]] = {
            "left": set(),
            "right": set(),
            "spanning": set(),
            "excision": set(),
        }
        counts = dict.fromkeys(
            (
                "total",
                "primary",
                "secondary",
                "supplementary",
                "duplicate",
                "unmapped",
                "qc_fail",
                "reverse",
                "forward",
                "mapq0",
                "paired",
                "proper_pair",
                "eligible",
                "excluded",
            ),
            0,
        )
        dedup = policy.paired_fragment_policy == PairedFragmentPolicy.FRAGMENT_DEDUPLICATED_BY_QNAME
        fetch_start0 = max(0, win_start0 - min_boundary_anchor)
        fetch_end0 = min(contig_len, win_end0 + min_boundary_anchor)

        for read in stream.fetch(chrom, fetch_start0, fetch_end0):
            _record_read_flags(read, counts)
            if not _is_read_eligible(read, target_strand=strand, policy=policy):
                counts["excluded"] += 1
                continue
            counts["eligible"] += 1
            _accumulate_eligible_read(
                read,
                win_start0=win_start0,
                win_end0=win_end0,
                contig_len=contig_len,
                min_boundary_anchor=min_boundary_anchor,
                dedup=dedup,
                depths=depths,
                seen=seen,
                ev_counts=ev_counts,
            )

    left_count, right_count = ev_counts["left"], ev_counts["right"]
    spanning_count, excision_count = ev_counts["spanning"], ev_counts["excision"]
    boundary_total = left_count + right_count
    donor_boundary: int | None = (
        right_count if strand == "-" else (left_count if strand == "+" else None)
    )
    acceptor_boundary: int | None = (
        left_count if strand == "-" else (right_count if strand == "+" else None)
    )

    body_mean = float(sum(depths)) / float(intron_len)
    excision_state = (
        MeasurementEvidenceState.MEASURED
        if excision_count > 0
        else MeasurementEvidenceState.MEASURED_ZERO
    )
    informative_total = excision_count + boundary_total + spanning_count
    if counts["eligible"] == 0 and sum(depths) == 0:
        evidence_state = MeasurementEvidenceState.MEASURED_ZERO
    elif informative_total < min_informative_reads:
        evidence_state = MeasurementEvidenceState.INSUFFICIENT_EVIDENCE
    else:
        evidence_state = MeasurementEvidenceState.MEASURED

    return SampleIntronEvidence(
        sample_id=sample_id,
        chrom=chrom,
        intron_start=intron_start,
        intron_end=intron_end,
        strand=strand,
        intron_length=intron_len,
        evidence_state=evidence_state,
        excision_state=excision_state,
        intronic_body_depths=tuple(depths),
        intronic_body_mean=body_mean,
        left_boundary_reads=left_count,
        right_boundary_reads=right_count,
        exon_intron_boundary_reads=boundary_total,
        donor_boundary_reads=donor_boundary,
        acceptor_boundary_reads=acceptor_boundary,
        complete_intron_spanning_reads=spanning_count,
        excision_junction_reads=excision_count,
        flag_summary=SampleReadFlagSummary(
            total_records=counts["total"],
            primary_records=counts["primary"],
            secondary_records=counts["secondary"],
            supplementary_records=counts["supplementary"],
            duplicate_records=counts["duplicate"],
            unmapped_records=counts["unmapped"],
            qc_fail_records=counts["qc_fail"],
            reverse_strand_records=counts["reverse"],
            forward_strand_records=counts["forward"],
            mapq_zero_records=counts["mapq0"],
            paired_records=counts["paired"],
            proper_pair_records=counts["proper_pair"],
            eligible_records=counts["eligible"],
            excluded_records=counts["excluded"],
        ),
        policy=policy,
    )


def measure_cohort_intron_evidence(
    sample_alignments: Sequence[tuple[str, Path | str]],
    *,
    chrom: str,
    intron_start: int,
    intron_end: int,
    strand: Literal["+", "-", "."] = "+",
    policy: ReadEligibilityPolicy = HISTORICAL_READ_ELIGIBILITY_POLICY,
    min_boundary_anchor: int = 1,
    min_informative_reads: int = 1,
    reference_fasta: Path | str | None = None,
) -> CohortIntronEvidence:
    """Measure sample-specific intron evidence across a cohort without junction intersection."""
    sample_ids = [sid for sid, _ in sample_alignments]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"Duplicate sample_id values in cohort measurement: {sample_ids}.")
    measured = tuple(
        measure_sample_intron_evidence(
            bam_path,
            sample_id=sample_id,
            chrom=chrom,
            intron_start=intron_start,
            intron_end=intron_end,
            strand=strand,
            policy=policy,
            min_boundary_anchor=min_boundary_anchor,
            min_informative_reads=min_informative_reads,
            reference_fasta=reference_fasta,
        )
        for sample_id, bam_path in sample_alignments
    )
    return CohortIntronEvidence(
        chrom=chrom,
        intron_start=intron_start,
        intron_end=intron_end,
        strand=strand,
        policy=policy,
        samples=measured,
    )
