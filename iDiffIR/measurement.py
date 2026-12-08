"""Verified coordinate-exact, deletion-aware, sample-specific intron measurement.

This module is intentionally separate from the preserved historical estimator in
:mod:`iDiffIR.Stat`. It establishes:

- Exact 1-based closed ``[start, end]`` -> 0-based half-open ``[start - 1, end)``
  coordinate conversion (measuring all ``end - start + 1`` intronic bases).
- Deletion-aware evidence semantics matching SAMv1 / ``pysam.get_aligned_pairs(
  matches_only=True)``: only query-aligned ``M``/``=``/``X`` bases can support
  intronic depth, exon-intron boundaries, or complete-intron spans; deletions
  (``D``) are tracked separately and never manufacture aligned sequence support.
- Cohort reference reconciliation via :func:`reconcile_contig_dictionaries` and
  :func:`extract_alignment_contig_metadata` (rejecting ``LN``/``M5``/``AS``
  conflicts while preserving missing-contig and unresolved identity states).
- Distinct observation counting (by alignment record or ``(RG, QNAME)``
  fragment) applied consistently across counts AND per-base coverage depths,
  preventing multi-category inflation of ``min_informative_reads``.
- Fail-closed read-policy enforcement: refuses unimplemented annotation-dependent
  ``overlap_policy`` values rather than echoing unenforced claims.
"""

from __future__ import annotations

from collections.abc import Sequence
from enum import StrEnum
from pathlib import Path
from typing import Literal

import pysam
from pydantic import BaseModel, ConfigDict, Field

from iDiffIR.annotation import (
    ContigReferenceMetadata,
    ReferenceIdentityEvidenceLevel,
    compute_file_sha256,
    reconcile_contig_dictionaries,
)
from iDiffIR.BamfileIO import (
    REFERENCE_MATCH_OPS,
    STRAND_TAG,
    CigarOp,
    extract_alignment_contig_metadata,
    open_alignment_file,
)

CountUnit = Literal["read", "fragment"]
DepthUnit = Literal["read_base", "fragment_base"]
ReferenceIdentityScope = Literal[
    "all_samples_target_contig",
    "partial_subset_target_contig",
    "no_samples_target_contig",
]
ObsKey = tuple[str | None, str]

_ENFORCED_BAM_POLICY_FIELDS: tuple[str, ...] = (
    "exclude_unmapped",
    "exclude_secondary",
    "exclude_supplementary",
    "exclude_duplicates",
    "exclude_qc_fail",
    "min_mapq",
    "strandedness",
    "paired_fragment_policy",
)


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
    policy_name="candidate_strict_bam_unapproved_default",
    exclude_unmapped=True,
    exclude_secondary=True,
    exclude_supplementary=True,
    exclude_duplicates=True,
    exclude_qc_fail=True,
    min_mapq=1,
    strandedness=AssayStrandedness.UNSTRANDED,
    paired_fragment_policy=PairedFragmentPolicy.FRAGMENT_DEDUPLICATED_BY_QNAME,
    overlap_policy=OverlapTranscriptionPolicy.ALLOW_ALL_HISTORICAL,
)

PROPOSED_OVERLAP_AWARE_POLICY = ReadEligibilityPolicy(
    policy_name="proposed_overlap_aware_requires_annotation_context",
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

    All count fields share ``count_unit`` (``"read"`` or ``"fragment"`` keyed by
    ``(RG, QNAME)``) and ``intronic_body_depths`` uses matching ``depth_unit``
    (``"read_base"`` or ``"fragment_base"``). Separated evidence classes are NOT
    interchangeable or calibrated molecule-fraction measurements.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    sample_id: str = Field(min_length=1)
    bam_sha256: str = Field(min_length=64, max_length=64)
    chrom: str = Field(min_length=1)
    intron_start: int = Field(ge=1)
    intron_end: int = Field(ge=1)
    strand: Literal["+", "-", "."]
    intron_length: int = Field(ge=1)
    coordinate_system: Literal["1-based-closed"] = "1-based-closed"
    count_unit: CountUnit
    depth_unit: DepthUnit
    min_boundary_anchor: int = Field(ge=1)
    min_informative_reads: int = Field(ge=0)
    contig_metadata: ContigReferenceMetadata | None
    reference_identity_evidence: ReferenceIdentityEvidenceLevel
    header_md5_verified_against_fasta: Literal[False] = False
    evidence_state: MeasurementEvidenceState
    excision_state: MeasurementEvidenceState
    informative_observations: int | None
    intronic_body_depths: tuple[int, ...] | None
    intronic_body_mean: float | None
    left_boundary_reads: int | None
    right_boundary_reads: int | None
    exon_intron_boundary_reads: int | None
    donor_boundary_reads: int | None
    acceptor_boundary_reads: int | None
    complete_intron_spanning_reads: int | None
    excision_junction_reads: int | None
    intronic_deletion_reads: int | None
    complete_intron_deletion_reads: int | None
    flag_summary: SampleReadFlagSummary
    policy: ReadEligibilityPolicy
    enforced_policy_fields: tuple[str, ...] = _ENFORCED_BAM_POLICY_FIELDS


class CohortIntronEvidence(BaseModel):
    """Independent per-sample intron evidence with reconciled cohort reference provenance.

    ``reference_identity_evidence`` reflects whole-cohort target-contig identity and
    is ``"unresolved"`` whenever any sample omits the target contig. Subset-level
    evidence over samples declaring ``chrom`` is reported separately via
    ``target_contig_identity_evidence``, ``reference_identity_scope``,
    ``target_contig_present_samples``, and ``target_contig_missing_samples``.
    Matching BAM header ``@SQ M5`` digests indicate header-level digest concordance
    only and do NOT constitute independent FASTA sequence verification
    (``header_md5_verified_against_fasta=False``).
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    chrom: str = Field(min_length=1)
    intron_start: int = Field(ge=1)
    intron_end: int = Field(ge=1)
    strand: Literal["+", "-", "."]
    coordinate_system: Literal["1-based-closed"] = "1-based-closed"
    min_boundary_anchor: int = Field(ge=1)
    min_informative_reads: int = Field(ge=0)
    reference_identity_evidence: ReferenceIdentityEvidenceLevel
    reference_identity_scope: ReferenceIdentityScope
    target_contig_identity_evidence: ReferenceIdentityEvidenceLevel
    target_contig_present_samples: tuple[str, ...]
    target_contig_missing_samples: tuple[str, ...]
    header_md5_verified_against_fasta: Literal[False] = False
    header_assembly: str | None
    reconciled_contig_metadata: ContigReferenceMetadata | None
    policy: ReadEligibilityPolicy
    enforced_policy_fields: tuple[str, ...] = _ENFORCED_BAM_POLICY_FIELDS
    samples: tuple[SampleIntronEvidence, ...]


def to_zero_based_half_open(start_1b: int, end_1b: int) -> tuple[int, int]:
    """Convert an exact 1-based closed interval ``[start_1b, end_1b]`` to 0-based ``[s0, e0)``."""
    if start_1b < 1 or end_1b < start_1b:
        raise ValueError(
            f"Invalid 1-based closed interval [{start_1b}, {end_1b}]: require 1 <= start <= end."
        )
    return start_1b - 1, end_1b


def _validate_executable_policy(policy: ReadEligibilityPolicy) -> None:
    if policy.overlap_policy != OverlapTranscriptionPolicy.ALLOW_ALL_HISTORICAL:
        raise ValueError(
            f"Unsupported active overlap_policy='{policy.overlap_policy.value}': "
            "standalone BAM measurement has no overlapping-annotation context and refuses "
            "to claim overlap-ambiguity exclusion without enforceable annotation inputs."
        )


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


def _extract_cigar_aligned_segments(
    read: pysam.AlignedSegment,
) -> tuple[list[tuple[int, int]], list[tuple[int, int]], list[tuple[int, int]]]:
    """Return ``(aligned_blocks_0b, deletions_0b, n_skips_0b)`` for one alignment record.

    - ``aligned_blocks_0b`` contains contiguous query-supported reference blocks
      formed strictly from ``M``/``=``/``X`` operations (merging across query
      insertions ``I`` only, and splitting on both ``D`` deletions and ``N``
      reference skips). Every coordinate inside ``aligned_blocks_0b`` matches
      ``pysam.AlignedSegment.get_aligned_pairs(matches_only=True)``.
    - ``deletions_0b`` contains exact ``D`` reference-deletion intervals.
    - ``n_skips_0b`` contains exact ``N`` reference-skip intervals.
    """
    if not read.cigartuples:
        return [], [], []

    aligned_blocks: list[tuple[int, int]] = []
    deletions: list[tuple[int, int]] = []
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
            if block_start is None:
                block_start = ref_pos
            block_end = seg_end
            ref_pos = seg_end
        elif op == CigarOp.DELETE:
            if block_start is not None and block_end is not None:
                aligned_blocks.append((block_start, block_end))
                block_start = None
                block_end = None
            deletions.append((ref_pos, ref_pos + op_len))
            ref_pos += op_len
        elif op == CigarOp.GAP:
            if block_start is not None and block_end is not None:
                aligned_blocks.append((block_start, block_end))
                block_start = None
                block_end = None
            n_skips.append((ref_pos, ref_pos + op_len))
            ref_pos += op_len

    if block_start is not None and block_end is not None:
        aligned_blocks.append((block_start, block_end))
    return aligned_blocks, deletions, n_skips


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


def _observation_key(read: pysam.AlignedSegment, *, dedup: bool, record_idx: int) -> ObsKey:
    if not dedup:
        return (None, f"read:{record_idx}")
    rg_val = str(read.get_tag("RG")) if read.has_tag("RG") else None
    return (rg_val, str(read.query_name or f"unnamed:{record_idx}"))


def _missing_sample_evidence(
    *,
    sample_id: str,
    bam_sha256: str,
    chrom: str,
    intron_start: int,
    intron_end: int,
    strand: Literal["+", "-", "."],
    intron_len: int,
    count_unit: CountUnit,
    depth_unit: DepthUnit,
    min_boundary_anchor: int,
    min_informative_reads: int,
    policy: ReadEligibilityPolicy,
) -> SampleIntronEvidence:
    return SampleIntronEvidence(
        sample_id=sample_id,
        bam_sha256=bam_sha256,
        chrom=chrom,
        intron_start=intron_start,
        intron_end=intron_end,
        strand=strand,
        intron_length=intron_len,
        count_unit=count_unit,
        depth_unit=depth_unit,
        min_boundary_anchor=min_boundary_anchor,
        min_informative_reads=min_informative_reads,
        contig_metadata=None,
        reference_identity_evidence="unresolved",
        evidence_state=MeasurementEvidenceState.MISSING_EVIDENCE,
        excision_state=MeasurementEvidenceState.MISSING_EVIDENCE,
        informative_observations=None,
        intronic_body_depths=None,
        intronic_body_mean=None,
        left_boundary_reads=None,
        right_boundary_reads=None,
        exon_intron_boundary_reads=None,
        donor_boundary_reads=None,
        acceptor_boundary_reads=None,
        complete_intron_spanning_reads=None,
        excision_junction_reads=None,
        intronic_deletion_reads=None,
        complete_intron_deletion_reads=None,
        flag_summary=SampleReadFlagSummary(),
        policy=policy,
    )


def _accumulate_eligible_read(
    read: pysam.AlignedSegment,
    *,
    obs_key: ObsKey,
    win_start0: int,
    win_end0: int,
    contig_len: int,
    min_boundary_anchor: int,
    dedup: bool,
    depths: list[int],
    seen_depth_pos: dict[ObsKey, set[int]],
    seen: dict[str, set[ObsKey]],
) -> None:
    aligned_blocks, deletions, skips = _extract_cigar_aligned_segments(read)
    frag_covered = seen_depth_pos.setdefault(obs_key, set()) if dedup else None

    for seg_s, seg_e in aligned_blocks:
        ov_s = max(seg_s, win_start0)
        ov_e = min(seg_e, win_end0)
        if ov_e <= ov_s:
            continue
        for pos in range(ov_s - win_start0, ov_e - win_start0):
            if frag_covered is not None:
                if pos in frag_covered:
                    continue
                frag_covered.add(pos)
            depths[pos] += 1

    if any(skip_s == win_start0 and skip_e == win_end0 for skip_s, skip_e in skips):
        seen["excision"].add(obs_key)

    if win_start0 >= min_boundary_anchor and any(
        b_s <= win_start0 - min_boundary_anchor and b_e >= win_start0 + min_boundary_anchor
        for b_s, b_e in aligned_blocks
    ):
        seen["left"].add(obs_key)

    if (win_end0 + min_boundary_anchor) <= contig_len and any(
        b_s <= win_end0 - min_boundary_anchor and b_e >= win_end0 + min_boundary_anchor
        for b_s, b_e in aligned_blocks
    ):
        seen["right"].add(obs_key)

    if any(b_s <= win_start0 and b_e >= win_end0 for b_s, b_e in aligned_blocks):
        seen["spanning"].add(obs_key)

    if any(max(d_s, win_start0) < min(d_e, win_end0) for d_s, d_e in deletions):
        seen["intronic_del"].add(obs_key)
    if any(d_s <= win_start0 and d_e >= win_end0 for d_s, d_e in deletions):
        seen["complete_del"].add(obs_key)


def _measure_from_stream(
    stream: pysam.AlignmentFile,
    *,
    alignment_path: Path,
    sample_id: str,
    bam_sha256: str,
    chrom: str,
    intron_start: int,
    intron_end: int,
    strand: Literal["+", "-", "."],
    policy: ReadEligibilityPolicy,
    min_boundary_anchor: int,
    min_informative_reads: int,
    header_meta: dict[str, ContigReferenceMetadata],
) -> SampleIntronEvidence:
    win_start0, win_end0 = to_zero_based_half_open(intron_start, intron_end)
    intron_len = win_end0 - win_start0
    dedup = policy.paired_fragment_policy == PairedFragmentPolicy.FRAGMENT_DEDUPLICATED_BY_QNAME
    count_unit: CountUnit = "fragment" if dedup else "read"
    depth_unit: DepthUnit = "fragment_base" if dedup else "read_base"

    contig_meta = header_meta.get(chrom)
    if contig_meta is None:
        return _missing_sample_evidence(
            sample_id=sample_id,
            bam_sha256=bam_sha256,
            chrom=chrom,
            intron_start=intron_start,
            intron_end=intron_end,
            strand=strand,
            intron_len=intron_len,
            count_unit=count_unit,
            depth_unit=depth_unit,
            min_boundary_anchor=min_boundary_anchor,
            min_informative_reads=min_informative_reads,
            policy=policy,
        )

    contig_len = contig_meta.length
    if intron_end > contig_len:
        raise ValueError(
            f"Intron [{intron_start}, {intron_end}] on '{chrom}' exceeds reference "
            f"contig length {contig_len} in '{alignment_path}'."
        )

    depths = [0] * intron_len
    seen_depth_pos: dict[ObsKey, set[int]] = {}
    seen: dict[str, set[ObsKey]] = {
        "left": set(),
        "right": set(),
        "spanning": set(),
        "excision": set(),
        "intronic_del": set(),
        "complete_del": set(),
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
    fetch_start0 = max(0, win_start0 - min_boundary_anchor)
    fetch_end0 = min(contig_len, win_end0 + min_boundary_anchor)

    for rec_idx, read in enumerate(stream.fetch(chrom, fetch_start0, fetch_end0)):
        _record_read_flags(read, counts)
        if not _is_read_eligible(read, target_strand=strand, policy=policy):
            counts["excluded"] += 1
            continue
        counts["eligible"] += 1
        obs_key = _observation_key(read, dedup=dedup, record_idx=rec_idx)
        _accumulate_eligible_read(
            read,
            obs_key=obs_key,
            win_start0=win_start0,
            win_end0=win_end0,
            contig_len=contig_len,
            min_boundary_anchor=min_boundary_anchor,
            dedup=dedup,
            depths=depths,
            seen_depth_pos=seen_depth_pos,
            seen=seen,
        )

    left_count = len(seen["left"])
    right_count = len(seen["right"])
    boundary_distinct = len(seen["left"] | seen["right"])
    spanning_count = len(seen["spanning"])
    excision_count = len(seen["excision"])
    informative_obs = len(seen["excision"] | seen["left"] | seen["right"] | seen["spanning"])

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
    if counts["eligible"] == 0 and sum(depths) == 0:
        evidence_state = MeasurementEvidenceState.MEASURED_ZERO
    elif informative_obs < min_informative_reads:
        evidence_state = MeasurementEvidenceState.INSUFFICIENT_EVIDENCE
    else:
        evidence_state = MeasurementEvidenceState.MEASURED

    id_evidence: ReferenceIdentityEvidenceLevel = (
        "sequence_verified" if contig_meta.md5 is not None else "name_length_compatible"
    )
    return SampleIntronEvidence(
        sample_id=sample_id,
        bam_sha256=bam_sha256,
        chrom=chrom,
        intron_start=intron_start,
        intron_end=intron_end,
        strand=strand,
        intron_length=intron_len,
        count_unit=count_unit,
        depth_unit=depth_unit,
        min_boundary_anchor=min_boundary_anchor,
        min_informative_reads=min_informative_reads,
        contig_metadata=contig_meta,
        reference_identity_evidence=id_evidence,
        evidence_state=evidence_state,
        excision_state=excision_state,
        informative_observations=informative_obs,
        intronic_body_depths=tuple(depths),
        intronic_body_mean=body_mean,
        left_boundary_reads=left_count,
        right_boundary_reads=right_count,
        exon_intron_boundary_reads=boundary_distinct,
        donor_boundary_reads=donor_boundary,
        acceptor_boundary_reads=acceptor_boundary,
        complete_intron_spanning_reads=spanning_count,
        excision_junction_reads=excision_count,
        intronic_deletion_reads=len(seen["intronic_del"]),
        complete_intron_deletion_reads=len(seen["complete_del"]),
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
    """Measure exact, deletion-aware, separated intron evidence classes for one sample."""
    if min_boundary_anchor < 1:
        raise ValueError("min_boundary_anchor must be >= 1.")
    if min_informative_reads < 0:
        raise ValueError("min_informative_reads must be >= 0.")
    _validate_executable_policy(policy)
    to_zero_based_half_open(intron_start, intron_end)

    path_obj = Path(alignment_path)
    bam_sha = compute_file_sha256(path_obj)
    with open_alignment_file(path_obj, reference_fasta=reference_fasta) as stream:
        header_meta = extract_alignment_contig_metadata(stream, source_label=str(path_obj))
        return _measure_from_stream(
            stream,
            alignment_path=path_obj,
            sample_id=sample_id,
            bam_sha256=bam_sha,
            chrom=chrom,
            intron_start=intron_start,
            intron_end=intron_end,
            strand=strand,
            policy=policy,
            min_boundary_anchor=min_boundary_anchor,
            min_informative_reads=min_informative_reads,
            header_meta=header_meta,
        )


def _reconcile_cohort_reference(
    sample_headers: list[tuple[str, dict[str, ContigReferenceMetadata]]],
    *,
    chrom: str,
) -> tuple[
    ContigReferenceMetadata | None,
    ReferenceIdentityEvidenceLevel,
    ReferenceIdentityScope,
    ReferenceIdentityEvidenceLevel,
    tuple[str, ...],
    tuple[str, ...],
    str | None,
]:
    """Reconcile all pairwise shared contigs across the cohort and report truthful scope.

    Delegates pairwise ``LN``/``M5``/``AS`` conflict checking across all sample pairs
    to :func:`reconcile_contig_dictionaries` regardless of whether a universal contig
    intersection exists. Missing target contigs remain distinct from reference
    incompatibility and prevent overclaiming whole-cohort sequence identity.
    """
    all_assemblies = {
        meta.assembly
        for _, header in sample_headers
        for meta in header.values()
        if meta.assembly is not None
    }
    if len(all_assemblies) > 1:
        raise ValueError(
            f"Conflicting BAM header @SQ AS assembly identifiers across cohort: "
            f"{sorted(all_assemblies)}."
        )

    present_ids = tuple(label for label, meta in sample_headers if chrom in meta)
    missing_ids = tuple(label for label, meta in sample_headers if chrom not in meta)

    reconciled_map, target_evidence, chrom_asm = reconcile_contig_dictionaries(
        sample_headers,
        target_contigs=[chrom],
    )
    header_asm = chrom_asm or (next(iter(all_assemblies)) if all_assemblies else None)

    if not present_ids:
        return (
            None,
            "unresolved",
            "no_samples_target_contig",
            "unresolved",
            present_ids,
            missing_ids,
            header_asm,
        )

    if missing_ids:
        return (
            reconciled_map[chrom],
            "unresolved",
            "partial_subset_target_contig",
            target_evidence,
            present_ids,
            missing_ids,
            header_asm,
        )

    return (
        reconciled_map[chrom],
        target_evidence,
        "all_samples_target_contig",
        target_evidence,
        present_ids,
        missing_ids,
        header_asm,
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
    """Measure sample-specific intron evidence across a cohort with reference reconciliation."""
    if min_boundary_anchor < 1:
        raise ValueError("min_boundary_anchor must be >= 1.")
    if min_informative_reads < 0:
        raise ValueError("min_informative_reads must be >= 0.")
    _validate_executable_policy(policy)
    to_zero_based_half_open(intron_start, intron_end)

    sample_ids = [sid for sid, _ in sample_alignments]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"Duplicate sample_id values in cohort measurement: {sample_ids}.")

    sample_headers: list[tuple[str, dict[str, ContigReferenceMetadata]]] = []
    sample_shas: dict[str, str] = {}
    for sample_id, bam_path in sample_alignments:
        path_obj = Path(bam_path)
        sample_shas[sample_id] = compute_file_sha256(path_obj)
        with open_alignment_file(path_obj, reference_fasta=reference_fasta) as stream:
            sample_headers.append(
                (sample_id, extract_alignment_contig_metadata(stream, source_label=str(path_obj)))
            )

    (
        reconciled_meta,
        id_evidence,
        id_scope,
        target_id_evidence,
        present_samples,
        missing_samples,
        header_asm,
    ) = _reconcile_cohort_reference(sample_headers, chrom=chrom)
    header_by_id = dict(sample_headers)
    measured: list[SampleIntronEvidence] = []
    for sample_id, bam_path in sample_alignments:
        path_obj = Path(bam_path)
        with open_alignment_file(path_obj, reference_fasta=reference_fasta) as stream:
            measured.append(
                _measure_from_stream(
                    stream,
                    alignment_path=path_obj,
                    sample_id=sample_id,
                    bam_sha256=sample_shas[sample_id],
                    chrom=chrom,
                    intron_start=intron_start,
                    intron_end=intron_end,
                    strand=strand,
                    policy=policy,
                    min_boundary_anchor=min_boundary_anchor,
                    min_informative_reads=min_informative_reads,
                    header_meta=header_by_id[sample_id],
                )
            )

    return CohortIntronEvidence(
        chrom=chrom,
        intron_start=intron_start,
        intron_end=intron_end,
        strand=strand,
        min_boundary_anchor=min_boundary_anchor,
        min_informative_reads=min_informative_reads,
        reference_identity_evidence=id_evidence,
        reference_identity_scope=id_scope,
        target_contig_identity_evidence=target_id_evidence,
        target_contig_present_samples=present_samples,
        target_contig_missing_samples=missing_samples,
        header_md5_verified_against_fasta=False,
        header_assembly=header_asm,
        reconciled_contig_metadata=reconciled_meta,
        policy=policy,
        samples=tuple(measured),
    )
