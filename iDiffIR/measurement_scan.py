"""Bounded per-sample sweep over frozen families and indexed alignment records."""

from __future__ import annotations

import hashlib
import json
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol

import polars as pl
import pysam

from iDiffIR.discovery_contract import Contig, Library, Policy
from iDiffIR.discovery_scan import _header, eligibility, skips
from iDiffIR.measurement import _extract_cigar_aligned_segments
from iDiffIR.measurement_contract import MeasurementPlan, Row

RAW = 1
PASSING = 2
LEFT = 4
RIGHT = 8
SPAN = 16
OVERLAP_DELETE = 32
COMPLETE_DELETE = 64
BODY = 128
INFORMATIVE = RAW | LEFT | RIGHT | SPAN
CROSSING_OR_SPAN = LEFT | RIGHT | SPAN
DELETION = OVERLAP_DELETE | COMPLETE_DELETE


class _Fingerprint(Protocol):
    def update(self, data: bytes) -> None: ...

    def digest(self) -> bytes: ...


@dataclass(frozen=True)
class Family:
    family_id: str
    contig: str
    start0: int
    end0: int


@dataclass
class FamilyAccumulator:
    family: Family
    masks: Counter[int] = field(default_factory=Counter)
    depth_deltas: Counter[int] = field(default_factory=Counter)

    def finish(self) -> tuple[Row, list[Row]]:
        counts = {
            channel: sum(n for mask, n in self.masks.items() if mask & channel)
            for channel in (RAW, PASSING, LEFT, RIGHT, SPAN, OVERLAP_DELETE, COMPLETE_DELETE, BODY)
        }
        informative = sum(n for mask, n in self.masks.items() if mask & INFORMATIVE)
        mixed = sum(
            n for mask, n in self.masks.items() if mask & DELETION and mask & CROSSING_OR_SPAN
        )
        runs, aligned, effective = _depth_runs(self.family, self.depth_deltas)
        length = self.family.end0 - self.family.start0
        row: Row = {
            "family_id": self.family.family_id,
            "contig": self.family.contig,
            "start0": self.family.start0,
            "end0": self.family.end0,
            "raw_skips": counts[RAW],
            "passing_skips": counts[PASSING],
            "failed_anchor_skips": counts[RAW] - counts[PASSING],
            "left_crossings": counts[LEFT],
            "right_crossings": counts[RIGHT],
            "either_crossing": sum(n for mask, n in self.masks.items() if mask & (LEFT | RIGHT)),
            "both_crossings": sum(
                n for mask, n in self.masks.items() if mask & LEFT and mask & RIGHT
            ),
            "complete_spans": counts[SPAN],
            "overlapping_deletions": counts[OVERLAP_DELETE],
            "complete_deletions": counts[COMPLETE_DELETE],
            "informative_records": informative,
            "mixed_evidence": mixed,
            "channel_mask_counts": json.dumps(sorted(self.masks.items()), separators=(",", ":")),
            "aligned_read_bases": aligned,
            "body_length": length,
            "assessed_bases": length,
            "effective_bases": effective,
            "mean_depth": aligned / length,
        }
        return row, runs


@dataclass
class SampleSweep:
    evidence: list[Row]
    coverage: list[Row]
    sample_row: Row
    audit_row: Row


def _depth_runs(family: Family, deltas: Counter[int]) -> tuple[list[Row], int, int]:
    if not deltas:
        return (
            [
                {
                    "family_id": family.family_id,
                    "start0": family.start0,
                    "end0": family.end0,
                    "depth": 0,
                }
            ],
            0,
            0,
        )
    runs: list[Row] = []
    position = family.start0
    depth = 0
    run_start = position
    aligned = effective = 0
    for next_position in sorted(deltas):
        if next_position < family.start0 or next_position > family.end0:
            raise ValueError("Depth delta outside family body")
        if deltas[next_position] == 0:
            continue
        if next_position > position:
            width = next_position - position
            aligned += depth * width
            effective += width if depth > 0 else 0
            runs.append(
                {
                    "family_id": family.family_id,
                    "start0": run_start,
                    "end0": next_position,
                    "depth": depth,
                }
            )
            position = next_position
            run_start = position
        depth += deltas[next_position]
        if depth < 0:
            raise ValueError("Negative coverage depth")
        if next_position == family.end0 and depth != 0:
            raise ValueError("Unclosed coverage delta")
    if depth != 0 or position > family.end0:
        raise ValueError("Depth deltas do not close within family body")
    if position < family.end0:
        runs.append(
            {
                "family_id": family.family_id,
                "start0": position,
                "end0": family.end0,
                "depth": 0,
            }
        )
    return runs, aligned, effective


def _add_body(acc: FamilyAccumulator, start: int, end: int) -> None:
    start = max(start, acc.family.start0)
    end = min(end, acc.family.end0)
    if start < end:
        acc.depth_deltas[start] += 1
        acc.depth_deltas[end] -= 1


def _accumulate_record(
    read: pysam.AlignedSegment,
    acc: FamilyAccumulator,
    contig_length: int,
    min_skip_anchor: int,
    min_boundary_anchor: int,
) -> None:
    family = acc.family
    blocks, deletions, n_skips = _extract_cigar_aligned_segments(read)
    mask = 0
    for start, end, bilateral_anchor in skips(read.reference_start, read.cigartuples or []):
        if (start, end) == (family.start0, family.end0):
            mask |= RAW
            if bilateral_anchor >= min_skip_anchor:
                mask |= PASSING
    for block_start, block_end in blocks:
        before = _add_body_size(acc, block_start, block_end)
        if before:
            mask |= BODY
        if (
            family.start0 >= min_boundary_anchor
            and block_start <= family.start0 - min_boundary_anchor
            and block_end >= family.start0 + min_boundary_anchor
        ):
            mask |= LEFT
        if (
            family.end0 + min_boundary_anchor <= contig_length
            and block_start <= family.end0 - min_boundary_anchor
            and block_end >= family.end0 + min_boundary_anchor
        ):
            mask |= RIGHT
        if block_start <= family.start0 and block_end >= family.end0:
            mask |= SPAN
    if any(max(start, family.start0) < min(end, family.end0) for start, end in deletions):
        mask |= OVERLAP_DELETE
    if any(start <= family.start0 and end >= family.end0 for start, end in deletions):
        mask |= COMPLETE_DELETE
    if mask:
        acc.masks[mask] += 1


def _add_body_size(acc: FamilyAccumulator, start: int, end: int) -> bool:
    overlap_start = max(start, acc.family.start0)
    overlap_end = min(end, acc.family.end0)
    if overlap_start >= overlap_end:
        return False
    _add_body(acc, overlap_start, overlap_end)
    return True


def _discovery_policy(plan: MeasurementPlan) -> Policy:
    return Policy(
        strand="unstranded",
        unique_mapping="nh1",
        min_mapq=plan.policy.min_mapq,
        min_anchor=plan.policy.min_skip_anchor,
        min_observations=1,
        min_specimens=1,
    )


def _finish_family(
    acc: FamilyAccumulator, sample_id: str, evidence: list[Row], coverage: list[Row]
) -> None:
    row, runs = acc.finish()
    row["sample_id"] = sample_id
    for run in runs:
        run["sample_id"] = sample_id
    evidence.append(row)
    coverage.extend(runs)


def _sweep_contig(
    stream: pysam.AlignmentFile,
    read: pysam.AlignedSegment,
    contig: Contig,
    families: list[Family],
    active: dict[str, FamilyAccumulator],
    next_family: int,
    plan: MeasurementPlan,
    sample_id: str,
    evidence: list[Row],
    coverage: list[Row],
) -> int:
    read_end = read.reference_end
    if read_end is None or read.reference_start < 0 or read_end > contig.length:
        raise ValueError("Invalid aligned CIGAR/reference bounds")
    lower = read.reference_start - plan.policy.min_boundary_anchor
    upper = read_end + plan.policy.min_boundary_anchor
    for family_id in list(active):
        if active[family_id].family.end0 < lower:
            _finish_family(active.pop(family_id), sample_id, evidence, coverage)
    while next_family < len(families) and families[next_family].start0 <= upper:
        family = families[next_family]
        active[family.family_id] = FamilyAccumulator(family)
        next_family += 1
    for acc in active.values():
        if acc.family.start0 <= upper and acc.family.end0 >= lower:
            _accumulate_record(
                read,
                acc,
                contig.length,
                plan.policy.min_skip_anchor,
                plan.policy.min_boundary_anchor,
            )
    return next_family


def _ordered_position(
    read: pysam.AlignedSegment, previous: tuple[int, int], unplaced: bool
) -> tuple[tuple[int, int], bool]:
    if read.reference_id < 0:
        return previous, True
    position = (read.reference_id, read.reference_start)
    if unplaced or read.reference_start < 0 or position < previous:
        raise ValueError("BAM records out of coordinate order")
    return position, False


def _validate_index(stream: pysam.AlignmentFile, fingerprints: Mapping[str, _Fingerprint]) -> int:
    indexed_records = 0
    for name, expected in fingerprints.items():
        retrieved = hashlib.sha256()
        for read in stream.fetch(name):
            if not read.is_unmapped:
                indexed_records += 1
                retrieved.update(stream.tell().to_bytes(8, "big"))
        if retrieved.digest() != expected.digest():
            raise ValueError(f"BAM/index record mismatch: {name}")
    return indexed_records


def sweep_sample(
    plan: MeasurementPlan,
    sample: Library,
    root: Path,
    families: Sequence[Family],
    md5s: dict[str, str],
) -> SampleSweep:
    bam = root / sample.bam
    index = root / sample.index
    by_contig: dict[str, list[Family]] = defaultdict(list)
    for family in sorted(
        families, key=lambda item: (item.contig, item.start0, item.end0, item.family_id)
    ):
        by_contig[family.contig].append(family)
    evidence: list[Row] = []
    coverage: list[Row] = []
    reasons: Counter[str] = Counter()
    contig_records: Counter[str] = Counter()
    contig_eligible: Counter[str] = Counter()
    indexed_records = 0
    with pysam.AlignmentFile(
        str(bam), "rb", index_filename=str(index), require_index=True
    ) as stream:
        if not stream.is_bam or not stream.check_index():
            raise ValueError("Expected indexed BAM with BAI or CSI")
        mapping = _header(stream, plan.reference, md5s)
        fingerprints = {name: hashlib.sha256() for name in mapping}
        active: dict[str, FamilyAccumulator] = {}
        next_family: Counter[str] = Counter()
        previous = (-1, -1)
        unplaced = False
        sequential = 0
        for read in stream.fetch(until_eof=True):
            sequential += 1
            previous, unplaced = _ordered_position(read, previous, unplaced)
            reason, _ = eligibility(read, _discovery_policy(plan))
            reasons[reason] += 1
            if not read.is_unmapped:
                if read.reference_name is None:
                    raise ValueError("Mapped record lacks contig identity")
                contig_records[mapping[read.reference_name][0].id] += 1
                fingerprints[read.reference_name].update(stream.tell().to_bytes(8, "big"))
            if reason != "eligible":
                continue
            if read.reference_name is None:
                raise ValueError("Mapped eligible record lacks contig identity")
            contig, _ = mapping[read.reference_name]
            contig_eligible[contig.id] += 1
            next_family[contig.id] = _sweep_contig(
                stream,
                read,
                contig,
                by_contig.get(contig.id, []),
                active,
                next_family[contig.id],
                plan,
                sample.sample_id,
                evidence,
                coverage,
            )
        for family_id in list(active):
            _finish_family(active.pop(family_id), sample.sample_id, evidence, coverage)
        indexed_records = _validate_index(stream, fingerprints)
    total = sum(reasons.values())
    if total != reasons["eligible"] + sum(
        count for reason, count in reasons.items() if reason != "eligible"
    ):
        raise AssertionError("Eligibility reconciliation failed")
    contig_evidence = {contig.id: level for contig, level in mapping.values()}
    bam_names = {contig.id: name for name, (contig, _) in mapping.items()}
    sample_row: Row = {
        "sample_id": sample.sample_id,
        "specimen_id": sample.specimen_id,
        "library_id": sample.library_id,
        "role": sample.role,
        "aligner": sample.aligner,
        "alignment_provenance": sample.alignment_provenance,
        "alignment_recipe_json": sample.alignment_recipe.model_dump_json()
        if sample.alignment_recipe
        else None,
        "bam": sample.bam,
        "bam_sha256": sample.bam_sha256,
        "index": sample.index,
        "index_sha256": sample.index_sha256,
        "contig_evidence_json": json.dumps(contig_evidence, sort_keys=True, separators=(",", ":")),
        "bam_contig_names_json": json.dumps(bam_names, sort_keys=True, separators=(",", ":")),
    }
    audit_row: Row = {
        "sample_id": sample.sample_id,
        "total_records": total,
        **{
            name: reasons[name]
            for name in (
                "eligible",
                "unmapped",
                "secondary",
                "supplementary",
                "duplicate",
                "qc_failed",
                "mapping_quality",
                "unverified_unique",
            )
        },
        "contig_record_counts": json.dumps(sorted(contig_records.items()), separators=(",", ":")),
        "contig_eligible_counts": json.dumps(
            sorted(contig_eligible.items()), separators=(",", ":")
        ),
        "sequential_records": sequential,
        "indexed_records": indexed_records,
        "whole_file_hashes": 4,
        "file_opens": 1,
    }
    return SampleSweep(evidence, coverage, sample_row, audit_row)


def measurement_frame(
    rows: list[Row], schema: dict[str, type[pl.DataType]], keys: list[str]
) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=schema).sort(keys)
