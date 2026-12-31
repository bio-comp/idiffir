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

from iDiffIR.BamfileIO import REFERENCE_MATCH_OPS, CigarOp
from iDiffIR.discovery_contract import Contig, Library, Policy
from iDiffIR.discovery_scan import _header, eligibility
from iDiffIR.measurement_contract import MeasurementPlan, Row

RAW = 1
PASSING = 2
LEFT = 4
RIGHT = 8
SPAN = 16
OVERLAP_DELETE = 32
COMPLETE_DELETE = 64
BODY = 128
_SUPPORTED_OPS = frozenset(
    {
        CigarOp.MATCH,
        CigarOp.INSERT,
        CigarOp.DELETE,
        CigarOp.GAP,
        CigarOp.SOFT_CLIP,
        CigarOp.HARD_CLIP,
        CigarOp.PAD,
        CigarOp.EQUAL,
        CigarOp.DIFF,
    }
)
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


@dataclass(frozen=True)
class RecordGeometry:
    blocks: tuple[tuple[int, int], ...]
    deletions: tuple[tuple[int, int], ...]
    skips: tuple[tuple[int, int, int], ...]


def _anchor(cigar: Sequence[tuple[int, int]], index: int, direction: int) -> int:
    total = 0
    while 0 <= index < len(cigar) and cigar[index][0] in REFERENCE_MATCH_OPS:
        total += cigar[index][1]
        index += direction
    return total


def _validate_cigar(cigar: list[tuple[int, int]]) -> list[CigarOp]:
    operations: list[CigarOp] = []
    for code, length in cigar:
        operation = CigarOp.from_code(code)
        if operation is None or length <= 0:
            raise ValueError(f"Invalid CIGAR operation {code}, length {length}")
        operations.append(operation)
    if any(op not in _SUPPORTED_OPS for op in operations):
        raise ValueError("Unsupported CIGAR operation")
    # SAM v1.6 §1.4: H may occur only as an outer end operation; S may occur
    # only at an end, possibly inside that outer H.
    if any(
        op is CigarOp.HARD_CLIP and index not in (0, len(operations) - 1)
        for index, op in enumerate(operations)
    ):
        raise ValueError("Illegal internal hard clipping in CIGAR")
    core_start = 1 if operations[0] is CigarOp.HARD_CLIP else 0
    core_end = len(operations) - 1 if operations[-1] is CigarOp.HARD_CLIP else len(operations)
    core = operations[core_start:core_end]
    first_non_soft = next(
        (index for index, op in enumerate(core) if op is not CigarOp.SOFT_CLIP), len(core)
    )
    last_non_soft = next(
        (index for index in range(len(core) - 1, -1, -1) if core[index] is not CigarOp.SOFT_CLIP),
        -1,
    )
    if any(
        op is CigarOp.SOFT_CLIP and first_non_soft <= index <= last_non_soft
        for index, op in enumerate(core)
    ):
        raise ValueError("Illegal internal soft clipping in CIGAR")
    return operations


def _record_geometry(read: pysam.AlignedSegment, contig_length: int) -> RecordGeometry:
    cigar = read.cigartuples
    if not cigar or read.reference_start < 0 or read.reference_end is None:
        raise ValueError("Invalid aligned CIGAR/reference bounds")
    if read.reference_end > contig_length:
        raise ValueError("Aligned CIGAR exceeds reference bounds")
    operations = _validate_cigar(cigar)
    blocks: list[tuple[int, int]] = []
    deletions: list[tuple[int, int]] = []
    exact_skips: list[tuple[int, int, int]] = []
    position = read.reference_start
    block_start: int | None = None

    def close_block(end: int | None) -> None:
        nonlocal block_start
        if block_start is not None and end is not None:
            blocks.append((block_start, end))
        block_start = None

    for index, ((_, length), operation) in enumerate(zip(cigar, operations, strict=True)):
        if operation in REFERENCE_MATCH_OPS:
            block_start = position if block_start is None else block_start
        elif operation is not CigarOp.INSERT:
            close_block(position)
            if operation is CigarOp.DELETE:
                deletions.append((position, position + length))
            elif operation is CigarOp.GAP:
                bilateral = min(_anchor(cigar, index - 1, -1), _anchor(cigar, index + 1, 1))
                exact_skips.append((position, position + length, bilateral))
        position += length if operation.consumes_reference else 0
    close_block(position)
    if position != read.reference_end:
        raise ValueError("CIGAR reference extent disagrees with alignment")
    return RecordGeometry(tuple(blocks), tuple(deletions), tuple(exact_skips))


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
            "effective_bases": length,
            "covered_bases": effective,
            "mean_depth": aligned / length,
        }
        return row, runs


@dataclass
class OperationReceipt:
    """Measured BAM/index digest calls and successful BAM stream opens."""

    whole_file_hashes: int = 0
    file_opens: int = 0

    def digest(self) -> None:
        self.whole_file_hashes += 1

    def opened(self) -> None:
        self.file_opens += 1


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
    geometry: RecordGeometry,
    acc: FamilyAccumulator,
    contig_length: int,
    min_skip_anchor: int,
    min_boundary_anchor: int,
) -> None:
    family = acc.family
    mask = 0
    for start, end, bilateral_anchor in geometry.skips:
        if (start, end) == (family.start0, family.end0):
            mask |= RAW
            if bilateral_anchor >= min_skip_anchor:
                mask |= PASSING
    for block_start, block_end in geometry.blocks:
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
    if any(max(start, family.start0) < min(end, family.end0) for start, end in geometry.deletions):
        mask |= OVERLAP_DELETE
    if any(start <= family.start0 and end >= family.end0 for start, end in geometry.deletions):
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
    geometry: RecordGeometry,
    read_start: int,
    read_end: int,
    contig: Contig,
    families: Sequence[Family],
    active: dict[str, FamilyAccumulator],
    next_family: int,
    plan: MeasurementPlan,
    sample_id: str,
    evidence: list[Row],
    coverage: list[Row],
) -> int:
    lower = read_start - plan.policy.min_boundary_anchor
    upper = read_end + plan.policy.min_boundary_anchor
    for family_id in list(active):
        if active[family_id].family.end0 < lower:
            _finish_family(active.pop(family_id), sample_id, evidence, coverage)
    while next_family < len(families) and families[next_family].start0 <= upper:
        family = families[next_family]
        if family.contig != contig.id:
            raise ValueError("Family/record contig disagreement")
        active[family.family_id] = FamilyAccumulator(family)
        next_family += 1
    for acc in active.values():
        if acc.family.contig != contig.id:
            raise ValueError("Active family/record contig disagreement")
        if acc.family.start0 <= upper and acc.family.end0 >= lower:
            _accumulate_record(
                geometry,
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


def _open_bam(bam: Path, index: Path, operations: OperationReceipt) -> pysam.AlignmentFile:
    stream = pysam.AlignmentFile(str(bam), "rb", index_filename=str(index), require_index=True)
    if not stream.is_bam or not stream.check_index():
        stream.close()
        raise ValueError("Expected indexed BAM with BAI or CSI")
    operations.opened()
    return stream


def sweep_sample(
    plan: MeasurementPlan,
    sample: Library,
    root: Path,
    families: Sequence[Family],
    md5s: dict[str, str],
    operations: OperationReceipt,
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
    with _open_bam(bam, index, operations) as stream:
        mapping = _header(stream, plan.reference, md5s)
        fingerprints = {name: hashlib.sha256() for name in mapping}
        active: dict[str, FamilyAccumulator] = {}
        active_contig: str | None = None
        next_family: Counter[str] = Counter()
        previous = (-1, -1)
        unplaced = False
        sequential = 0
        for read in stream.fetch(until_eof=True):
            sequential += 1
            previous, unplaced = _ordered_position(read, previous, unplaced)
            contig: Contig | None = None
            geometry: RecordGeometry | None = None
            if not read.is_unmapped:
                if read.reference_name is None:
                    raise ValueError("Mapped record lacks contig identity")
                contig, _ = mapping[read.reference_name]
                geometry = _record_geometry(read, contig.length)
                contig_records[contig.id] += 1
                fingerprints[read.reference_name].update(stream.tell().to_bytes(8, "big"))
            reason, _ = eligibility(read, _discovery_policy(plan))
            reasons[reason] += 1
            if reason != "eligible":
                continue
            if contig is None or geometry is None or read.reference_end is None:
                raise ValueError("Mapped eligible record lacks contig identity")
            contig_eligible[contig.id] += 1
            if active_contig != contig.id:
                for family_id in list(active):
                    _finish_family(active.pop(family_id), sample.sample_id, evidence, coverage)
                active_contig = contig.id
            next_family[contig.id] = _sweep_contig(
                geometry,
                read.reference_start,
                read.reference_end,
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
        "whole_file_hashes": operations.whole_file_hashes,
        "file_opens": operations.file_opens,
    }
    return SampleSweep(evidence, coverage, sample_row, audit_row)


def measurement_frame(
    rows: list[Row], schema: dict[str, type[pl.DataType]], keys: list[str]
) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=schema).sort(keys)
