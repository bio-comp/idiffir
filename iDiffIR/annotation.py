"""Native typed genomic annotation, reference identity, and indexed FASTA access.

Replaces legacy SpliceGrapher GFF3/GTF parsing and FASTA readers with a
standalone, explicitly typed Python 3.14 module backed by ``gffutils`` and
``pysam``. All internal coordinates follow explicit 1-based closed genomic
intervals ``[start, end]`` unless documented otherwise (for example, BED cache
and GenomeSpy exports convert explicitly to 0-based half-open ``[start-1, end)``).

Exact reference contig, gene, and transcript identifiers are preserved without
silent case normalization; optional case-alias resolution requires an explicit
one-to-one match and rejects ambiguity.
"""

from __future__ import annotations

import gzip
import hashlib
import os
import secrets
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from enum import StrEnum
from pathlib import Path
from typing import Literal

import gffutils
import pysam
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

_GENE_FEATURE_TYPES = frozenset({"gene", "pseudogene", "ncrna_gene", "transposable_element_gene"})
_TRANSCRIPT_FEATURE_TYPES = frozenset(
    {
        "mrna",
        "transcript",
        "lnc_rna",
        "ncrna",
        "rrna",
        "trna",
        "snrna",
        "snorna",
        "mirna",
        "pseudogenic_transcript",
    }
)
_EXON_FEATURE_TYPES = frozenset({"exon", "pseudogenic_exon"})
_CDS_FEATURE_TYPES = frozenset({"cds"})

_COMPLEMENT_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
ContigLengthSource = Literal["bam_header", "fasta_index", "explicit", "unknown"]
ReferenceIdentityEvidenceLevel = Literal[
    "sequence_verified",
    "name_length_compatible",
    "unresolved",
]
AssemblySource = Literal["bam_header", "fasta_index", "caller_declared", "unresolved"]
UNRESOLVED_ASSEMBLIES = frozenset({"", "unspecified", "unknown"})


class Strand(StrEnum):
    """Genomic strand orientation."""

    PLUS = "+"
    MINUS = "-"
    UNKNOWN = "."


class CoordinateSystem(StrEnum):
    """Explicit genomic coordinate convention."""

    ONE_BASED_CLOSED = "1-based-closed"
    ZERO_BASED_HALF_OPEN = "0-based-half-open"


def resolve_identifier(
    requested: str,
    available: Iterable[str],
    *,
    allow_case_alias: bool = False,
    kind: str = "identifier",
) -> str:
    """Resolve ``requested`` against ``available`` using exact identity first.

    When ``allow_case_alias=True``, a unique case-insensitive match is accepted;
    any case-ambiguous collision (for example both ``Chr1`` and ``chr1`` present)
    always raises ``ValueError``.
    """
    available_list = list(dict.fromkeys(available))
    available_set = set(available_list)
    if requested in available_set:
        return requested

    lowered = requested.lower()
    ci_matches = sorted(item for item in available_list if item.lower() == lowered)
    if len(ci_matches) > 1:
        raise ValueError(
            f"Ambiguous {kind} '{requested}': matches distinct identifiers {ci_matches}."
        )
    if allow_case_alias and len(ci_matches) == 1:
        return ci_matches[0]
    raise KeyError(f"{kind.capitalize()} '{requested}' not found.")


def _validate_hex_md5(value: str | None) -> str | None:
    if value is None:
        return None
    stripped = value.strip().lower()
    if len(stripped) != 32 or any(ch not in "0123456789abcdef" for ch in stripped):
        raise ValueError(f"Reference M5 digest must be a 32-char hex MD5, got {value!r}.")
    return stripped


class ContigReferenceMetadata(BaseModel):
    """Per-contig reference evidence from SAM/BAM ``@SQ`` headers or indexed FASTA."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    length: int = Field(ge=1)
    md5: str | None = None
    assembly: str | None = None

    @field_validator("length", mode="before")
    @classmethod
    def _validate_length(cls, value: object) -> int:
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"Contig length must be a positive integer, got {value!r}.")
        return value

    @field_validator("md5")
    @classmethod
    def _validate_md5(cls, value: str | None) -> str | None:
        return _validate_hex_md5(value)

    @field_validator("assembly")
    @classmethod
    def _validate_as(cls, value: str | None) -> str | None:
        if value is None:
            return None
        stripped = value.strip()
        return stripped or None


class ReferenceIdentity(BaseModel):
    """Validated reference assembly and authoritative sequence-contig identity.

    Separates true reference sequence lengths, optional per-contig SAM ``@SQ``
    ``M5``/``AS`` evidence, and explicit ``identity_evidence`` /
    ``assembly_source`` provenance from annotation extents and caller labels.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    assembly: str = Field(default="unknown", min_length=1)
    assembly_source: AssemblySource = "unresolved"
    coordinate_system: CoordinateSystem = CoordinateSystem.ONE_BASED_CLOSED
    contigs: dict[str, int] = Field(default_factory=dict)
    contig_metadata: dict[str, ContigReferenceMetadata] = Field(default_factory=dict)
    contig_length_source: ContigLengthSource = "unknown"
    identity_evidence: ReferenceIdentityEvidenceLevel = "unresolved"
    sequence_source_path: str | None = None
    sequence_sha256: str | None = None

    @field_validator("assembly")
    @classmethod
    def _validate_assembly(cls, value: str) -> str:
        stripped = value.strip()
        if not stripped:
            raise ValueError("Reference assembly name must be non-empty.")
        return stripped

    @field_validator("contigs")
    @classmethod
    def _validate_contigs(cls, value: dict[str, int]) -> dict[str, int]:
        cleaned: dict[str, int] = {}
        for name, length in value.items():
            if not name.strip():
                raise ValueError("Contig name must be non-empty.")
            if isinstance(length, bool) or length < 1:
                raise ValueError(f"Contig '{name}' length must be a positive integer, got {length}")
            cleaned[name] = int(length)
        return cleaned

    @field_validator("sequence_sha256")
    @classmethod
    def _validate_sequence_sha256(cls, value: str | None) -> str | None:
        if value is None:
            return None
        stripped = value.strip().lower()
        if len(stripped) != 64 or any(ch not in "0123456789abcdef" for ch in stripped):
            raise ValueError("sequence_sha256 must be a 64-character lowercase hex digest.")
        return stripped

    @model_validator(mode="after")
    def _validate_evidence_consistency(self) -> ReferenceIdentity:
        for name, meta in self.contig_metadata.items():
            if name not in self.contigs:
                raise ValueError(
                    f"contig_metadata entry '{name}' is absent from reference.contigs."
                )
            if self.contigs[name] != meta.length:
                raise ValueError(
                    f"Contig '{name}' length mismatch between contigs ({self.contigs[name]}) "
                    f"and contig_metadata ({meta.length})."
                )
            if (
                meta.assembly is not None
                and self.is_assembly_resolved
                and meta.assembly != self.assembly
            ):
                raise ValueError(
                    f"Contig '{name}' header assembly '{meta.assembly}' contradicts "
                    f"declared reference assembly '{self.assembly}'."
                )
        if self.identity_evidence == "sequence_verified":
            if not self.contigs:
                raise ValueError("Cannot declare sequence_verified identity with no contigs.")
            all_md5 = all(
                name in self.contig_metadata and self.contig_metadata[name].md5 is not None
                for name in self.contigs
            )
            if not all_md5 and self.sequence_sha256 is None:
                raise ValueError(
                    "identity_evidence='sequence_verified' requires per-contig M5 digests "
                    "for every contig or an explicit sequence_sha256."
                )
        return self

    @property
    def is_assembly_resolved(self) -> bool:
        """Return whether the reference assembly name is explicitly resolved."""
        return self.assembly.lower() not in UNRESOLVED_ASSEMBLIES


@dataclass(frozen=True, order=True)
class Exon:
    """One 1-based closed exonic or CDS interval."""

    start: int
    end: int
    chrom: str = field(compare=False)
    strand: Strand = field(compare=False)
    feature_type: str = field(default="exon", compare=False)
    attrs: dict[str, str] = field(default_factory=dict, compare=False)

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(
                f"Invalid 1-based closed exon interval [{self.start}, {self.end}] on {self.chrom}"
            )

    @property
    def minpos(self) -> int:
        """1-based inclusive start coordinate."""
        return self.start

    @property
    def maxpos(self) -> int:
        """1-based inclusive end coordinate."""
        return self.end

    def __len__(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True, order=True)
class Intron:
    """One 1-based closed intronic interval derived between consecutive exons."""

    start: int
    end: int
    chrom: str = field(compare=False)
    strand: Strand = field(compare=False)
    donor_exon_end: int = field(compare=False)
    acceptor_exon_start: int = field(compare=False)

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(
                f"Invalid 1-based closed intron interval [{self.start}, {self.end}] on {self.chrom}"
            )

    @property
    def zero_based_start(self) -> int:
        """0-based inclusive start coordinate (BED / GenomeSpy)."""
        return self.start - 1

    @property
    def zero_based_end(self) -> int:
        """0-based exclusive end coordinate (BED / GenomeSpy)."""
        return self.end

    def __len__(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class Transcript:
    """Typed transcript/isoform containing sorted exons and optional CDS blocks."""

    transcript_id: str
    gene_id: str
    chrom: str
    strand: Strand
    exons: tuple[Exon, ...]
    cds: tuple[Exon, ...] = ()
    attrs: dict[str, str] = field(default_factory=dict)

    @property
    def start(self) -> int:
        """1-based inclusive transcript start across exons/CDS."""
        blocks = self.exons or self.cds
        return min(block.start for block in blocks)

    @property
    def end(self) -> int:
        """1-based inclusive transcript end across exons/CDS."""
        blocks = self.exons or self.cds
        return max(block.end for block in blocks)

    def sorted_exons(self, *, use_cds: bool = False) -> tuple[Exon, ...]:
        """Return exons (or CDS fallback) sorted by ascending genomic coordinates."""
        blocks = self.cds if (use_cds or not self.exons) else self.exons
        return tuple(sorted(blocks, key=lambda item: (item.start, item.end)))

    def derive_introns(self, *, use_cds: bool = False) -> tuple[Intron, ...]:
        """Derive consecutive 1-based closed introns strictly between sorted exons."""
        ordered = self.sorted_exons(use_cds=use_cds)
        introns: list[Intron] = []
        for left, right in zip(ordered, ordered[1:], strict=False):
            intron_start = left.end + 1
            intron_end = right.start - 1
            if intron_start <= intron_end:
                introns.append(
                    Intron(
                        start=intron_start,
                        end=intron_end,
                        chrom=self.chrom,
                        strand=self.strand,
                        donor_exon_end=left.end,
                        acceptor_exon_start=right.start,
                    )
                )
        return tuple(introns)


@dataclass(frozen=True)
class Gene:
    """Typed gene record with exact genomic bounds and all child transcripts."""

    gene_id: str
    name: str
    chrom: str
    strand: Strand
    start: int
    end: int
    transcripts: dict[str, Transcript]
    note: str | None = None
    attrs: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(f"Invalid gene interval [{self.start}, {self.end}] for {self.gene_id}")

    @property
    def id(self) -> str:
        """Exact gene identifier."""
        return self.gene_id

    @property
    def chromosome(self) -> str:
        """Exact chromosome identifier."""
        return self.chrom

    @property
    def minpos(self) -> int:
        """1-based inclusive gene start coordinate."""
        return self.start

    @property
    def maxpos(self) -> int:
        """1-based inclusive gene end coordinate."""
        return self.end

    def sorted_exons(self) -> tuple[Exon, ...]:
        """Return unique exons across all transcripts sorted by genomic position."""
        seen: set[tuple[int, int]] = set()
        unique: list[Exon] = []
        for transcript in self.transcripts.values():
            for exon in transcript.sorted_exons():
                key = (exon.start, exon.end)
                if key not in seen:
                    seen.add(key)
                    unique.append(exon)
        return tuple(sorted(unique, key=lambda item: (item.start, item.end)))


@dataclass(frozen=True)
class AnnotationCatalog:
    """Indexed collection of typed genes, transcripts, and observed annotation extents.

    ``observed_contig_extents`` records the maximum 1-based annotated coordinate
    seen on each contig in the GFF3/GTF file and is explicitly distinct from true
    reference sequence lengths.
    """

    genes_by_chrom: dict[str, tuple[Gene, ...]]
    observed_contig_extents: dict[str, int]
    source_path: Path | None = None
    source_sha256: str | None = None
    reference_assembly: str = "unknown"
    coordinate_system: CoordinateSystem = CoordinateSystem.ONE_BASED_CLOSED

    @property
    def chromosomes(self) -> tuple[str, ...]:
        """Return sorted exact chromosome names present in the catalog."""
        return tuple(sorted(self.genes_by_chrom.keys()))

    def genes_for_chrom(
        self,
        chrom: str,
        *,
        allow_case_alias: bool = False,
    ) -> tuple[Gene, ...]:
        """Return coordinate-sorted genes on ``chrom`` using exact identity by default."""
        try:
            resolved = resolve_identifier(
                chrom,
                self.genes_by_chrom.keys(),
                allow_case_alias=allow_case_alias,
                kind="contig",
            )
        except KeyError:
            return ()
        return self.genes_by_chrom[resolved]

    def all_genes(self) -> tuple[Gene, ...]:
        """Return all genes sorted deterministically by chromosome, start, end, and ID."""
        records: list[Gene] = []
        for chrom in self.chromosomes:
            records.extend(self.genes_by_chrom[chrom])
        return tuple(records)

    def gene_by_id(
        self,
        gene_id: str,
        *,
        allow_case_alias: bool = False,
    ) -> Gene | None:
        """Return one gene by exact identifier (or unique alias when opted in)."""
        by_id = {gene.gene_id: gene for gene in self.all_genes()}
        try:
            resolved = resolve_identifier(
                gene_id,
                by_id.keys(),
                allow_case_alias=allow_case_alias,
                kind="gene_id",
            )
        except KeyError:
            return None
        return by_id[resolved]

    def reference_identity(
        self,
        *,
        reference_contigs: Mapping[str, int] | None = None,
        contig_length_source: ContigLengthSource = "unknown",
        sequence_source_path: str | None = None,
        sequence_sha256: str | None = None,
    ) -> ReferenceIdentity:
        """Build a ``ReferenceIdentity`` without fabricating lengths from annotation extents."""
        contigs = dict(sorted(reference_contigs.items())) if reference_contigs is not None else {}
        return ReferenceIdentity(
            assembly=self.reference_assembly,
            contigs=contigs,
            contig_length_source=contig_length_source,
            sequence_source_path=sequence_source_path,
            sequence_sha256=sequence_sha256,
        )


def validate_contig_maps_compatible(
    left: Mapping[str, int],
    right: Mapping[str, int],
    *,
    left_label: str = "left",
    right_label: str = "right",
) -> None:
    """Reject any contig length disagreement across two authoritative contig tables."""
    shared = sorted(set(left) & set(right))
    for contig in shared:
        if int(left[contig]) != int(right[contig]):
            raise ValueError(
                f"Incompatible reference length for contig '{contig}': "
                f"{left_label} reports {left[contig]}, {right_label} reports {right[contig]}."
            )


def _check_contig_pair_compatible(
    contig: str,
    left: ContigReferenceMetadata,
    right: ContigReferenceMetadata,
    *,
    left_label: str,
    right_label: str,
) -> None:
    if left.length != right.length:
        raise ValueError(
            f"Incompatible reference length for contig '{contig}': "
            f"{left_label} reports {left.length}, {right_label} reports {right.length}."
        )
    if left.md5 is not None and right.md5 is not None and left.md5 != right.md5:
        raise ValueError(
            f"Conflicting reference sequence M5 checksum for contig '{contig}': "
            f"{left_label} reports '{left.md5}', {right_label} reports '{right.md5}'."
        )
    if left.assembly is not None and right.assembly is not None and left.assembly != right.assembly:
        raise ValueError(
            f"Conflicting reference assembly AS identifier for contig '{contig}': "
            f"{left_label} reports '{left.assembly}', {right_label} reports '{right.assembly}'."
        )


def reconcile_contig_dictionaries(
    sources: Sequence[tuple[str, Mapping[str, ContigReferenceMetadata]]],
    *,
    target_contigs: Iterable[str] | None = None,
) -> tuple[dict[str, ContigReferenceMetadata], ReferenceIdentityEvidenceLevel, str | None]:
    """Reconcile SAM/BAM/FASTA contig dictionaries preserving ``LN``, ``M5``, and ``AS``.

    Rejects conflicting lengths, conflicting ``M5`` sequence digests, and
    conflicting ``AS`` assembly identifiers across sources without fabricating
    missing optional fields or treating omitted ``M5``/``AS`` as incompatibility.
    """
    if not sources:
        return {}, "unresolved", None

    for idx, (left_label, left_map) in enumerate(sources):
        for right_label, right_map in sources[idx + 1 :]:
            for contig in sorted(set(left_map) & set(right_map)):
                _check_contig_pair_compatible(
                    contig,
                    left_map[contig],
                    right_map[contig],
                    left_label=left_label,
                    right_label=right_label,
                )

    if target_contigs is not None:
        selected = sorted(dict.fromkeys(target_contigs))
    else:
        common = set.intersection(*(set(m.keys()) for _, m in sources))
        selected = sorted(common)

    if not selected:
        return {}, "unresolved", None

    reconciled: dict[str, ContigReferenceMetadata] = {}
    observed_assemblies: set[str] = set()
    all_sources_md5_verified = True

    for contig in selected:
        entries = [m[contig] for _, m in sources if contig in m]
        if not entries:
            continue
        length = entries[0].length
        md5s = [e.md5 for e in entries if e.md5 is not None]
        assemblies = [e.assembly for e in entries if e.assembly is not None]
        if len(md5s) != len(entries):
            all_sources_md5_verified = False
        chosen_md5 = md5s[0] if md5s else None
        chosen_as = assemblies[0] if assemblies else None
        if chosen_as is not None:
            observed_assemblies.add(chosen_as)
        reconciled[contig] = ContigReferenceMetadata(
            length=length,
            md5=chosen_md5,
            assembly=chosen_as,
        )

    if len(observed_assemblies) > 1:
        raise ValueError(
            "Conflicting reference assembly AS identifiers across reconciled contigs: "
            f"{sorted(observed_assemblies)}."
        )

    header_assembly = next(iter(observed_assemblies)) if observed_assemblies else None
    evidence: ReferenceIdentityEvidenceLevel = (
        "sequence_verified" if all_sources_md5_verified else "name_length_compatible"
    )
    return reconciled, evidence, header_assembly


def reconcile_assembly_declaration(
    *,
    caller_assembly: str,
    header_assembly: str | None,
) -> tuple[str, AssemblySource]:
    """Reconcile caller ``--assembly`` with BAM header ``@SQ AS`` without misrepresenting proof."""
    caller_clean = caller_assembly.strip()
    caller_resolved = caller_clean.lower() not in UNRESOLVED_ASSEMBLIES
    if header_assembly is not None:
        if caller_resolved and caller_clean != header_assembly:
            raise ValueError(
                f"Conflicting reference assembly identifier: BAM header declares "
                f"'{header_assembly}', but caller requested '{caller_clean}'."
            )
        return header_assembly, "bam_header"
    if caller_resolved:
        return caller_clean, "caller_declared"
    return "unknown", "unresolved"


class EvidenceAvailability(StrEnum):
    """Distinguishes measured alignment evidence from unavailable genomic evidence."""

    ASSESSED = "assessed"
    NO_ALIGNMENT_PROVIDED = "no_alignment_provided"
    MISSING_REFERENCE_CONTIG = "missing_reference_contig"


@dataclass(frozen=True)
class ReferenceCompatibilityReport:
    """Explicit partition of annotated contigs against an authoritative reference dictionary."""

    assessable_contigs: frozenset[str]
    missing_annotation_contigs: frozenset[str]
    unannotated_reference_contigs: frozenset[str]
    reference_contigs: dict[str, int]

    @property
    def is_complete(self) -> bool:
        """Return True when every annotated contig is present in the reference dictionary."""
        return not self.missing_annotation_contigs

    @property
    def has_assessable_contigs(self) -> bool:
        """Return True when at least one annotated contig is present in the reference."""
        return bool(self.assessable_contigs)


def validate_reference_compatibility(
    *,
    catalog: AnnotationCatalog,
    reference_contigs: Mapping[str, int],
    source_label: str = "reference",
) -> ReferenceCompatibilityReport:
    """Validate annotation contigs and gene bounds against authoritative reference lengths.

    - Preserves exact case-sensitive contig identifiers.
    - Rejects ambiguous case-only contig collisions between annotation and reference.
    - Rejects any annotated gene whose 1-based coordinates exceed the authoritative
      reference contig length before measurement begins.
    - Returns a :class:`ReferenceCompatibilityReport` explicitly partitioning
      assessable contigs from contigs absent in the reference dictionary.
    """
    ref_names = list(reference_contigs.keys())
    ref_set = set(ref_names)
    assessable: set[str] = set()
    missing: set[str] = set()

    for chrom in catalog.chromosomes:
        if chrom not in ref_set:
            matches = sorted(name for name in ref_names if name.lower() == chrom.lower())
            if len(matches) > 1:
                raise ValueError(
                    f"Ambiguous contig '{chrom}' in annotation matches multiple {source_label} "
                    f"contigs: {matches}."
                )
            missing.add(chrom)
            continue

        contig_len = int(reference_contigs[chrom])
        for gene in catalog.genes_for_chrom(chrom):
            if gene.end > contig_len:
                raise ValueError(
                    f"Gene '{gene.gene_id}' coordinates [{gene.start}, {gene.end}] on contig "
                    f"'{chrom}' exceed {source_label} contig length {contig_len}."
                )
        assessable.add(chrom)

    unannotated = ref_set - set(catalog.chromosomes)
    return ReferenceCompatibilityReport(
        assessable_contigs=frozenset(assessable),
        missing_annotation_contigs=frozenset(missing),
        unannotated_reference_contigs=frozenset(unannotated),
        reference_contigs={str(k): int(v) for k, v in reference_contigs.items()},
    )


def compute_file_sha256(path: Path) -> str:
    """Compute SHA-256 hex digest of a file in fixed-size streaming chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def ensure_safe_output_target(target: Path, *, base_dir: Path | None = None) -> Path:
    """Validate that ``target`` is not a symlink and stays strictly inside ``base_dir``."""
    if base_dir is not None:
        if base_dir.is_symlink():
            raise ValueError(f"Refusing to write inside symlink directory: '{base_dir}'.")
        base_dir.mkdir(parents=True, exist_ok=True)
        resolved_base = base_dir.resolve()
        current = target
        while True:
            if current.is_symlink():
                raise ValueError(f"Refusing to write through symlink path: '{current}'.")
            if current == base_dir or current.parent == current:
                break
            try:
                if current.resolve() == resolved_base:
                    break
            except OSError:
                pass
            current = current.parent
        parent_resolved = target.parent.resolve()
        if not parent_resolved.is_relative_to(resolved_base):
            raise ValueError(f"Refusing to write output outside '{resolved_base}': '{target}'.")
    else:
        if target.is_symlink():
            raise ValueError(f"Refusing to write through symlink path: '{target}'.")
        if target.parent.is_symlink():
            raise ValueError(f"Refusing to write inside symlink directory: '{target.parent}'.")
        target.parent.mkdir(parents=True, exist_ok=True)

    if target.exists() and not target.is_file():
        raise ValueError(f"Refusing to overwrite non-regular destination: '{target}'.")
    return target


def safe_write_bytes(
    target: Path,
    content: bytes,
    *,
    base_dir: Path | None = None,
) -> Path:
    """Atomically write bytes without following symlinks or escaping ``base_dir``."""
    checked = ensure_safe_output_target(target, base_dir=base_dir)
    checked.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = checked.parent / f".{checked.name}.{secrets.token_hex(6)}.tmp"
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    fd = os.open(str(tmp_path), flags, 0o644)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(content)
            handle.flush()
        if checked.is_symlink():
            raise ValueError(f"Refusing to overwrite symlink destination: '{checked}'.")
        os.replace(tmp_path, checked)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise
    return checked


def safe_write_text(
    target: Path,
    content: str,
    *,
    base_dir: Path | None = None,
) -> Path:
    """Atomically write UTF-8 text without following symlinks or escaping ``base_dir``."""
    return safe_write_bytes(target, content.encode("utf-8"), base_dir=base_dir)


def safe_write_gzip_text(
    target: Path,
    content: str,
    *,
    base_dir: Path | None = None,
) -> Path:
    """Atomically write deterministic gzip-compressed UTF-8 text without following symlinks."""
    payload = gzip.compress(content.encode("utf-8"), mtime=0)
    return safe_write_bytes(target, payload, base_dir=base_dir)


def reverse_complement(sequence: str) -> str:
    """Return the DNA reverse complement of ``sequence``."""
    return sequence.translate(_COMPLEMENT_TABLE)[::-1]


def _parse_strand(raw: str | None) -> Strand:
    if raw == "+":
        return Strand.PLUS
    if raw == "-":
        return Strand.MINUS
    return Strand.UNKNOWN


def _first_attr(feature: gffutils.Feature, keys: tuple[str, ...]) -> str | None:
    for key in keys:
        values = feature.attributes.get(key)
        if values:
            first = str(values[0]).strip()
            if first:
                return first
    return None


def _extract_parent_ids(feature: gffutils.Feature, *, context: str) -> tuple[str, ...] | None:
    """Extract all ordered, deduplicated GFF3 Parent IDs from gffutils' decoded list.

    ``gffutils`` already splits on unescaped GFF3 commas and percent-decodes
    individual values (so ``Parent=T%2C1,T2`` arrives as ``['T,1', 'T2']``).
    Splitting again on ``','`` would corrupt escaped identifiers.
    """
    if "Parent" not in feature.attributes:
        return None
    raw_values = feature.attributes.get("Parent")
    if not raw_values:
        raise ValueError(f"Empty Parent attribute on {context}.")
    parsed: list[str] = []
    seen: set[str] = set()
    for raw_item in raw_values:
        token = str(raw_item).strip()
        if not token:
            raise ValueError(f"Malformed empty Parent entry on {context}.")
        if token not in seen:
            seen.add(token)
            parsed.append(token)
    if not parsed:
        raise ValueError(f"Empty Parent attribute on {context}.")
    return tuple(parsed)


def _flatten_attrs(feature: gffutils.Feature) -> dict[str, str]:
    return {str(key): ",".join(str(v) for v in vals) for key, vals in feature.attributes.items()}


def _open_gffutils_db(
    annotation_path: Path,
    *,
    db_path: Path,
    infer_genes: bool,
) -> gffutils.FeatureDB:
    return gffutils.create_db(
        str(annotation_path),
        dbfn=str(db_path),
        force=True,
        keep_order=True,
        merge_strategy="create_unique",
        sort_attribute_values=True,
        disable_infer_genes=not infer_genes,
        disable_infer_transcripts=True,
    )


@dataclass
class _RawGeneMeta:
    gene_id: str
    chrom: str
    strand: Strand
    name: str
    note: str | None
    start: int
    end: int
    attrs: dict[str, str]


@dataclass
class _ExtractedFeatures:
    gene_meta: dict[str, _RawGeneMeta] = field(default_factory=dict)
    declared_gene_ids: set[str] = field(default_factory=set)
    declared_transcript_ids: set[str] = field(default_factory=set)
    transcript_parent_explicit: set[str] = field(default_factory=set)
    segment_parent_explicit: set[str] = field(default_factory=set)
    transcript_gene: dict[str, str] = field(default_factory=dict)
    transcript_meta: dict[str, tuple[str, Strand, dict[str, str]]] = field(default_factory=dict)
    exon_groups: dict[str, list[Exon]] = field(default_factory=lambda: defaultdict(list))
    cds_groups: dict[str, list[Exon]] = field(default_factory=lambda: defaultdict(list))
    exon_seen: dict[str, set[tuple[int, int, str, Strand, str]]] = field(
        default_factory=lambda: defaultdict(set)
    )
    cds_seen: dict[str, set[tuple[int, int, str, Strand, str]]] = field(
        default_factory=lambda: defaultdict(set)
    )
    chrom_max: dict[str, int] = field(default_factory=dict)


def _validate_feature_bounds(feature: gffutils.Feature) -> tuple[int, int]:
    start = int(feature.start)
    end = int(feature.end)
    if start < 1 or end < start:
        raise ValueError(
            f"Malformed annotation feature coordinates [{start}, {end}] on {feature.seqid}."
        )
    return start, end


def _check_chrom_strand_match(
    *,
    entity_kind: str,
    entity_id: str,
    expected_chrom: str,
    expected_strand: Strand,
    observed_chrom: str,
    observed_strand: Strand,
) -> Strand:
    if expected_chrom != observed_chrom:
        raise ValueError(
            f"Conflicting chromosome for {entity_kind} '{entity_id}': "
            f"'{expected_chrom}' vs '{observed_chrom}'."
        )
    if (
        expected_strand != Strand.UNKNOWN
        and observed_strand != Strand.UNKNOWN
        and expected_strand != observed_strand
    ):
        raise ValueError(
            f"Conflicting strand for {entity_kind} '{entity_id}': "
            f"'{expected_strand.value}' vs '{observed_strand.value}'."
        )
    return expected_strand if expected_strand != Strand.UNKNOWN else observed_strand


def _collect_features_from_db(db: gffutils.FeatureDB) -> _ExtractedFeatures:
    extracted = _ExtractedFeatures()
    for feature in db.all_features():
        raw_chrom = str(feature.seqid).strip()
        if not raw_chrom:
            raise ValueError("Annotation feature has an empty chromosome/seqid field.")
        start, end = _validate_feature_bounds(feature)
        extracted.chrom_max[raw_chrom] = max(extracted.chrom_max.get(raw_chrom, 0), end)
        strand = _parse_strand(feature.strand)
        ftype = str(feature.featuretype).lower()
        attrs = _flatten_attrs(feature)

        if ftype in _GENE_FEATURE_TYPES:
            _record_gene_feature(feature, extracted, raw_chrom, strand, start, end, attrs)
        elif ftype in _TRANSCRIPT_FEATURE_TYPES:
            _record_transcript_feature(feature, extracted, raw_chrom, strand, attrs)
        elif ftype in _EXON_FEATURE_TYPES:
            _record_segment_feature(
                feature,
                extracted,
                is_cds=False,
                chrom=raw_chrom,
                strand=strand,
                start=start,
                end=end,
                ftype=ftype,
                attrs=attrs,
            )
        elif ftype in _CDS_FEATURE_TYPES:
            _record_segment_feature(
                feature,
                extracted,
                is_cds=True,
                chrom=raw_chrom,
                strand=strand,
                start=start,
                end=end,
                ftype=ftype,
                attrs=attrs,
            )
    return extracted


def _record_gene_feature(
    feature: gffutils.Feature,
    extracted: _ExtractedFeatures,
    chrom: str,
    strand: Strand,
    start: int,
    end: int,
    attrs: dict[str, str],
) -> None:
    raw_id = _first_attr(feature, ("gene_id", "ID", "Name", "gene", "gene_name")) or str(feature.id)
    if not raw_id:
        return
    gene_id = raw_id
    extracted.declared_gene_ids.add(gene_id)
    name = _first_attr(feature, ("Name", "gene_name", "gene_id")) or raw_id
    note = _first_attr(feature, ("Note", "gene_biotype"))
    existing = extracted.gene_meta.get(gene_id)
    if existing is None:
        extracted.gene_meta[gene_id] = _RawGeneMeta(
            gene_id=gene_id,
            chrom=chrom,
            strand=strand,
            name=name,
            note=note,
            start=start,
            end=end,
            attrs=attrs,
        )
    else:
        resolved_strand = _check_chrom_strand_match(
            entity_kind="gene",
            entity_id=gene_id,
            expected_chrom=existing.chrom,
            expected_strand=existing.strand,
            observed_chrom=chrom,
            observed_strand=strand,
        )
        existing.strand = resolved_strand
        existing.start = min(existing.start, start)
        existing.end = max(existing.end, end)


def _record_transcript_feature(
    feature: gffutils.Feature,
    extracted: _ExtractedFeatures,
    chrom: str,
    strand: Strand,
    attrs: dict[str, str],
) -> None:
    transcript_id = _first_attr(feature, ("transcript_id", "ID", "Name")) or str(feature.id)
    if not transcript_id:
        return
    extracted.declared_transcript_ids.add(transcript_id)
    prev_meta = extracted.transcript_meta.get(transcript_id)
    if prev_meta is not None:
        merged_strand = _check_chrom_strand_match(
            entity_kind="transcript",
            entity_id=transcript_id,
            expected_chrom=prev_meta[0],
            expected_strand=prev_meta[1],
            observed_chrom=chrom,
            observed_strand=strand,
        )
        extracted.transcript_meta[transcript_id] = (chrom, merged_strand, {**prev_meta[2], **attrs})
    else:
        extracted.transcript_meta[transcript_id] = (chrom, strand, attrs)

    parents = _extract_parent_ids(feature, context=f"transcript '{transcript_id}' on {chrom}")
    if parents is not None:
        if len(parents) > 1:
            raise ValueError(
                f"Transcript '{transcript_id}' lists multiple distinct gene parents: "
                f"{list(parents)}."
            )
        parent_gene = parents[0]
        prev_gene = extracted.transcript_gene.get(transcript_id)
        if prev_gene is not None and prev_gene != parent_gene:
            raise ValueError(
                f"Conflicting gene assignment for transcript '{transcript_id}': "
                f"'{prev_gene}' vs '{parent_gene}'."
            )
        extracted.transcript_gene[transcript_id] = parent_gene
        extracted.transcript_parent_explicit.add(transcript_id)
        return

    gene_ref = _first_attr(feature, ("gene_id", "gene", "gene_name", "Name"))
    if gene_ref:
        prev_gene = extracted.transcript_gene.get(transcript_id)
        if prev_gene is not None and prev_gene != gene_ref:
            raise ValueError(
                f"Conflicting gene assignment for transcript '{transcript_id}': "
                f"'{prev_gene}' vs '{gene_ref}'."
            )
        extracted.transcript_gene[transcript_id] = gene_ref


def _attach_segment_to_parent(
    *,
    parent_id: str,
    extracted: _ExtractedFeatures,
    is_cds: bool,
    chrom: str,
    strand: Strand,
    start: int,
    end: int,
    ftype: str,
    attrs: dict[str, str],
    gene_ref: str | None,
    explicit_parent: bool,
) -> None:
    prev_meta = extracted.transcript_meta.get(parent_id)
    if prev_meta is not None:
        merged_strand = _check_chrom_strand_match(
            entity_kind="transcript",
            entity_id=parent_id,
            expected_chrom=prev_meta[0],
            expected_strand=prev_meta[1],
            observed_chrom=chrom,
            observed_strand=strand,
        )
        extracted.transcript_meta[parent_id] = (prev_meta[0], merged_strand, prev_meta[2])
    else:
        extracted.transcript_meta[parent_id] = (chrom, strand, {})

    seen_map = extracted.cds_seen if is_cds else extracted.exon_seen
    groups = extracted.cds_groups if is_cds else extracted.exon_groups
    seg_key = (start, end, chrom, strand, ftype)
    if seg_key not in seen_map[parent_id]:
        seen_map[parent_id].add(seg_key)
        groups[parent_id].append(
            Exon(start=start, end=end, chrom=chrom, strand=strand, feature_type=ftype, attrs=attrs)
        )

    if explicit_parent:
        extracted.segment_parent_explicit.add(parent_id)

    if gene_ref:
        prev_gene = extracted.transcript_gene.get(parent_id)
        if prev_gene is not None and prev_gene != gene_ref:
            raise ValueError(
                f"Conflicting gene assignment for transcript '{parent_id}': "
                f"'{prev_gene}' vs '{gene_ref}'."
            )
        extracted.transcript_gene[parent_id] = gene_ref


def _record_segment_feature(
    feature: gffutils.Feature,
    extracted: _ExtractedFeatures,
    *,
    is_cds: bool,
    chrom: str,
    strand: Strand,
    start: int,
    end: int,
    ftype: str,
    attrs: dict[str, str],
) -> None:
    context = f"{ftype} {chrom}:{start}-{end}"
    gene_ref = _first_attr(feature, ("gene_id", "gene", "gene_name"))
    parents = _extract_parent_ids(feature, context=context)
    if parents is not None:
        for parent_id in parents:
            _attach_segment_to_parent(
                parent_id=parent_id,
                extracted=extracted,
                is_cds=is_cds,
                chrom=chrom,
                strand=strand,
                start=start,
                end=end,
                ftype=ftype,
                attrs=attrs,
                gene_ref=gene_ref,
                explicit_parent=True,
            )
        return

    transcript_id = _first_attr(feature, ("transcript_id", "ID"))
    if not transcript_id:
        return
    _attach_segment_to_parent(
        parent_id=transcript_id,
        extracted=extracted,
        is_cds=is_cds,
        chrom=chrom,
        strand=strand,
        start=start,
        end=end,
        ftype=ftype,
        attrs=attrs,
        gene_ref=gene_ref,
        explicit_parent=False,
    )


def _validate_explicit_parents(extracted: _ExtractedFeatures) -> None:
    if extracted.declared_gene_ids:
        for transcript_id in sorted(extracted.transcript_parent_explicit):
            parent_gene = extracted.transcript_gene.get(transcript_id)
            if parent_gene is not None and parent_gene not in extracted.declared_gene_ids:
                raise ValueError(
                    f"Transcript '{transcript_id}' references unknown Parent gene '{parent_gene}'."
                )

    valid_segment_parents = extracted.declared_transcript_ids | extracted.declared_gene_ids
    if valid_segment_parents:
        for parent_id in sorted(extracted.segment_parent_explicit):
            if parent_id not in valid_segment_parents:
                raise ValueError(f"Exon/CDS feature references unknown Parent '{parent_id}'.")


def _resolve_transcript(
    transcript_id: str,
    extracted: _ExtractedFeatures,
) -> tuple[str, Transcript, tuple[str, Strand, int, int]] | None:
    exons = tuple(
        sorted(
            extracted.exon_groups.get(transcript_id, []),
            key=lambda item: (item.start, item.end),
        )
    )
    cds = tuple(
        sorted(
            extracted.cds_groups.get(transcript_id, []),
            key=lambda item: (item.start, item.end),
        )
    )
    if not exons and not cds:
        return None

    meta = extracted.transcript_meta.get(transcript_id)
    first_seg = exons[0] if exons else cds[0]
    chrom = meta[0] if meta is not None else first_seg.chrom
    strand = meta[1] if meta is not None else first_seg.strand
    t_attrs = meta[2] if meta is not None else {}

    raw_gene_id = extracted.transcript_gene.get(transcript_id)
    if raw_gene_id is None and transcript_id in extracted.declared_gene_ids:
        raw_gene_id = transcript_id
    if raw_gene_id is None:
        raw_gene_id = first_seg.attrs.get("gene_id") or first_seg.attrs.get("gene")
    if raw_gene_id is None:
        raw_gene_id = f"gene_{transcript_id}"

    t_start = min(seg.start for seg in (*exons, *cds))
    t_end = max(seg.end for seg in (*exons, *cds))
    transcript = Transcript(
        transcript_id=transcript_id,
        gene_id=raw_gene_id,
        chrom=chrom,
        strand=strand,
        exons=exons,
        cds=cds,
        attrs=t_attrs,
    )
    return raw_gene_id, transcript, (chrom, strand, t_start, t_end)


def _assemble_catalog(
    extracted: _ExtractedFeatures,
    *,
    source_path: Path,
    source_sha256: str,
    reference_assembly: str,
) -> AnnotationCatalog:
    _validate_explicit_parents(extracted)

    gene_transcripts: dict[str, dict[str, Transcript]] = defaultdict(dict)
    gene_bounds: dict[str, tuple[str, Strand, int, int]] = {}

    all_transcripts = sorted(
        set(extracted.exon_groups) | set(extracted.cds_groups) | set(extracted.transcript_meta)
    )
    for transcript_id in all_transcripts:
        resolved = _resolve_transcript(transcript_id, extracted)
        if resolved is None:
            continue
        gene_id, transcript, (chrom, strand, t_start, t_end) = resolved
        gene_transcripts[gene_id][transcript_id] = transcript

        existing_bounds = gene_bounds.get(gene_id)
        if existing_bounds is None:
            gene_bounds[gene_id] = (chrom, strand, t_start, t_end)
            continue
        prev_chrom, prev_strand, prev_start, prev_end = existing_bounds
        merged_strand = _check_chrom_strand_match(
            entity_kind="gene",
            entity_id=gene_id,
            expected_chrom=prev_chrom,
            expected_strand=prev_strand,
            observed_chrom=chrom,
            observed_strand=strand,
        )
        gene_bounds[gene_id] = (
            prev_chrom,
            merged_strand,
            min(prev_start, t_start),
            max(prev_end, t_end),
        )

    grouped_by_chrom: dict[str, list[Gene]] = defaultdict(list)
    for gene_id in sorted(gene_transcripts):
        chrom, strand, min_start, max_end = gene_bounds[gene_id]
        raw_meta = extracted.gene_meta.get(gene_id)
        if raw_meta is not None:
            resolved_strand = _check_chrom_strand_match(
                entity_kind="gene",
                entity_id=gene_id,
                expected_chrom=raw_meta.chrom,
                expected_strand=raw_meta.strand,
                observed_chrom=chrom,
                observed_strand=strand,
            )
            start = min(raw_meta.start, min_start)
            end = max(raw_meta.end, max_end)
            name = raw_meta.name
            note = raw_meta.note
            attrs = raw_meta.attrs
        else:
            start = min_start
            end = max_end
            name = gene_id
            note = None
            attrs = {}
            resolved_strand = strand

        grouped_by_chrom[chrom].append(
            Gene(
                gene_id=gene_id,
                name=name,
                chrom=chrom,
                strand=resolved_strand,
                start=start,
                end=end,
                transcripts=dict(sorted(gene_transcripts[gene_id].items())),
                note=note,
                attrs=attrs,
            )
        )

    genes_by_chrom: dict[str, tuple[Gene, ...]] = {}
    for chrom, genes in sorted(grouped_by_chrom.items()):
        genes.sort(key=lambda item: (item.start, item.end, item.gene_id))
        genes_by_chrom[chrom] = tuple(genes)

    return AnnotationCatalog(
        genes_by_chrom=genes_by_chrom,
        observed_contig_extents=dict(sorted(extracted.chrom_max.items())),
        source_path=source_path,
        source_sha256=source_sha256,
        reference_assembly=reference_assembly,
    )


def _iter_transcript_introns(gene: Gene) -> Iterator[tuple[str, int, Intron]]:
    for transcript_id, transcript in sorted(gene.transcripts.items()):
        use_cds = not transcript.exons and bool(transcript.cds)
        for index, intron in enumerate(transcript.derive_introns(use_cds=use_cds), start=1):
            yield transcript_id, index, intron


def write_intron_cache(catalog: AnnotationCatalog, outdir: Path) -> Path:
    """Write deterministic 0-based half-open BED intron cache under ``outdir/.idiffir_cache``."""
    cache_path = outdir / ".idiffir_cache" / "idiffir_introns.bed"
    lines: list[str] = []
    for gene in catalog.all_genes():
        for transcript_id, index, intron in _iter_transcript_introns(gene):
            lines.append(
                f"{gene.chrom}\t{intron.zero_based_start}\t{intron.zero_based_end}\t"
                f"{gene.gene_id}\t{transcript_id}\t{gene.strand.value}\tintron_{index}\n"
            )
    return safe_write_text(cache_path, "".join(lines), base_dir=outdir)


def load_annotations(
    annotation_path: Path | str,
    *,
    outdir: Path | str | None = None,
    reference_assembly: str = "unknown",
) -> AnnotationCatalog:
    """Load GFF3 or GTF annotations via ``gffutils`` into a typed ``AnnotationCatalog``.

    Always closes the temporary SQLite database cleanly before removing its
    backing directory so no ``ResourceWarning`` or stale files remain.
    """
    resolved = Path(annotation_path)
    if not resolved.is_file():
        raise FileNotFoundError(f"Annotation file not found: {resolved}")

    source_sha = compute_file_sha256(resolved)
    is_gtf = ".gtf" in resolved.name.lower()
    with tempfile.TemporaryDirectory(prefix="idiffir_gffutils_") as tmp_dir:
        db_path = Path(tmp_dir) / "annotations.sqlite"
        try:
            db = _open_gffutils_db(resolved, db_path=db_path, infer_genes=is_gtf)
        except gffutils.exceptions.EmptyInputError as exc:
            raise ValueError(
                f"No valid genes or exons found in annotation file: {resolved}"
            ) from exc
        try:
            extracted = _collect_features_from_db(db)
        finally:
            db.conn.close()

    catalog = _assemble_catalog(
        extracted,
        source_path=resolved,
        source_sha256=source_sha,
        reference_assembly=reference_assembly,
    )
    if not catalog.all_genes():
        raise ValueError(f"No valid genes or exons found in annotation file: {resolved}")
    if outdir is not None:
        write_intron_cache(catalog, Path(outdir))
    return catalog


class ReferenceSequenceStore:
    """Indexed FASTA reader backed by ``pysam.FastaFile`` with exact contig identity."""

    def __init__(self, fasta_path: Path | str, *, assembly: str = "unknown") -> None:
        self._path = Path(fasta_path)
        if not self._path.is_file():
            raise FileNotFoundError(f"Reference FASTA file not found: {self._path}")
        self._assembly = assembly
        self._fasta = pysam.FastaFile(str(self._path))
        self._contigs: dict[str, int] = {}
        for ref, length in zip(self._fasta.references, self._fasta.lengths, strict=True):
            ref_name = str(ref)
            if ref_name in self._contigs:
                self._fasta.close()
                raise ValueError(
                    f"Duplicate contig name '{ref_name}' in FASTA index for '{self._path}'."
                )
            self._contigs[ref_name] = int(length)

    def __enter__(self) -> ReferenceSequenceStore:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def close(self) -> None:
        """Close the underlying ``pysam.FastaFile`` handle."""
        if not self._fasta.closed:
            self._fasta.close()

    def contigs(self) -> dict[str, int]:
        """Return mapping of exact contig names to sequence lengths."""
        return dict(self._contigs)

    def fetch(
        self,
        chrom: str,
        start: int,
        end: int,
        *,
        strand: Strand | str = Strand.PLUS,
        coordinate_system: CoordinateSystem = CoordinateSystem.ONE_BASED_CLOSED,
        allow_case_alias: bool = False,
    ) -> str:
        """Fetch reference sequence for ``chrom`` with explicit coordinate & strand semantics."""
        resolved = resolve_identifier(
            chrom,
            self._contigs.keys(),
            allow_case_alias=allow_case_alias,
            kind="contig",
        )
        contig_len = self._contigs[resolved]
        if coordinate_system is CoordinateSystem.ONE_BASED_CLOSED:
            if start < 1 or end < start or end > contig_len:
                raise ValueError(
                    f"Invalid 1-based closed interval [{start}, {end}] for contig "
                    f"'{resolved}' (length {contig_len})."
                )
            raw_seq = str(self._fasta.fetch(resolved, start - 1, end))
        else:
            if start < 0 or end <= start or end > contig_len:
                raise ValueError(
                    f"Invalid 0-based half-open interval [{start}, {end}) for contig "
                    f"'{resolved}' (length {contig_len})."
                )
            raw_seq = str(self._fasta.fetch(resolved, start, end))

        strand_enum = strand if isinstance(strand, Strand) else _parse_strand(strand)
        if strand_enum is Strand.MINUS:
            return reverse_complement(raw_seq)
        return raw_seq

    def fetch_one_based_closed(
        self,
        chrom: str,
        start: int,
        end: int,
        *,
        strand: Strand | str = Strand.PLUS,
        allow_case_alias: bool = False,
    ) -> str:
        """Fetch sequence on a 1-based closed interval ``[start, end]``."""
        return self.fetch(
            chrom,
            start,
            end,
            strand=strand,
            coordinate_system=CoordinateSystem.ONE_BASED_CLOSED,
            allow_case_alias=allow_case_alias,
        )

    def fetch_zero_based_half_open(
        self,
        chrom: str,
        start: int,
        end: int,
        *,
        strand: Strand | str = Strand.PLUS,
        allow_case_alias: bool = False,
    ) -> str:
        """Fetch sequence on a 0-based half-open interval ``[start, end)``."""
        return self.fetch(
            chrom,
            start,
            end,
            strand=strand,
            coordinate_system=CoordinateSystem.ZERO_BASED_HALF_OPEN,
            allow_case_alias=allow_case_alias,
        )

    def contig_md5(self, chrom: str) -> str:
        """Compute SAMv1 Section 1.3.2 uppercase-sequence MD5 (``@SQ M5``) for ``chrom``."""
        if chrom not in self._contigs:
            raise KeyError(f"Contig '{chrom}' not found in FASTA '{self._path}'.")
        seq = str(self._fasta.fetch(chrom))
        normalized = "".join(seq.split()).upper().encode("ascii")
        return hashlib.md5(normalized).hexdigest()

    def contig_metadata(self) -> dict[str, ContigReferenceMetadata]:
        """Return per-contig length and SAMv1 ``M5`` metadata for every FASTA contig."""
        asm = None if self._assembly.lower() in UNRESOLVED_ASSEMBLIES else self._assembly
        return {
            name: ContigReferenceMetadata(
                length=length,
                md5=self.contig_md5(name),
                assembly=asm,
            )
            for name, length in sorted(self._contigs.items())
        }

    def reference_identity(self) -> ReferenceIdentity:
        """Return validated sequence-verified ``ReferenceIdentity`` from the indexed FASTA."""
        meta = self.contig_metadata()
        asm_source: AssemblySource = (
            "unresolved" if self._assembly.lower() in UNRESOLVED_ASSEMBLIES else "caller_declared"
        )
        return ReferenceIdentity(
            assembly=self._assembly,
            assembly_source=asm_source,
            contigs=dict(sorted(self._contigs.items())),
            contig_metadata=meta,
            contig_length_source="fasta_index",
            identity_evidence="sequence_verified",
            sequence_source_path=str(self._path),
            sequence_sha256=compute_file_sha256(self._path),
        )
