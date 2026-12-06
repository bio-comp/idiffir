"""Native typed genomic annotation and reference-sequence access for iDiffIR.

All annotation coordinates in this module use explicit **1-based, closed**
genomic intervals ``[start, end]`` matching GFF3/GTF conventions. BED exports
and ``pysam`` fetches convert explicitly to **0-based, half-open** intervals.
"""

from __future__ import annotations

import hashlib
import shutil
import tempfile
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass, field
from enum import StrEnum
from pathlib import Path

import gffutils
import pysam
from pydantic import BaseModel, ConfigDict, Field

GENE_FEATURE_TYPES: frozenset[str] = frozenset({"gene", "predicted_gene", "pseudogene"})
TRANSCRIPT_FEATURE_TYPES: frozenset[str] = frozenset(
    {"mrna", "transcript", "pseudogenic_transcript"}
)
EXON_FEATURE_TYPES: frozenset[str] = frozenset({"exon"})
CDS_FEATURE_TYPES: frozenset[str] = frozenset({"cds", "five_prime_utr", "three_prime_utr"})

_COMPLEMENT_TABLE = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


class Strand(StrEnum):
    """Genomic strand orientation."""

    PLUS = "+"
    MINUS = "-"
    UNKNOWN = "."


class CoordinateSystem(StrEnum):
    """Explicit coordinate convention identifiers for provenance and interchange."""

    ONE_BASED_CLOSED = "1-based-closed"
    ZERO_BASED_HALF_OPEN = "0-based-half-open"


class ReferenceIdentity(BaseModel):
    """Validated reference-genome identity and contig-length metadata."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    assembly: str = Field(default="unspecified", min_length=1)
    contigs: dict[str, int] = Field(default_factory=dict)
    source_path: str | None = None
    sha256: str | None = None


@dataclass(frozen=True)
class Exon:
    """One 1-based closed exon or coding segment interval."""

    start: int
    end: int
    chrom: str
    strand: Strand
    feature_type: str = "exon"
    attrs: dict[str, str] = field(default_factory=dict, hash=False)

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(
                f"Invalid 1-based closed interval [{self.start}, {self.end}] on '{self.chrom}'."
            )

    @property
    def minpos(self) -> int:
        """Return 1-based inclusive start coordinate."""
        return self.start

    @property
    def maxpos(self) -> int:
        """Return 1-based inclusive end coordinate."""
        return self.end

    def __len__(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class Intron:
    """One 1-based closed intron interval derived between consecutive exons."""

    start: int
    end: int
    chrom: str
    strand: Strand
    gene_id: str
    transcript_ids: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(
                f"Invalid 1-based closed intron [{self.start}, {self.end}] on '{self.chrom}'."
            )

    @property
    def zero_based_start(self) -> int:
        """Return 0-based inclusive start coordinate (BED / GenomeSpy)."""
        return self.start - 1

    @property
    def zero_based_end(self) -> int:
        """Return 0-based exclusive end coordinate (BED / GenomeSpy)."""
        return self.end

    def __len__(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class Transcript:
    """One annotated transcript isoform with coordinate-sorted exons and optional CDS."""

    transcript_id: str
    gene_id: str
    chrom: str
    strand: Strand
    exons: tuple[Exon, ...]
    cds: tuple[Exon, ...] = ()
    attrs: dict[str, str] = field(default_factory=dict, hash=False)

    @property
    def start(self) -> int:
        """Return minimum 1-based coordinate across transcript features."""
        features = self.exons or self.cds
        return min(feat.start for feat in features)

    @property
    def end(self) -> int:
        """Return maximum 1-based coordinate across transcript features."""
        features = self.exons or self.cds
        return max(feat.end for feat in features)

    def sorted_exons(self, *, use_cds: bool = False) -> tuple[Exon, ...]:
        """Return exons (or CDS segments) sorted in ascending genomic order."""
        source = self.cds if use_cds else self.exons
        return tuple(sorted(source, key=lambda item: (item.start, item.end)))

    def derive_introns(self, *, use_cds: bool = False) -> tuple[Intron, ...]:
        """Derive non-empty 1-based closed introns between adjacent exons."""
        ordered = self.sorted_exons(use_cds=use_cds)
        introns: list[Intron] = []
        for left, right in zip(ordered[:-1], ordered[1:], strict=True):
            intron_start = left.end + 1
            intron_end = right.start - 1
            if intron_start <= intron_end:
                introns.append(
                    Intron(
                        start=intron_start,
                        end=intron_end,
                        chrom=self.chrom,
                        strand=self.strand,
                        gene_id=self.gene_id,
                        transcript_ids=(self.transcript_id,),
                    )
                )
        return tuple(introns)


@dataclass(frozen=True)
class Gene:
    """One annotated gene record with normalized identifier and transcript dictionary."""

    gene_id: str
    name: str
    chrom: str
    strand: Strand
    start: int
    end: int
    transcripts: dict[str, Transcript] = field(default_factory=dict)
    note: str | None = None
    attrs: dict[str, str] = field(default_factory=dict, hash=False)

    def __post_init__(self) -> None:
        if self.start < 1 or self.end < self.start:
            raise ValueError(
                f"Invalid gene interval [{self.start}, {self.end}] for '{self.gene_id}'."
            )

    @property
    def id(self) -> str:
        """Return canonical uppercase gene identifier."""
        return self.gene_id

    @property
    def chromosome(self) -> str:
        """Return lowercase normalized chromosome name."""
        return self.chrom

    @property
    def minpos(self) -> int:
        """Return 1-based inclusive start coordinate."""
        return self.start

    @property
    def maxpos(self) -> int:
        """Return 1-based inclusive end coordinate."""
        return self.end

    def sorted_exons(self) -> tuple[Exon, ...]:
        """Return unique sorted exon intervals across all transcripts."""
        seen: dict[tuple[int, int], Exon] = {}
        for transcript in self.transcripts.values():
            for exon in transcript.exons:
                seen.setdefault((exon.start, exon.end), exon)
        return tuple(seen[key] for key in sorted(seen))


@dataclass(frozen=True)
class AnnotationCatalog:
    """Indexed collection of typed genes, transcripts, and contig bounds."""

    genes_by_chrom: dict[str, tuple[Gene, ...]]
    contig_lengths: dict[str, int]
    canonical_chrom_names: dict[str, str]
    source_path: Path | None = None
    source_sha256: str | None = None
    reference_assembly: str = "unspecified"
    coordinate_system: CoordinateSystem = CoordinateSystem.ONE_BASED_CLOSED

    @property
    def chromosomes(self) -> tuple[str, ...]:
        """Return sorted lowercase chromosome keys present in the catalog."""
        return tuple(sorted(self.genes_by_chrom.keys()))

    def genes_for_chrom(self, chrom: str) -> tuple[Gene, ...]:
        """Return coordinate-sorted genes on ``chrom`` (case-insensitive)."""
        return self.genes_by_chrom.get(chrom.lower(), ())

    def all_genes(self) -> tuple[Gene, ...]:
        """Return all genes sorted deterministically by chromosome, start, end, and ID."""
        records: list[Gene] = []
        for chrom in self.chromosomes:
            records.extend(self.genes_by_chrom[chrom])
        return tuple(records)

    def gene_by_id(self, gene_id: str) -> Gene | None:
        """Return one gene by case-insensitive identifier, or ``None`` if absent."""
        target = gene_id.upper()
        for genes in self.genes_by_chrom.values():
            for gene in genes:
                if gene.gene_id == target:
                    return gene
        return None

    def reference_identity(self) -> ReferenceIdentity:
        """Return validated reference identity derived from catalog contigs."""
        return ReferenceIdentity(
            assembly=self.reference_assembly,
            contigs=dict(sorted(self.contig_lengths.items())),
            source_path=str(self.source_path) if self.source_path is not None else None,
            sha256=self.source_sha256,
        )


def compute_file_sha256(path: Path) -> str:
    """Compute SHA-256 hex digest of a file in fixed-size streaming chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def reverse_complement(sequence: str) -> str:
    """Return DNA reverse complement preserving ASCII case."""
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
            return str(values[0])
    return None


def _flatten_attrs(feature: gffutils.Feature) -> dict[str, str]:
    return {str(key): str(values[0]) for key, values in feature.attributes.items() if values}


def _open_gffutils_db(
    source_path: Path,
    cache_dir: Path | None,
) -> tuple[gffutils.FeatureDB, Path | None]:
    """Build a gffutils FeatureDB, returning an optional temp dir to clean up."""
    temp_root: Path | None = None
    if cache_dir is None:
        temp_root = Path(tempfile.mkdtemp(prefix="idiffir_gffutils_"))
        db_path = temp_root / "annotations.db"
    else:
        cache_dir.mkdir(parents=True, exist_ok=True)
        stat_result = source_path.stat()
        key = f"{source_path.resolve()}::{stat_result.st_mtime_ns}::{stat_result.st_size}"
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()[:16]
        db_path = cache_dir / f"annotation_{digest}.db"

    try:
        db = gffutils.create_db(
            str(source_path),
            dbfn=str(db_path),
            force=True,
            keep_order=True,
            merge_strategy="create_unique",
            sort_attribute_values=True,
            disable_infer_genes=False,
            disable_infer_transcripts=False,
        )
    except Exception as exc:
        if temp_root is not None:
            shutil.rmtree(temp_root, ignore_errors=True)
        raise ValueError(f"Failed to parse annotation file '{source_path}': {exc}") from exc
    return db, temp_root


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
    gene_meta: dict[str, _RawGeneMeta]
    transcript_gene: dict[str, str]
    transcript_meta: dict[str, tuple[str, Strand, dict[str, str]]]
    exon_groups: dict[str, list[Exon]]
    cds_groups: dict[str, list[Exon]]
    chrom_max: dict[str, int]
    canonical_chroms: dict[str, str]


def _validate_feature_bounds(feature: gffutils.Feature) -> tuple[int, int]:
    start = int(feature.start)
    end = int(feature.end)
    if start < 1 or end < start:
        raise ValueError(
            f"Malformed annotation coordinates [{start}, {end}] on '{feature.seqid}' "
            f"for feature '{feature.featuretype}'."
        )
    return start, end


def _collect_features_from_db(db: gffutils.FeatureDB) -> _ExtractedFeatures:
    gene_meta: dict[str, _RawGeneMeta] = {}
    transcript_gene: dict[str, str] = {}
    transcript_meta: dict[str, tuple[str, Strand, dict[str, str]]] = {}
    exon_groups: dict[str, list[Exon]] = defaultdict(list)
    cds_groups: dict[str, list[Exon]] = defaultdict(list)
    chrom_max: dict[str, int] = {}
    canonical_chroms: dict[str, str] = {}

    for feature in db.all_features(order_by=("seqid", "start", "end")):
        start, end = _validate_feature_bounds(feature)
        raw_chrom = str(feature.seqid)
        chrom = raw_chrom.lower()
        canonical_chroms.setdefault(chrom, raw_chrom)
        chrom_max[chrom] = max(chrom_max.get(chrom, 0), end)
        strand = _parse_strand(feature.strand)
        ftype = str(feature.featuretype).lower()
        attrs = _flatten_attrs(feature)

        if ftype in GENE_FEATURE_TYPES:
            _record_gene_feature(feature, gene_meta, chrom, strand, start, end, attrs)
        elif ftype in TRANSCRIPT_FEATURE_TYPES:
            _record_transcript_feature(
                feature, transcript_gene, transcript_meta, chrom, strand, attrs
            )
        elif ftype in EXON_FEATURE_TYPES:
            _record_segment_feature(
                feature,
                exon_groups,
                transcript_gene,
                transcript_meta,
                chrom,
                strand,
                start,
                end,
                ftype,
                attrs,
            )
        elif ftype in CDS_FEATURE_TYPES:
            _record_segment_feature(
                feature,
                cds_groups,
                transcript_gene,
                transcript_meta,
                chrom,
                strand,
                start,
                end,
                ftype,
                attrs,
            )

    return _ExtractedFeatures(
        gene_meta=gene_meta,
        transcript_gene=transcript_gene,
        transcript_meta=transcript_meta,
        exon_groups=exon_groups,
        cds_groups=cds_groups,
        chrom_max=chrom_max,
        canonical_chroms=canonical_chroms,
    )


def _record_gene_feature(
    feature: gffutils.Feature,
    gene_meta: dict[str, _RawGeneMeta],
    chrom: str,
    strand: Strand,
    start: int,
    end: int,
    attrs: dict[str, str],
) -> None:
    raw_id = _first_attr(feature, ("gene_id", "ID", "Name", "gene", "gene_name")) or str(feature.id)
    if not raw_id:
        return
    gene_id = raw_id.upper()
    name = _first_attr(feature, ("Name", "gene_name", "gene_id")) or raw_id
    note = _first_attr(feature, ("Note", "gene_biotype"))
    existing = gene_meta.get(gene_id)
    if existing is None:
        gene_meta[gene_id] = _RawGeneMeta(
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
        existing.start = min(existing.start, start)
        existing.end = max(existing.end, end)


def _record_transcript_feature(
    feature: gffutils.Feature,
    transcript_gene: dict[str, str],
    transcript_meta: dict[str, tuple[str, Strand, dict[str, str]]],
    chrom: str,
    strand: Strand,
    attrs: dict[str, str],
) -> None:
    transcript_id = _first_attr(feature, ("transcript_id", "ID", "Name")) or str(feature.id)
    if not transcript_id:
        return
    transcript_meta[transcript_id] = (chrom, strand, attrs)
    parents = feature.attributes.get("Parent")
    if parents:
        transcript_gene[transcript_id] = str(parents[0])
        return
    gene_ref = _first_attr(feature, ("gene_id", "gene", "gene_name", "Name"))
    if gene_ref:
        transcript_gene.setdefault(transcript_id, gene_ref)


def _record_segment_feature(
    feature: gffutils.Feature,
    groups: dict[str, list[Exon]],
    transcript_gene: dict[str, str],
    transcript_meta: dict[str, tuple[str, Strand, dict[str, str]]],
    chrom: str,
    strand: Strand,
    start: int,
    end: int,
    ftype: str,
    attrs: dict[str, str],
) -> None:
    transcript_id = _first_attr(feature, ("transcript_id", "Parent", "ID"))
    if not transcript_id:
        return
    groups[transcript_id].append(
        Exon(start=start, end=end, chrom=chrom, strand=strand, feature_type=ftype, attrs=attrs)
    )
    transcript_meta.setdefault(transcript_id, (chrom, strand, {}))
    gene_ref = _first_attr(feature, ("gene_id", "gene", "gene_name"))
    parents = feature.attributes.get("Parent")
    if gene_ref:
        transcript_gene.setdefault(transcript_id, gene_ref)
    elif parents and transcript_id not in transcript_gene:
        transcript_gene[transcript_id] = str(parents[0])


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
    if raw_gene_id is None:
        raw_gene_id = first_seg.attrs.get("gene_id") or first_seg.attrs.get("gene")
    if raw_gene_id is None:
        raw_gene_id = f"gene_{transcript_id}"
    gene_id = raw_gene_id.upper()

    t_start = min(seg.start for seg in (*exons, *cds))
    t_end = max(seg.end for seg in (*exons, *cds))
    transcript = Transcript(
        transcript_id=transcript_id,
        gene_id=gene_id,
        chrom=chrom,
        strand=strand,
        exons=exons,
        cds=cds,
        attrs=t_attrs,
    )
    return gene_id, transcript, (chrom, strand, t_start, t_end)


def _assemble_catalog(
    extracted: _ExtractedFeatures,
    *,
    source_path: Path,
    source_sha256: str,
    reference_assembly: str,
) -> AnnotationCatalog:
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
        if prev_chrom != chrom:
            raise ValueError(
                f"Ambiguous chromosome assignment for gene '{gene_id}': "
                f"'{prev_chrom}' vs '{chrom}'."
            )
        gene_bounds[gene_id] = (
            prev_chrom,
            prev_strand if prev_strand != Strand.UNKNOWN else strand,
            min(prev_start, t_start),
            max(prev_end, t_end),
        )

    grouped_by_chrom: dict[str, list[Gene]] = defaultdict(list)
    for gene_id in sorted(gene_transcripts):
        chrom, strand, min_start, max_end = gene_bounds[gene_id]
        raw_meta = extracted.gene_meta.get(gene_id)
        if raw_meta is not None:
            start = min(raw_meta.start, min_start)
            end = max(raw_meta.end, max_end)
            name = raw_meta.name
            note = raw_meta.note
            attrs = raw_meta.attrs
            resolved_strand = raw_meta.strand if raw_meta.strand != Strand.UNKNOWN else strand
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
        contig_lengths=dict(sorted(extracted.chrom_max.items())),
        canonical_chrom_names=dict(sorted(extracted.canonical_chroms.items())),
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
    """Write a deterministic 0-based half-open BED intron cache from ``catalog``."""
    cache_dir = outdir / ".idiffir_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / "idiffir_introns.bed"

    with cache_path.open("w", encoding="utf-8") as handle:
        for gene in catalog.all_genes():
            for transcript_id, intron_index, intron in _iter_transcript_introns(gene):
                handle.write(
                    f"{gene.chrom}\t{intron.zero_based_start}\t{intron.zero_based_end}\t"
                    f"{gene.gene_id}\t{transcript_id}\t{intron_index}\t{gene.strand.value}\n"
                )
    return cache_path


def load_annotations(
    path: Path | str,
    *,
    cache_dir: Path | None = None,
    outdir: Path | None = None,
    reference_assembly: str = "unspecified",
) -> AnnotationCatalog:
    """Load GFF3/GTF annotations through ``gffutils`` into a typed :class:`AnnotationCatalog`."""
    model_path = Path(path)
    if not model_path.is_file():
        raise FileNotFoundError(f"Annotation file not found: {model_path}")
    if model_path.stat().st_size == 0:
        raise ValueError(f"Annotation file is empty: {model_path}")

    source_sha256 = compute_file_sha256(model_path)
    db, temp_root = _open_gffutils_db(model_path, cache_dir)
    try:
        extracted = _collect_features_from_db(db)
    finally:
        db.conn.close()
        if temp_root is not None:
            shutil.rmtree(temp_root, ignore_errors=True)

    catalog = _assemble_catalog(
        extracted,
        source_path=model_path,
        source_sha256=source_sha256,
        reference_assembly=reference_assembly,
    )
    if outdir is not None:
        write_intron_cache(catalog, Path(outdir))
    return catalog


class ReferenceSequenceStore:
    """Indexed FASTA reader backed by ``pysam.FastaFile`` with explicit coordinate APIs."""

    def __init__(self, fasta_path: Path | str, *, assembly: str = "unspecified") -> None:
        self.fasta_path = Path(fasta_path)
        self.assembly = assembly
        if not self.fasta_path.is_file():
            raise FileNotFoundError(f"Reference FASTA file not found: {self.fasta_path}")
        self._handle: pysam.FastaFile | None = None
        self._chrom_map: dict[str, str] = {}

    def __enter__(self) -> ReferenceSequenceStore:
        self._handle = pysam.FastaFile(str(self.fasta_path))
        self._chrom_map = {}
        for ref in self._handle.references:
            self._chrom_map[ref] = ref
            self._chrom_map[ref.lower()] = ref
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def close(self) -> None:
        """Close the underlying ``pysam.FastaFile`` handle if open."""
        if self._handle is not None:
            self._handle.close()
            self._handle = None

    def _require_open(self) -> pysam.FastaFile:
        if self._handle is None:
            raise RuntimeError("ReferenceSequenceStore must be used as a context manager.")
        return self._handle

    def _resolve_chrom(self, chrom: str) -> str:
        resolved = self._chrom_map.get(chrom) or self._chrom_map.get(chrom.lower())
        if resolved is None:
            raise KeyError(f"Contig '{chrom}' not found in FASTA '{self.fasta_path}'.")
        return resolved

    def contigs(self) -> dict[str, int]:
        """Return mapping of canonical contig name to reference length."""
        handle = self._require_open()
        return {
            str(ref): int(length)
            for ref, length in zip(handle.references, handle.lengths, strict=True)
        }

    def reference_identity(self) -> ReferenceIdentity:
        """Return validated reference identity including FASTA SHA-256."""
        return ReferenceIdentity(
            assembly=self.assembly,
            contigs=self.contigs(),
            source_path=str(self.fasta_path),
            sha256=compute_file_sha256(self.fasta_path),
        )

    def fetch_one_based_closed(
        self,
        chrom: str,
        start: int,
        end: int,
        *,
        strand: Strand | str = Strand.PLUS,
    ) -> str:
        """Fetch an inclusive 1-based genomic interval ``[start, end]``."""
        if start < 1 or end < start:
            raise ValueError(f"Invalid 1-based closed interval [{start}, {end}].")
        return self.fetch_zero_based_half_open(chrom, start - 1, end, strand=strand)

    def fetch_zero_based_half_open(
        self,
        chrom: str,
        start: int,
        end: int,
        *,
        strand: Strand | str = Strand.PLUS,
    ) -> str:
        """Fetch a 0-based half-open genomic interval ``[start, end)``."""
        handle = self._require_open()
        resolved = self._resolve_chrom(chrom)
        contig_len = int(handle.get_reference_length(resolved))
        if start < 0 or end <= start or end > contig_len:
            raise ValueError(
                f"Interval [{start}, {end}) out of bounds for contig '{resolved}' "
                f"(length {contig_len})."
            )
        seq = str(handle.fetch(resolved, start, end))
        if strand == Strand.MINUS or strand == "-":
            return reverse_complement(seq)
        return seq
