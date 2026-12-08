"""Version 1 short-read discovery inputs and stable coordinate identity."""

from __future__ import annotations

import hashlib
import json
import unicodedata
from pathlib import Path
from typing import Annotated, Literal, Self

from pydantic import AfterValidator, BaseModel, ConfigDict, Field, model_validator

from iDiffIR.annotation import compute_file_sha256


def _identifier(value: str) -> str:
    if not value or value != value.strip() or not unicodedata.is_normalized("NFC", value):
        raise ValueError("Expected a nonempty NFC identifier without surrounding whitespace")
    if any(unicodedata.category(char).startswith("C") for char in value):
        raise ValueError("Control characters are not allowed in identifiers")
    return value


type Identifier = Annotated[str, AfterValidator(_identifier)]
type Digest = Annotated[str, Field(pattern=r"^[0-9a-f]{64}$", max_length=64)]
type Strand = Literal["+", "-", "."]
type Positive = Annotated[int, Field(gt=0)]


class Contract(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)


class Contig(Contract):
    id: Identifier
    length: Positive
    sha256: Digest
    aliases: tuple[Identifier, ...] = ()


class Reference(Contract):
    assembly: Identifier
    fasta: Identifier
    fasta_sha256: Digest
    contigs: tuple[Contig, ...] = Field(min_length=1)

    @model_validator(mode="after")
    def _unique_aliases(self) -> Self:
        names = [name for contig in self.contigs for name in (contig.id, *contig.aliases)]
        if len(set(names)) != len(names):
            raise ValueError("Ambiguous reference contig/alias")
        return self

    def aliases(self) -> dict[str, Contig]:
        return {name: contig for contig in self.contigs for name in (contig.id, *contig.aliases)}


class AlignmentRecipe(Contract):
    version: Identifier
    parameters: tuple[str, ...]
    reference_index_sha256: Digest
    annotation_sha256: Digest | None
    junction_specimens: tuple[Identifier, ...]


class Library(Contract):
    sample_id: Identifier
    specimen_id: Identifier
    library_id: Identifier
    role: Literal["discovery", "held_out"]
    bam: Identifier
    bam_sha256: Digest
    index: Identifier
    index_sha256: Digest
    aligner: Identifier
    alignment_provenance: Identifier
    alignment_recipe: AlignmentRecipe | None = None


class Annotation(Contract):
    path: Identifier
    sha256: Digest
    release: Identifier
    assembly: Identifier


class Policy(Contract):
    strand: Literal["unstranded", "xs"]
    unique_mapping: Literal["nh1"]
    min_mapq: Annotated[int, Field(ge=0, le=254)]
    min_anchor: Positive
    min_observations: Positive
    min_specimens: Positive

    def identity(self) -> str:
        return canonical_hash(["idiffir-discovery-policy-v1", self.model_dump(mode="json")])


class DiscoveryPlan(Contract):
    schema_version: Literal["1.0.0"]
    mode: Literal["descriptive", "inductive"] = "descriptive"
    reference: Reference
    annotation: Annotation | None = None
    policy: Policy
    samples: tuple[Library, ...] = Field(min_length=1)

    def discovery_samples(self) -> tuple[Library, ...]:
        return tuple(
            sorted((s for s in self.samples if s.role == "discovery"), key=lambda s: s.sample_id)
        )

    @model_validator(mode="after")
    def _validate_design(self) -> Self:
        if self.annotation and self.annotation.assembly != self.reference.assembly:
            raise ValueError("Annotation assembly mismatch")
        for attr in ("sample_id", "library_id", "bam_sha256"):
            values = [getattr(s, attr) for s in self.samples]
            if len(set(values)) != len(values):
                raise ValueError(f"Duplicate {attr} in samples")
        chosen = self.discovery_samples()
        specimens = {s.specimen_id for s in chosen}
        withheld = {s.specimen_id for s in self.samples if s.role == "held_out"}
        if not chosen or specimens & withheld:
            raise ValueError("Require discovery samples disjoint from held-out specimens")
        for sample in chosen:
            recipe = sample.alignment_recipe
            if self.mode == "inductive" and (
                recipe is None or not set(recipe.junction_specimens) <= specimens
            ):
                raise ValueError(
                    "Unverified upstream junction contributors for inductive discovery"
                )
        return self


def canonical_hash(value: object) -> str:
    data = json.dumps(
        value, ensure_ascii=False, separators=(",", ":"), sort_keys=True, allow_nan=False
    ).encode("utf-8")
    return hashlib.sha256(data).hexdigest()


def event_keys(assembly: str, contig: Contig, start: int, end: int, strand: str) -> tuple[str, str]:
    locus = [assembly, contig.id, contig.sha256, start, end]
    return (
        canonical_hash(["idiffir-intron-v1", *locus, strand]),
        canonical_hash(["idiffir-intron-family-v1", *locus]),
    )


def verified_input(root: Path, name: str, expected: str) -> Path:
    path = root / name
    if compute_file_sha256(path) != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return path
