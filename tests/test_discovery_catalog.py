"""Synthetic coordinate truth for frozen short-read candidates and provenance."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pysam
import pytest
from hypothesis import given
from hypothesis import strategies as st
from pydantic import ValidationError

from iDiffIR.discovery import build_catalog
from iDiffIR.discovery_catalog import read_catalog
from iDiffIR.discovery_scan import skips


def digest(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def bam(root: Path, name: str, rows: list[tuple[int, str]]) -> dict[str, Any]:
    path = root / (name + ".bam")
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chrToy", "LN": 300}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as stream:
        for i, (pos, cigar) in enumerate(sorted(rows)):
            read = pysam.AlignedSegment(stream.header)
            read.query_name = f"{name}-{i}"
            read.reference_id = 0
            read.reference_start = pos
            read.cigarstring = cigar
            read.mapping_quality = 60
            read.set_tag("NH", 1)
            read.set_tag("XS", "+", "A")
            stream.write(read)
    pysam.index(str(path))
    index = Path(str(path) + ".bai")
    return dict(
        sample_id=name,
        library_id=name,
        specimen_id=name,
        role="discovery",
        bam=path.name,
        bam_sha256=digest(path.read_bytes()),
        index=index.name,
        index_sha256=digest(index.read_bytes()),
        aligner="fixture",
        alignment_provenance="independent synthetic CIGAR truth",
    )


def plan(root: Path, rows: list[tuple[int, str]]) -> dict[str, Any]:
    fa = root / "ref.fa"
    fa.write_text(">toy\n" + "A" * 300 + "\n")
    return {
        "schema_version": "1.0.0",
        "reference": {
            "assembly": "fixture:toy-v1",
            "fasta": fa.name,
            "fasta_sha256": digest(fa.read_bytes()),
            "contigs": [
                {"id": "toy", "length": 300, "sha256": digest(b"A" * 300), "aliases": ["chrToy"]}
            ],
        },
        "policy": {
            "strand": "unstranded",
            "min_mapq": 20,
            "unique_mapping": "nh1",
            "min_observations": 1,
            "min_specimens": 1,
            "min_anchor": 8,
        },
        "samples": [bam(root, "sample", rows)],
    }


def request(root: Path, data: dict[str, Any]) -> Path:
    path = root / "request.json"
    path.write_text(json.dumps(data))
    return path


def annotate(root: Path, data: dict[str, Any], body: str, suffix: str = "gff3") -> None:
    path = root / ("release." + suffix)
    path.write_text(body)
    data["annotation"] = dict(
        path=path.name,
        sha256=digest(path.read_bytes()),
        release="toy-v1",
        assembly=data["reference"]["assembly"],
    )


def test_exact_excised_locus_and_bilateral_anchors(tmp_path: Path) -> None:
    data = plan(
        tmp_path,
        [
            (92, "8M20N8M"),
            (99, "1M20N10M"),
            (90, "10M20N1M"),
            (90, "10M20D10M"),
            (100, "20M"),
            (30, "5M5N5M"),
        ],
    )
    output = tmp_path / "output"
    initial = build_catalog(request(tmp_path, data), output)
    manifest, tables = read_catalog(output)
    assert initial == manifest
    assert manifest.bam_contig_names == {"sample": {"toy": "chrToy"}}
    assert manifest.scanned_contigs == {"sample": {"toy": "name_and_length"}}
    (event,) = tables["events"].to_dicts()
    assert (event["contig"], event["start0"], event["end0"], event["strand"]) == (
        "toy",
        100,
        120,
        ".",
    )
    assert event["event_id"] == "3dbfee2e656bba9c5112f63ccc5ca93d839b9b987087c75db61216a2bf28c17a"
    assert event["annotation_match"] == "not_assessed"
    assert tables["support"].select("raw", "passing", "short_anchor").sort("raw").rows() == [
        (1, 0, 1),
        (3, 1, 2),
    ]
    assert tables["audit"]["selection"].sort().to_list() == [
        "admitted",
        "insufficient_observations",
    ]
    assert manifest.record_audit == {"sample": {"eligible": 6}}
    with pytest.raises(FileExistsError):
        build_catalog(request(tmp_path, data), output)


@given(st.integers(0, 10000), st.integers(1, 100), st.integers(1, 500), st.integers(1, 100))
def test_coordinate_projection(start: int, left: int, gap: int, right: int) -> None:
    cigar = [(4, 2), (0, left), (3, gap), (7, right), (8, 2), (1, 1), (3, 3), (0, 5)]
    assert list(skips(start, cigar)) == [
        (start + left, start + left + gap, min(left, right + 2)),
        (start + left + gap + right + 2, start + left + gap + right + 5, 0),
    ]
    assert list(skips(start, [(0, left), (2, gap), (0, right)])) == []


def gff(kind: str, attrs: str, parent: str = "T") -> str:
    return (
        f"##gff-version 3\nchrToy\ts\t{kind}\t81\t140\t.\t+\t.\t{attrs}\n"
        f"chrToy\ts\texon\t81\t100\t.\t+\t.\tParent={parent}\n"
        f"chrToy\ts\texon\t121\t140\t.\t+\t.\tParent={parent}\n"
    )


@pytest.mark.parametrize(
    ("kind", "attrs", "links"),
    [
        ("mRNA", "ID=T;Name=Display", [(None, "T")]),
        ("gene", "ID=T", []),
        ("mRNA", "Name=T", []),
    ],
)
def test_only_source_supported_memberships(
    tmp_path: Path, kind: str, attrs: str, links: list[tuple[str | None, str]]
) -> None:
    data = plan(tmp_path, [])
    annotate(tmp_path, data, gff(kind, attrs))
    output = tmp_path / "catalog"
    build_catalog(request(tmp_path, data), output)
    meta, frames = read_catalog(output)
    assert meta.annotation_contigs == {"chrToy": "toy"}
    assert frames["associations"].select("gene_id", "transcript_id").rows() == links
    assert frames["events"].height == len(links)
    if not links:
        assert meta.annotation_audit == {"exon_without_transcript": 2}


def test_gtf_explicit_transcript_and_strand_resolution(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M")])
    attrs = 'gene_id "G"; transcript_id "T";'
    body = (
        "\n".join(f"toy\ts\texon\t{a}\t{b}\t.\t-\t.\t{attrs}" for a, b in [(81, 100), (121, 140)])
        + "\n"
    )
    annotate(tmp_path, data, body, "gtf")
    data["policy"]["strand"] = "xs"
    build_catalog(request(tmp_path, data), tmp_path / "out")
    _, frames = read_catalog(tmp_path / "out")
    assert frames["events"].select(
        "strand", "annotated", "alignment_discovered", "annotation_match"
    ).sort("strand").rows() == [("+", False, True, "coordinate_only"), ("-", True, False, "exact")]
    assert frames["associations"].select("gene_id", "transcript_id").rows() == [("G", "T")]


def test_specimen_independence_and_frozen_population(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M")])
    second = bam(tmp_path, "second", [(92, "8M20N8M")])
    second["specimen_id"] = "sample"
    data["samples"].append(second)
    data["policy"]["min_specimens"] = 2
    build_catalog(request(tmp_path, data), tmp_path / "both")
    _, tables = read_catalog(tmp_path / "both")
    assert tables["events"].is_empty()
    assert tables["audit"].select("passing", "supporting_specimens", "selection").row(0) == (
        2,
        1,
        "insufficient_specimens",
    )
    second["specimen_id"] = "second"
    expected = build_catalog(request(tmp_path, data), tmp_path / "separate")
    assert expected.tables["events"].rows == 1
    held = {
        **second,
        "sample_id": "held",
        "library_id": "held",
        "specimen_id": "held",
        "role": "held_out",
        "bam": "absent.bam",
        "index": "absent.bai",
        "bam_sha256": "a" * 64,
    }
    data["samples"] = [held, *reversed(data["samples"])]
    actual = build_catalog(request(tmp_path, data), tmp_path / "held")
    assert actual == expected
    held["specimen_id"] = "sample"
    with pytest.raises(ValidationError, match="disjoint"):
        build_catalog(request(tmp_path, data), tmp_path / "leaked")


@pytest.mark.parametrize(
    "change",
    [
        lambda m: m["inputs"]["policy"].update(strand="xs"),
        lambda m: m["record_audit"]["sample"].update(eligible=0),
        lambda m: m["record_audit"]["sample"].update(invalid_xs=1),
        lambda m: m["record_audit"]["sample"].update(fiction=1),
        lambda m: m["annotation_audit"].update(fiction=1),
        lambda m: m["bam_contig_names"]["sample"].update(toy="wrong"),
    ],
)
def test_resealed_inconsistent_evidence(
    tmp_path: Path, change: Callable[[dict[str, Any]], None]
) -> None:
    data = plan(tmp_path, [(92, "8M20N8M")])
    output = tmp_path / "out"
    build_catalog(request(tmp_path, data), output)
    path = output / "manifest.json"
    m = json.loads(path.read_bytes())
    change(m)
    m["policy_id"] = digest(
        json.dumps(
            ["idiffir-discovery-policy-v1", m["inputs"]["policy"]],
            sort_keys=True,
            separators=(",", ":"),
        ).encode()
    )
    payload = {k: v for k, v in m.items() if k not in {"tables", "catalog_id"}}
    payload["tables"] = {k: r["logical_sha256"] for k, r in m["tables"].items()}
    m["catalog_id"] = digest(
        json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()
    )
    path.write_text(json.dumps(m))
    with pytest.raises(ValueError):
        read_catalog(output)


def test_annotation_receipt_required_for_link(tmp_path: Path) -> None:
    data = plan(tmp_path, [])
    annotate(tmp_path, data, gff("mRNA", "ID=T"))
    out = tmp_path / "result"
    meta = build_catalog(request(tmp_path, data), out)
    from iDiffIR.discovery_catalog import catalog_identity

    changed = meta.model_copy(update={"annotation_contigs": {}})
    sealed = changed.model_copy(update={"catalog_id": catalog_identity(changed)})
    (out / "manifest.json").write_text(sealed.model_dump_json())
    with pytest.raises(ValueError, match="association"):
        read_catalog(out)


@pytest.mark.parametrize(
    ("flag", "mapq", "tags", "result"),
    [
        (4, 60, [], "unmapped"),
        (256, 60, [], "secondary"),
        (2048, 60, [], "supplementary"),
        (1024, 60, [], "duplicate"),
        (512, 60, [], "qc_failed"),
        (0, 255, [], "mapping_quality"),
        (0, 1, [], "mapping_quality"),
        (0, 60, [], "unverified_unique"),
        (0, 60, [("NH", 2, "i")], "unverified_unique"),
        (0, 60, [("NH", "1", "Z")], "unverified_unique"),
        (0, 60, [("NH", 1, "i"), ("NH", 1, "i")], "unverified_unique"),
        (0, 60, [("NH", 1, "i")], "invalid_xs"),
        (0, 60, [("NH", 1, "i"), ("XS", "+", "Z")], "invalid_xs"),
        (0, 60, [("NH", 1, "i"), ("XS", "+", "A"), ("XS", "-", "A")], "invalid_xs"),
        (0, 60, [("NH", 1, "i"), ("XS", "-", "A")], "eligible"),
    ],
)
def test_strand_and_uniqueness_contract(
    flag: int, mapq: int, tags: list[tuple[str, int | str, str]], result: str
) -> None:
    from iDiffIR.discovery_contract import Policy
    from iDiffIR.discovery_scan import eligibility

    read = pysam.AlignedSegment()
    read.flag = flag
    read.mapping_quality = mapq
    read.set_tags(tags)
    policy = Policy(
        strand="xs",
        unique_mapping="nh1",
        min_mapq=10,
        min_anchor=8,
        min_observations=1,
        min_specimens=1,
    )
    assert eligibility(read, policy) == (result, "-" if result == "eligible" else ".")


def test_inductive_alignment_history_and_failed_write(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M")])
    data["mode"] = "inductive"
    sample = data["samples"][0]
    out = tmp_path / "product"
    with pytest.raises(ValueError, match="upstream"):
        build_catalog(request(tmp_path, data), out)
    assert not out.exists()
    recipe = dict(
        version="v1",
        parameters=["--one-pass"],
        annotation_sha256=None,
        reference_index_sha256="0" * 64,
        junction_specimens=["held"],
    )
    sample["alignment_recipe"] = recipe
    with pytest.raises(ValueError, match="upstream"):
        build_catalog(request(tmp_path, data), out)
    recipe["junction_specimens"] = []
    sample["index_sha256"] = "2" * 64
    with pytest.raises(ValueError, match="SHA-256"):
        build_catalog(request(tmp_path, data), out)
    assert not out.exists()
    sample["index_sha256"] = digest((tmp_path / sample["index"]).read_bytes())
    assert build_catalog(request(tmp_path, data), out).inputs.mode == "inductive"


def test_annotated_masked_and_omitted_identical_reads(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M"), (32, "8M10N8M"), (180, "15M")])
    data["policy"]["strand"] = "xs"
    positive = gff("mRNA", "ID=T") + gff("mRNA", "ID=U", "U").replace("81\t", "151\t").replace(
        "140\t", "201\t"
    ).replace("100\t", "170\t").replace("121\t", "190\t")
    ids = []
    for name, body in [("omitted", None), ("masked", "##gff-version 3\n"), ("full", positive)]:
        if body:
            annotate(tmp_path, data, body)
        build_catalog(request(tmp_path, data), tmp_path / name)
        _, frames = read_catalog(tmp_path / name)
        events = {r["start0"]: r for r in frames["events"].to_dicts()}
        assert events[40]["alignment_discovered"]
        assert events[100]["annotated"] == (name == "full")
        assert (
            events[100]["annotation_match"]
            == {"full": "exact", "masked": "absent_from_release", "omitted": "not_assessed"}[name]
        )
        assert (170 in events) == (name == "full")
        if name == "full":
            assert not events[170]["alignment_discovered"]
        ids.append(events[100]["event_id"])
    assert len(set(ids)) == 1


def test_hash_correct_index_must_retrieve_sequential_mapped_records(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M")])
    empty = bam(tmp_path, "empty", [])
    library = data["samples"][0]
    library.update(index=empty["index"], index_sha256=empty["index_sha256"])
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="BAM/index record mismatch"):
        build_catalog(request(tmp_path, data), out)
    assert not out.exists()


def test_unmapped_records_and_genuine_partial_contigs(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M")])
    sample = data["samples"][0]
    original = tmp_path / sample["bam"]
    mixed = tmp_path / "mixed.bam"
    with (
        pysam.AlignmentFile(str(original), "rb") as src,
        pysam.AlignmentFile(str(mixed), "wb", template=src) as dest,
    ):
        dest.write(next(src))
        for ref_id, position in [(0, 250), (-1, -1)]:
            read = pysam.AlignedSegment(dest.header)
            read.query_name = "unmapped"
            read.flag = 4
            read.reference_id = ref_id
            read.reference_start = position
            dest.write(read)
    pysam.index(str(mixed))
    bai = Path(str(mixed) + ".bai")
    sample.update(
        bam=mixed.name,
        bam_sha256=digest(mixed.read_bytes()),
        index=bai.name,
        index_sha256=digest(bai.read_bytes()),
    )
    ref = data["reference"]
    fasta = tmp_path / ref["fasta"]
    with fasta.open("a") as dst:
        dst.write(">absent\n" + "C" * 300 + "\n")
    ref["fasta_sha256"] = digest(fasta.read_bytes())
    ref["contigs"].append({"id": "absent", "length": 300, "sha256": digest(b"C" * 300)})
    annotate(tmp_path, data, gff("mRNA", "ID=T").replace("chrToy", "absent"))
    out = tmp_path / "result"
    meta = build_catalog(request(tmp_path, data), out)
    assert meta.record_audit["sample"] == {"eligible": 1, "unmapped": 2}
    assert meta.scanned_contigs["sample"] == {"toy": "name_and_length"}
    _, frames = read_catalog(out)
    assert frames["events"].select("contig", "alignment_discovered", "annotated").sort(
        "contig"
    ).rows() == [("absent", False, True), ("toy", True, False)]


def test_reference_and_membership_conflicts_fail_atomically(tmp_path: Path) -> None:
    data = plan(tmp_path, [])
    ref = data["reference"]
    ref["contigs"][0]["aliases"].append("toy")
    out = tmp_path / "result"
    with pytest.raises(ValueError, match="Ambiguous"):
        build_catalog(request(tmp_path, data), out)
    ref["contigs"][0]["aliases"].pop()
    annotate(tmp_path, data, gff("mRNA", "ID=T"))
    data["annotation"]["assembly"] = "wrong"
    with pytest.raises(ValueError, match="assembly"):
        build_catalog(request(tmp_path, data), out)
    annotate(tmp_path, data, gff("mRNA", "ID=T").replace("140\t", "301\t"))
    with pytest.raises(ValueError, match="extent"):
        build_catalog(request(tmp_path, data), out)
    assert not out.exists()


def test_exact_id_sensitivity_and_duplicate_exons(tmp_path: Path) -> None:
    data = plan(tmp_path, [(92, "8M20N8M"), (93, "8M20N8M")])
    s = gff("mRNA", "ID=T")
    annotate(tmp_path, data, s + s.splitlines()[-1] + "\n")
    output = tmp_path / "first"
    build_catalog(request(tmp_path, data), output)
    _, frames = read_catalog(output)
    events = frames["events"].sort(["start0", "strand"])
    assert len(set(events["event_id"])) == 3
    assert len(set(events["family_id"])) == 2
    assert frames["associations"].height == 1
    ref = data["reference"]
    fasta = tmp_path / ref["fasta"]
    fasta.write_text(">toy\n" + "C" * 300 + "\n")
    ref["fasta_sha256"] = digest(fasta.read_bytes())
    ref["contigs"][0]["sha256"] = digest(b"C" * 300)
    new = tmp_path / "replacement"
    build_catalog(request(tmp_path, data), new)
    _, changed = read_catalog(new)
    assert set(changed["events"]["event_id"]).isdisjoint(events["event_id"])


def test_eligible_record_budget_across_strands_and_overlapping_skips(tmp_path: Path) -> None:
    from iDiffIR.discovery_catalog import catalog_identity

    # First record supplies two distinct skips. The other two supply overlapping
    # intervals, one on the same strand and one on the opposite strand.
    data = plan(tmp_path, [(92, "8M20N8M10N8M"), (92, "8M20N8M"), (93, "8M20N8M")])
    data["policy"]["strand"] = "xs"
    sample = data["samples"][0]
    mixed = tmp_path / "mixed.bam"
    with (
        pysam.AlignmentFile(str(tmp_path / sample["bam"]), "rb") as src,
        pysam.AlignmentFile(str(mixed), "wb", template=src) as out,
    ):
        for read in src:
            if read.cigarstring == "8M20N8M" and read.reference_start == 92:
                read.set_tag("XS", "-", "A")
            out.write(read)
    pysam.index(str(mixed))
    bai = Path(str(mixed) + ".bai")
    sample.update(
        bam=mixed.name,
        bam_sha256=digest(mixed.read_bytes()),
        index=bai.name,
        index_sha256=digest(bai.read_bytes()),
    )
    product = tmp_path / "catalog"
    meta = build_catalog(request(tmp_path, data), product)
    _, frames = read_catalog(product)
    assert meta.record_audit == {"sample": {"eligible": 3}}
    assert frames["support"]["raw"].sum() == 4
    assert frames["events"].select("start0", "end0", "strand").sort(
        ["start0", "strand"]
    ).rows() == [(100, 120, "+"), (100, 120, "-"), (101, 121, "+"), (128, 138, "+")]
    for impossible in (1, 2):
        changed = meta.model_copy(update={"record_audit": {"sample": {"eligible": impossible}}})
        sealed = changed.model_copy(update={"catalog_id": catalog_identity(changed)})
        (product / "manifest.json").write_text(sealed.model_dump_json())
        with pytest.raises(ValueError, match="Joint locus"):
            read_catalog(product)


@pytest.mark.parametrize(
    ("body", "compressed"),
    [
        ("", False),
        ("##gff-version 3\n", False),
        ("# header only\n##sequence-region chrToy 1 300\n", True),
        ("##gff-version 3\n##FASTA\n>chrToy\nAAAA\n", True),
    ],
)
def test_featureless_annotation_closes_resources(
    tmp_path: Path, body: str, compressed: bool
) -> None:
    import gc
    import gzip
    import warnings

    data = plan(tmp_path, [(92, "8M20N8M")])
    annotate(tmp_path, data, body)
    if compressed:
        gz = tmp_path / "release.gff3.gz"
        gz.write_bytes(gzip.compress(body.encode(), mtime=0))
        data["annotation"].update(path=gz.name, sha256=digest(gz.read_bytes()))
    gc.collect()
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always", ResourceWarning)
        output = tmp_path / "out"
        build_catalog(request(tmp_path, data), output)
        meta, frames = read_catalog(output)
        gc.collect()
    assert [str(w.message) for w in recorded if issubclass(w.category, ResourceWarning)] == []
    assert meta.annotation_contigs == {}
    assert frames["events"]["annotation_match"].to_list() == ["absent_from_release"]


@pytest.mark.parametrize("suffix", ["gff3", "gtf"])
def test_compressed_annotation_features_and_invalid_coordinates(
    tmp_path: Path, suffix: str
) -> None:
    import gzip

    data = plan(tmp_path, [])
    attrs = 'gene_id "G"; transcript_id "T";'
    text = (
        gff("mRNA", "ID=T")
        if suffix == "gff3"
        else "\n".join(
            f"chrToy\ts\texon\t{a}\t{b}\t.\t+\t.\t{attrs}" for a, b in [(81, 100), (121, 140)]
        )
        + "\n"
    )
    path = tmp_path / ("release." + suffix + ".gz")
    for invalid in [False, True]:
        body = text.replace("\t81\t", "\t0\t") if invalid else text
        path.write_bytes(gzip.compress(body.encode(), mtime=0))
        data["annotation"] = dict(
            path=path.name,
            sha256=digest(path.read_bytes()),
            assembly="fixture:toy-v1",
            release="test",
        )
        if invalid:
            with pytest.raises(ValueError, match="coordinates"):
                build_catalog(request(tmp_path, data), tmp_path / "invalid")
            assert not (tmp_path / "invalid").exists()
        else:
            out = tmp_path / "valid"
            build_catalog(request(tmp_path, data), out)
            _, frames = read_catalog(out)
            assert frames["events"].select("start0", "end0").rows() == [(100, 120)]
