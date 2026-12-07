"""R5 red-green regression controls for R4-F01 through R4-F04 (#63, IDIR-D-008)."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

import polars as pl
import pysam
import pytest

from iDiffIR.annotation import compute_file_sha256, load_annotations
from iDiffIR.BamfileIO import validate_bam_inputs
from iDiffIR.config import EventType, IDiffIRRunConfig, MultipleTestMethod
from iDiffIR.IntronModel import makeModels
from iDiffIR.results import load_result_bundle, write_result_artifacts
from iDiffIR.splice_core.events import detect_intron_retention
from iDiffIR.splice_core.filtering import (
    SequenceSiteLabel,
    SpliceSiteSvmModel,
    SpliceSiteType,
    TrainableSequenceRecord,
)
from iDiffIR.splice_core.graph import build_splice_graph
from iDiffIR.Stat import computeIRStatistics
from scripts.get_gene_expression import compute_gene_expression_table
from scripts.get_intron_expression import compute_intron_expression_table
from scripts.getDepths import extract_bam_depths
from tests.helpers.idiffir_fixture_builder import build_fixture

ROOT = Path(__file__).resolve().parents[1]


def _write_indexed_bam(
    path: Path,
    sq_entries: list[dict[str, Any]],
    reads: list[tuple[str, int, list[tuple[int, int]]]],
) -> Path:
    header: dict[str, Any] = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq_entries}
    unsorted = path.with_suffix(".unsorted.bam")
    name_to_tid = {str(entry["SN"]): idx for idx, entry in enumerate(sq_entries)}
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for idx, (chrom, start0, cigar) in enumerate(reads):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"r_{idx}"
            seq_len = sum(length for op, length in cigar if op in {0, 1, 4, 7, 8})
            seg.query_sequence = "A" * max(1, seq_len)
            seg.flag = 0
            seg.reference_id = name_to_tid[chrom]
            seg.reference_start = start0
            seg.mapping_quality = 60
            seg.cigartuples = cigar
            seg.query_qualities = pysam.qualitystring_to_array("I" * max(1, seq_len))
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def _bundle_hashes(artifact_dir: Path) -> dict[str, str]:
    names = (
        "events.parquet",
        "exons.parquet",
        "coverage.parquet",
        "junctions.parquet",
        "manifest.json",
    )
    return {name: compute_file_sha256(artifact_dir / name) for name in names}


def _rewrite_events_and_rehash(
    artifact_dir: Path,
    mutate_fn: Callable[[pl.DataFrame], pl.DataFrame],
) -> Path:
    manifest_path = artifact_dir / "manifest.json"
    events_path = artifact_dir / "events.parquet"
    frame = pl.read_parquet(events_path)
    mutated = mutate_fn(frame)
    mutated.write_parquet(events_path)
    manifest_data = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_data["events_table"]["sha256"] = compute_file_sha256(events_path)
    manifest_data["events_table"]["row_count"] = mutated.height
    manifest_path.write_text(json.dumps(manifest_data, indent=2) + "\n", encoding="utf-8")
    return manifest_path


def _build_valid_ir_bundle(
    work_dir: Path,
    *,
    strand: str = "+",
    gene_id: str = "gene1",
) -> tuple[Path, IDiffIRRunConfig, Any, Any, list[Any]]:
    work_dir.mkdir(parents=True, exist_ok=True)
    gene2_id = f"{gene_id}_b"
    gff = work_dir / f"{gene_id}.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                f"chr1\tsrc\tgene\t1\t300\t.\t{strand}\t.\tID={gene_id};Name={gene_id}",
                f"chr1\tsrc\tmRNA\t1\t300\t.\t{strand}\t.\tID=T1;Parent={gene_id}",
                f"chr1\tsrc\texon\t1\t100\t.\t{strand}\t.\tID=E1;Parent=T1",
                f"chr1\tsrc\texon\t201\t300\t.\t{strand}\t.\tID=E2;Parent=T1",
                f"chr1\tsrc\tgene\t401\t700\t.\t{strand}\t.\tID={gene2_id};Name={gene2_id}",
                f"chr1\tsrc\tmRNA\t401\t700\t.\t{strand}\t.\tID=T2;Parent={gene2_id}",
                f"chr1\tsrc\texon\t401\t500\t.\t{strand}\t.\tID=E3;Parent=T2",
                f"chr1\tsrc\texon\t601\t700\t.\t{strand}\t.\tID=E4;Parent=T2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    f1_reads = (
        [
            ("chr1", 0, [(0, 100)]),
            ("chr1", 200, [(0, 100)]),
            ("chr1", 80, [(0, 20), (3, 100), (0, 20)]),
        ]
        * 8
        + [("chr1", 90, [(0, 120)])] * 8
        + [
            ("chr1", 400, [(0, 100)]),
            ("chr1", 600, [(0, 100)]),
            ("chr1", 480, [(0, 20), (3, 100), (0, 20)]),
        ]
        * 8
        + [("chr1", 490, [(0, 120)])] * 2
    )
    f2_reads = (
        [
            ("chr1", 0, [(0, 100)]),
            ("chr1", 200, [(0, 100)]),
            ("chr1", 80, [(0, 20), (3, 100), (0, 20)]),
        ]
        * 8
        + [("chr1", 90, [(0, 120)])] * 2
        + [
            ("chr1", 400, [(0, 100)]),
            ("chr1", 600, [(0, 100)]),
            ("chr1", 480, [(0, 20), (3, 100), (0, 20)]),
        ]
        * 8
        + [("chr1", 490, [(0, 120)])] * 8
    )
    sq = [{"SN": "chr1", "LN": 800}]
    f1_bam = _write_indexed_bam(work_dir / "f1.bam", sq, f1_reads)
    f2_bam = _write_indexed_bam(work_dir / "f2.bam", sq, f2_reads)

    config = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(f1_bam,),
        factor2bamfiles=(f2_bam,),
        outdir=work_dir / "out",
        factorlabels=("Mut", "WT"),
        krange=(2, 4),
        coverage=0.5,
        dexp_thresh=10.0,
        procs=1,
        fdrlevel=0.05,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="synth_r5",
    )
    preflight = validate_bam_inputs(config.factor1bamfiles, config.factor2bamfiles)
    catalog = load_annotations(gff)
    gene_records = makeModels(catalog, None, exonic=False, procs=1)
    computeIRStatistics(
        gene_records,
        config.to_namespace(),
        preflight.valid_chroms,
        preflight.factor1_norm_factors,
        preflight.factor2_norm_factors,
    )
    artifact_dir = work_dir / "out" / "artifacts"
    manifest_path = write_result_artifacts(
        catalog=catalog,
        gene_records=gene_records,
        config=config,
        preflight=preflight,
        artifact_dir=artifact_dir,
    )
    return manifest_path, config, catalog, preflight, gene_records


# ============================================================================
# R4-F01: Unchecked scientific output destinations (CLI + retained writers)
# ============================================================================


def test_r4_f01_cli_rejects_symlinks_for_gene_clusters_all_introns_and_all_ses(
    tmp_path: Path,
) -> None:
    """Actual idiffir CLI must reject symlink geneClusters.txt, allIntrons.txt, and allSEs.txt."""
    fixture = build_fixture(tmp_path / "ir_fixture")
    sentinel_text = "BENIGN_SENTINEL_MUST_NOT_CHANGE\n"

    # 1. Symlink geneClusters.txt via actual IR CLI
    sentinel_clusters = tmp_path / "sentinel_clusters.txt"
    sentinel_clusters.write_text(sentinel_text, encoding="utf-8")
    out_clusters = tmp_path / "out_clusters"
    (out_clusters / "lists").mkdir(parents=True)
    (out_clusters / "lists" / "geneClusters.txt").symlink_to(sentinel_clusters)

    cp_clusters = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_clusters),
            "-m",
            "BH",
            str(fixture.gff3),
            str(fixture.factor1_bam),
            str(fixture.factor2_bam),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_clusters.returncode != 0, "CLI succeeded despite symlink geneClusters.txt"
    assert sentinel_clusters.read_text(encoding="utf-8") == sentinel_text

    # 2. Symlink allIntrons.txt via actual IR CLI
    sentinel_introns = tmp_path / "sentinel_introns.txt"
    sentinel_introns.write_text(sentinel_text, encoding="utf-8")
    out_introns = tmp_path / "out_introns"
    (out_introns / "lists").mkdir(parents=True)
    (out_introns / "lists" / "allIntrons.txt").symlink_to(sentinel_introns)

    cp_introns = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(out_introns),
            "-m",
            "BH",
            str(fixture.gff3),
            str(fixture.factor1_bam),
            str(fixture.factor2_bam),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_introns.returncode != 0, "CLI succeeded despite symlink allIntrons.txt"
    assert sentinel_introns.read_text(encoding="utf-8") == sentinel_text

    # 3. Symlink allSEs.txt via actual SE CLI (-e SE)
    se_gff = tmp_path / "se.gff3"
    se_gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=GSE1;Name=GSE1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T1;Parent=GSE1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E3;Parent=T1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T2;Parent=GSE1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E4;Parent=T2",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E5;Parent=T2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sq = [{"SN": "chr1", "LN": 600}]
    se_f1 = _write_indexed_bam(
        tmp_path / "se_f1.bam",
        sq,
        [("chr1", 0, [(0, 100)]), ("chr1", 200, [(0, 100)]), ("chr1", 400, [(0, 100)])] * 6,
    )
    se_f2 = _write_indexed_bam(
        tmp_path / "se_f2.bam",
        sq,
        [("chr1", 0, [(0, 100)]), ("chr1", 400, [(0, 100)])] * 6,
    )
    sentinel_se = tmp_path / "sentinel_se.txt"
    sentinel_se.write_text(sentinel_text, encoding="utf-8")
    out_se = tmp_path / "out_se"
    (out_se / "lists").mkdir(parents=True)
    (out_se / "lists" / "allSEs.txt").symlink_to(sentinel_se)

    cp_se = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-e",
            "SE",
            "-o",
            str(out_se),
            "-m",
            "BH",
            str(se_gff),
            str(se_f1),
            str(se_f2),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_se.returncode != 0, "SE CLI succeeded despite symlink allSEs.txt"
    assert sentinel_se.read_text(encoding="utf-8") == sentinel_text

    # 4. Symlink outdir itself rejected by CLI, and ordinary file overwrite still works
    real_ext_dir = tmp_path / "external_dir"
    real_ext_dir.mkdir()
    symlink_outdir = tmp_path / "symlink_outdir"
    symlink_outdir.symlink_to(real_ext_dir)
    cp_dir_sym = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(symlink_outdir),
            "-m",
            "BH",
            str(fixture.gff3),
            str(fixture.factor1_bam),
            str(fixture.factor2_bam),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_dir_sym.returncode != 0
    assert list(real_ext_dir.iterdir()) == []

    # 5. Classifier model save & getDepths symlink directory rejection
    records = [
        TrainableSequenceRecord(
            sequence="ACGTACGT" + "GT" + "ACGTACGTACGTACG", label=SequenceSiteLabel.POSITIVE
        ),
        TrainableSequenceRecord(
            sequence="ACGTACGT" + "GT" + "ACGTACGTACGTACA", label=SequenceSiteLabel.POSITIVE
        ),
        TrainableSequenceRecord(
            sequence="TTTTTTTT" + "GT" + "TTTTTTTTTTTTTTT", label=SequenceSiteLabel.NEGATIVE
        ),
        TrainableSequenceRecord(
            sequence="CCCCCCCC" + "GT" + "CCCCCCCCCCCCCCC", label=SequenceSiteLabel.NEGATIVE
        ),
    ]
    model = SpliceSiteSvmModel.train(records, site_type=SpliceSiteType.DONOR, dimer="GT")
    art_sentinel = tmp_path / "art_sentinel.bin"
    art_sentinel.write_bytes(b"KEEP_ME")
    art_link = tmp_path / "model.skops"
    art_link.symlink_to(art_sentinel)
    with pytest.raises(ValueError, match="symlink"):
        model.save(artifact_path=art_link, metadata_path=tmp_path / "model.metadata.json")
    assert art_sentinel.read_bytes() == b"KEEP_ME"

    depths_ext = tmp_path / "depths_ext"
    depths_ext.mkdir()
    depths_link = tmp_path / "depths_link"
    depths_link.symlink_to(depths_ext)
    with pytest.raises(ValueError, match="symlink"):
        extract_bam_depths(fixture.factor1_bam, depths_link)
    assert list(depths_ext.iterdir()) == []

    # 6. Authorized ordinary file overwrite succeeds via safe_write_text, while CLI
    #    enforces the R8 single-run output-directory contract (fresh/empty dirs succeed,
    #    pre-populated managed lists/ directories are rejected fail-closed).
    from iDiffIR.results import safe_write_text

    ordinary_dir = tmp_path / "ordinary_overwrite_dir"
    ordinary_dir.mkdir()
    ordinary_file = ordinary_dir / "note.txt"
    ordinary_file.write_text("old_content\n", encoding="utf-8")
    safe_write_text(ordinary_file, "new_content\n", base_dir=ordinary_dir)
    assert ordinary_file.read_text(encoding="utf-8") == "new_content\n"

    normal_out = tmp_path / "normal_out"
    normal_out.mkdir()
    cp_ok = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "idiffir.py"),
            "-o",
            str(normal_out),
            "-m",
            "BH",
            str(fixture.gff3),
            str(fixture.factor1_bam),
            str(fixture.factor2_bam),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_ok.returncode == 0, cp_ok.stderr
    assert "geneID\t" in (normal_out / "lists" / "allIntrons.txt").read_text(encoding="utf-8")


# ============================================================================
# R4-F02: Rejected results & write failures must preserve previous valid bundle
# ============================================================================


def test_r4_f02_failed_replacement_and_write_error_preserve_previous_bundle(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Validation or write failures must leave prior complete bundle intact and readable."""
    manifest_path, config, catalog, preflight, gene_records = _build_valid_ir_bundle(tmp_path)
    artifact_dir = manifest_path.parent
    initial_hashes = _bundle_hashes(artifact_dir)
    initial_bundle = load_result_bundle(manifest_path, verify_hashes=True)
    assert initial_bundle.events.height == 2

    # 1. Invalid semantic replacement (p_value = -0.2) rejected with zero mutation to prior bundle
    bad_records = makeModels(catalog, None, exonic=False, procs=1)
    computeIRStatistics(
        bad_records,
        config.to_namespace(),
        preflight.valid_chroms,
        preflight.factor1_norm_factors,
        preflight.factor2_norm_factors,
    )
    bad_records[0].IRPvals[0] = [-0.2] * len(bad_records[0].IRPvals[0])

    with pytest.raises(ValueError, match="out of \\[0.0, 1.0\\]"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=bad_records,
            config=config,
            preflight=preflight,
            artifact_dir=artifact_dir,
        )

    assert _bundle_hashes(artifact_dir) == initial_hashes
    recovered = load_result_bundle(manifest_path, verify_hashes=True)
    assert recovered.events.height == initial_bundle.events.height

    # 2. Controlled ordinary write failure mid-commit restores prior bundle completely
    real_replace = os.replace
    replace_calls = {"n": 0}

    def _flaky_replace(src: str | os.PathLike[str], dst: str | os.PathLike[str]) -> None:
        dst_path = Path(dst)
        if dst_path.parent.resolve() == artifact_dir.resolve() and not dst_path.name.startswith(
            "."
        ):
            replace_calls["n"] += 1
            if replace_calls["n"] == 3:
                raise OSError("Simulated mid-publication disk failure")
        real_replace(src, dst)

    monkeypatch.setattr("iDiffIR.results.os.replace", _flaky_replace)
    with pytest.raises(OSError, match="Simulated mid-publication disk failure"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=gene_records,
            config=config,
            preflight=preflight,
            artifact_dir=artifact_dir,
        )
    monkeypatch.undo()

    assert _bundle_hashes(artifact_dir) == initial_hashes
    recovered_after_io = load_result_bundle(manifest_path, verify_hashes=True)
    assert recovered_after_io.events.height == initial_bundle.events.height
    assert not any(p.name.startswith(".bundle_") for p in artifact_dir.iterdir())

    # 3. Initial publication write failure leaves no partial bundle behind
    empty_dir = tmp_path / "empty_artifacts"
    replace_calls["n"] = 0

    def _flaky_initial_replace(src: str | os.PathLike[str], dst: str | os.PathLike[str]) -> None:
        dst_path = Path(dst)
        if dst_path.parent.resolve() == empty_dir.resolve() and not dst_path.name.startswith("."):
            replace_calls["n"] += 1
            if replace_calls["n"] == 2:
                raise OSError("Simulated initial publication failure")
        real_replace(src, dst)

    monkeypatch.setattr("iDiffIR.results.os.replace", _flaky_initial_replace)
    with pytest.raises(OSError, match="Simulated initial publication failure"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=gene_records,
            config=config,
            preflight=preflight,
            artifact_dir=empty_dir,
        )
    monkeypatch.undo()
    assert list(empty_dir.iterdir()) == []

    # 4. Valid replacement succeeds cleanly under overwrite contract
    updated_config = config.model_copy(update={"reference_assembly": "synth_r5_v2"})
    new_manifest = write_result_artifacts(
        catalog=catalog,
        gene_records=gene_records,
        config=updated_config,
        preflight=preflight,
        artifact_dir=artifact_dir,
    )
    loaded_new = load_result_bundle(new_manifest, verify_hashes=True)
    assert loaded_new.manifest.reference.assembly == "synth_r5_v2"
    assert _bundle_hashes(artifact_dir)["manifest.json"] != initial_hashes["manifest.json"]


# ============================================================================
# R4-F03: Event identity, flanking coordinates, and strand agreement
# ============================================================================


def test_r4_f03_event_identity_coordinates_and_strand_invariants(tmp_path: Path) -> None:
    """Reject contradictory event_id, strand, and flanking exon bounds; accept +, -, . strands."""
    # Valid +, -, and unresolved '.' strand bundles all pass cleanly
    for label, strand in (("plus", "+"), ("minus", "-"), ("unresolved", ".")):
        m_path, _, _, _, _ = _build_valid_ir_bundle(
            tmp_path / f"valid_{label}",
            strand=strand,
            gene_id=f"g_{label}",
        )
        bundle = load_result_bundle(m_path, verify_hashes=True)
        assert bundle.events["strand"].to_list() == [strand, strand]

    # Independent single-field corruptions with recomputed exact SHA-256 hashes
    # 1. Contradictory event_id coordinates (prefix matches, span disagrees)
    m1, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_id", strand="+")
    _rewrite_events_and_rehash(
        m1.parent,
        lambda df: df.with_columns(
            pl.when(pl.col("gene_id") == "gene1")
            .then(pl.lit("gene1:IR:1-2"))
            .otherwise(pl.col("event_id"))
            .alias("event_id")
        ),
    )
    with pytest.raises(ValueError, match="Event identity"):
        load_result_bundle(m1, verify_hashes=True)

    # 2. Contradictory strand ('-' when exons declare '+')
    m2, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_strand_flip", strand="+")
    _rewrite_events_and_rehash(
        m2.parent,
        lambda df: df.with_columns(pl.lit("-").alias("strand")),
    )
    with pytest.raises(ValueError, match="strand"):
        load_result_bundle(m2, verify_hashes=True)

    # 3. Unresolved strand '.' when exons declare '+' AND '+' when exons declare '.'
    m3a, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_strand_dot", strand="+")
    _rewrite_events_and_rehash(
        m3a.parent,
        lambda df: df.with_columns(pl.lit(".").alias("strand")),
    )
    with pytest.raises(ValueError, match="strand"):
        load_result_bundle(m3a, verify_hashes=True)

    m3b, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_strand_fabricated", strand=".")
    _rewrite_events_and_rehash(
        m3b.parent,
        lambda df: df.with_columns(pl.lit("+").alias("strand")),
    )
    with pytest.raises(ValueError, match="strand"):
        load_result_bundle(m3b, verify_hashes=True)

    # 4. downstream_exon_end exceeding declared reference length (999999 > 500)
    m4, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_dn_oob", strand="+")
    _rewrite_events_and_rehash(
        m4.parent,
        lambda df: df.with_columns(pl.lit(999999, dtype=pl.Int64).alias("downstream_exon_end")),
    )
    with pytest.raises(ValueError, match="exceeds reference contig"):
        load_result_bundle(m4, verify_hashes=True)

    # 5. Flanking exon ordering violation (upstream_exon_end overlaps event_start)
    m5, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_up_order", strand="+")
    _rewrite_events_and_rehash(
        m5.parent,
        lambda df: df.with_columns(pl.lit(150, dtype=pl.Int64).alias("upstream_exon_end")),
    )
    with pytest.raises(ValueError, match="upstream_exon"):
        load_result_bundle(m5, verify_hashes=True)

    # 6. Half-null flanking exon rejected; legitimate paired-null flanking exons accepted
    m6_half, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "bad_half_null", strand="+")
    _rewrite_events_and_rehash(
        m6_half.parent,
        lambda df: df.with_columns(pl.lit(None, dtype=pl.Int64).alias("upstream_exon_end")),
    )
    with pytest.raises(ValueError, match="upstream_exon"):
        load_result_bundle(m6_half, verify_hashes=True)

    m6_null, _, _, _, _ = _build_valid_ir_bundle(tmp_path / "ok_paired_null", strand="+")
    _rewrite_events_and_rehash(
        m6_null.parent,
        lambda df: df.with_columns(
            pl.lit(None, dtype=pl.Int64).alias("upstream_exon_start"),
            pl.lit(None, dtype=pl.Int64).alias("upstream_exon_end"),
        ),
    )
    loaded_paired_null = load_result_bundle(m6_null, verify_hashes=True)
    assert loaded_paired_null.events["upstream_exon_start"].to_list() == [None, None]

    # 7. Writer-side parity: contradictory strand and OOB flanking exon rejected before publish
    m7, cfg7, cat7, pre7, recs7 = _build_valid_ir_bundle(tmp_path / "writer_check", strand="+")
    recs7[0].strand = "-"
    with pytest.raises(ValueError, match="strand"):
        write_result_artifacts(
            catalog=cat7,
            gene_records=recs7,
            config=cfg7,
            preflight=pre7,
            artifact_dir=tmp_path / "writer_check" / "bad_strand_out",
        )
    assert not (tmp_path / "writer_check" / "bad_strand_out" / "manifest.json").exists()


# ============================================================================
# R4-F04: Reference assessability across splice graph and expression CLIs
# ============================================================================


def test_r4_f04_graph_distinguishes_absent_evidence_from_measured_zero(tmp_path: Path) -> None:
    """Graph explicitly separates missing reference contigs from measured zero support."""
    gff = tmp_path / "partial.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_zero;Name=G_zero",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T_zero;Parent=G_zero",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T_zero",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T_zero",
                "chr_missing\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_miss;Name=G_miss",
                "chr_missing\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T_miss;Parent=G_miss",
                "chr_missing\tsrc\texon\t1\t100\t.\t+\t.\tID=E3;Parent=T_miss",
                "chr_missing\tsrc\texon\t201\t300\t.\t+\t.\tID=E4;Parent=T_miss",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    # BAM contains chr1 (with 0 reads in G_zero; one read far away at 400..450) and NO chr_missing
    bam_partial = _write_indexed_bam(
        tmp_path / "partial.bam",
        [{"SN": "chr1", "LN": 600}],
        [("chr1", 400, [(0, 50)])],
    )
    ctx_partial = build_splice_graph(annotation_path=gff, alignment_path=bam_partial)
    by_gene = {item.gene_id: item for item in ctx_partial.introns}

    assert by_gene["G_miss"].junction_support is None
    assert by_gene["G_miss"].retained_support is None
    assert by_gene["G_miss"].evidence_availability == "missing_reference_contig"
    assert by_gene["G_zero"].evidence_availability == "assessed"
    assert by_gene["G_zero"].junction_support == 0
    assert by_gene["G_zero"].retained_support == 0

    # Even with min_retained_support=0, unassessed introns must NOT be reported as 0-support IR
    ir_zero = detect_intron_retention(ctx_partial, min_retained_support=0, min_total_support=0)
    assert all(ev.gene_id != "G_miss" for ev in ir_zero)

    # Disjoint reference population: BAM has only chr_other
    bam_disjoint = _write_indexed_bam(
        tmp_path / "disjoint.bam",
        [{"SN": "chr_other", "LN": 600}],
        [("chr_other", 10, [(0, 50)])],
    )
    ctx_disjoint = build_splice_graph(annotation_path=gff, alignment_path=bam_disjoint)
    assert ctx_disjoint.reference_compatibility is not None
    assert ctx_disjoint.reference_compatibility.assessable_contigs == frozenset()
    assert ctx_disjoint.reference_compatibility.missing_annotation_contigs == frozenset(
        {"chr1", "chr_missing"}
    )
    assert all(
        item.evidence_availability == "missing_reference_contig"
        and item.junction_support is None
        and item.retained_support is None
        for item in ctx_disjoint.introns
    )

    # Complete reference population: BAM has both chr1 and chr_missing
    bam_complete = _write_indexed_bam(
        tmp_path / "complete.bam",
        [{"SN": "chr1", "LN": 600}, {"SN": "chr_missing", "LN": 600}],
        [("chr1", 80, [(0, 20), (3, 100), (0, 20)])],
    )
    ctx_complete = build_splice_graph(annotation_path=gff, alignment_path=bam_complete)
    assert ctx_complete.reference_compatibility is not None
    assert ctx_complete.reference_compatibility.is_complete
    comp_by_gene = {item.gene_id: item for item in ctx_complete.introns}
    assert comp_by_gene["G_zero"].junction_support == 1
    assert comp_by_gene["G_miss"].evidence_availability == "assessed"
    assert comp_by_gene["G_miss"].junction_support == 0

    # Annotation-only graph (no alignment) explicitly reports no_alignment_provided
    ctx_no_aln = build_splice_graph(annotation_path=gff, alignment_path=None)
    assert all(
        item.evidence_availability == "no_alignment_provided"
        and item.junction_support is None
        and item.retained_support is None
        for item in ctx_no_aln.introns
    )


def test_r4_f04_expression_clis_handle_partial_complete_and_disjoint_references(
    tmp_path: Path,
) -> None:
    """Both expression CLIs apply common-contig eligibility and never write partial output."""
    gff = tmp_path / "two_chroms.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_chr1;Name=G_chr1",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G_chr1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1",
                "chr2\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_chr2;Name=G_chr2",
                "chr2\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T2;Parent=G_chr2",
                "chr2\tsrc\texon\t1\t100\t.\t+\t.\tID=E3;Parent=T2",
                "chr2\tsrc\texon\t201\t300\t.\t+\t.\tID=E4;Parent=T2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    m5_c1 = hashlib.md5(b"A" * 500).hexdigest()
    m5_c2 = hashlib.md5(b"C" * 500).hexdigest()

    # Partial overlap: f1_rep1 has chr1+chr2, f1_rep2 has chr1 only, f2_rep1 has chr1+chr2
    f1_rep1 = _write_indexed_bam(
        tmp_path / "f1_rep1.bam",
        [{"SN": "chr1", "LN": 500, "M5": m5_c1}, {"SN": "chr2", "LN": 500, "M5": m5_c2}],
        [("chr1", 0, [(0, 100)]), ("chr1", 200, [(0, 100)]), ("chr2", 0, [(0, 100)])],
    )
    f1_rep2 = _write_indexed_bam(
        tmp_path / "f1_rep2.bam",
        [{"SN": "chr1", "LN": 500, "M5": m5_c1}],
        [("chr1", 0, [(0, 100)]), ("chr1", 200, [(0, 100)])],
    )
    f2_rep1 = _write_indexed_bam(
        tmp_path / "f2_rep1.bam",
        [{"SN": "chr1", "LN": 500, "M5": m5_c1}, {"SN": "chr2", "LN": 500, "M5": m5_c2}],
        [("chr1", 0, [(0, 100)]), ("chr1", 200, [(0, 100)]), ("chr2", 0, [(0, 100)])],
    )

    gene_out = tmp_path / "partial_gene_exp.tsv"
    intron_out = tmp_path / "partial_intron_exp.tsv"
    compute_gene_expression_table(gff, [f1_rep1, f1_rep2], [f2_rep1], gene_out)
    compute_intron_expression_table(gff, [f1_rep1, f1_rep2], [f2_rep1], intron_out)

    gene_rows = {
        line.split("\t")[0]: line.split("\t")
        for line in gene_out.read_text(encoding="utf-8").splitlines()[1:]
    }
    assert gene_rows["G_chr1"][-1] == "assessed"
    assert float(gene_rows["G_chr1"][1]) > 0.0
    assert gene_rows["G_chr2"][1] == "-"
    assert gene_rows["G_chr2"][2] == "-"
    assert gene_rows["G_chr2"][-1] == "missing_reference_contig"

    intron_rows = {
        line.split("\t")[0]: line.split("\t")
        for line in intron_out.read_text(encoding="utf-8").splitlines()[1:]
    }
    assert intron_rows["G_chr1"][-1] == "assessed"
    assert float(intron_rows["G_chr1"][5]) > 0.0
    assert intron_rows["G_chr2"][5] == "-"
    assert intron_rows["G_chr2"][7] == "-"
    assert intron_rows["G_chr2"][-1] == "missing_reference_contig"

    # Complete overlap: both factors have chr1 and chr2 -> both assessed
    gene_complete = tmp_path / "complete_gene_exp.tsv"
    intron_complete = tmp_path / "complete_intron_exp.tsv"
    compute_gene_expression_table(gff, [f1_rep1], [f2_rep1], gene_complete)
    compute_intron_expression_table(gff, [f1_rep1], [f2_rep1], intron_complete)
    comp_gene_rows = {
        line.split("\t")[0]: line.split("\t")
        for line in gene_complete.read_text(encoding="utf-8").splitlines()[1:]
    }
    assert comp_gene_rows["G_chr1"][-1] == "assessed"
    assert comp_gene_rows["G_chr2"][-1] == "assessed"
    assert float(comp_gene_rows["G_chr2"][1]) > 0.0

    # Disjoint BAMs (chr1 vs chr_other): rejected with ValueError and NO output file created
    bam_other = _write_indexed_bam(
        tmp_path / "other.bam",
        [{"SN": "chr_other", "LN": 500}],
        [("chr_other", 0, [(0, 100)])],
    )
    disjoint_gene_out = tmp_path / "disjoint_bams_gene.tsv"
    disjoint_intron_out = tmp_path / "disjoint_bams_intron.tsv"
    with pytest.raises(ValueError, match="No common reference chromosomes"):
        compute_gene_expression_table(gff, [f1_rep2], [bam_other], disjoint_gene_out)
    with pytest.raises(ValueError, match="No common reference chromosomes"):
        compute_intron_expression_table(gff, [f1_rep2], [bam_other], disjoint_intron_out)
    assert not disjoint_gene_out.exists()
    assert not disjoint_intron_out.exists()

    # Disjoint annotation vs common BAMs: both BAMs share chr_other; annotation has chr1+chr2
    disjoint_ann_gene = tmp_path / "disjoint_ann_gene.tsv"
    disjoint_ann_intron = tmp_path / "disjoint_ann_intron.tsv"
    compute_gene_expression_table(gff, [bam_other], [bam_other], disjoint_ann_gene)
    compute_intron_expression_table(gff, [bam_other], [bam_other], disjoint_ann_intron)
    da_rows = {
        line.split("\t")[0]: line.split("\t")
        for line in disjoint_ann_gene.read_text(encoding="utf-8").splitlines()[1:]
    }
    assert da_rows["G_chr1"][1] == "-" and da_rows["G_chr1"][-1] == "missing_reference_contig"
    assert da_rows["G_chr2"][1] == "-" and da_rows["G_chr2"][-1] == "missing_reference_contig"

    # Actual CLI invocations on partially overlapping replicates succeed with exit 0
    cli_gene_out = tmp_path / "cli_partial_gene.tsv"
    cli_intron_out = tmp_path / "cli_partial_intron.tsv"
    cp_g = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "get_gene_expression.py"),
            str(gff),
            f"{f1_rep1}:{f1_rep2}",
            str(f2_rep1),
            "-o",
            str(cli_gene_out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_g.returncode == 0, cp_g.stderr
    assert "G_chr2	-	-	-	-	missing_reference_contig" in cli_gene_out.read_text(
        encoding="utf-8"
    )
    cp_i = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "get_intron_expression.py"),
            str(gff),
            f"{f1_rep1}:{f1_rep2}",
            str(f2_rep1),
            "-o",
            str(cli_intron_out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_i.returncode == 0, cp_i.stderr
    assert (
        "G_chr2	chr2	101	200	False	-	-	-	-	missing_reference_contig"
        in (cli_intron_out.read_text(encoding="utf-8"))
    )

    # Case-sensitive exact identifier identity preserved: Chr1 != chr1
    gff_case = tmp_path / "case_only.gff3"
    gff_case.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "Chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_upper;Name=G_upper",
                "Chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=TU;Parent=G_upper",
                "Chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=EU1;Parent=TU",
                "Chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=EU2;Parent=TU",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    ctx_case = build_splice_graph(annotation_path=gff_case, alignment_path=f1_rep2)
    assert ctx_case.introns[0].evidence_availability == "missing_reference_contig"
    assert ctx_case.introns[0].junction_support is None
