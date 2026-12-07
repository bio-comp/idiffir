"""Independent expected-value fixtures and discriminating controls for R4 (R3-F01..R3-F05)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import polars as pl
import pysam
import pytest
from pydantic import ValidationError

from iDiffIR import genomespy as genomespy_mod
from iDiffIR.annotation import (
    ContigReferenceMetadata,
    ReferenceIdentity,
    ReferenceSequenceStore,
    compute_file_sha256,
    load_annotations,
    reconcile_assembly_declaration,
    reconcile_contig_dictionaries,
    write_intron_cache,
)
from iDiffIR.BamfileIO import validate_bam_inputs
from iDiffIR.genomespy import (
    build_locus_genomespy_spec,
    export_genomespy_specs_batch,
    write_locus_genomespy_spec,
)
from iDiffIR.results import (
    load_result_bundle,
    load_result_manifest,
    resolve_safe_output_path,
)
from iDiffIR.splice_core.graph import build_gene_splice_graph, build_splice_graph
from scripts.get_gene_expression import compute_gene_expression_table
from scripts.get_intron_expression import compute_intron_expression_table
from scripts.getDepths import extract_bam_depths
from tests.test_r3_scientific_identity_and_integrity import _build_two_gene_multi_contig_run


def _write_bam_with_sq(
    path: Path,
    *,
    sq_entries: list[dict[str, object]],
    reads: list[tuple[int, int, list[tuple[int, int]]]],
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6"}, "SQ": sq_entries}
    with pysam.AlignmentFile(str(raw), "wb", header=header) as handle:
        for idx, (ref_id, start_0, cigar) in enumerate(reads, start=1):
            seg = pysam.AlignedSegment(handle.header)
            seg.query_name = f"r_{idx}"
            seg.reference_id = ref_id
            seg.reference_start = start_0
            seg.cigartuples = list(cigar)
            qlen = sum(length for op, length in cigar if op == 0)
            seg.query_sequence = "A" * qlen
            seg.query_qualities = pysam.qualitystring_to_array("I" * qlen)
            seg.mapping_quality = 60
            handle.write(seg)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    raw.unlink()
    return path


# ---------------------------------------------------------------------------
# R3-F01: Reference-sequence identity contradictions (M5, AS, evidence levels)
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r3_f01_reference_m5_as_reconciliation_and_evidence_levels(tmp_path: Path) -> None:
    """Conflicting M5/AS tags fail; absent optional fields stay compatible, not verified."""
    seq_a = "ACGT" * 250  # 1000 bp
    seq_b = "TGCA" * 250  # 1000 bp
    m5_a = hashlib.md5(seq_a.encode("ascii")).hexdigest()
    m5_b = hashlib.md5(seq_b.encode("ascii")).hexdigest()
    sample_reads = [(0, 10, [(0, 50)])]

    bam_a1 = _write_bam_with_sq(
        tmp_path / "a1.bam",
        sq_entries=[{"SN": "chr1", "LN": 1000, "M5": m5_a, "AS": "TAIR10"}],
        reads=sample_reads,
    )
    bam_a2 = _write_bam_with_sq(
        tmp_path / "a2.bam",
        sq_entries=[{"SN": "chr1", "LN": 1000, "M5": m5_a.upper(), "AS": "TAIR10"}],
        reads=sample_reads,
    )
    bam_diff_m5 = _write_bam_with_sq(
        tmp_path / "diff_m5.bam",
        sq_entries=[{"SN": "chr1", "LN": 1000, "M5": m5_b, "AS": "TAIR10"}],
        reads=sample_reads,
    )
    bam_diff_as = _write_bam_with_sq(
        tmp_path / "diff_as.bam",
        sq_entries=[{"SN": "chr1", "LN": 1000, "M5": m5_a, "AS": "GRCh38"}],
        reads=sample_reads,
    )
    bam_no_opt = _write_bam_with_sq(
        tmp_path / "no_opt.bam",
        sq_entries=[{"SN": "chr1", "LN": 1000}],
        reads=sample_reads,
    )

    # Matching M5 & AS across all BAMs -> sequence_verified
    ok_verified = validate_bam_inputs([bam_a1], [bam_a2])
    assert ok_verified.identity_evidence == "sequence_verified"
    assert ok_verified.header_assembly == "TAIR10"
    assert ok_verified.contig_metadata["chr1"].md5 == m5_a

    # Negative control 1: conflicting M5 checksum on identical SN/LN
    with pytest.raises(ValueError, match="Conflicting reference sequence M5"):
        validate_bam_inputs([bam_a1], [bam_diff_m5])

    # Negative control 2: conflicting AS assembly identifier on identical SN/LN
    with pytest.raises(ValueError, match="Conflicting reference assembly AS"):
        validate_bam_inputs([bam_a1], [bam_diff_as])

    # Absent optional metadata on one BAM is NOT proof of incompatibility,
    # but downgrades evidence to name_length_compatible (never fabricating verification).
    partial = validate_bam_inputs([bam_a1], [bam_no_opt])
    assert partial.identity_evidence == "name_length_compatible"
    assert partial.header_assembly == "TAIR10"
    assert partial.contig_metadata["chr1"].md5 == m5_a

    # Absent optional metadata on both BAMs preserves None without fabricating checksums.
    untagged = validate_bam_inputs([bam_no_opt], [bam_no_opt])
    assert untagged.identity_evidence == "name_length_compatible"
    assert untagged.header_assembly is None
    assert untagged.contig_metadata["chr1"].md5 is None

    # Caller-provided assembly is explicitly marked caller_declared, never verified sequence proof;
    # contradicting BAM @SQ AS fails loudly.
    assert reconcile_assembly_declaration(caller_assembly="custom_asm", header_assembly=None) == (
        "custom_asm",
        "caller_declared",
    )
    assert reconcile_assembly_declaration(caller_assembly="unknown", header_assembly="TAIR10") == (
        "TAIR10",
        "bam_header",
    )
    with pytest.raises(ValueError, match="Conflicting reference assembly identifier"):
        reconcile_assembly_declaration(caller_assembly="GRCh38", header_assembly="TAIR10")

    # FASTA SAMv1 MD5 reconciles cleanly with matching BAM M5 and rejects mismatching BAM M5.
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chr1\n{seq_a}\n", encoding="utf-8")
    pysam.faidx(str(fasta))
    with ReferenceSequenceStore(fasta, assembly="TAIR10") as store:
        assert store.contig_md5("chr1") == m5_a
        ref_id = store.reference_identity()
        assert ref_id.identity_evidence == "sequence_verified"
        reconciled, ev_level, hdr_asm = reconcile_contig_dictionaries(
            [("fasta", store.contig_metadata()), ("bam_a1", ok_verified.contig_metadata)]
        )
        assert ev_level == "sequence_verified"
        assert hdr_asm == "TAIR10"
        assert reconciled["chr1"].md5 == m5_a
        with pytest.raises(ValueError, match="Conflicting reference sequence M5"):
            reconcile_contig_dictionaries(
                [
                    ("fasta", store.contig_metadata()),
                    (
                        "bam_diff",
                        {"chr1": ContigReferenceMetadata(length=1000, md5=m5_b, assembly="TAIR10")},
                    ),
                ]
            )

    # Cannot claim sequence_verified on ReferenceIdentity without digests.
    with pytest.raises(ValidationError, match="sequence_verified"):
        ReferenceIdentity(
            assembly="caller_only",
            assembly_source="caller_declared",
            contigs={"chr1": 1000},
            contig_metadata={"chr1": ContigReferenceMetadata(length=1000)},
            contig_length_source="bam_header",
            identity_evidence="sequence_verified",
        )


# ---------------------------------------------------------------------------
# R3-F02: Public build_splice_graph & retained expression CLIs enforce bounds
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r3_f02_public_splice_graph_and_expression_clis_reject_incompatible_inputs(
    tmp_path: Path,
) -> None:
    """Public build_splice_graph and expression CLIs reject out-of-range annotation & M5 clash."""
    # Exact R3-F02 control: annotation gene spans 1-600 while BAM chr1 length is 500
    gff = tmp_path / "oob.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t600\t.\t+\t.\tID=G_oob\n"
        "chr1\tsrc\tmRNA\t1\t600\t.\t+\t.\tID=T_oob;Parent=G_oob\n"
        "chr1\tsrc\texon\t1\t200\t.\t+\t.\tID=E1;Parent=T_oob\n"
        "chr1\tsrc\texon\t401\t600\t.\t+\t.\tID=E2;Parent=T_oob\n",
        encoding="utf-8",
    )
    bam_short = _write_bam_with_sq(
        tmp_path / "short.bam",
        sq_entries=[{"SN": "chr1", "LN": 500}],
        reads=[(0, 10, [(0, 50)])],
    )

    with pytest.raises(ValueError, match="exceed"):
        build_splice_graph(annotation_path=gff, alignment_path=bam_short)

    with pytest.raises(ValueError, match="exceed"):
        compute_gene_expression_table(gff, [bam_short], [bam_short], tmp_path / "gene.tsv")

    with pytest.raises(ValueError, match="exceed"):
        compute_intron_expression_table(gff, [bam_short], [bam_short], tmp_path / "intron.tsv")

    # Conflicting M5 digests across BAMs also rejected by expression CLIs
    gff_ok = tmp_path / "ok.gff3"
    gff_ok.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1\n"
        "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1\n",
        encoding="utf-8",
    )
    b_m5_1 = _write_bam_with_sq(
        tmp_path / "m5_1.bam",
        sq_entries=[{"SN": "chr1", "LN": 500, "M5": "a" * 32}],
        reads=[(0, 10, [(0, 50)])],
    )
    b_m5_2 = _write_bam_with_sq(
        tmp_path / "m5_2.bam",
        sq_entries=[{"SN": "chr1", "LN": 500, "M5": "b" * 32}],
        reads=[(0, 10, [(0, 50)])],
    )
    with pytest.raises(ValueError, match="Conflicting reference sequence M5"):
        compute_gene_expression_table(gff_ok, [b_m5_1], [b_m5_2], tmp_path / "gene_m5.tsv")
    with pytest.raises(ValueError, match="Conflicting reference sequence M5"):
        compute_intron_expression_table(gff_ok, [b_m5_1], [b_m5_2], tmp_path / "intron_m5.tsv")


# ---------------------------------------------------------------------------
# R3-F03: Complete scientific artifact semantics + batch GenomeSpy export
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r3_f03_artifact_semantics_reject_all_director_controls_and_batch_loads_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """All four director semantic controls fail even with recomputed valid SHA-256 checksums."""
    _gff, out_dir, manifest_path = _build_two_gene_multi_contig_run(tmp_path / "sem")
    artifact_dir = out_dir / "artifacts"
    orig_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    orig_events = pl.read_parquet(artifact_dir / "events.parquet")
    orig_cov = pl.read_parquet(artifact_dir / "coverage.parquet")
    orig_jct = pl.read_parquet(artifact_dir / "junctions.parquet")

    def _write_variant(
        name: str,
        *,
        table_key: str | None = None,
        frame: pl.DataFrame | None = None,
        manifest_overrides: dict[str, object] | None = None,
    ) -> Path:
        manifest_copy = json.loads(json.dumps(orig_manifest))
        if table_key is not None and frame is not None:
            pq_name = f"{name}.parquet"
            pq_path = artifact_dir / pq_name
            frame.write_parquet(pq_path)
            manifest_copy[table_key] = {
                "filename": pq_name,
                "sha256": compute_file_sha256(pq_path),
                "row_count": frame.height,
            }
        if manifest_overrides:
            manifest_copy.update(manifest_overrides)
        mpath = artifact_dir / f"{name}.manifest.json"
        mpath.write_text(json.dumps(manifest_copy), encoding="utf-8")
        return mpath

    # Control 1: tested events with p_value=-0.2 and adj_p_value=1.4 (valid checksum!)
    bad_probs = orig_events.with_columns(
        pl.when(pl.col("status") == "tested")
        .then(-0.2)
        .otherwise(pl.col("p_value"))
        .alias("p_value"),
        pl.when(pl.col("status") == "tested")
        .then(1.4)
        .otherwise(pl.col("adj_p_value"))
        .alias("adj_p_value"),
    )
    m_prob = _write_variant("bad_probs", table_key="events_table", frame=bad_probs)
    with pytest.raises(ValueError, match=r"out of \[0\.0, 1\.0\] domain"):
        load_result_bundle(m_prob, verify_hashes=True)

    # Control 2: duplicate junction evidence rows (valid checksum!)
    dup_jct = pl.concat([orig_jct, orig_jct.head(1)])
    m_jct = _write_variant("dup_jct", table_key="junctions_table", frame=dup_jct)
    with pytest.raises(ValueError, match="Duplicate junction evidence keys"):
        load_result_bundle(m_jct, verify_hashes=True)

    # Control 3: null depth among otherwise valid coverage rows (valid checksum!)
    null_depth_cov = (
        orig_cov.with_row_index("_row_idx")
        .with_columns(
            pl.when(pl.col("_row_idx") == 0).then(None).otherwise(pl.col("depth")).alias("depth")
        )
        .drop("_row_idx")
    )
    m_cov = _write_variant("null_depth", table_key="coverage_table", frame=null_depth_cov)
    with pytest.raises(
        ValueError, match=r"Null value\(s\) found in required column coverage\.depth"
    ):
        load_result_bundle(m_cov, verify_hashes=True)

    # Control 4: manifest coordinate_system="0-based-half-open" rejected by manifest & GenomeSpy
    m_coord = _write_variant(
        "wrong_coord", manifest_overrides={"coordinate_system": "0-based-half-open"}
    )
    with pytest.raises(ValidationError, match="1-based-closed"):
        load_result_manifest(m_coord, verify_hashes=True)
    with pytest.raises(ValidationError, match="1-based-closed"):
        build_locus_genomespy_spec(m_coord, gene_id="G_alpha", verify_hashes=True)

    # Additional control 5: non-finite NaN z_score rejected
    nan_events = orig_events.with_columns(
        pl.when(pl.col("status") == "tested")
        .then(float("nan"))
        .otherwise(pl.col("z_score"))
        .alias("z_score")
    )
    m_nan = _write_variant("nan_z", table_key="events_table", frame=nan_events)
    with pytest.raises(ValueError, match="Non-finite"):
        load_result_bundle(m_nan, verify_hashes=True)

    # Additional control 6: overlapping coverage intervals rejected
    overlap_row = orig_cov.head(1).with_columns((pl.col("pos_end") + 1).alias("pos_end"))
    overlap_cov = pl.concat([orig_cov, overlap_row])
    m_ov = _write_variant("overlap_cov", table_key="coverage_table", frame=overlap_cov)
    with pytest.raises(ValueError, match="Overlapping coverage intervals"):
        load_result_bundle(m_ov, verify_hashes=True)

    # Additional control 7: tested event significant flag contradicting adj_p_value < fdrlevel
    bad_sig = orig_events.with_columns(
        pl.when(pl.col("status") == "tested")
        .then(~pl.col("historical_threshold_crossed"))
        .otherwise(pl.col("historical_threshold_crossed"))
        .alias("historical_threshold_crossed")
    )
    m_sig = _write_variant("bad_sig", table_key="events_table", frame=bad_sig)
    with pytest.raises(ValueError, match="contradicts adj_p_value"):
        load_result_bundle(m_sig, verify_hashes=True)

    # Validation-once batch GenomeSpy export loads the bundle exactly ONCE for multiple genes
    # and preserves identity_evidence, assembly_source, and historical qv_unqualified provenance.
    load_calls = 0
    real_loader = load_result_bundle

    def _counting_loader(path: Path | str, *, verify_hashes: bool = True) -> object:
        nonlocal load_calls
        load_calls += 1
        return real_loader(path, verify_hashes=verify_hashes)

    monkeypatch.setattr(genomespy_mod, "load_result_bundle", _counting_loader)
    batch_dir = tmp_path / "batch_specs"
    written = export_genomespy_specs_batch(
        manifest_path,
        gene_ids=["G_alpha", "G_beta"],
        output_dir=batch_dir,
        expected_assembly="synth_r3_v1",
    )
    assert load_calls == 1
    assert len(written) == 2
    spec_data = json.loads(written[0].read_text(encoding="utf-8"))
    assert "evidence=name_length_compatible" in spec_data["description"]
    assert "source=caller_declared" in spec_data["description"]
    assert "qv_unqualified" in spec_data["description"]


# ---------------------------------------------------------------------------
# R3-F04: Unsafe existing output symlinks refused across all writers
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r3_f04_output_symlinks_rejected_and_ordinary_overwrite_preserved(tmp_path: Path) -> None:
    """Existing output symlinks never overwrite external sentinels; ordinary files overwrite."""
    gff, out_dir, manifest_path = _build_two_gene_multi_contig_run(tmp_path / "sym_run")
    sentinel = tmp_path / "sentinel.txt"
    sentinel.write_text("DO_NOT_OVERWRITE", encoding="utf-8")

    spec_dir = tmp_path / "specs_out"
    spec_dir.mkdir()
    symlink_spec = spec_dir / "G_alpha.genomespy.json"
    symlink_spec.symlink_to(sentinel)

    # 1. Resolver, single writer, and batch writer ALL refuse existing symlink; sentinel intact.
    with pytest.raises(ValueError, match="symlink"):
        resolve_safe_output_path(spec_dir, "G_alpha", suffix=".genomespy.json")
    with pytest.raises(ValueError, match="symlink"):
        write_locus_genomespy_spec(
            manifest_path,
            gene_id="G_alpha",
            output_path=symlink_spec,
            expected_assembly="synth_r3_v1",
            base_dir=spec_dir,
        )
    with pytest.raises(ValueError, match="symlink"):
        export_genomespy_specs_batch(
            manifest_path,
            gene_ids=["G_alpha"],
            output_dir=spec_dir,
            expected_assembly="synth_r3_v1",
        )
    assert sentinel.read_text(encoding="utf-8") == "DO_NOT_OVERWRITE"

    # 2. Removing symlink and placing an ordinary file allows deliberate overwrite cleanly.
    symlink_spec.unlink()
    symlink_spec.write_text("old-ordinary-content", encoding="utf-8")
    written = write_locus_genomespy_spec(
        manifest_path,
        gene_id="G_alpha",
        output_path=symlink_spec,
        expected_assembly="synth_r3_v1",
        base_dir=spec_dir,
    )
    assert written == symlink_spec
    assert json.loads(symlink_spec.read_text(encoding="utf-8"))["assembly"] == "synth_r3_v1"

    # 3. Existing directory at destination fails cleanly.
    dir_target = spec_dir / "not_a_file.json"
    dir_target.mkdir()
    with pytest.raises(ValueError, match="non-regular destination"):
        write_locus_genomespy_spec(
            manifest_path,
            gene_id="G_alpha",
            output_path=dir_target,
            expected_assembly="synth_r3_v1",
            base_dir=spec_dir,
        )

    # 4. Unsafe and case-colliding identifiers stay contained and distinct.
    p_a = resolve_safe_output_path(spec_dir, "geneA", suffix=".genomespy.json", disambiguate=True)
    p_b = resolve_safe_output_path(spec_dir, "GENEA", suffix=".genomespy.json", disambiguate=True)
    assert p_a != p_b
    assert p_a.parent == spec_dir.resolve()

    # 5. Other generated writers (intron cache, expression CLIs, getDepths) also refuse symlinks.
    catalog = load_annotations(gff)
    cache_out = tmp_path / "cache_test"
    (cache_out / ".idiffir_cache").mkdir(parents=True)
    (cache_out / ".idiffir_cache" / "idiffir_introns.bed").symlink_to(sentinel)
    with pytest.raises(ValueError, match="symlink"):
        write_intron_cache(catalog, cache_out)

    f1_bam = tmp_path / "sym_run" / "f1_r1.bam"
    f2_bam = tmp_path / "sym_run" / "f2_r1.bam"
    expr_sym = tmp_path / "expr_sym.tsv"
    expr_sym.symlink_to(sentinel)
    with pytest.raises(ValueError, match="symlink"):
        compute_gene_expression_table(gff, [f1_bam], [f2_bam], expr_sym)
    with pytest.raises(ValueError, match="symlink"):
        compute_intron_expression_table(gff, [f1_bam], [f2_bam], expr_sym)

    depths_dir = tmp_path / "depths_sym"
    depths_dir.mkdir()
    (depths_dir / "chr1.cnt.gz").symlink_to(sentinel)
    with pytest.raises(ValueError, match="symlink"):
        extract_bam_depths(f1_bam, depths_dir)
    assert sentinel.read_text(encoding="utf-8") == "DO_NOT_OVERWRITE"


# ---------------------------------------------------------------------------
# R3-F05: GFF3 percent-escaped identifiers preserved without comma splitting
# ---------------------------------------------------------------------------


@pytest.mark.unit
def test_r3_f05_gff3_percent_escaped_parent_identifiers_preserved(tmp_path: Path) -> None:
    """Percent-escaped GFF3 ID=T%2C1 (decoded 'T,1') stays intact as one parent alongside T2."""
    gff = tmp_path / "escaped.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=G%2C1;Name=G%2C1",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T%2C1;Parent=G%2C1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T2;Parent=G%2C1",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T%3B3%26x%3D1;Parent=G%2C1",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E_shared;Parent=T%2C1,T2,T%3B3%26x%3D1",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E_t1;Parent=T%2C1,T%2C1",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E_t2;Parent=T2,T%3B3%26x%3D1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    catalog = load_annotations(gff)
    gene = catalog.gene_by_id("G,1")
    assert gene is not None
    assert set(gene.transcripts.keys()) == {"T,1", "T2", "T;3&x=1"}
    assert [(e.start, e.end) for e in gene.transcripts["T,1"].sorted_exons()] == [
        (1, 100),
        (201, 300),
    ]
    assert [(e.start, e.end) for e in gene.transcripts["T2"].sorted_exons()] == [
        (1, 100),
        (401, 500),
    ]
    assert [(i.start, i.end) for i in gene.transcripts["T,1"].derive_introns()] == [(101, 200)]
    assert [(i.start, i.end) for i in gene.transcripts["T2"].derive_introns()] == [(101, 400)]
    graph = build_gene_splice_graph(gene)
    assert graph.edge_spans() == ((100, 201), (100, 401))

    # Genuinely dangling percent-escaped Parent reference rejected loudly
    dangling = tmp_path / "escaped_dangling.gff3"
    dangling.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T%2C1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T%2C1,T%2CMISSING\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="unknown Parent 'T,MISSING'"):
        load_annotations(dangling)

    # Malformed empty Parent entry alongside escaped parent still rejected
    empty_tok = tmp_path / "escaped_empty.gff3"
    empty_tok.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T%2C1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T%2C1,,T%2C1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Malformed empty Parent"):
        load_annotations(empty_tok)
