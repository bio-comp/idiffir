"""Independent fixtures and discriminating negative controls for R3 (R2-F01..R2-F08)."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import polars as pl
import pysam
import pytest
import skops.io as skops_io
from pydantic import ValidationError
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from iDiffIR.annotation import (
    ReferenceSequenceStore,
    Strand,
    compute_file_sha256,
    load_annotations,
    validate_reference_compatibility,
)
from iDiffIR.BamfileIO import (
    collect_alignment_evidence,
    getDepthsFromBam,
    validate_bam_inputs,
)
from iDiffIR.genomespy import build_locus_genomespy_spec
from iDiffIR.observability import configure_observability
from iDiffIR.results import (
    load_result_bundle,
    load_result_manifest,
    resolve_safe_output_path,
)
from iDiffIR.splice_core.filtering import (
    SequenceSiteLabel,
    SpliceSiteSvmModel,
    TrainableSequenceRecord,
)
from iDiffIR.splice_core.graph import build_gene_splice_graph
from scripts import idiffir as idiffir_cli

ROOT = Path(__file__).resolve().parents[1]


def _write_indexed_bam(
    path: Path,
    *,
    contigs: list[tuple[str, int]],
    reads: list[tuple[int, int, list[tuple[int, int]]]],
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = path.with_suffix(".unsorted.bam")
    header = {
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": name, "LN": length} for name, length in contigs],
    }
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


def _build_two_gene_multi_contig_run(
    tmp_path: Path,
    *,
    factor_labels: tuple[str, str] = ("F1", "F2"),
    assembly: str | None = "synth_r3_v1",
    replicates: int = 1,
    same_basenames: bool = False,
) -> tuple[Path, Path, Path]:
    tmp_path.mkdir(parents=True, exist_ok=True)
    gff = tmp_path / "r3_model.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G_alpha;Name=G_alpha",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T_alpha;Parent=G_alpha",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T_alpha",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T_alpha",
                "chr1\tsrc\tgene\t501\t800\t.\t+\t.\tID=G_beta;Name=G_beta",
                "chr1\tsrc\tmRNA\t501\t800\t.\t+\t.\tID=T_beta;Parent=G_beta",
                "chr1\tsrc\texon\t501\t600\t.\t+\t.\tID=E3;Parent=T_beta",
                "chr1\tsrc\texon\t701\t800\t.\t+\t.\tID=E4;Parent=T_beta",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    def _reads(ir_a: int, ir_b: int) -> list[tuple[int, int, list[tuple[int, int]]]]:
        out: list[tuple[int, int, list[tuple[int, int]]]] = []
        for pos in (10, 210, 510, 710):
            out.extend([(0, pos, [(0, 80)]) for _ in range(16)])
        out.extend([(0, 60, [(0, 40), (3, 100), (0, 40)]) for _ in range(12)])
        out.extend([(0, 560, [(0, 40), (3, 100), (0, 40)]) for _ in range(12)])
        out.extend([(0, 110, [(0, 80)]) for _ in range(ir_a)])
        out.extend([(0, 610, [(0, 80)]) for _ in range(ir_b)])
        return out

    contigs = [("chr1", 1200), ("chr_tiny", 10), ("chr_other", 5000)]
    f1_bams: list[Path] = []
    f2_bams: list[Path] = []
    for rep in range(1, replicates + 1):
        p1 = (
            tmp_path / f"cond1_rep{rep}" / "sample.bam"
            if same_basenames
            else tmp_path / f"f1_r{rep}.bam"
        )
        p2 = (
            tmp_path / f"cond2_rep{rep}" / "sample.bam"
            if same_basenames
            else tmp_path / f"f2_r{rep}.bam"
        )
        f1_bams.append(_write_indexed_bam(p1, contigs=contigs, reads=_reads(18 + rep, 2)))
        f2_bams.append(_write_indexed_bam(p2, contigs=contigs, reads=_reads(2, 18 + rep)))

    out_dir = tmp_path / "run_out"
    cmd = [
        sys.executable,
        str(ROOT / "scripts" / "idiffir.py"),
        str(gff),
        ":".join(str(p) for p in f1_bams),
        ":".join(str(p) for p in f2_bams),
        "-l",
        factor_labels[0],
        factor_labels[1],
        "-c",
        "0.5",
        "-m",
        "BH",
        "-o",
        str(out_dir),
    ]
    if assembly is not None:
        cmd.extend(["--assembly", assembly, "--genomespy-spec"])
    cp = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
    assert cp.returncode == 0, cp.stdout + cp.stderr
    return gff, out_dir, out_dir / "artifacts" / "manifest.json"


# ---------------------------------------------------------------------------
# R2-F01: Multi-parent annotation relationships (GFF3 & GTF, both strands)
# ---------------------------------------------------------------------------


@pytest.mark.unit
def test_r2_f01_multiparent_gff3_and_gtf_both_strands_repeated_and_invalid(
    tmp_path: Path,
) -> None:
    """Shared GFF3 exons (Parent=T1,T2) and GTF isoforms preserve every valid parent & junction."""
    gff3 = tmp_path / "multiparent.gff3"
    gff3.write_text(
        "\n".join(
            [
                "##gff-version 3",
                # Exact R2-F01 plus-strand independent fixture
                "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=G_plus;Name=G_plus",
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G_plus",
                "chr1\tsrc\tmRNA\t1\t500\t.\t+\t.\tID=T2;Parent=G_plus",
                "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E_shared;Parent=T1,T2",
                "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E_t1;Parent=T1,T1",
                "chr1\tsrc\texon\t401\t500\t.\t+\t.\tID=E_t2;Parent=T2",
                # Minus-strand shared exon with repeated parent & repeated identical exon line
                "chr1\tsrc\tgene\t601\t1100\t.\t-\t.\tID=G_minus;Name=G_minus",
                "chr1\tsrc\tmRNA\t601\t1100\t.\t-\t.\tID=TM1;Parent=G_minus",
                "chr1\tsrc\tmRNA\t801\t1100\t.\t-\t.\tID=TM2;Parent=G_minus",
                "chr1\tsrc\texon\t1001\t1100\t.\t-\t.\tID=EM_shared;Parent=TM1,TM2,TM1",
                "chr1\tsrc\texon\t801\t900\t.\t-\t.\tID=EM_t2;Parent=TM2",
                "chr1\tsrc\texon\t601\t700\t.\t-\t.\tID=EM_t1;Parent=TM1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    catalog = load_annotations(gff3)

    g_plus = catalog.gene_by_id("G_plus")
    assert g_plus is not None
    assert [(e.start, e.end) for e in g_plus.transcripts["T1"].sorted_exons()] == [
        (1, 100),
        (201, 300),
    ]
    assert [(e.start, e.end) for e in g_plus.transcripts["T2"].sorted_exons()] == [
        (1, 100),
        (401, 500),
    ]
    assert [(i.start, i.end) for i in g_plus.transcripts["T1"].derive_introns()] == [(101, 200)]
    assert [(i.start, i.end) for i in g_plus.transcripts["T2"].derive_introns()] == [(101, 400)]

    graph_plus = build_gene_splice_graph(g_plus)
    assert graph_plus.edge_spans() == ((100, 201), (100, 401))

    g_minus = catalog.gene_by_id("G_minus")
    assert g_minus is not None
    assert [(e.start, e.end) for e in g_minus.transcripts["TM1"].sorted_exons()] == [
        (601, 700),
        (1001, 1100),
    ]
    assert [(e.start, e.end) for e in g_minus.transcripts["TM2"].sorted_exons()] == [
        (801, 900),
        (1001, 1100),
    ]
    graph_minus = build_gene_splice_graph(g_minus)
    assert graph_minus.edge_spans() == ((700, 1001), (900, 1001))

    # Independent GTF fixture (both strands + repeated exon deduplication)
    gtf = tmp_path / "isoforms.gtf"
    gtf.write_text(
        "\n".join(
            [
                'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "G_gtf"; transcript_id "T1";',
                'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "G_gtf"; transcript_id "T1";',
                'chr1\tsrc\texon\t201\t300\t.\t+\t.\tgene_id "G_gtf"; transcript_id "T1";',
                'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "G_gtf"; transcript_id "T2";',
                'chr1\tsrc\texon\t401\t500\t.\t+\t.\tgene_id "G_gtf"; transcript_id "T2";',
                'chr1\tsrc\texon\t601\t700\t.\t-\t.\tgene_id "G_gtf_m"; transcript_id "TM1";',
                'chr1\tsrc\texon\t801\t900\t.\t-\t.\tgene_id "G_gtf_m"; transcript_id "TM1";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    gtf_cat = load_annotations(gtf)
    g_gtf = gtf_cat.gene_by_id("G_gtf")
    assert g_gtf is not None
    assert [(e.start, e.end) for e in g_gtf.transcripts["T1"].sorted_exons()] == [
        (1, 100),
        (201, 300),
    ]
    assert [(e.start, e.end) for e in g_gtf.transcripts["T2"].sorted_exons()] == [
        (1, 100),
        (401, 500),
    ]

    # Negative control 1: dangling GFF3 Parent reference
    dangling = tmp_path / "dangling.gff3"
    dangling.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1,T_MISSING\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="unknown Parent 'T_MISSING'"):
        load_annotations(dangling)

    # Negative control 2: malformed empty Parent entry
    bad_parent = tmp_path / "bad_parent.gff3"
    bad_parent.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1,,T1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Malformed empty Parent"):
        load_annotations(bad_parent)

    # Negative control 3: conflicting strand between exon and parent transcript
    bad_strand = tmp_path / "bad_strand.gff3"
    bad_strand.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t-\t.\tID=E1;Parent=T1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Conflicting strand"):
        load_annotations(bad_strand)

    # Negative control 4: conflicting GTF gene_id for same transcript_id
    bad_gtf = tmp_path / "bad.gtf"
    bad_gtf.write_text(
        'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsrc\texon\t201\t300\t.\t+\t.\tgene_id "G2"; transcript_id "T1";\n',
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Conflicting gene assignment"):
        load_annotations(bad_gtf)


# ---------------------------------------------------------------------------
# R2-F02: Exact reference and identifier identity across BAM, FASTA, annotation
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r2_f02_exact_contig_and_gene_identity_and_bounds_rejection(tmp_path: Path) -> None:
    """Distinct Chr1 (depth 1) and chr1 (depth 3) never collapse; ambiguity & bounds fail loudly."""
    bam = _write_indexed_bam(
        tmp_path / "dual_case.bam",
        contigs=[("Chr1", 200), ("chr1", 200)],
        reads=[
            (0, 9, [(0, 50)]),  # Chr1: depth 1 on [10, 59]
            (1, 9, [(0, 50)]),  # chr1: depth 3 on [10, 59]
            (1, 9, [(0, 50)]),
            (1, 9, [(0, 50)]),
        ],
    )
    d_upper, _ = getDepthsFromBam(bam, "Chr1", 10, 59)
    d_lower, _ = getDepthsFromBam(bam, "chr1", 10, 59)
    assert d_upper.tolist() == [1] * 50
    assert d_lower.tolist() == [3] * 50

    with pytest.raises(ValueError, match="Ambiguous contig"):
        getDepthsFromBam(bam, "CHR1", 10, 59, allow_case_alias=True)
    with pytest.raises(ValueError, match="exceeds BAM contig length"):
        getDepthsFromBam(bam, "Chr1", 1, 250)

    ev_depths, _ = collect_alignment_evidence(bam)
    assert set(ev_depths.keys()) == {"Chr1", "chr1"}
    assert ev_depths["Chr1"][20] == 1
    assert ev_depths["chr1"][20] == 3

    # Indexed FASTA preserves exact Chr1 vs chr1 and rejects ambiguous CHR1
    fasta = tmp_path / "dual.fa"
    fasta.write_text(">Chr1\n" + ("A" * 20) + "\n>chr1\n" + ("C" * 20) + "\n", encoding="utf-8")
    pysam.faidx(str(fasta))
    with ReferenceSequenceStore(fasta, assembly="dual_asm") as store:
        assert store.contigs() == {"Chr1": 20, "chr1": 20}
        assert store.fetch_one_based_closed("Chr1", 1, 4, strand=Strand.PLUS) == "AAAA"
        assert store.fetch_one_based_closed("chr1", 1, 4, strand=Strand.PLUS) == "CCCC"
        with pytest.raises(ValueError, match="Ambiguous contig"):
            store.fetch_one_based_closed("CHR1", 1, 4, allow_case_alias=True)

    # Annotation preserves exact case for contigs and gene IDs
    dual_gff = tmp_path / "dual.gff3"
    dual_gff.write_text(
        "##gff-version 3\n"
        "Chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=GeneA\n"
        "Chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=TA;Parent=GeneA\n"
        "Chr1\tsrc\texon\t1\t40\t.\t+\t.\tID=EA1;Parent=TA\n"
        "Chr1\tsrc\texon\t61\t100\t.\t+\t.\tID=EA2;Parent=TA\n"
        "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=genea\n"
        "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=Ta;Parent=genea\n"
        "chr1\tsrc\texon\t1\t40\t.\t+\t.\tID=Ea1;Parent=Ta\n"
        "chr1\tsrc\texon\t61\t100\t.\t+\t.\tID=Ea2;Parent=Ta\n",
        encoding="utf-8",
    )
    cat = load_annotations(dual_gff)
    assert cat.chromosomes == ("Chr1", "chr1")
    assert cat.gene_by_id("GeneA") is not None
    assert cat.gene_by_id("genea") is not None
    with pytest.raises(ValueError, match="Ambiguous gene_id"):
        cat.gene_by_id("GENEA", allow_case_alias=True)

    # Incompatible contig lengths across BAMs rejected by preflight
    bam_short = _write_indexed_bam(
        tmp_path / "short.bam",
        contigs=[("Chr1", 100)],
        reads=[(0, 5, [(0, 40)])],
    )
    with pytest.raises(ValueError, match="Incompatible reference length"):
        validate_bam_inputs([bam], [bam_short])

    # Out-of-range annotation bounds rejected before measurement
    with pytest.raises(ValueError, match="exceed BAM contig length"):
        validate_reference_compatibility(
            catalog=cat,
            reference_contigs={"Chr1": 80, "chr1": 200},
            source_label="BAM",
        )


# ---------------------------------------------------------------------------
# R2-F03 & R2-F04: Authoritative contig lengths, provenance & sample identity
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r2_f03_and_r2_f04_exact_contigs_provenance_and_duplicate_labels(
    tmp_path: Path,
) -> None:
    """Multi-contig exact lengths, separated provenance, and duplicate labels/basenames."""
    _gff, out_dir, manifest_path = _build_two_gene_multi_contig_run(
        tmp_path / "dup_labels",
        factor_labels=("same", "same"),
        assembly="synth_r3_v1",
        replicates=2,
        same_basenames=True,
    )
    bundle = load_result_bundle(manifest_path, verify_hashes=True)
    manifest = bundle.manifest

    # R2-F03: exact authoritative BAM contig lengths, zero inflation, separated hashes
    assert manifest.reference.contigs == {"chr1": 1200, "chr_other": 5000, "chr_tiny": 10}
    assert manifest.reference.contig_length_source == "bam_header"
    assert manifest.reference.sequence_sha256 is None
    assert manifest.reference.sequence_source_path is None
    assert len(manifest.annotation_sha256) == 64
    assert manifest.annotation_extents == {"chr1": 800}

    spec = build_locus_genomespy_spec(
        manifest_path, gene_id="G_alpha", expected_assembly="synth_r3_v1"
    )
    gs_contigs = {
        c["name"]: c["size"]
        for c in spec["genomes"]["synth_r3_v1"]["contigs"]  # type: ignore[index]
    }
    assert gs_contigs == {"chr1": 1200, "chr_other": 5000, "chr_tiny": 10}

    # R2-F04: 4 distinct samples despite identical "-l same same" AND identical "sample.bam" names
    sample_ids = [s.sample_id for s in manifest.samples]
    assert sample_ids == ["factor1_rep1", "factor1_rep2", "factor2_rep1", "factor2_rep2"]
    assert [s.condition_id for s in manifest.samples] == [
        "factor1",
        "factor1",
        "factor2",
        "factor2",
    ]
    assert all(s.condition_label == "same" for s in manifest.samples)
    assert len({s.bam_path for s in manifest.samples}) == 4

    cov_tracks = [
        t["name"]
        for t in spec["vconcat"]  # type: ignore[attr-defined]
        if str(t["name"]).startswith("coverage_")
    ]
    assert cov_tracks == [
        "coverage_factor1_rep1",
        "coverage_factor1_rep2",
        "coverage_factor2_rep1",
        "coverage_factor2_rep2",
    ]
    jct_track = spec["vconcat"][-1]  # type: ignore[index]
    assert jct_track["encoding"]["color"]["field"] == "condition_id"

    # Negative control: unresolved assembly identity rejected by GenomeSpy exporter
    _gff2, _out2, unresolved_manifest = _build_two_gene_multi_contig_run(
        tmp_path / "unresolved_asm",
        assembly=None,
    )
    with pytest.raises(ValueError, match="unresolved"):
        build_locus_genomespy_spec(unresolved_manifest, gene_id="G_alpha")

    # Negative control: duplicate sample_id in crafted manifest rejected by Pydantic
    raw_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    raw_manifest["samples"][1]["sample_id"] = raw_manifest["samples"][0]["sample_id"]
    dup_path = tmp_path / "dup_manifest.json"
    dup_path.write_text(json.dumps(raw_manifest), encoding="utf-8")
    with pytest.raises(ValidationError, match="Duplicate sample_id"):
        load_result_manifest(dup_path, verify_hashes=False)


# ---------------------------------------------------------------------------
# R2-F05: Artifact containment, row counts, schemas, keys, FKs, safe filenames
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r2_f05_artifact_integrity_containment_and_safe_filenames(tmp_path: Path) -> None:
    """Containment, row counts, schemas, bounds, keys, FKs, and population always enforced."""
    _gff, out_dir, manifest_path = _build_two_gene_multi_contig_run(tmp_path / "base")
    artifact_dir = out_dir / "artifacts"
    orig_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    orig_events = pl.read_parquet(artifact_dir / "events.parquet")
    orig_exons = pl.read_parquet(artifact_dir / "exons.parquet")
    orig_cov = pl.read_parquet(artifact_dir / "coverage.parquet")

    # 1. Path traversal with matching SHA-256 rejected (both verify_hashes True & False)
    outside = tmp_path / "outside.parquet"
    orig_events.write_parquet(outside)
    m_trav = json.loads(json.dumps(orig_manifest))
    m_trav["events_table"]["filename"] = "../outside.parquet"
    m_trav["events_table"]["sha256"] = compute_file_sha256(outside)
    p_trav = artifact_dir / "m_trav.json"
    p_trav.write_text(json.dumps(m_trav), encoding="utf-8")
    with pytest.raises(ValidationError, match="contained"):
        load_result_manifest(p_trav, verify_hashes=False)

    # 2. Escaping symlink inside artifact_dir rejected even when verify_hashes=False
    sym_dir = tmp_path / "sym_bundle"
    sym_dir.mkdir()
    for name in ("exons.parquet", "coverage.parquet", "junctions.parquet"):
        (sym_dir / name).write_bytes((artifact_dir / name).read_bytes())
    (sym_dir / "events.parquet").symlink_to(outside)
    sym_manifest = sym_dir / "manifest.json"
    sym_manifest.write_text(json.dumps(orig_manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="Refusing symlink"):
        load_result_bundle(sym_manifest, verify_hashes=False)

    # 3. Matching SHA-256 but false row_count rejected (both verify_hashes True & False)
    m_rc = json.loads(json.dumps(orig_manifest))
    m_rc["events_table"]["row_count"] = 999
    p_rc = artifact_dir / "m_rc.json"
    p_rc.write_text(json.dumps(m_rc), encoding="utf-8")
    with pytest.raises(ValueError, match="row_count mismatch"):
        load_result_bundle(p_rc, verify_hashes=True)
    with pytest.raises(ValueError, match="row_count mismatch"):
        load_result_bundle(p_rc, verify_hashes=False)

    # 4. Wrong schema rejected even with matching SHA-256 & row_count
    bad_schema_file = artifact_dir / "bad_events.parquet"
    pl.DataFrame({"wrong_col": [1, 2]}).write_parquet(bad_schema_file)
    m_sch = json.loads(json.dumps(orig_manifest))
    m_sch["events_table"] = {
        "filename": "bad_events.parquet",
        "sha256": compute_file_sha256(bad_schema_file),
        "row_count": 2,
    }
    p_sch = artifact_dir / "m_sch.json"
    p_sch.write_text(json.dumps(m_sch), encoding="utf-8")
    with pytest.raises(ValueError, match="Schema column mismatch"):
        load_result_bundle(p_sch, verify_hashes=False)

    # 5. Out-of-range locus (reference contig shorter than exon_end) rejected
    m_oob = json.loads(json.dumps(orig_manifest))
    m_oob["reference"]["contigs"]["chr1"] = 250
    m_oob["reference"]["contig_metadata"]["chr1"]["length"] = 250
    p_oob = artifact_dir / "m_oob.json"
    p_oob.write_text(json.dumps(m_oob), encoding="utf-8")
    with pytest.raises(ValueError, match="exceeds reference contig"):
        load_result_bundle(p_oob, verify_hashes=False)

    # 6. Duplicate event_id rejected
    dup_events_file = artifact_dir / "dup_events.parquet"
    dup_events = pl.concat([orig_events.head(1), orig_events.head(1)])
    dup_events.write_parquet(dup_events_file)
    m_dup = json.loads(json.dumps(orig_manifest))
    m_dup["events_table"] = {
        "filename": "dup_events.parquet",
        "sha256": compute_file_sha256(dup_events_file),
        "row_count": dup_events.height,
    }
    p_dup = artifact_dir / "m_dup.json"
    p_dup.write_text(json.dumps(m_dup), encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate event_id"):
        load_result_bundle(p_dup, verify_hashes=False)

    # 7. Undeclared sample_id foreign key in coverage rejected
    bad_cov_file = artifact_dir / "bad_cov.parquet"
    bad_cov = orig_cov.with_columns(
        pl.when(pl.col("sample_id") == "factor1_rep1")
        .then(pl.lit("ghost_sample"))
        .otherwise(pl.col("sample_id"))
        .alias("sample_id")
    )
    bad_cov.write_parquet(bad_cov_file)
    m_fk = json.loads(json.dumps(orig_manifest))
    m_fk["coverage_table"] = {
        "filename": "bad_cov.parquet",
        "sha256": compute_file_sha256(bad_cov_file),
        "row_count": bad_cov.height,
    }
    p_fk = artifact_dir / "m_fk.json"
    p_fk.write_text(json.dumps(m_fk), encoding="utf-8")
    with pytest.raises(ValueError, match="undeclared sample_id"):
        load_result_bundle(p_fk, verify_hashes=False)

    # 8. Population count mismatch rejected
    m_pop = json.loads(json.dumps(orig_manifest))
    m_pop["population"] = {
        "total_events": 2,
        "tested": 1,
        "untested": 1,
        "unassessable": 0,
        "historical_threshold_crossed": 0,
    }
    p_pop = artifact_dir / "m_pop.json"
    p_pop.write_text(json.dumps(m_pop), encoding="utf-8")
    with pytest.raises(ValueError, match="Population summary mismatch"):
        load_result_bundle(p_pop, verify_hashes=False)

    # 9. Missing contig in GenomeSpy exporter rejected (never fabricated)
    bad_exons_file = artifact_dir / "other_chrom_exons.parquet"
    extra_exon = orig_exons.head(1).with_columns(
        pl.lit("G_unmapped").alias("gene_id"),
        pl.lit("chr_missing").alias("chrom"),
    )
    merged_exons = pl.concat([orig_exons, extra_exon])
    merged_exons.write_parquet(bad_exons_file)
    m_mc = json.loads(json.dumps(orig_manifest))
    m_mc["exons_table"] = {
        "filename": "other_chrom_exons.parquet",
        "sha256": compute_file_sha256(bad_exons_file),
        "row_count": merged_exons.height,
    }
    p_mc = artifact_dir / "m_mc.json"
    p_mc.write_text(json.dumps(m_mc), encoding="utf-8")
    with pytest.raises(ValueError, match="absent from authoritative manifest.reference.contigs"):
        build_locus_genomespy_spec(p_mc, gene_id="G_unmapped", verify_hashes=False)

    # 10. Safe output filenames stay contained and disambiguate colliding identifiers
    spec_dir = tmp_path / "safe_specs"
    p_esc = resolve_safe_output_path(spec_dir, "../../escape/gene", suffix=".genomespy.json")
    assert p_esc.parent == spec_dir.resolve()
    p_slash = resolve_safe_output_path(spec_dir, "G/1", suffix=".genomespy.json")
    p_under = resolve_safe_output_path(spec_dir, "G_1", suffix=".genomespy.json")
    assert p_slash != p_under


# ---------------------------------------------------------------------------
# R2-F06: Disposable multi-ref Git push qualification
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r2_f06_disposable_multiref_git_push_qualifies_every_ref(tmp_path: Path) -> None:
    """Native pre-push hook receives complete multi-ref stream: good+bad fails; good+tag passes."""
    remote = tmp_path / "remote.git"
    local = tmp_path / "local"
    subprocess.run(["git", "init", "--bare", str(remote)], check=True, capture_output=True)
    subprocess.run(["git", "init", str(local)], check=True, capture_output=True)
    subprocess.run(["git", "-C", str(local), "config", "user.name", "Test"], check=True)
    subprocess.run(["git", "-C", str(local), "config", "user.email", "t@example.com"], check=True)
    subprocess.run(["git", "-C", str(local), "remote", "add", "origin", str(remote)], check=True)

    # Install a native pre-push hook exercising parse_pre_push_stream + per-commit detached check
    hooks_dir = local / ".githooks"
    hooks_dir.mkdir()
    hook_script = hooks_dir / "pre-push"
    hook_script.write_text(
        f"""#!{sys.executable}
import subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, {str(ROOT)!r})
from scripts.check_before_push import parse_pre_push_stream

lines = sys.stdin.readlines()
shas, count = parse_pre_push_stream(lines)
if count == 0:
    sys.stderr.write("EMPTY_STREAM_REFUSED\\n")
    raise SystemExit(2)
for sha in shas:
    with tempfile.TemporaryDirectory() as td:
        wt = Path(td) / "wt"
        subprocess.run(
            ["git", "worktree", "add", "--detach", str(wt), sha],
            check=True,
            capture_output=True,
        )
        try:
            cp = subprocess.run(
                [sys.executable, "-m", "compileall", "-q", str(wt)],
                capture_output=True,
            )
            if cp.returncode != 0:
                sys.stderr.write(f"FAILED_COMMIT:{{sha}}\\n")
                raise SystemExit(1)
        finally:
            subprocess.run(["git", "worktree", "remove", "--force", str(wt)], capture_output=True)
""",
        encoding="utf-8",
    )
    hook_script.chmod(0o755)
    subprocess.run(
        ["git", "-C", str(local), "config", "core.hooksPath", ".githooks"],
        check=True,
    )

    # Commit 1: good branch
    (local / "ok.py").write_text("x = 1\n", encoding="utf-8")
    subprocess.run(["git", "-C", str(local), "add", "ok.py"], check=True)
    subprocess.run(
        ["git", "-C", str(local), "commit", "-m", "good1"], check=True, capture_output=True
    )
    subprocess.run(["git", "-C", str(local), "branch", "good"], check=True)
    subprocess.run(["git", "-C", str(local), "tag", "v0.4-test"], check=True)

    # Commit 2 on separate branch: broken syntax
    subprocess.run(
        ["git", "-C", str(local), "checkout", "-b", "bad"], check=True, capture_output=True
    )
    (local / "bad.py").write_text("def broken(:\n", encoding="utf-8")
    subprocess.run(["git", "-C", str(local), "add", "bad.py"], check=True)
    subprocess.run(
        ["git", "-C", str(local), "commit", "-m", "bad1"], check=True, capture_output=True
    )
    bad_sha = subprocess.check_output(
        ["git", "-C", str(local), "rev-parse", "HEAD"], text=True
    ).strip()

    # Switch back to clean passing branch before pushing BOTH good and bad together
    subprocess.run(["git", "-C", str(local), "checkout", "good"], check=True, capture_output=True)

    # 1. Passing ref followed by failing ref MUST reject BOTH
    cp_multi_fail = subprocess.run(
        ["git", "-C", str(local), "push", "origin", "good", "bad"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_multi_fail.returncode != 0
    assert f"FAILED_COMMIT:{bad_sha}" in cp_multi_fail.stderr

    # 2. Passing branch + tag succeeds
    cp_good_tag = subprocess.run(
        ["git", "-C", str(local), "push", "origin", "good", "v0.4-test"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_good_tag.returncode == 0, cp_good_tag.stderr

    # 3. Branch update succeeds
    (local / "ok.py").write_text("x = 2\n", encoding="utf-8")
    subprocess.run(["git", "-C", str(local), "add", "ok.py"], check=True)
    subprocess.run(
        ["git", "-C", str(local), "commit", "-m", "good2"], check=True, capture_output=True
    )
    cp_update = subprocess.run(
        ["git", "-C", str(local), "push", "origin", "good"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_update.returncode == 0, cp_update.stderr

    # 4. Pure remote branch deletion succeeds
    cp_del = subprocess.run(
        ["git", "-C", str(local), "push", "origin", ":good"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp_del.returncode == 0, cp_del.stderr


# ---------------------------------------------------------------------------
# R2-F07: Classifier semantic compatibility at loading boundary
# ---------------------------------------------------------------------------


@pytest.mark.unit
def test_r2_f07_classifier_rejects_fitted_multiclass_ngram_and_version_mismatch(
    tmp_path: Path,
) -> None:
    """Fitted but semantically incompatible skops classifiers fail loudly at load time."""
    records = [
        TrainableSequenceRecord(sequence="AAAAGTCCCC", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="AAAGGTCCCA", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="AACCGTCCGG", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="TTTTCCGGGG", label=SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord(sequence="TTTGCCGGTA", label=SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord(sequence="TTCCCCGGAA", label=SequenceSiteLabel.NEGATIVE),
    ]
    valid_model = SpliceSiteSvmModel.train(records, ngram_min=1, ngram_max=3)
    valid_art = tmp_path / "valid.skops"
    valid_meta_path = tmp_path / "valid.metadata.json"
    saved_meta = valid_model.save(artifact_path=valid_art, metadata_path=valid_meta_path)

    def _save_raw(name: str, pipe: Pipeline, meta_updates: dict[str, object]) -> tuple[Path, Path]:
        art = tmp_path / f"{name}.skops"
        skops_io.dump(pipe, str(art))
        meta = saved_meta.model_copy(
            update={
                "artifact_filename": art.name,
                "artifact_sha256": compute_file_sha256(art),
                **meta_updates,
            }
        )
        mpath = tmp_path / f"{name}.metadata.json"
        mpath.write_text(meta.model_dump_json(), encoding="utf-8")
        return art, mpath

    # 1. Fitted 3-class [0, 1, 2] SVC must be rejected at load time (not at inference!)
    pipe_3cls = Pipeline(
        [
            ("vectorizer", CountVectorizer(analyzer="char", ngram_range=(1, 3), lowercase=False)),
            ("scaler", StandardScaler(with_mean=False)),
            ("svc", SVC(kernel="linear")),
        ]
    )
    pipe_3cls.fit(["AAAAGTCCCC", "TTTTCCGGGG", "CCCCGGAAAA"], [0, 1, 2])
    art_3, meta_3 = _save_raw("three_class", pipe_3cls, {})
    with pytest.raises(ValueError, match=r"binary with classes \[0, 1\]"):
        SpliceSiteSvmModel.load(artifact_path=art_3, metadata_path=meta_3)

    # 2. Fitted binary pipeline with ngram_range=(1, 4) vs metadata (1, 3) rejected
    pipe_ngram = Pipeline(
        [
            ("vectorizer", CountVectorizer(analyzer="char", ngram_range=(1, 4), lowercase=False)),
            ("scaler", StandardScaler(with_mean=False)),
            ("svc", SVC(kernel="linear")),
        ]
    )
    pipe_ngram.fit(["AAAAGTCCCC", "TTTTCCGGGG"], [1, 0])
    art_ng, meta_ng = _save_raw("bad_ngram", pipe_ngram, {})
    with pytest.raises(ValueError, match="ngram_range"):
        SpliceSiteSvmModel.load(artifact_path=art_ng, metadata_path=meta_ng)

    # 3. Fitted binary pipeline with lowercase=True rejected
    pipe_lc = Pipeline(
        [
            ("vectorizer", CountVectorizer(analyzer="char", ngram_range=(1, 3), lowercase=True)),
            ("scaler", StandardScaler(with_mean=False)),
            ("svc", SVC(kernel="linear")),
        ]
    )
    pipe_lc.fit(["AAAAGTCCCC", "TTTTCCGGGG"], [1, 0])
    art_lc, meta_lc = _save_raw("bad_lc", pipe_lc, {})
    with pytest.raises(ValueError, match="lowercase=False"):
        SpliceSiteSvmModel.load(artifact_path=art_lc, metadata_path=meta_lc)

    # 4. Incompatible scikit-learn major.minor version rejected
    bad_ver_meta = tmp_path / "bad_ver.metadata.json"
    bad_ver_meta.write_text(
        saved_meta.model_copy(update={"sklearn_version": "1.4.2"}).model_dump_json(),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Incompatible scikit-learn version"):
        SpliceSiteSvmModel.load(artifact_path=valid_art, metadata_path=bad_ver_meta)


# ---------------------------------------------------------------------------
# R2-F08: Observability bootstrap failure isolation
# ---------------------------------------------------------------------------


@pytest.mark.integration
def test_r2_f08_observability_bootstrap_failure_is_isolated_from_cli(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Injected observability bootstrap errors warn on stderr without aborting the CLI."""
    import logfire

    # 1. Direct configure_observability isolates internal logfire.configure error
    def _boom(*_args: object, **_kwargs: object) -> object:
        raise RuntimeError("injected logfire init failure")

    monkeypatch.setattr(logfire, "configure", _boom)
    assert configure_observability(local=True) is None
    assert "Bootstrap failed (RuntimeError)" in capsys.readouterr().err

    # 2. CLI main() isolates even a failure in scripts.idiffir.configure_observability
    gff = tmp_path / "obs.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\tsrc\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T1\n"
        "chr1\tsrc\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T1\n"
        "chr1\tsrc\tgene\t501\t800\t.\t+\t.\tID=G2\n"
        "chr1\tsrc\tmRNA\t501\t800\t.\t+\t.\tID=T2;Parent=G2\n"
        "chr1\tsrc\texon\t501\t600\t.\t+\t.\tID=E3;Parent=T2\n"
        "chr1\tsrc\texon\t701\t800\t.\t+\t.\tID=E4;Parent=T2\n",
        encoding="utf-8",
    )
    b1 = _write_indexed_bam(
        tmp_path / "f1.bam",
        contigs=[("chr1", 1200)],
        reads=(
            [(0, p, [(0, 80)]) for p in (10, 210, 510, 710) for _ in range(14)]
            + [(0, 60, [(0, 40), (3, 100), (0, 40)]) for _ in range(10)]
            + [(0, 560, [(0, 40), (3, 100), (0, 40)]) for _ in range(10)]
            + [(0, 110, [(0, 80)]) for _ in range(16)]
            + [(0, 610, [(0, 80)]) for _ in range(2)]
        ),
    )
    b2 = _write_indexed_bam(
        tmp_path / "f2.bam",
        contigs=[("chr1", 1200)],
        reads=(
            [(0, p, [(0, 80)]) for p in (10, 210, 510, 710) for _ in range(14)]
            + [(0, 60, [(0, 40), (3, 100), (0, 40)]) for _ in range(10)]
            + [(0, 560, [(0, 40), (3, 100), (0, 40)]) for _ in range(10)]
            + [(0, 110, [(0, 80)]) for _ in range(2)]
            + [(0, 610, [(0, 80)]) for _ in range(16)]
        ),
    )

    monkeypatch.setattr(idiffir_cli, "configure_observability", _boom)
    out_dir = tmp_path / "cli_obs_out"
    rc = idiffir_cli.main([str(gff), str(b1), str(b2), "-c", "0.5", "-m", "BH", "-o", str(out_dir)])
    assert rc == 0
    assert "Bootstrap failed (RuntimeError)" in capsys.readouterr().err
    assert (out_dir / "lists" / "allIntrons.txt").is_file()
    assert (out_dir / "artifacts" / "manifest.json").is_file()
