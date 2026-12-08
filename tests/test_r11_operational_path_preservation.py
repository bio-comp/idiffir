"""R11 regression suite for R10-F01 operational path preservation through ancestor symlinks.

Covers:
1. Ordinary directly indexed BAM paths (independent oracle).
2. Relative and absolute operational BAM paths.
3. Ancestor directory symbolic links.
4. Parent traversal (``..``) through an ancestor symbolic link (exact director counterexample).
5. Staged BAM symlinks with adjacent indexes and unindexed canonical targets (including via
   parent traversal through an ancestor symbolic link).
6. Retention of sample-binding negative controls (alias entry mismatch, swapped factors,
   reordered replicates, sample-count mismatch, stale SHA-256) with prior bundle preservation.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from iDiffIR.annotation import load_annotations
from iDiffIR.BamfileIO import validate_bam_inputs
from iDiffIR.config import EventType, IDiffIRRunConfig, InferenceMode, MultipleTestMethod
from iDiffIR.IntronModel import makeModels
from iDiffIR.results import load_result_bundle, write_result_artifacts
from iDiffIR.Stat import computeIRStatistics
from tests.test_r8_scientific_integrity_corrections import (
    _run_cli,
    _tree_hashes,
    _write_two_gene_fixture,
)

ROOT = Path(__file__).resolve().parents[1]
IDIFFIR_SCRIPT = ROOT / "scripts" / "idiffir.py"


def _run_cli_in_cwd(args: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(IDIFFIR_SCRIPT), *args],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )


def test_r10_f01_parent_traversal_through_ancestor_symlink_and_all_operational_path_modes(
    tmp_path: Path,
) -> None:
    """Operational BAM paths with ancestor symlinks and ``..`` must match direct-indexed oracle."""
    # Direct fixture inside actual/
    actual = tmp_path / "actual"
    actual_child = actual / "child"
    actual_child.mkdir(parents=True)
    gff, direct_b1, direct_b2 = _write_two_gene_fixture(actual)

    # Exact director counterexample layout: lexical/link -> actual/child
    lexical = tmp_path / "lexical"
    lexical.mkdir()
    lexical_link = lexical / "link"
    lexical_link.symlink_to(actual_child)
    assert not (lexical / "f1.bam").exists()
    assert not (lexical / "f2.bam").exists()

    # Ancestor directory symlink: ancestor_link -> actual
    ancestor_link = tmp_path / "ancestor_link"
    ancestor_link.symlink_to(actual)

    # Operational paths traversing parent through ancestor symlink
    trav_b1 = lexical_link / ".." / "f1.bam"
    trav_b2 = lexical_link / ".." / "f2.bam"
    with (
        pysam.AlignmentFile(str(trav_b1), "rb") as s1,
        pysam.AlignmentFile(str(trav_b2), "rb") as s2,
    ):
        assert s1.has_index() is True
        assert s2.has_index() is True

    # 1. Ordinary directly indexed BAM paths (independent positive control oracle)
    out_direct = tmp_path / "out_direct"
    cp_direct = _run_cli(
        [
            "-o",
            str(out_direct),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r11",
            str(gff),
            str(direct_b1),
            str(direct_b2),
        ]
    )
    assert cp_direct.returncode == 0, cp_direct.stderr
    direct_bundle = load_result_bundle(
        out_direct / "artifacts" / "manifest.json", verify_hashes=True
    )

    # 2. Relative paths (including relative traversal through ancestor symlink)
    out_rel = tmp_path / "out_relative"
    cp_rel = _run_cli_in_cwd(
        [
            "-o",
            "out_relative",
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r11",
            "actual/two_genes.gff3",
            "lexical/link/../f1.bam",
            "lexical/link/../f2.bam",
        ],
        cwd=tmp_path,
    )
    assert cp_rel.returncode == 0, cp_rel.stderr
    rel_bundle = load_result_bundle(out_rel / "artifacts" / "manifest.json", verify_hashes=True)
    assert rel_bundle.events.to_dicts() == direct_bundle.events.to_dicts()
    assert rel_bundle.coverage.to_dicts() == direct_bundle.coverage.to_dicts()
    assert rel_bundle.junctions.to_dicts() == direct_bundle.junctions.to_dicts()

    # 3. Ancestor directory symbolic link (ancestor_link/f1.bam -> actual/f1.bam)
    out_anc = tmp_path / "out_ancestor"
    cp_anc = _run_cli(
        [
            "-o",
            str(out_anc),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r11",
            str(gff),
            str(ancestor_link / "f1.bam"),
            str(ancestor_link / "f2.bam"),
        ]
    )
    assert cp_anc.returncode == 0, cp_anc.stderr
    anc_bundle = load_result_bundle(out_anc / "artifacts" / "manifest.json", verify_hashes=True)
    assert anc_bundle.events.to_dicts() == direct_bundle.events.to_dicts()
    assert anc_bundle.coverage.to_dicts() == direct_bundle.coverage.to_dicts()
    assert anc_bundle.junctions.to_dicts() == direct_bundle.junctions.to_dicts()

    # 4. Absolute parent traversal through ancestor symlink (exact director counterexample)
    out_trav = tmp_path / "out_traversal"
    cp_trav = _run_cli(
        [
            "-o",
            str(out_trav),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r11",
            str(gff),
            str(trav_b1),
            str(trav_b2),
        ]
    )
    assert cp_trav.returncode == 0, cp_trav.stderr
    trav_bundle = load_result_bundle(out_trav / "artifacts" / "manifest.json", verify_hashes=True)
    assert trav_bundle.events.to_dicts() == direct_bundle.events.to_dicts()
    assert trav_bundle.coverage.to_dicts() == direct_bundle.coverage.to_dicts()
    assert trav_bundle.junctions.to_dicts() == direct_bundle.junctions.to_dicts()

    # 5. Staged BAM symlinks with adjacent .bai indexes and unindexed canonical targets,
    #    accessed via parent traversal through an ancestor symlink
    unindexed_targets = tmp_path / "unindexed_targets"
    unindexed_targets.mkdir()
    t_b1 = unindexed_targets / "t1.bam"
    t_b2 = unindexed_targets / "t2.bam"
    shutil.copy2(direct_b1, t_b1)
    shutil.copy2(direct_b2, t_b2)
    with pysam.AlignmentFile(str(t_b1), "rb") as ft1, pysam.AlignmentFile(str(t_b2), "rb") as ft2:
        assert ft1.has_index() is False
        assert ft2.has_index() is False

    staged_in_actual_1 = actual / "staged_f1.bam"
    staged_in_actual_2 = actual / "staged_f2.bam"
    staged_in_actual_1.symlink_to(t_b1)
    staged_in_actual_2.symlink_to(t_b2)
    shutil.copy2(direct_b1.with_suffix(".bam.bai"), actual / "staged_f1.bam.bai")
    shutil.copy2(direct_b2.with_suffix(".bam.bai"), actual / "staged_f2.bam.bai")

    trav_staged_1 = lexical_link / ".." / "staged_f1.bam"
    trav_staged_2 = lexical_link / ".." / "staged_f2.bam"
    out_trav_staged = tmp_path / "out_trav_staged"
    cp_ts = _run_cli(
        [
            "-o",
            str(out_trav_staged),
            "-c",
            "0.5",
            "-m",
            "BH",
            "--assembly",
            "synth_r11",
            str(gff),
            str(trav_staged_1),
            str(trav_staged_2),
        ]
    )
    assert cp_ts.returncode == 0, cp_ts.stderr
    ts_bundle = load_result_bundle(
        out_trav_staged / "artifacts" / "manifest.json", verify_hashes=True
    )
    assert ts_bundle.events.to_dicts() == direct_bundle.events.to_dicts()
    assert ts_bundle.coverage.to_dicts() == direct_bundle.coverage.to_dicts()
    assert ts_bundle.junctions.to_dicts() == direct_bundle.junctions.to_dicts()


def test_r10_f01_preserves_sample_binding_rejections_and_prior_bundle(tmp_path: Path) -> None:
    """Path traversal fix must retain all sample-binding rejections and preserve prior bundles."""
    actual = tmp_path / "actual"
    actual_child = actual / "child"
    actual_child.mkdir(parents=True)
    gff, b1_a, b2_a = _write_two_gene_fixture(actual)

    b1_b = actual / "f1_rep2.bam"
    b2_b = actual / "f2_rep2.bam"
    shutil.copy2(b1_a, b1_b)
    shutil.copy2(b1_a.with_suffix(".bam.bai"), b1_b.with_suffix(".bam.bai"))
    shutil.copy2(b2_a, b2_b)
    shutil.copy2(b2_a.with_suffix(".bam.bai"), b2_b.with_suffix(".bam.bai"))

    lexical = tmp_path / "lexical"
    lexical.mkdir()
    lexical_link = lexical / "link"
    lexical_link.symlink_to(actual_child)

    trav_f1_a = lexical_link / ".." / "f1.bam"
    trav_f1_b = lexical_link / ".." / "f1_rep2.bam"
    trav_f2_a = lexical_link / ".." / "f2.bam"
    trav_f2_b = lexical_link / ".." / "f2_rep2.bam"

    cfg = IDiffIRRunConfig(
        genemodel=gff,
        factor1bamfiles=(trav_f1_a, trav_f1_b),
        factor2bamfiles=(trav_f2_a, trav_f2_b),
        outdir=tmp_path / "bound_out",
        coverage=0.5,
        mult_test=MultipleTestMethod.BH,
        event=EventType.IR,
        reference_assembly="synth_r11",
        inference_mode=InferenceMode.HISTORICAL_EXPLORATORY,
    )
    preflight = validate_bam_inputs(cfg.factor1bamfiles, cfg.factor2bamfiles)
    catalog = load_annotations(cfg.genemodel, reference_assembly="synth_r11")
    genes = makeModels(catalog, cfg.outdir, verbose=False)
    computeIRStatistics(
        genes,
        cfg.to_namespace(),
        preflight.valid_chroms,
        preflight.factor1_norm_factors,
        preflight.factor2_norm_factors,
    )
    art_dir = tmp_path / "accepted_artifacts"
    manifest_path = write_result_artifacts(
        catalog=catalog,
        gene_records=genes,
        config=cfg,
        preflight=preflight,
        artifact_dir=art_dir,
    )
    assert load_result_bundle(manifest_path, verify_hashes=True).manifest.schema_version == "2.0.0"
    prior_hashes = _tree_hashes(art_dir)

    # 1. Different operational BAM entry alias to same canonical target -> rejected
    alias_f1 = actual / "alias_f1.bam"
    alias_f1.symlink_to(b1_a)
    shutil.copy2(b1_a.with_suffix(".bam.bai"), actual / "alias_f1.bam.bai")
    with pytest.raises(ValueError, match="operational path mismatch"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg.model_copy(
                update={"factor1bamfiles": (lexical_link / ".." / "alias_f1.bam", trav_f1_b)}
            ),
            preflight=preflight,
            artifact_dir=art_dir,
        )
    assert _tree_hashes(art_dir) == prior_hashes

    # 2. Swapped factor assignments -> rejected
    with pytest.raises(ValueError, match="mismatch"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg.model_copy(
                update={
                    "factor1bamfiles": (trav_f2_a, trav_f2_b),
                    "factor2bamfiles": (trav_f1_a, trav_f1_b),
                }
            ),
            preflight=preflight,
            artifact_dir=art_dir,
        )
    assert _tree_hashes(art_dir) == prior_hashes

    # 3. Within-factor replicate reordering -> rejected
    with pytest.raises(ValueError, match="mismatch"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg.model_copy(update={"factor1bamfiles": (trav_f1_b, trav_f1_a)}),
            preflight=preflight,
            artifact_dir=art_dir,
        )
    assert _tree_hashes(art_dir) == prior_hashes

    # 4. Sample-count mismatch -> rejected
    with pytest.raises(ValueError, match="count mismatch"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg.model_copy(update={"factor1bamfiles": (trav_f1_a,)}),
            preflight=preflight,
            artifact_dir=art_dir,
        )
    assert _tree_hashes(art_dir) == prior_hashes

    # 5. Stale SHA-256 fingerprint after in-place replacement -> rejected
    shutil.copy2(b2_a, b1_a)
    shutil.copy2(b2_a.with_suffix(".bam.bai"), b1_a.with_suffix(".bam.bai"))
    with pytest.raises(ValueError, match="SHA-256|fingerprint"):
        write_result_artifacts(
            catalog=catalog,
            gene_records=genes,
            config=cfg,
            preflight=preflight,
            artifact_dir=art_dir,
        )
    assert _tree_hashes(art_dir) == prior_hashes
