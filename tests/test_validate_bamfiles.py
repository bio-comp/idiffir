"""Unit tests for BAM input validation across retained iDiffIR modules and scripts."""

from __future__ import annotations

from pathlib import Path

import pytest

from iDiffIR.BamfileIO import validate_bam_inputs
from scripts.get_gene_expression import compute_gene_expression_table
from scripts.get_intron_expression import compute_intron_expression_table


@pytest.mark.unit
def test_missing_bam_paths_fail_explicitly(tmp_path: Path) -> None:
    missing = tmp_path / "does-not-exist.bam"
    gff = tmp_path / "model.gff3"
    gff.write_text("##gff-version 3\n", encoding="utf-8")

    with pytest.raises((FileNotFoundError, OSError)):
        validate_bam_inputs([missing], [missing])

    with pytest.raises(FileNotFoundError):
        compute_gene_expression_table(gff, [missing], [missing], tmp_path / "g.tsv")

    with pytest.raises(FileNotFoundError):
        compute_intron_expression_table(gff, [missing], [missing], tmp_path / "i.tsv")
