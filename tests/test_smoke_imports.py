"""Smoke tests verifying all maintained iDiffIR modules and CLIs import cleanly."""

from __future__ import annotations

import importlib
import importlib.util
from pathlib import Path
from types import ModuleType

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load_script_module(module_name: str, relative_path: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(module_name, ROOT / relative_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.smoke
def test_core_modules_import() -> None:
    modules = [
        "iDiffIR",
        "iDiffIR.annotation",
        "iDiffIR.BamfileIO",
        "iDiffIR.config",
        "iDiffIR.execution",
        "iDiffIR.genomespy",
        "iDiffIR.IntronModel",
        "iDiffIR.multi_test",
        "iDiffIR.observability",
        "iDiffIR.results",
        "iDiffIR.Stat",
        "iDiffIR.splice_core",
        "iDiffIR.splice_core.events",
        "iDiffIR.splice_core.filtering",
        "iDiffIR.splice_core.graph",
    ]
    for module_name in modules:
        importlib.import_module(module_name)

    load_script_module("script_idiffir", "scripts/idiffir.py")
    load_script_module("script_export_genomespy_spec", "scripts/export_genomespy_spec.py")
    load_script_module("script_convert_sam", "scripts/convertSam.py")
    load_script_module("script_get_depths", "scripts/getDepths.py")
    load_script_module("script_get_gene_expression", "scripts/get_gene_expression.py")
    load_script_module("script_get_intron_expression", "scripts/get_intron_expression.py")
    load_script_module("script_train_splice_site_svm", "scripts/train_splice_site_svm.py")
