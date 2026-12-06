# iDiffIR

**iDiffIR** is a standalone Python 3.14 package for identifying differential intron retention (IR) and exon skipping (SE) from RNA-seq alignments.

## Architecture & Runtime (0.4.0 Hard Cutover)

- **Python:** CPython **3.14** only (`requires-python = ">=3.14,<3.15"`).
- **Zero SpliceGrapher dependency (IDIR-D-008):** The vendored `iDiffIR/SpliceGrapher/` tree has been completely removed. Annotation loading (`iDiffIR.annotation`), SAM/BAM/CRAM alignment I/O (`iDiffIR.BamfileIO`), NetworkX splice graphs (`iDiffIR.splice_core`), reduced models (`iDiffIR.IntronModel`), and historical statistical testing (`iDiffIR.Stat`) are native standalone modules backed by `gffutils`, `pysam`, `networkx`, `numpy`, `scipy`, `scikit-learn`/`skops`, `pydantic`, and `polars`.
- **GenomeSpy-only visualization seam:** Legacy Matplotlib/SpliceGrapher plotting (`iDiffIR/Plot.py`, `scripts/idiffir_plotter.py`) has been retired. `idiffir.py` writes versioned scientific result artifacts (`artifacts/manifest.json` + Polars Parquet tables covering tested, untested, and unassessable events, exons, per-sample RLE coverage, and splice junctions) and exports GenomeSpy 1.3.0 JSON locus specs via `--genomespy-spec` or `idiffir-genomespy`. Shared GenomeSpy browser/workbench rendering qualification is owned by Evidiome (`bio-comp/evidiome#56`); iDiffIR computation executes with no browser, Matplotlib, or Evidiome dependency.

## Installation and Development with `uv`

```bash
uv sync --locked --group dev
```

### Verification Commands

```bash
uv lock --check
uv run --no-sync python -W error::SyntaxWarning -m compileall -f -q iDiffIR scripts tests
uv run --no-sync ruff check --no-fix .
uv run --no-sync ruff format --check .
uv run --no-sync mypy iDiffIR scripts tests
uv run --no-sync pytest -m "not performance" --cov --cov-report=term
uv build --wheel --no-build-isolation
```

### Local Git Hooks (`prek`)

```bash
prek validate-config
prek install --hook-type pre-commit --hook-type pre-push
```

- `pre-commit` runs fast staged Ruff lint and format checks.
- `pre-push` runs `scripts/check_before_push.py`, qualifying each exact outgoing commit SHA in a clean detached worktree (including locked wheel build and outside-tree install smoke).

### CLI Interfaces & Retired Legacy Scripts

**Retained / Modernized CLIs:**
- `idiffir.py` — Differential IR / SE analysis, legacy text summaries (`lists/`), versioned Parquet/manifest artifacts (`artifacts/`), and optional `--genomespy-spec` export.
- `idiffir-genomespy` (`scripts/export_genomespy_spec.py`) — Export a GenomeSpy 1.3.0 JSON locus spec from a validated `artifacts/manifest.json`.
- `get_gene_expression.py` — Per-gene and retained-intron expression summaries.
- `get_intron_expression.py` — Per-intron expression summaries.
- `getDepths.py` — Chromosomal depth (`.cnt.gz`) and splice-junction (`.jct.gz`) extraction via `pysam`.
- `convertSam.py` — SAM-to-sorted-indexed-BAM conversion via `pysam.samtools`.
- `train_splice_site_svm.py` — Train a `skops`-serialized char-kmer splice-site SVM with validated metadata.

**Retired Legacy CLIs (archived in Git history `4cf6b109`):**
- `idiffir_plotter.py` — Replaced by `artifacts/` + `idiffir-genomespy` (GenomeSpy).
- `make_MISO_IR_GFF.py`, `make_MISO_AS_GFF.py`, `make_MISO_SE_GFF.py`, `run_miso_ir.py` — Obsolete Python-2 MISO wrappers.
- `simulate_IR.py` — Legacy unseeded SpliceGrapher simulator (future generative simulation governed under IDIR-D-007).
- `migrate_classifier_archives.py` — Historical one-time PyML-to-joblib SpliceGrapher archive migration utility.

### Structured Diagnostics (Non-Exporting Logfire)

`iDiffIR.observability.configure_observability()` configures Logfire for local non-exporting structured diagnostics by default (`send_to_logfire=False`) and explicitly blocks both Logfire hosted export and OpenTelemetry OTLP environment exporters (`OTEL_EXPORTER_OTLP_*`, `OTEL_*_EXPORTER`). Layered environment settings use the `IDIFFIR_` prefix.

## Packaging, Licensing & Attribution

- Packaging uses PEP 621 metadata in `pyproject.toml` with `hatchling`.
- iDiffIR is distributed under the GNU GPLv3; see `LICENSE`.
- See `NOTICE` and `CONTRIBUTORS.md` for contributor attribution and historical SpliceGrapher LGPL/GPL archival notices.
