# iDiffIR

**iDiffIR** is a standalone Python 3.14 package for identifying differential intron retention (IR) and exon skipping (SE) from RNA-seq alignments.

## Architecture & Runtime (0.4.0 Hard Cutover)

- **Python:** CPython **3.14** only (`requires-python = ">=3.14,<3.15"`).
- **Zero SpliceGrapher dependency (IDIR-D-008):** The vendored `iDiffIR/SpliceGrapher/` tree has been completely removed. Annotation loading (`iDiffIR.annotation`), SAM/BAM/CRAM alignment I/O (`iDiffIR.BamfileIO`), NetworkX splice graphs (`iDiffIR.splice_core`), reduced models (`iDiffIR.IntronModel`), and historical statistical testing (`iDiffIR.Stat`) are native standalone modules backed by `gffutils`, `pysam`, `networkx`, `numpy`, `scipy`, `scikit-learn`/`skops`, `pydantic`, and `polars`.
- **GenomeSpy-only visualization seam:** Legacy Matplotlib/SpliceGrapher plotting (`iDiffIR/Plot.py`, `scripts/idiffir_plotter.py`) has been retired. `idiffir.py` writes versioned scientific result artifacts (`artifacts/manifest.json` + Polars Parquet tables covering tested, untested, and unassessable events, exons, per-sample RLE coverage, and splice junctions) and exports GenomeSpy 1.3.0 JSON locus specs via `--genomespy-spec` or `idiffir-genomespy`. Shared GenomeSpy browser/workbench rendering qualification is owned by Evidiome (`bio-comp/evidiome#56`); iDiffIR computation executes with no browser, Matplotlib, or Evidiome dependency.

## Scientific Boundaries, Artifact Contracts & Known Limitations

- **Inference modes (`--inference-mode`):**
  - `historical_exploratory` (**default**): Runs the preserved `historical_v0.4` estimator explicitly labeled as `unqualified_historical_exploratory` (`qualified_significance_available=false`), suppresses legacy discovery list/LaTeX files (`allDIR*.txt`, `upDIR*.txt`, `downDIR*.txt`, `dirTable*.tex`), and records complete candidate-event populations in schema `2.0.0` artifacts.
  - `historical_reproduction` (**explicit opt-in**): Preserves legacy parity reproduction behavior (including legacy discovery lists and LaTeX tables) while still marking outputs as scientifically unqualified (`qualified_significance_available=false`) and requiring an explicit `execution_status="completed_historical_reproduction"`.
- **Historical threshold semantics of `-f/--fdrlevel` & `QV`:** The `-f/--fdrlevel` parameter defines a **historical exploratory cutoff** applied to uncalibrated historical adjusted values (`historical_threshold_crossed`), **not** a calibrated FDR or scientifically qualified significance guarantee. In particular, the historical `QV` estimator (`iDiffIR.multi_test.qvalues`) is preserved strictly for parity and can produce $\hat{\pi}_0 = 0$ and `adj_p_value = 0.0` from finite positive p-values. Explicit estimator identity (`historical_v0.4`) and documented limitations (`SCI-01`–`SCI-05`) are recorded in every `artifacts/manifest.json` and `qualification_notice.json`.
- **Artifact schema `2.0.0` & retirement of `significant`:** Schema `2.0.0` is an explicit breaking change from pre-release schema `1.0.0` (schema `1.0.0` bundles and manifests omitting required fields such as `schema_version` or `execution_status` are rejected fail-closed). The ambiguous generic `significant` column has been retired and replaced by `historical_threshold_crossed` (boolean exploratory cutoff crossing) paired with `scientifically_qualified_significant` (always `null` while `qualified_significance_available=false`) and `inference_qualification`. Producer and reader paths share identical cross-field invariants across `inference_mode`, `execution_status`, `inference_qualification`, `inference_failure_reason`, event rows, and population summaries.
- **Qualification notice (`qualification_notice.json`):** Written unconditionally to the run output directory on every completed or undefined-inference CLI execution—even when `--no-artifacts` is supplied—so downstream consumers always have a machine-readable record of `inference_mode`, `execution_status`, `inference_qualification`, `qualified_significance_available=false`, and estimator limitations. `legacy_discovery_lists_written` is `true` only for completed `historical_reproduction` runs (recording `allDIR*.txt`/`dirTable.tex` for `IR` and `dirTableSE.tex` for `SE`) and `false` for `historical_exploratory` and `undefined_inference` runs.
- **Undefined inference (`execution_status="undefined_inference"`):** When the observed population of historical statistics has zero variance (for example, a single eligible event or identical statistics across all eligible events), Z-score standardization is undefined. Instead of fabricating p-values or biological negatives, `idiffir.py` persists schema `2.0.0` diagnostics (`execution_status="undefined_inference"`, `inference_qualification="undefined_degenerate_null"`, non-empty `inference_failure_reason`, null `p_value`/`adj_p_value`/`z_score`/`best_pseudocount_a`, and preserved mixed assessment states for unrelated `untested`/`unassessable` candidates) together with `qualification_notice.json` in the fresh output directory and exits with nonzero status `2`.
- **Single-run output-directory contract:** Every `idiffir.py` invocation requires a fresh non-existent `-o/--output-dir` or a preexisting directory containing **no managed iDiffIR outputs** (genuinely empty directories and unrelated non-managed files are permitted). Exclusive single-run ownership is acquired atomically via `lists/` creation before any scientific persistence begins, so both sequential reuse and concurrent competing invocations targeting a directory with managed outputs (`lists/`, `artifacts/`, `undefined_inference_artifacts/`, `genomespy/`, `.idiffir_cache/`, `qualification_notice.json`, or related managed files) fail closed without modifying winning or prior evidence. (This supersedes the earlier R7 same-directory `undefined_inference_artifacts/` fallback.)
- **Measurement units vs. statistical/biological inference (`iDiffIR.measurement`):** Standalone intron measurement counts query-aligned (`M`/`=`/`X`) CIGAR evidence separately from deletions (`D`) and splicing skips (`N`) in explicit units: `count_unit="read"` / `depth_unit="read_base"` (historical read-level policy) or `count_unit="fragment"` / `depth_unit="fragment_base"` deduplicated by `(RG, QNAME)` (fragment-level policy). Separated evidence counts (intronic body depths, boundary reads, complete-intron spans, excision junctions) represent **alignment-level read/fragment evidence** only—they are neither calibrated transcript-molecule fractions nor scientifically qualified statistical or biological intron-retention calls.
- **Exact reference and sample identity:** Contig, gene, and transcript identifiers are preserved verbatim without silent case normalization. Authoritative reference contig lengths come strictly from BAM headers or indexed FASTA files (never fabricated from annotation extents), and immutable sample/condition identities (`factor1_repN`, `factor2_repN`) are separated from user display labels (`-l`). Cohort measurement reconciles all pairwise shared contigs across samples regardless of whether a universal contig intersection exists, distinguishes missing contigs (`MISSING_EVIDENCE`) from incompatible metadata (`LN`/`M5`/`AS` conflicts), exposes exact target-contig coverage scope (`reference_identity_scope`, `target_contig_present_samples`, `target_contig_missing_samples`), and explicitly marks header `@SQ M5` concordance as non-FASTA verification (`header_md5_verified_against_fasta=false`).
- **Removed SpliceGrapher predicted-graph CLI options (`-g/--graph-dirs`, `-G/--graph-dirs-only`):** These options were SpliceGrapher-specific input interfaces tied to legacy serialized SpliceGrapher prediction directories and were deliberately removed under IDIR-D-008. Their removal retires only the obsolete SpliceGrapher format; the native `iDiffIR.splice_core` graph representation (`IntronSupport.source`) keeps an explicit seam for future annotation-independent splice discovery once designed and approved separately.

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
uv run --no-sync pytest -m performance --no-cov
uv build --wheel --no-build-isolation
```

### Local Git Hooks (`.githooks` + `prek`)

```bash
prek validate-config .pre-commit-config.yaml
git config core.hooksPath .githooks
```

- `.githooks/pre-commit` delegates staged Python files to `prek` (Ruff lint and format checks).
- `.githooks/pre-push` passes Git's **complete native multi-ref stdin stream** directly to `scripts/check_before_push.py --from-stdin`, qualifying **every** non-delete outgoing commit SHA in a clean detached temporary worktree (including locked wheel build and outside-tree deterministic scientific execution).
- `scripts/check_before_push.py` fails closed if outgoing ref identity is missing or truncated (such as under `prek 0.5.10`, which drops refs 2..N on multi-ref pushes) and never silently substitutes `HEAD`.

### CLI Interfaces & Retired Legacy Scripts

**Retained / Modernized CLIs:**
- `idiffir-discover` — Build and independently verify a frozen short-read intron candidate catalog from a pinned reference, discovery BAMs and optional GTF/GFF3. [Discovery inputs and interpretation](docs/discovery.md).
- `idiffir.py` — Differential IR / SE analysis in a fresh/empty single-run output directory, always writing `qualification_notice.json`, writing schema `2.0.0` Parquet/manifest artifacts (`artifacts/`) unless `--no-artifacts` is set, confining legacy discovery lists (`allDIR*.txt`, `dirTable*.tex`) to `--inference-mode historical_reproduction`, exiting with code `2` on undefined degenerate-null inference, and optionally exporting GenomeSpy specs via `--genomespy-spec` (requires explicit `--assembly`).
- `idiffir-genomespy` (`scripts/export_genomespy_spec.py`) — Export a GenomeSpy 1.3.0 JSON locus spec from a validated `artifacts/manifest.json`.
- `get_gene_expression.py` — Per-gene and retained-intron expression summaries.
- `get_intron_expression.py` — Per-intron expression summaries.
- `getDepths.py` — Chromosomal depth (`.cnt.gz`) and splice-junction (`.jct.gz`) extraction via `pysam`.
- `convertSam.py` — SAM-to-sorted-indexed-BAM conversion via `pysam.samtools`.
- `train_splice_site_svm.py` — Train a `skops`-serialized char-kmer splice-site SVM with validated metadata and semantic load-time verification.

**Retired Legacy CLIs (archived in Git history `4cf6b109`):**
- `idiffir_plotter.py` — Replaced by `artifacts/` + `idiffir-genomespy` (GenomeSpy).
- `make_MISO_IR_GFF.py`, `make_MISO_AS_GFF.py`, `make_MISO_SE_GFF.py`, `run_miso_ir.py` — Obsolete Python-2 MISO wrappers.
- `simulate_IR.py` — Legacy unseeded SpliceGrapher simulator (future generative simulation governed under IDIR-D-007).
- `migrate_classifier_archives.py` — Historical one-time PyML-to-joblib SpliceGrapher archive migration utility.

### Structured Diagnostics (Non-Exporting Logfire)

`iDiffIR.observability.configure_observability()` configures Logfire for local non-exporting structured diagnostics by default (`send_to_logfire=False`) and explicitly blocks both Logfire hosted export and OpenTelemetry OTLP environment exporters (`OTEL_EXPORTER_OTLP_*`, `OTEL_*_EXPORTER`). Observability bootstrap and span failures are isolated from valid scientific execution. Layered environment settings use the `IDIFFIR_` prefix.

## Packaging, Licensing & Attribution

- Packaging uses PEP 621 metadata in `pyproject.toml` with `hatchling`.
- iDiffIR is distributed under the GNU GPLv3; see `LICENSE`.
- See `NOTICE` and `CONTRIBUTORS.md` for contributor attribution and historical SpliceGrapher LGPL/GPL archival notices.
