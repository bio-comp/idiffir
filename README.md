# iDiffIR

iDiffIR identifies differential intron retention from RNA-seq data.

## Python Support

iDiffIR targets **CPython 3.14** (`requires-python = ">=3.14,<3.15"`). Earlier Python series (2.x and 3.9–3.13) are not supported.

## Installation and Development with `uv`

### Locked Setup

```bash
uv sync --locked --group dev
```

This creates the project virtual environment and installs pinned runtime and development dependencies from `uv.lock`.

### Verification Commands

```bash
uv lock --check
uv run --no-sync python -W error::SyntaxWarning -m compileall -f -q iDiffIR scripts tests
uv run --no-sync ruff check --no-fix .
uv run --no-sync ruff format --check .
uv run --no-sync mypy iDiffIR scripts tests
uv run --no-sync pytest -m "not performance" --cov --cov-report=term
uv build --wheel
```

### Local Git Hooks (`prek`)

```bash
prek validate-config
prek install --hook-type pre-commit --hook-type pre-push
```

`pre-commit` runs fast staged Ruff lint/format checks; `pre-push` invokes `scripts/check_before_push.py`.

### Structured Diagnostics (Non-Exporting Logfire)

iDiffIR configures Logfire for local non-exporting structured diagnostics by default (`send_to_logfire=False` even if external tokens exist in the environment). Layered environment settings use the `IDIFFIR_` prefix (e.g., `IDIFFIR_LOG_LEVEL=debug`, `IDIFFIR_CONSOLE_LOGGING=true`).

## Packaging & Licensing

- Packaging uses PEP 621 metadata in `pyproject.toml` with `hatchling`.
- iDiffIR is distributed under the GNU GPLv3; see `LICENSE`.
- Embedded legacy SpliceGrapher components carry a separate LGPL notice under `iDiffIR/SpliceGrapher/LICENSE`.

## Documentation

- Project docs source lives under `doc/`.
- Read the Docs hosting is tracked in Issue `#47`.

## Release Notes

### 0.4.0 (In Progress — Issue #63)

- Hard cutover to CPython 3.14 with locked `uv` synchronization (`pysam>=0.24.1` / HTSlib 1.24).
- Added Pydantic v2 boundary models (`iDiffIR/config.py`, `model_schema.py`, `SpliceSiteModelMetadata`) and non-exporting Logfire observability (`iDiffIR/observability.py`).
- Fixed Python 3 `filter` iterator exhaustion in `iDiffIR/Stat.py` junction sums.
- Replaced unbounded blocking `Queue.get()` loops in `iDiffIR/Stat.py` with managed worker lifecycle execution (`iDiffIR/execution.py`).
- Replaced `skops` auto-trust with an explicit version-qualified type allowlist and added ZIP/config path-containment checks in `sklearn_migration.py`.
- Added strict invalid-BAM validation (zero mapped reads, missing index, disjoint chromosomes) and CPython 3.14 SQLite connection cleanup.
