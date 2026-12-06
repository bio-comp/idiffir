# Contributing to iDiffIR

## Runtime and Authority

- **Python:** CPython 3.14 only (`requires-python = ">=3.14,<3.15"`).
- **Architecture (IDIR-D-004 / IDIR-D-008):** Standalone Python 3.14 package with zero `SpliceGrapher` dependency and no legacy Matplotlib/Seaborn/Plotly/Altair plotting backend. Visualization uses versioned result artifacts (`manifest.json` + Polars Parquet tables) and GenomeSpy 1.3.0 JSON specifications (`idiffir-genomespy`), with shared renderer/workbench qualification governed under `bio-comp/evidiome#56`.
- **Governance:** GitHub owns engineering issues, PRs, code, and CI; scientific governance decisions (`IDIR-D-001` through `IDIR-D-008`) live in the project governance documents.

## Workflow

1. Open or reference a GitHub issue for each discrete change.
2. Create a dedicated feature branch from the integration branch.
3. Open a PR referencing the issue after passing all required local gates.
4. Keep `AGENTS.md` local-only (ignored by `.gitignore`).

## Community Conduct

Follow `CODE_OF_CONDUCT.md` in all project interactions.

## Local Setup

```bash
uv lock --check
uv sync --locked --group dev
prek validate-config .pre-commit-config.yaml
git config core.hooksPath .githooks
```

## Required Verification

All checks below must pass on the exact outgoing commit before pushing (also enforced by `prek` via `scripts/check_before_push.py`):

```bash
uv run --locked python -W error::SyntaxWarning -m compileall -f -q iDiffIR scripts tests
uv run --locked ruff check --no-fix .
uv run --locked ruff format --check .
uv run --locked mypy iDiffIR scripts tests
uv run --locked pytest -m "not performance" --cov
uv run --locked pytest -m performance --no-cov
uv build --wheel --no-build-isolation
```

## Style and Refactoring

- Follow repository conventions from `pyproject.toml`, `NOTICE`, and local `AGENTS.md`.
- Maintain strict type annotations (`mypy`), Pydantic v2 boundary models, Polars/Parquet analytical artifacts, non-exporting default Logfire observability, and `skops` classifier trust boundaries.
- Never weaken coverage (`>=85%` combined branch+statement), typing, lint, or security gates.
