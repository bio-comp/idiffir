============
Get iDiffIR
============

Requirements
============

iDiffIR requires **CPython 3.14** and ``uv`` with locked dependencies managed in
``pyproject.toml`` and ``uv.lock``.

Core runtime dependencies include:

- ``gffutils`` (GFF3/GTF annotation loading)
- ``pysam`` (indexed FASTA and SAM/BAM/CRAM alignment access)
- ``networkx`` (native splice-graph construction)
- ``numpy``, ``scipy``, ``scikit-learn``, ``skops`` (statistical testing and splice-site SVM models)
- ``pydantic``, ``pydantic-settings``, ``polars``, ``logfire`` (validated config, Parquet artifacts, non-exporting default observability)

Legacy ``SpliceGrapher`` and ``matplotlib`` dependencies were permanently retired under
IDIR-D-008 (Issue #63). Visualization uses versioned result artifacts and GenomeSpy 1.3.0
JSON specifications (shared renderer qualification owned by ``bio-comp/evidiome#56``).

Install
=======

.. code-block:: bash

    uv sync --locked
    uv run --locked idiffir.py --help

For development and verification:

.. code-block:: bash

    uv sync --locked --group dev
    uv run --locked pytest -m "not performance" --cov
