#!/usr/bin/env python
#    iDiffIR- identifying differential intron retention (IR) from RNA-seq
#    Copyright (C) 2015  Michael Hamilton
#
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
"""Main iDiffIR CLI for standalone differential intron-retention and exon-skipping analysis."""

from __future__ import annotations

import sys
from argparse import ArgumentParser, Namespace
from collections.abc import Sequence
from pathlib import Path

from pydantic import ValidationError

from iDiffIR.annotation import (
    AnnotationCatalog,
    load_annotations,
    reconcile_assembly_declaration,
    validate_reference_compatibility,
)
from iDiffIR.BamfileIO import BamPreflightSummary, validate_bam_inputs
from iDiffIR.config import EventType, IDiffIRRunConfig, InferenceMode, MultipleTestMethod
from iDiffIR.genomespy import export_genomespy_specs_batch
from iDiffIR.IntronModel import ExonModel, IntronModel, makeModels
from iDiffIR.observability import (
    configure_observability,
    emit_event,
    emit_exception,
    operation_span,
)
from iDiffIR.results import (
    ExecutionStatus,
    InferenceQualificationState,
    QualificationNotice,
    fullTexTable,
    fullTexTableSE,
    summary,
    summarySE,
    write_qualification_notice,
    write_result_artifacts,
    writeAll,
    writeAllSE,
    writeLists,
)
from iDiffIR.Stat import (
    DegenerateNullInferenceError,
    computeIRStatistics,
    computeSEStatistics,
)


def fileList(raw: str) -> list[str]:
    """Split a colon-separated path string into stripped path tokens."""
    return [token.strip() for token in raw.strip().split(":") if token.strip()]


def build_parser() -> ArgumentParser:
    """Build the command-line parser for ``idiffir.py``."""
    parser = ArgumentParser(description="Identify differentially expressed introns or exons.")
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="verbose status output to stderr [default: quiet]",
    )
    parser.add_argument(
        "-l",
        "--factorlabel",
        dest="factorlabels",
        action="store",
        nargs=2,
        type=str,
        default=["factor1", "factor2"],
        help="factor labels, e.g. -l Mutant Wildtype",
        metavar="FACTORLABEL",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        dest="outdir",
        action="store",
        default="iDiffIR_output",
        help="output directory path [default: iDiffIR_output]",
    )
    parser.add_argument(
        "-k",
        "--krange",
        dest="krange",
        action="store",
        default=[2, 6],
        type=int,
        nargs=2,
        help="kmin kmax pseudocount exponent range [default: 2 6]",
    )
    parser.add_argument(
        "-c",
        "--coverage",
        dest="coverage",
        action="store",
        default=0.99,
        type=float,
        help="minimum covered fraction cutoff [default: 0.99]",
    )
    parser.add_argument(
        "-d",
        "--dexpThresh",
        dest="dexpThresh",
        action="store",
        default=10.0,
        type=float,
        help="differential gene expression threshold [default: 10.0]",
    )
    parser.add_argument(
        "-p",
        "--procs",
        dest="procs",
        action="store",
        default=1,
        type=int,
        help="number of worker processes [default: 1]",
    )
    parser.add_argument(
        "-f",
        "--fdrlevel",
        dest="fdrlevel",
        action="store",
        default=0.05,
        type=float,
        help="FDR significance cutoff [default: 0.05]",
    )
    parser.add_argument(
        "-m",
        "--multTest",
        dest="multTest",
        choices=["BF", "BH", "QV"],
        type=str,
        default="QV",
        help="multiple-testing method (BF, BH, QV) [default: QV]",
    )
    parser.add_argument(
        "-e",
        "--event",
        choices=["IR", "SE"],
        type=str,
        default="IR",
        help="event class to test (IR or SE) [default: IR]",
    )
    parser.add_argument(
        "--assembly",
        dest="reference_assembly",
        type=str,
        default="unspecified",
        help="reference genome assembly identifier recorded in artifacts",
    )
    parser.add_argument(
        "--no-artifacts",
        dest="write_artifacts",
        action="store_false",
        default=True,
        help="skip writing versioned Parquet/manifest result artifacts",
    )
    parser.add_argument(
        "--genomespy-spec",
        dest="export_genomespy_specs",
        action="store_true",
        default=False,
        help="export GenomeSpy 1.3.0 JSON locus specs for tested genes",
    )
    parser.add_argument(
        "--inference-mode",
        dest="inference_mode",
        choices=[mode.value for mode in InferenceMode],
        type=str,
        default=InferenceMode.HISTORICAL_EXPLORATORY.value,
        help=(
            "explicit inference mode: historical_exploratory (default, unqualified) or "
            "historical_reproduction (legacy parity reproduction)"
        ),
    )
    parser.add_argument(
        "genemodel",
        type=str,
        help="gene model file: NAME.gtf[.gz] | NAME.gff3[.gz]",
    )
    parser.add_argument(
        "factor1bamfiles",
        type=fileList,
        help="colon-separated BAM paths for factor 1 replicates",
    )
    parser.add_argument(
        "factor2bamfiles",
        type=fileList,
        help="colon-separated BAM paths for factor 2 replicates",
    )
    return parser


def parse_config(argv: Sequence[str] | None = None) -> IDiffIRRunConfig:
    """Parse and Pydantic-validate CLI arguments."""
    args = build_parser().parse_args(argv)
    try:
        return IDiffIRRunConfig(
            genemodel=Path(args.genemodel),
            factor1bamfiles=tuple(Path(p) for p in args.factor1bamfiles),
            factor2bamfiles=tuple(Path(p) for p in args.factor2bamfiles),
            outdir=Path(args.outdir),
            factorlabels=(str(args.factorlabels[0]), str(args.factorlabels[1])),
            krange=(int(args.krange[0]), int(args.krange[1])),
            coverage=float(args.coverage),
            dexp_thresh=float(args.dexpThresh),
            procs=int(args.procs),
            fdrlevel=float(args.fdrlevel),
            mult_test=MultipleTestMethod(args.multTest),
            event=EventType(args.event),
            verbose=bool(args.verbose),
            reference_assembly=str(args.reference_assembly),
            write_artifacts=bool(args.write_artifacts),
            export_genomespy_specs=bool(args.export_genomespy_specs),
            inference_mode=InferenceMode(args.inference_mode),
        )
    except ValidationError as exc:
        emit_exception("idiffir_invalid_arguments", exc)
        raise ValueError(f"Argument Errors: {exc}") from exc


def writeStatus(status: str, verbose: bool = False) -> None:
    """Write a formatted status banner to stderr when ``verbose`` is True."""
    if not verbose:
        return
    bar = "-" * (len(status) + 2)
    sys.stderr.write(f"{bar}\n {status} \n{bar}\n")


def _export_specs_if_requested(
    manifest_path: Path,
    gene_records: Sequence[IntronModel],
    outdir: Path,
    assembly: str,
) -> None:
    tested_gene_ids = [
        gene.gid
        for gene in gene_records
        if gene.IRGTested or (isinstance(gene, ExonModel) and gene.SEGTested)
    ]
    if not tested_gene_ids:
        return
    export_genomespy_specs_batch(
        manifest_path,
        gene_ids=tested_gene_ids,
        output_dir=outdir / "genomespy",
        expected_assembly=assembly,
        verify_hashes=True,
    )


def _persist_undefined_inference_bundle(
    *,
    config: IDiffIRRunConfig,
    catalog: AnnotationCatalog,
    gene_records: Sequence[IntronModel],
    preflight: BamPreflightSummary,
    error: DegenerateNullInferenceError,
) -> tuple[Path | None, bool]:
    """Durably persist undefined-inference measurements without clobbering prior valid bundles."""
    primary_artifact_dir = config.outdir / "artifacts"
    prior_exists = (primary_artifact_dir / "manifest.json").exists()
    target_dir = (
        config.outdir / "undefined_inference_artifacts" if prior_exists else primary_artifact_dir
    )
    manifest_path: Path | None = None
    if config.write_artifacts or config.export_genomespy_specs:
        manifest_path = write_result_artifacts(
            catalog=catalog,
            gene_records=gene_records,
            config=config,
            preflight=preflight,
            artifact_dir=target_dir,
            execution_status=ExecutionStatus.UNDEFINED_INFERENCE,
            inference_failure_reason=str(error),
        )
    write_qualification_notice(
        config.outdir,
        QualificationNotice(
            inference_mode=config.inference_mode,
            inference_qualification=InferenceQualificationState.UNDEFINED_DEGENERATE_NULL,
            execution_status=ExecutionStatus.UNDEFINED_INFERENCE,
            mult_test=config.mult_test.value,
            event_type=config.event,
            legacy_discovery_lists_written=False,
            inference_failure_reason=str(error),
            artifacts_manifest_path=str(manifest_path) if manifest_path is not None else None,
        ),
    )
    return manifest_path, prior_exists


def _run_analysis(
    config: IDiffIRRunConfig,
    catalog: AnnotationCatalog,
    gene_records: Sequence[IntronModel],
    nspace: Namespace,
    preflight: BamPreflightSummary,
) -> tuple[Path | None, int]:
    a_vals = list(range(config.krange[0], config.krange[1] + 1))
    lists_dir = config.outdir / "lists"
    lists_dir.mkdir(parents=True, exist_ok=True)
    is_reproduction = config.inference_mode == InferenceMode.HISTORICAL_REPRODUCTION

    try:
        if config.event == EventType.IR:
            writeStatus("Computing statistics", config.verbose)
            computeIRStatistics(
                gene_records,
                nspace,
                preflight.valid_chroms,
                preflight.factor1_norm_factors,
                preflight.factor2_norm_factors,
            )
            if is_reproduction:
                summary_dict = summary(gene_records, a_vals, config.fdrlevel)
                fullTexTable(summary_dict, lists_dir)
                writeLists(summary_dict, lists_dir)
            writeAll(gene_records, a_vals, lists_dir)
        else:
            se_records = [rec for rec in gene_records if isinstance(rec, ExonModel)]
            writeStatus("Computing SE statistics", config.verbose)
            computeSEStatistics(
                se_records,
                nspace,
                preflight.valid_chroms,
                preflight.factor1_norm_factors,
                preflight.factor2_norm_factors,
            )
            if is_reproduction:
                summary_dict_se = summarySE(se_records, a_vals, config.fdrlevel)
                fullTexTableSE(summary_dict_se, lists_dir)
            writeAllSE(se_records, a_vals, lists_dir)
    except DegenerateNullInferenceError as deg_exc:
        diag_manifest, preserved_prior = _persist_undefined_inference_bundle(
            config=config,
            catalog=catalog,
            gene_records=gene_records,
            preflight=preflight,
            error=deg_exc,
        )
        prior_msg = " Existing accepted artifacts preserved untouched." if preserved_prior else ""
        sys.stderr.write(
            f"[iDiffIR:undefined_inference] {deg_exc} manifest={diag_manifest}.{prior_msg}\n"
        )
        return diag_manifest, 2

    manifest_path: Path | None = None
    if config.write_artifacts or config.export_genomespy_specs:
        manifest_path = write_result_artifacts(
            catalog=catalog,
            gene_records=gene_records,
            config=config,
            preflight=preflight,
            artifact_dir=config.outdir / "artifacts",
        )
        if config.export_genomespy_specs:
            resolved_asm, _asm_src = reconcile_assembly_declaration(
                caller_assembly=config.reference_assembly,
                header_assembly=preflight.header_assembly,
            )
            _export_specs_if_requested(
                manifest_path,
                gene_records,
                config.outdir,
                resolved_asm,
            )

    exec_status = (
        ExecutionStatus.COMPLETED_HISTORICAL_REPRODUCTION
        if is_reproduction
        else ExecutionStatus.COMPLETED_UNQUALIFIED_HISTORICAL_EXPLORATORY
    )
    write_qualification_notice(
        config.outdir,
        QualificationNotice(
            inference_mode=config.inference_mode,
            inference_qualification=InferenceQualificationState.UNQUALIFIED_HISTORICAL_EXPLORATORY,
            execution_status=exec_status,
            mult_test=config.mult_test.value,
            event_type=config.event,
            legacy_discovery_lists_written=is_reproduction,
            artifacts_manifest_path=str(manifest_path) if manifest_path is not None else None,
        ),
    )
    return manifest_path, 0


def _bootstrap_observability_safely() -> None:
    try:
        configure_observability()
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(
            f"[observability] Bootstrap failed ({type(exc).__name__}); "
            "continuing with observability disabled.\n"
        )


def main(argv: Sequence[str] | None = None) -> int:
    """Execute the standalone iDiffIR differential-splicing pipeline."""
    _bootstrap_observability_safely()
    try:
        config = parse_config(argv)
        nspace = config.to_namespace()
        with operation_span(
            "idiffir_run",
            event=config.event.value,
            procs=config.procs,
            mult_test=config.mult_test.value,
        ):
            try:
                preflight = validate_bam_inputs(config.factor1bamfiles, config.factor2bamfiles)
                reconcile_assembly_declaration(
                    caller_assembly=config.reference_assembly,
                    header_assembly=preflight.header_assembly,
                )
            except ValueError as exc:
                sys.exit(f"Invalid BAM input: {exc}")

            if config.outdir.is_symlink():
                sys.exit(
                    f"Unsafe output directory: refusing to write inside symlink '{config.outdir}'."
                )
            if (config.outdir / "lists").is_symlink():
                sys.exit(
                    "Unsafe output directory: refusing to write inside symlink "
                    f"'{config.outdir / 'lists'}'."
                )
            (config.outdir / "lists").mkdir(parents=True, exist_ok=True)
            writeStatus("Loading models", config.verbose)
            catalog = load_annotations(
                config.genemodel,
                outdir=config.outdir,
                reference_assembly=config.reference_assembly,
            )
            try:
                validate_reference_compatibility(
                    catalog=catalog,
                    reference_contigs=preflight.contig_lengths,
                    source_label="BAM",
                )
            except ValueError as exc:
                sys.exit(f"Incompatible reference/annotation coordinates: {exc}")
            writeStatus("Making reduced models", config.verbose)
            if config.inference_mode == InferenceMode.HISTORICAL_EXPLORATORY:
                sys.stderr.write(
                    "[iDiffIR:qualification] "
                    f"mode={config.inference_mode.value} "
                    "qualification=unqualified_historical_exploratory "
                    f"mult_test={config.mult_test.value} "
                    "qualified_significance_available=false\n"
                )
            gene_records = makeModels(
                catalog,
                config.outdir,
                verbose=config.verbose,
                exonic=config.event == EventType.SE,
                procs=config.procs,
                historical_se_flanks=(
                    config.inference_mode == InferenceMode.HISTORICAL_REPRODUCTION
                ),
            )
            _manifest_path, exit_code = _run_analysis(
                config, catalog, gene_records, nspace, preflight
            )
            emit_event(
                "idiffir_run_completed",
                event=config.event.value,
                gene_count=len(gene_records),
                valid_chroms=len(preflight.valid_chroms),
                exit_code=exit_code,
            )
        return exit_code
    except Exception as exc:
        emit_exception("idiffir_run_failed", exc)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
