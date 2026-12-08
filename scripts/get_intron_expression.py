#!/usr/bin/env python
#    Author: Mike Hamilton, Colorado State University, 2013
"""Compute per-gene and per-intron expression summaries across retained and excised introns."""

from __future__ import annotations

from argparse import ArgumentParser
from collections.abc import Sequence
from pathlib import Path

import numpy

from iDiffIR.annotation import (
    EvidenceAvailability,
    ensure_safe_output_target,
    load_annotations,
    safe_write_text,
    validate_reference_compatibility,
)
from iDiffIR.BamfileIO import getDepthsFromBamfiles, validate_bam_inputs
from iDiffIR.IntronModel import makeModels


def fileList(raw: str) -> list[str]:
    """Split a colon-separated path string into stripped path tokens."""
    return [token.strip() for token in raw.strip().split(":") if token.strip()]


def build_parser() -> ArgumentParser:
    """Build argument parser for ``get_intron_expression.py``."""
    parser = ArgumentParser(description="Compute per-gene and per-intron mean read depth.")
    parser.add_argument(
        "-v", "--verbose", action="store_true", default=False, help="verbose output"
    )
    parser.add_argument("-p", "--procs", type=int, default=1, help="worker count [default: 1]")
    parser.add_argument(
        "-o",
        "--outfile",
        type=Path,
        default=Path("intron_expression.txt"),
        help="output TSV file path",
    )
    parser.add_argument("genemodel", type=Path, help="gene model file (GFF3/GTF)")
    parser.add_argument("factor1bamfiles", type=fileList, help="colon-separated factor 1 BAM paths")
    parser.add_argument("factor2bamfiles", type=fileList, help="colon-separated factor 2 BAM paths")
    return parser


def compute_intron_expression_table(
    genemodel: Path,
    factor1_bams: Sequence[Path],
    factor2_bams: Sequence[Path],
    outfile: Path,
    *,
    verbose: bool = False,
) -> Path:
    """Write tab-separated per-intron expression rows to ``outfile``."""
    for path in (genemodel, *factor1_bams, *factor2_bams):
        if not path.is_file():
            raise FileNotFoundError(f"Required input file not found: {path}")

    ensure_safe_output_target(outfile)
    preflight = validate_bam_inputs(factor1_bams, factor2_bams)
    catalog = load_annotations(genemodel, outdir=outfile.parent)
    compat = validate_reference_compatibility(
        catalog=catalog,
        reference_contigs=preflight.contig_lengths,
        source_label="BAM",
    )
    gene_records = makeModels(catalog, None, verbose=verbose, exonic=False, procs=1)

    lines: list[str] = [
        "geneID\tchrom\tintronStart\tintronEnd\tknownRetained\t"
        "f1Exp_gene\tf2Exp_gene\tf1Exp_intron\tf2Exp_intron\tstatus\n"
    ]
    for gene in gene_records:
        if gene.chrom not in compat.assessable_contigs:
            for idx, (s, e) in enumerate(gene.introns):
                if e <= s:
                    continue
                int_s, int_e = gene.intronsR[idx][0], gene.intronsR[idx][1] - 1
                lines.append(
                    f"{gene.gid}\t{gene.chrom}\t{int_s}\t{int_e}\t{gene.retained[idx]}\t"
                    f"-\t-\t-\t-\t{EvidenceAvailability.MISSING_REFERENCE_CONTIG.value}\n"
                )
            continue
        f1_ev, f2_ev, _f1_j, _f2_j = getDepthsFromBamfiles(gene, factor1_bams, factor2_bams)
        if f1_ev.size == 0 or f2_ev.size == 0 or not gene.exonsI:
            for idx, (s, e) in enumerate(gene.introns):
                if e <= s:
                    continue
                int_s, int_e = gene.intronsR[idx][0], gene.intronsR[idx][1] - 1
                lines.append(
                    f"{gene.gid}\t{gene.chrom}\t{int_s}\t{int_e}\t{gene.retained[idx]}\t"
                    "-\t-\t-\t-\tunassessable\n"
                )
            continue
        f1_c = numpy.array(
            [
                [float(f1_ev[i][s : (e + 1)].mean()) for s, e in gene.exonsI]
                for i in range(len(f1_ev))
            ]
        ).mean(0)
        f2_c = numpy.array(
            [
                [float(f2_ev[i][s : (e + 1)].mean()) for s, e in gene.exonsI]
                for i in range(len(f2_ev))
            ]
        ).mean(0)
        f1_depth = float(numpy.mean(f1_c))
        f2_depth = float(numpy.mean(f2_c))

        for idx, (s, e) in enumerate(gene.introns):
            if e <= s:
                continue
            int_s, int_e = gene.intronsR[idx][0], gene.intronsR[idx][1] - 1
            f1_int = float(numpy.mean([float(f1_ev[r][s:e].mean()) for r in range(len(f1_ev))]))
            f2_int = float(numpy.mean([float(f2_ev[r][s:e].mean()) for r in range(len(f2_ev))]))
            lines.append(
                f"{gene.gid}\t{gene.chrom}\t{int_s}\t{int_e}\t{gene.retained[idx]}\t"
                f"{f1_depth:f}\t{f2_depth:f}\t{f1_int:f}\t{f2_int:f}\t"
                f"{EvidenceAvailability.ASSESSED.value}\n"
            )
    return safe_write_text(outfile, "".join(lines))


def main(argv: Sequence[str] | None = None) -> int:
    """Run per-intron expression summary extraction."""
    args = build_parser().parse_args(argv)
    compute_intron_expression_table(
        args.genemodel,
        [Path(p) for p in args.factor1bamfiles],
        [Path(p) for p in args.factor2bamfiles],
        args.outfile,
        verbose=bool(args.verbose),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
