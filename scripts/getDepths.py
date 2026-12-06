#!/usr/bin/env python
#    iDiffIR- identifying differential intron retention (IR) from RNA-seq
#    Copyright (C) 2015  Michael Hamilton
"""Extract per-chromosome read depths and splice junctions from an indexed BAM file."""

from __future__ import annotations

import gzip
import sys
from argparse import ArgumentParser
from collections import defaultdict
from collections.abc import Sequence
from pathlib import Path

import numpy
import pysam

from iDiffIR.BamfileIO import DepthArray, JunctionCounts, processRead


def build_parser() -> ArgumentParser:
    """Build CLI argument parser for ``getDepths.py``."""
    parser = ArgumentParser(description="Extract chromosomal read depths and splice junctions.")
    parser.add_argument(
        "-o",
        "--output-dir",
        dest="outdir",
        type=Path,
        default=Path("iDiffIR_counts"),
        help="output directory path [default: iDiffIR_counts]",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="verbose status output",
    )
    parser.add_argument(
        "bamfile_in",
        type=Path,
        help="sorted, indexed BAM file",
    )
    return parser


def _safe_chrom_stem(chromosome: str, *, disambiguate: bool) -> str:
    import hashlib
    import re

    safe = re.sub(r"[^A-Za-z0-9._-]", "_", chromosome).strip(".") or "contig"
    if disambiguate or safe != chromosome or safe in {".", ".."}:
        digest = hashlib.sha256(chromosome.encode("utf-8")).hexdigest()[:8]
        return f"{safe}_{digest}"
    return safe


def _write_chromosome_outputs(
    outdir: Path,
    chromosome: str,
    depths: DepthArray,
    junctions: JunctionCounts,
    *,
    disambiguate: bool = False,
) -> None:
    chrom_key = _safe_chrom_stem(chromosome, disambiguate=disambiguate)
    cnt_path = outdir / f"{chrom_key}.cnt.gz"
    jct_path = outdir / f"{chrom_key}.jct.gz"
    for target in (cnt_path, jct_path):
        if target.is_symlink():
            raise ValueError(f"Refusing to overwrite symlink output file: '{target}'.")
    with gzip.open(cnt_path, "wt", encoding="utf-8") as cnt_out:
        cnt_out.write(" ".join(str(int(val)) for val in depths))
        cnt_out.write("\n")
    with gzip.open(jct_path, "wt", encoding="utf-8") as jct_out:
        for (start, end), count in sorted(junctions.items()):
            jct_out.write(f"{start}\t{end}\t{count}\n")


def extract_bam_depths(bam_path: Path, outdir: Path, *, verbose: bool = False) -> list[str]:
    """Write ``<chrom>.cnt.gz`` and ``<chrom>.jct.gz`` for each contig with reads."""
    if not bam_path.is_file():
        raise FileNotFoundError(f"BAM file not found: {bam_path}")
    outdir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []

    with pysam.AlignmentFile(str(bam_path), "rb") as bamfile:
        if not bamfile.has_index():
            raise ValueError(f"BAM file '{bam_path}' must be indexed.")
        lower_counts: defaultdict[str, int] = defaultdict(int)
        for ref in bamfile.references:
            lower_counts[str(ref).lower()] += 1
        for chrom, length in zip(bamfile.references, bamfile.lengths, strict=True):
            depths: DepthArray = numpy.zeros(int(length), dtype=int)
            junctions: defaultdict[tuple[int, int], int] = defaultdict(int)
            read_count = 0
            for read in bamfile.fetch(chrom):
                if read.is_unmapped:
                    continue
                processRead(read, depths, junctions, 0, int(length))
                read_count += 1
            if read_count == 0:
                continue
            _write_chromosome_outputs(
                outdir,
                str(chrom),
                depths,
                dict(junctions),
                disambiguate=lower_counts[str(chrom).lower()] > 1,
            )
            written.append(str(chrom))
            if verbose:
                nonzero = int(numpy.sum(depths > 0))
                sys.stderr.write(
                    f"{chrom}: reads={read_count:,} nonzero={nonzero:,}/{length:,} "
                    f"junctions={len(junctions):,}\n"
                )
    return written


def main(argv: Sequence[str] | None = None) -> int:
    """Run chromosomal depth/junction extraction."""
    args = build_parser().parse_args(argv)
    extract_bam_depths(args.bamfile_in, args.outdir, verbose=bool(args.verbose))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
