#!/usr/bin/env python
#    Convert SAM to indexed, sorted BAM file using pysam.samtools
#    Copyright (C) 2015  Michael Hamilton
"""Convert a SAM file to a coordinate-sorted, indexed BAM file via ``pysam.samtools``."""

from __future__ import annotations

import sys
import time
from argparse import ArgumentParser
from collections.abc import Sequence
from pathlib import Path

import pysam.samtools


def write_status(status: str) -> None:
    """Write a timestamped status message to stderr."""
    sys.stderr.write(f"<{time.asctime()}> {status}\n")


def convert(
    samfile: Path,
    bamfile: Path,
    *,
    verbose: bool = False,
    processors: int = 1,
    memory_gb: int = 2,
) -> Path:
    """Convert ``samfile`` into a coordinate-sorted, indexed BAM at ``bamfile``."""
    if not samfile.is_file():
        raise FileNotFoundError(f"SAM input file not found: {samfile}")
    if processors < 1:
        raise ValueError("processors must be >= 1")
    if memory_gb < 1:
        raise ValueError("memory_gb must be >= 1")

    start = time.monotonic()
    bamfile.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        write_status(f"Sorting and converting {samfile} -> {bamfile}")

    pysam.samtools.sort(
        "-@",
        str(processors),
        "-m",
        f"{memory_gb}G",
        "-O",
        "bam",
        "-o",
        str(bamfile),
        str(samfile),
        catch_stdout=False,
    )
    if verbose:
        write_status(f"Indexing {bamfile}")
    pysam.samtools.index("-@", str(processors), str(bamfile), catch_stdout=False)
    if verbose:
        elapsed_min = (time.monotonic() - start) / 60.0
        write_status(f"Elapsed time: {elapsed_min:.2f} minutes.")
    return bamfile


def build_parser() -> ArgumentParser:
    """Build argument parser for ``convertSam.py``."""
    parser = ArgumentParser(description="Generate sorted BAM and index files for a SAM file.")
    parser.add_argument("samfile", type=Path, help="Input SAM file to convert")
    parser.add_argument(
        "-o",
        "--outfile",
        dest="bamfile",
        type=Path,
        default=None,
        help="Output BAM file path [default: <samfile>.bam]",
    )
    parser.add_argument(
        "-p",
        "--procs",
        dest="procs",
        type=int,
        default=1,
        help="Number of threads for sorting and indexing [default: 1]",
    )
    parser.add_argument(
        "-m",
        "--memory",
        dest="memory",
        type=int,
        default=2,
        help="Max memory per thread in GB [default: 2]",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="Print verbose status output",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run SAM-to-sorted-indexed-BAM conversion."""
    args = build_parser().parse_args(argv)
    target = args.bamfile if args.bamfile is not None else args.samfile.with_suffix(".bam")
    convert(
        args.samfile,
        target,
        verbose=bool(args.verbose),
        processors=int(args.procs),
        memory_gb=int(args.memory),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
