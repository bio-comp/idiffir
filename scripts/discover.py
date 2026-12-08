"""Standalone short-read candidate discovery and frozen catalog verification."""

import argparse
from pathlib import Path

import polars as pl

from iDiffIR.discovery import build_catalog
from iDiffIR.discovery_catalog import read_catalog


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="Discover and atomically publish a new catalog")
    build.add_argument("manifest", type=Path)
    build.add_argument("output", type=Path)
    verify = commands.add_parser("verify", help="Independently verify a frozen catalog")
    verify.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "build":
            result = build_catalog(args.manifest, args.output)
        else:
            result, _ = read_catalog(args.output)
    except (OSError, ValueError, pl.exceptions.PolarsError) as exc:
        parser.exit(1, f"Discovery failed: {exc}\n")
    print(result.catalog_id)


if __name__ == "__main__":
    main()
