"""Standalone short-read candidate discovery and frozen catalog verification."""

import argparse
import sys
from pathlib import Path

import polars as pl

from iDiffIR import observability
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
        logger = observability.configure_observability(console_output=sys.stderr)
    except Exception as exc:
        sys.stderr.write(
            f"[observability] Bootstrap failed ({type(exc).__name__}); "
            "continuing with observability disabled.\n"
        )
        logger = None
    try:
        if args.command == "build":
            result = build_catalog(args.manifest, args.output)
        else:
            result, _ = read_catalog(args.output)
    except Exception as exc:
        observability.emit_exception(
            "idiffir_discovery_failed",
            exc,
            logger=logger,
            include_error_message=False,
            command=args.command,
        )
        if isinstance(exc, (OSError, ValueError, pl.exceptions.PolarsError)):
            parser.exit(1, f"Discovery failed: {exc}\n")
        raise
    observability.emit_event(
        "idiffir_discovery_completed",
        logger=logger,
        command=args.command,
        catalog_id=result.catalog_id,
    )
    print(result.catalog_id)


if __name__ == "__main__":
    main()
