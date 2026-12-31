"""Standalone read-level cohort measurement and offline bundle verification."""

import argparse
import sys
from pathlib import Path

import polars as pl

from iDiffIR import observability
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_producer import build_measurements


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="Measure a frozen catalog across declared samples")
    build.add_argument("catalog", type=Path)
    build.add_argument("samples", type=Path)
    build.add_argument("output", type=Path)
    verify = commands.add_parser("verify", help="Verify a measurement bundle offline")
    verify.add_argument("output", type=Path)
    verify.add_argument("--expected-id")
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
            result = build_measurements(args.samples, args.catalog, args.output)
        else:
            result, _ = read_measurements(args.output, expected_id=args.expected_id)
    except Exception as exc:
        observability.emit_exception(
            "idiffir_measurement_failed",
            exc,
            logger=logger,
            include_error_message=False,
            command=args.command,
        )
        if isinstance(exc, FileExistsError):
            parser.exit(1, "Measurement failed: output already exists\n")
        if isinstance(exc, (OSError, ValueError, pl.exceptions.PolarsError)):
            message = (
                f"Measurement failed ({type(exc).__name__}): "
                "invalid input or verification failure\n"
            )
            parser.exit(1, message)
        raise
    observability.emit_event(
        "idiffir_measurement_completed",
        logger=logger,
        command=args.command,
        measurement_id=result.measurement_id,
    )
    print(result.measurement_id)


if __name__ == "__main__":
    main()
