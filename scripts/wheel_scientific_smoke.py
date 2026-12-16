"""Deterministic outside-tree scientific verification for an installed iDiffIR wheel.

Runs inside a temporary directory using an installed wheel virtual environment
to prove:
1. ``iDiffIR`` imports from site-packages (not the source tree) with zero
   ``SpliceGrapher`` or ``matplotlib`` modules available.
2. ``idiffir.py`` executes an end-to-end differential intron retention workflow
   on a deterministic synthetic 2-gene + unrelated-contig fixture.
3. Result artifacts pass full containment, checksum, schema, coordinate, key,
   referential, and population validation, preserve exact unrelated contig
   lengths (no fabrication), and produce expected opposite-sign fold changes.
4. ``idiffir-genomespy`` exports valid GenomeSpy 1.3.0 locus specs with exact
   reference contig lengths and unique sample/condition tracks.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import polars as pl
import pysam

import iDiffIR
from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery_catalog import CatalogManifest, read_catalog
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import REQUIRED_SOURCE_PATHS
from iDiffIR.results import load_result_bundle


def _build_deterministic_fixture(work_dir: Path) -> tuple[Path, Path, Path]:
    gff = work_dir / "wheel_smoke.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tsmoke\tgene\t1\t300\t.\t+\t.\tID=G_up;Name=G_up",
                "chr1\tsmoke\tmRNA\t1\t300\t.\t+\t.\tID=T_up;Parent=G_up",
                "chr1\tsmoke\texon\t1\t100\t.\t+\t.\tID=E1;Parent=T_up",
                "chr1\tsmoke\texon\t201\t300\t.\t+\t.\tID=E2;Parent=T_up",
                "chr1\tsmoke\tgene\t501\t800\t.\t+\t.\tID=G_down;Name=G_down",
                "chr1\tsmoke\tmRNA\t501\t800\t.\t+\t.\tID=T_down;Parent=G_down",
                "chr1\tsmoke\texon\t501\t600\t.\t+\t.\tID=E3;Parent=T_down",
                "chr1\tsmoke\texon\t701\t800\t.\t+\t.\tID=E4;Parent=T_down",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    def _write_bam(name: str, *, ir_up: int, ir_down: int) -> Path:
        raw = work_dir / f"{name}.unsorted.bam"
        final = work_dir / f"{name}.bam"
        header = {
            "HD": {"VN": "1.6"},
            "SQ": [
                {"SN": "chr1", "LN": 1500},
                {"SN": "chr_tiny", "LN": 10},
            ],
        }
        with pysam.AlignmentFile(str(raw), "wb", header=header) as handle:
            idx = 0

            def _emit(pos_0: int, cigar: list[tuple[int, int]]) -> None:
                nonlocal idx
                idx += 1
                seg = pysam.AlignedSegment(handle.header)
                seg.query_name = f"r_{idx}"
                seg.reference_id = 0
                seg.reference_start = pos_0
                seg.cigartuples = cigar
                seq_len = sum(length for op, length in cigar if op == 0)
                seg.query_sequence = "A" * seq_len
                seg.query_qualities = pysam.qualitystring_to_array("I" * seq_len)
                seg.mapping_quality = 60
                handle.write(seg)

            for pos_0 in (10, 210, 510, 710):
                for _ in range(16):
                    _emit(pos_0, [(0, 80)])
            for _ in range(12):
                _emit(60, [(0, 40), (3, 100), (0, 40)])
                _emit(560, [(0, 40), (3, 100), (0, 40)])
            for _ in range(ir_up):
                _emit(110, [(0, 80)])
            for _ in range(ir_down):
                _emit(610, [(0, 80)])
        pysam.sort("-o", str(final), str(raw))
        pysam.index(str(final))
        raw.unlink()
        return final

    bam_f1 = _write_bam("factor1", ir_up=20, ir_down=2)
    bam_f2 = _write_bam("factor2", ir_up=2, ir_down=20)
    return gff, bam_f1, bam_f2


def _discovery_smoke(
    work_dir: Path, venv_bin: Path, template: Path, gff: Path
) -> tuple[Path, CatalogManifest]:
    # Pin the same synthetic reference as the historical smoke. Explicit NH/XS
    # tags on a separate fixture give the discovery policy independent truth.
    fasta = work_dir / "reference.fa"
    contigs = {"chr1": 1500, "chr_tiny": 10}
    fasta.write_text("".join(f">{c}\n{'A' * n}\n" for c, n in contigs.items()))
    bam = work_dir / "discovery.bam"
    with (
        pysam.AlignmentFile(str(template), "rb") as old,
        pysam.AlignmentFile(str(bam), "wb", template=old) as out,
    ):
        for record in old:
            record.set_tag("NH", 1)
            record.set_tag("XS", "+", "A")
            out.write(record)
    pysam.index(str(bam))
    bai = Path(str(bam) + ".bai")
    plan = {
        "schema_version": "1.0.0",
        "reference": {
            "assembly": "wheel_qual_v1",
            "fasta": fasta.name,
            "fasta_sha256": compute_file_sha256(fasta),
            "contigs": [
                {"id": c, "length": n, "sha256": hashlib.sha256(b"A" * n).hexdigest()}
                for c, n in contigs.items()
            ],
        },
        "annotation": {
            "path": gff.name,
            "sha256": compute_file_sha256(gff),
            "assembly": "wheel_qual_v1",
            "release": "toy-wheel",
        },
        "samples": [
            {
                "sample_id": "lib1",
                "library_id": "lib1",
                "specimen_id": "spec1",
                "role": "discovery",
                "bam": bam.name,
                "bam_sha256": compute_file_sha256(bam),
                "index": bai.name,
                "index_sha256": compute_file_sha256(bai),
                "aligner": "synthetic",
                "alignment_provenance": "constructed wheel fixture",
            }
        ],
        "policy": {
            "min_anchor": 8,
            "min_observations": 2,
            "min_specimens": 1,
            "min_mapq": 20,
            "strand": "xs",
            "unique_mapping": "nh1",
        },
    }
    manifest = work_dir / "discovery.json"
    manifest.write_text(json.dumps(plan))
    output = work_dir / "catalog"
    command = str(venv_bin / "idiffir-discover")
    quiet_env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith(("IDIFFIR_", "LOGFIRE_", "OTEL_"))
    }
    quiet_env["IDIFFIR_CONSOLE_LOGGING"] = "false"
    invocations = [
        [command, "build", str(manifest), str(output)],
        [command, "verify", str(output)],
    ]
    completed = [
        subprocess.run(
            args,
            cwd=work_dir,
            env=quiet_env,
            capture_output=True,
            text=True,
            check=False,
        )
        for args in invocations
    ]
    if any(result.returncode != 0 for result in completed):
        raise RuntimeError(f"Installed discovery command failed: {completed}")
    meta, frames = read_catalog(output)
    for result in completed:
        if result.stdout != meta.catalog_id + "\n" or result.stderr:
            raise RuntimeError(f"Unexpected installed discovery output: {result}")

    before_conflict = {path.name: path.read_bytes() for path in output.iterdir()}
    conflict = subprocess.run(
        invocations[0],
        cwd=work_dir,
        env=quiet_env,
        capture_output=True,
        text=True,
        check=False,
    )
    after_conflict = {path.name: path.read_bytes() for path in output.iterdir()}
    if (
        conflict.returncode != 1
        or conflict.stdout
        or "Output already exists" not in conflict.stderr
        or after_conflict != before_conflict
    ):
        raise RuntimeError(f"Installed discovery no-replace contract failed: {conflict}")

    console_env = dict(quiet_env)
    console_env.update(
        IDIFFIR_CONSOLE_LOGGING="true",
        LOGFIRE_TOKEN="pylf_v1_fake_do_not_export",
        LOGFIRE_SEND_TO_LOGFIRE="true",
        OTEL_EXPORTER_OTLP_ENDPOINT="http://127.0.0.1:9",
        OTEL_TRACES_EXPORTER="otlp",
    )
    console_output = work_dir / "console-catalog"
    console_commands = [
        [command, "build", str(manifest), str(console_output)],
        [command, "verify", str(console_output)],
    ]
    for args in console_commands:
        result = subprocess.run(
            args,
            cwd=work_dir,
            env=console_env,
            capture_output=True,
            text=True,
            check=False,
        )
        if (
            result.returncode != 0
            or result.stdout != meta.catalog_id + "\n"
            or result.stderr.count("idiffir_discovery_completed") != 1
            or "idiffir_discovery_failed" in result.stderr
        ):
            raise RuntimeError(f"Installed discovery console diagnostics failed: {result}")
    console_meta, console_frames = read_catalog(console_output)
    if console_meta.catalog_id != meta.catalog_id or any(
        not console_frames[name].equals(frame) for name, frame in frames.items()
    ):
        raise RuntimeError("Console diagnostics changed installed discovery science or identity")

    loci = (
        frames["events"]
        .sort("start0")
        .select("start0", "end0", "strand", "annotated", "alignment_discovered")
    )
    if loci.rows() != [(100, 200, "+", True, True), (600, 700, "+", True, True)]:
        raise RuntimeError(f"Unexpected frozen discovery loci: {loci}")
    if sorted(frames["support"]["passing"]) != [12, 12] or meta.tables["associations"].rows != 2:
        raise RuntimeError("Unexpected installed discovery counts or memberships")
    return output, meta


def _measurement_smoke(
    work_dir: Path, venv_bin: Path, catalog: Path, catalog_manifest: CatalogManifest
) -> None:
    source = work_dir / "discovery.bam"
    bam = work_dir / "measurement.bam"
    with (
        pysam.AlignmentFile(str(source), "rb") as old,
        pysam.AlignmentFile(str(bam), "wb", template=old) as out,
    ):
        for index, record in enumerate(old):
            record.query_name = f"measurement-{index}"
            out.write(record)
    pysam.index(str(bam))
    bai = Path(str(bam) + ".bai")
    sample = {
        "sample_id": "held-out-library",
        "specimen_id": "held-out-specimen",
        "library_id": "held-out-preparation",
        "role": "held_out",
        "bam": bam.name,
        "bam_sha256": compute_file_sha256(bam),
        "index": bai.name,
        "index_sha256": compute_file_sha256(bai),
        "aligner": "synthetic",
        "alignment_provenance": "renamed literal wheel records",
    }
    plan = {
        "schema_version": "1.0.0",
        "expected_catalog_id": catalog_manifest.catalog_id,
        "reference": catalog_manifest.inputs.reference.model_dump(mode="json"),
        "samples": [sample],
        "policy": {
            "strand": "unstranded",
            "count_unit": "alignment_record",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_skip_anchor": 8,
            "min_boundary_anchor": 1,
            "min_informative_records": 1,
        },
    }
    request = work_dir / "measurement.json"
    request.write_text(json.dumps(plan), encoding="utf-8")
    output = work_dir / "measurements"
    quiet_env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith(("IDIFFIR_", "LOGFIRE_", "OTEL_"))
    }
    quiet_env["IDIFFIR_CONSOLE_LOGGING"] = "false"
    command = str(venv_bin / "idiffir-measure")
    built = subprocess.run(
        [command, "build", str(catalog), str(request), str(output)],
        cwd=work_dir,
        env=quiet_env,
        capture_output=True,
        text=True,
        check=False,
    )
    if built.returncode or built.stderr:
        raise RuntimeError(f"Installed measurement build failed: {built}")
    measurement_id = built.stdout.strip()
    verified = subprocess.run(
        [command, "verify", str(output), "--expected-id", measurement_id],
        cwd=work_dir,
        env=quiet_env,
        capture_output=True,
        text=True,
        check=False,
    )
    if (verified.returncode, verified.stdout, verified.stderr) != (0, built.stdout, ""):
        raise RuntimeError(f"Installed measurement verify failed: {verified}")
    meta, tables = read_measurements(output, expected_id=measurement_id)
    if meta.measurement_id != measurement_id:
        raise RuntimeError("Installed measurement identity disagreement")
    if not set(REQUIRED_SOURCE_PATHS) <= {source.path for source in meta.executable.sources}:
        raise RuntimeError("Installed wheel lacks required executable source inventory")
    expected = {
        "raw_skips": 12,
        "passing_skips": 12,
        "left_crossings": 0,
        "right_crossings": 0,
        "complete_spans": 0,
        "informative_records": 12,
        "body_length": 100,
        "assessed_bases": 100,
        "effective_bases": 100,
        "covered_bases": 80,
    }
    expected_aligned = {100: 1600, 600: 160}
    for row in tables["evidence"].sort("start0").to_dicts():
        expected["aligned_read_bases"] = expected_aligned[row["start0"]]
        if {key: row[key] for key in expected} != expected:
            raise RuntimeError(f"Unexpected installed measurement cell: {row}")
    if tables["coverage"].group_by("family_id").len().sort("family_id")["len"].to_list() != [3, 3]:
        raise RuntimeError("Installed measurement depth runs are not canonical")
    substituted = subprocess.run(
        [command, "verify", str(output), "--expected-id", "0" * 64],
        cwd=work_dir,
        env=quiet_env,
        capture_output=True,
        text=True,
        check=False,
    )
    if substituted.returncode != 1 or substituted.stdout:
        raise RuntimeError(f"Installed measurement substitution was accepted: {substituted}")


def _two_contig_measurement_smoke(work_dir: Path, venv_bin: Path) -> None:
    root = work_dir / "two-contig"
    root.mkdir()
    contigs = ("alpha", "beta")
    fasta = root / "reference.fa"
    fasta.write_text("".join(f">{name}\n{'A' * 300}\n" for name in contigs), encoding="utf-8")
    reference = {
        "assembly": "wheel-two-contig-v1",
        "fasta": fasta.name,
        "fasta_sha256": compute_file_sha256(fasta),
        "contigs": [
            {"id": name, "length": 300, "sha256": hashlib.sha256(b"A" * 300).hexdigest()}
            for name in contigs
        ],
    }

    def make_bam(name: str, rows: list[tuple[str, int, str]]) -> dict[str, object]:
        path = root / f"{name}.bam"
        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": contig, "LN": 300} for contig in contigs],
        }
        order = {contig: index for index, contig in enumerate(contigs)}
        with pysam.AlignmentFile(str(path), "wb", header=header) as stream:
            for contig, start, cigar in sorted(rows, key=lambda row: (order[row[0]], row[1])):
                read = pysam.AlignedSegment(stream.header)
                read.query_name = f"{name}-{contig}-{start}"
                read.reference_id = order[contig]
                read.reference_start = start
                read.cigarstring = cigar
                read.mapping_quality = 60
                read.set_tag("NH", 1)
                stream.write(read)
        pysam.index(str(path))
        bai = Path(str(path) + ".bai")
        return {
            "sample_id": name,
            "specimen_id": f"specimen-{name}",
            "library_id": f"library-{name}",
            "role": "held_out",
            "bam": path.name,
            "bam_sha256": compute_file_sha256(path),
            "index": bai.name,
            "index_sha256": compute_file_sha256(bai),
            "aligner": "wheel-two-contig",
            "alignment_provenance": "literal contig isolation fixture",
        }

    discovery_samples = []
    for contig in contigs:
        sample = make_bam(f"discovery-{contig}", [(contig, 92, "8M20N8M")])
        sample["role"] = "discovery"
        discovery_samples.append(sample)
    discovery_plan = {
        "schema_version": "1.0.0",
        "reference": reference,
        "samples": discovery_samples,
        "policy": {
            "strand": "unstranded",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_anchor": 8,
            "min_observations": 1,
            "min_specimens": 1,
        },
    }
    discovery_request = root / "discovery.json"
    discovery_request.write_text(json.dumps(discovery_plan), encoding="utf-8")
    catalog = root / "catalog"
    env = dict(os.environ, IDIFFIR_CONSOLE_LOGGING="false")
    discovered = subprocess.run(
        [str(venv_bin / "idiffir-discover"), "build", str(discovery_request), str(catalog)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if discovered.returncode:
        raise RuntimeError(f"Two-contig discovery failed: {discovered}")
    sample = make_bam("measurement", [("alpha", 108, "5M"), ("beta", 92, "8M20N8M")])
    plan = {
        "schema_version": "1.0.0",
        "expected_catalog_id": discovered.stdout.strip(),
        "reference": reference,
        "samples": [sample],
        "policy": {
            "strand": "unstranded",
            "count_unit": "alignment_record",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_skip_anchor": 8,
            "min_boundary_anchor": 1,
            "min_informative_records": 1,
        },
    }
    request = root / "samples.json"
    request.write_text(json.dumps(plan), encoding="utf-8")
    output = root / "measurements"
    built = subprocess.run(
        [str(venv_bin / "idiffir-measure"), "build", str(catalog), str(request), str(output)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if built.returncode:
        raise RuntimeError(f"Two-contig measurement failed: {built}")
    verified = subprocess.run(
        [
            str(venv_bin / "idiffir-measure"),
            "verify",
            str(output),
            "--expected-id",
            built.stdout.strip(),
        ],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if (verified.returncode, verified.stdout, verified.stderr) != (0, built.stdout, ""):
        raise RuntimeError(f"Two-contig verification failed: {verified}")
    _, tables = read_measurements(output)
    rows = {row["contig"]: row for row in tables["evidence"].to_dicts()}
    alpha, beta = rows["alpha"], rows["beta"]
    expected_alpha = (0, 0, 5, 0, 5, 20, "insufficient")
    expected_beta = (1, 1, 0, 1, 0, 20, "sufficient")
    if (
        alpha["raw_skips"],
        alpha["passing_skips"],
        alpha["aligned_read_bases"],
        alpha["informative_records"],
        alpha["covered_bases"],
        alpha["effective_bases"],
        alpha["adequacy"],
    ) != expected_alpha or (
        beta["raw_skips"],
        beta["passing_skips"],
        beta["aligned_read_bases"],
        beta["informative_records"],
        beta["covered_bases"],
        beta["effective_bases"],
        beta["adequacy"],
    ) != expected_beta:
        raise RuntimeError(f"Two-contig evidence leaked or disagreed: {rows}")
    if alpha["channel_mask_counts"] != "[[128,1]]" or beta["channel_mask_counts"] != "[[3,1]]":
        raise RuntimeError("Two-contig channel masks leaked")


def run_wheel_scientific_smoke(*, forbidden_source_root: Path | None = None) -> None:
    """Verify the installed wheel end-to-end on a deterministic scientific fixture."""
    if importlib.util.find_spec("iDiffIR.SpliceGrapher") is not None:
        raise RuntimeError("Forbidden module 'iDiffIR.SpliceGrapher' found in wheel env.")
    if importlib.util.find_spec("matplotlib") is not None:
        raise RuntimeError("Forbidden module 'matplotlib' found in wheel env.")

    imported_path = Path(str(iDiffIR.__file__)).resolve()
    if forbidden_source_root is not None and imported_path.is_relative_to(
        forbidden_source_root.resolve()
    ):
        raise RuntimeError(
            f"iDiffIR imported from source tree '{imported_path}' instead of installed wheel."
        )

    venv_bin = Path(sys.executable).parent
    with tempfile.TemporaryDirectory(prefix="idiffir_wheel_sci_") as tmp_dir:
        work_dir = Path(tmp_dir)
        gff, bam_f1, bam_f2 = _build_deterministic_fixture(work_dir)
        catalog, catalog_manifest = _discovery_smoke(work_dir, venv_bin, bam_f1, gff)
        _measurement_smoke(work_dir, venv_bin, catalog, catalog_manifest)
        _two_contig_measurement_smoke(work_dir, venv_bin)
        out_dir = work_dir / "out"

        subprocess.run(
            [
                str(venv_bin / "idiffir.py"),
                str(gff),
                str(bam_f1),
                str(bam_f2),
                "-l",
                "same",
                "same",
                "-c",
                "0.5",
                "-m",
                "BH",
                "--assembly",
                "wheel_qual_v1",
                "--genomespy-spec",
                "-o",
                str(out_dir),
            ],
            cwd=work_dir,
            check=True,
        )

        manifest_path = out_dir / "artifacts" / "manifest.json"
        bundle = load_result_bundle(manifest_path, verify_hashes=True)
        if bundle.manifest.reference.contigs != {"chr1": 1500, "chr_tiny": 10}:
            raise RuntimeError(
                f"Unexpected reference contigs in manifest: {bundle.manifest.reference.contigs}"
            )
        if bundle.manifest.population.tested != 2:
            raise RuntimeError(
                f"Expected 2 tested IR events, observed {bundle.manifest.population.tested}"
            )

        by_gene = {
            str(row["gene_id"]): float(row["log2_fold_change"])
            for row in bundle.events.filter(pl.col("status") == "tested").to_dicts()
        }
        if not (by_gene["G_up"] > 0.0 and by_gene["G_down"] < 0.0):
            raise RuntimeError(f"Expected opposite signed IR fold changes, observed {by_gene}")

        cli_spec_path = work_dir / "G_down.cli.genomespy.json"
        subprocess.run(
            [
                str(venv_bin / "idiffir-genomespy"),
                "--manifest",
                str(manifest_path),
                "--gene",
                "G_down",
                "--assembly",
                "wheel_qual_v1",
                "-o",
                str(cli_spec_path),
            ],
            cwd=work_dir,
            check=True,
        )
        spec = json.loads(cli_spec_path.read_text(encoding="utf-8"))
        contigs = {c["name"]: c["size"] for c in spec["genomes"]["wheel_qual_v1"]["contigs"]}
        if contigs != {"chr1": 1500, "chr_tiny": 10}:
            raise RuntimeError(f"GenomeSpy fabricated contig sizes: {contigs}")
        cov_tracks = [t["name"] for t in spec["vconcat"] if str(t["name"]).startswith("coverage_")]
        if cov_tracks != ["coverage_factor1_rep1", "coverage_factor2_rep1"]:
            raise RuntimeError(f"Unexpected coverage track identities: {cov_tracks}")


def main() -> int:
    forbidden = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    run_wheel_scientific_smoke(forbidden_source_root=forbidden)
    print(f"wheel_scientific_smoke_ok {iDiffIR.__version__}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
