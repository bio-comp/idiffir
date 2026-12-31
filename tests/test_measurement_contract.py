"""Population, integrity, and failure controls for read-level cohort measurement."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import polars as pl
import pysam
import pytest
from pydantic import ValidationError

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery import build_catalog
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import (
    MeasurementManifest,
    logical_digest,
    measurement_identity,
)
from iDiffIR.measurement_producer import build_measurements
from tests.helpers.measurement_fixtures import (
    GOLDEN_ROWS,
    digest,
    frozen_catalog,
    measurement_plan,
    reference,
    write_bam,
)


def _annotation(
    root: Path, strands: tuple[str, ...] = ("+",), contig: str = "toy"
) -> dict[str, Any]:
    path = root / f"annotation-{contig}-{''.join(strands)}.gff3"
    lines = ["##gff-version 3"]
    for index, strand in enumerate(strands):
        lines.extend(
            [
                f"{contig}\ts\tmRNA\t81\t140\t.\t{strand}\t.\tID=T{index}",
                f"{contig}\ts\texon\t81\t100\t.\t{strand}\t.\tParent=T{index}",
                f"{contig}\ts\texon\t121\t140\t.\t{strand}\t.\tParent=T{index}",
            ]
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "path": path.name,
        "sha256": digest(path.read_bytes()),
        "release": "literal-annotation",
        "assembly": "fixture:toy-v1",
    }


def _custom_catalog(
    root: Path,
    *,
    strands: tuple[str, ...] = (),
    discovery_rows: list[tuple[str, int, str]] | None = None,
    contig: str = "toy",
    extra_contig: bool = False,
    terminal_annotation: bool = False,
    masked_annotation: bool = False,
) -> tuple[Path, str]:
    rows = discovery_rows if discovery_rows is not None else [("positive", 92, "8M20N8M")]
    sample = write_bam(root, f"discovery-{contig}-{len(strands)}", rows, contig=contig)
    sample["role"] = "discovery"
    ref = reference(root)
    if extra_contig:
        fasta = root / ref["fasta"]
        with fasta.open("a", encoding="utf-8") as stream:
            stream.write(">other\n" + "C" * 300 + "\n")
        ref["fasta_sha256"] = digest(fasta.read_bytes())
        ref["contigs"].append({"id": "other", "length": 300, "sha256": digest(b"C" * 300)})
    request: dict[str, Any] = {
        "schema_version": "1.0.0",
        "reference": ref,
        "samples": [sample],
        "policy": {
            "strand": "unstranded",
            "unique_mapping": "nh1",
            "min_mapq": 20,
            "min_anchor": 8,
            "min_observations": 1,
            "min_specimens": 1,
        },
    }
    if masked_annotation:
        gff = root / "masked.gff3"
        gff.write_text("##gff-version 3\n", encoding="utf-8")
        request["annotation"] = {
            "path": gff.name,
            "sha256": digest(gff.read_bytes()),
            "release": "masked",
            "assembly": "fixture:toy-v1",
        }
    elif terminal_annotation:
        gff = root / "terminal.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "toy\ts\tmRNA\t261\t300\t.\t+\t.\tID=Terminal\n"
            "toy\ts\texon\t261\t280\t.\t+\t.\tParent=Terminal\n"
            "toy\ts\texon\t300\t300\t.\t+\t.\tParent=Terminal\n",
            encoding="utf-8",
        )
        request["annotation"] = {
            "path": gff.name,
            "sha256": digest(gff.read_bytes()),
            "release": "terminal",
            "assembly": "fixture:toy-v1",
        }
    elif strands:
        request["annotation"] = _annotation(root, strands, contig)
    suffix = "masked" if masked_annotation else "terminal" if terminal_annotation else len(strands)
    path = root / f"discovery-request-{contig}-{suffix}.json"
    path.write_text(json.dumps(request), encoding="utf-8")
    output = root / f"catalog-{contig}-{suffix}"
    manifest = build_catalog(path, output)
    return output, manifest.catalog_id


def _build(
    root: Path, catalog: Path, catalog_id: str, plan: dict[str, Any], name: str = "out"
) -> tuple[Path, MeasurementManifest]:
    request = root / f"{name}.json"
    request.write_text(json.dumps(plan), encoding="utf-8")
    output = root / name
    manifest = build_measurements(request, catalog, output)
    return output, manifest


def _rewrite_table(root: Path, name: str, frame: pl.DataFrame) -> None:
    path = root / f"{name}.parquet"
    frame.write_parquet(path)
    manifest_path = root / "manifest.json"
    values = json.loads(manifest_path.read_bytes())
    values["tables"][name] = {
        "sha256": compute_file_sha256(path),
        "logical_sha256": logical_digest(frame),
        "rows": frame.height,
    }
    manifest = MeasurementManifest.model_validate_json(json.dumps(values))
    manifest = manifest.model_copy(update={"measurement_id": measurement_identity(manifest)})
    manifest_path.write_text(manifest.model_dump_json(), encoding="utf-8")


def test_present_zero_missing_contig_and_empty_catalog(tmp_path: Path) -> None:
    empty_catalog, empty_id = _custom_catalog(tmp_path, discovery_rows=[])
    plan = measurement_plan(tmp_path, empty_id)
    plan["samples"] = [write_bam(tmp_path, "empty", [], note="empty measurement")]
    output, _ = _build(tmp_path, empty_catalog, empty_id, plan, "empty-measurement")
    _, tables = read_measurements(output)
    assert tables["evidence"].is_empty()
    assert tables["assessments"].is_empty()
    assert tables["coverage"].is_empty()
    assert tables["samples"].height == tables["audit"].height == 1

    catalog, catalog_id = _custom_catalog(tmp_path, strands=("+",), discovery_rows=[])
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [write_bam(tmp_path, "zero", [], note="zero measurement")]
    output, _ = _build(tmp_path, catalog, catalog_id, plan, "zero-measurement")
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (row["availability"], row["support"], row["reason"]) == (
        "present",
        "observed_zero",
        "observed_zero",
    )
    assert row["aligned_read_bases"] == row["covered_bases"] == 0
    assert row["effective_bases"] == 20
    assert tables["coverage"].select("start0", "end0", "depth").rows() == [(100, 120, 0)]

    partial = tmp_path / "partial"
    partial.mkdir()
    catalog, catalog_id = _custom_catalog(
        partial, strands=("+",), discovery_rows=[], extra_contig=True
    )
    plan = measurement_plan(partial, catalog_id)
    plan["reference"] = json.loads((catalog / "manifest.json").read_bytes())["inputs"]["reference"]
    with (partial / "reference.fa").open("a", encoding="utf-8") as stream:
        stream.write(">other\n" + "C" * 300 + "\n")
    plan["samples"] = [write_bam(partial, "missing", [], contig="other", note="partial")]
    output, _ = _build(partial, catalog, catalog_id, plan, "missing-measurement")
    _, tables = read_measurements(output)
    (row,) = tables["evidence"].to_dicts()
    assert (row["availability"], row["support"], row["reason"]) == (
        "missing_contig",
        "missing",
        "missing_contig",
    )
    assert row["body_length"] == 20
    assert row["raw_skips"] is row["mean_depth"] is row["assessed_bases"] is None
    assert tables["coverage"].is_empty()


def test_opposite_strands_pool_one_family_without_attribution(tmp_path: Path) -> None:
    catalog, catalog_id = _custom_catalog(tmp_path, strands=("+", "-"))
    plan = measurement_plan(tmp_path, catalog_id)
    output, _ = _build(tmp_path, catalog, catalog_id, plan)
    _, tables = read_measurements(output)
    assert tables["evidence"].height == 1
    assert tables["assessments"].height == 3  # annotated +, annotated -, and observed dot
    assert set(tables["assessments"]["opposite_strand_ambiguity"]) == {True}
    assert set(tables["assessments"]["shared_endpoints"]) == {True}
    assert set(tables["assessments"]["strand_specific_channels"]) == {None}
    assert set(tables["assessments"]["transcript_donor"]) == {None}


def test_plan_order_and_changed_bam_identity_are_distinct(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    second = write_bam(tmp_path, "second", [("other-name", 100, "20M")])
    plan["samples"].append(second)
    first_output, first = _build(tmp_path, catalog, catalog_id, plan, "ordered")
    plan["samples"].reverse()
    second_output, second_manifest = _build(tmp_path, catalog, catalog_id, plan, "reordered")
    assert first.measurement_id == second_manifest.measurement_id
    _, first_tables = read_measurements(first_output)
    _, second_tables = read_measurements(second_output)
    assert all(first_tables[name].equals(second_tables[name]) for name in first_tables)

    changed_rows = [(f"renamed-{name}", start, cigar) for name, start, cigar in GOLDEN_ROWS]
    plan["samples"][1] = write_bam(tmp_path, "golden", changed_rows)
    changed_output, changed = _build(tmp_path, catalog, catalog_id, plan, "changed-bam")
    _, changed_tables = read_measurements(changed_output)
    assert changed.measurement_id != first.measurement_id
    assert changed_tables["evidence"].equals(first_tables["evidence"])
    assert changed_tables["coverage"].equals(first_tables["coverage"])
    assert not changed_tables["samples"].equals(first_tables["samples"])


def test_wrong_pin_precedes_sample_access_and_held_out_leakage_fails(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, "0" * 64)
    plan["samples"][0]["bam"] = "does-not-exist.bam"
    with pytest.raises(ValueError, match="caller pin"):
        _build(tmp_path, catalog, catalog_id, plan, "wrong-pin")

    plan = measurement_plan(tmp_path, catalog_id)
    discovery = json.loads((catalog / "manifest.json").read_bytes())["inputs"]["samples"][0]
    plan["samples"] = [discovery]
    _build(tmp_path, catalog, catalog_id, plan, "discovery-replay")

    plan["samples"] = [dict(discovery, sample_id="remapped")]
    with pytest.raises(ValueError, match="Remapped discovery"):
        _build(tmp_path, catalog, catalog_id, plan, "remapped")
    plan["samples"] = [dict(discovery, role="held_out")]
    with pytest.raises(ValueError, match="overlaps discovery"):
        _build(tmp_path, catalog, catalog_id, plan, "held-out-leakage")


def test_strict_plan_rejects_extra_boolean_and_unsupported_modes(tmp_path: Path) -> None:
    plan = measurement_plan(tmp_path, "0" * 64)
    from iDiffIR.measurement_contract import MeasurementPlan

    with pytest.raises(ValidationError):
        MeasurementPlan.model_validate({**plan, "unexpected": True})
    for field in ("min_mapq", "min_skip_anchor", "min_boundary_anchor", "min_informative_records"):
        changed = json.loads(json.dumps(plan))
        changed["policy"][field] = True
        with pytest.raises(ValidationError):
            MeasurementPlan.model_validate(changed)
    for field, value in (("strand", "xs"), ("count_unit", "fragment"), ("unique_mapping", "any")):
        changed = json.loads(json.dumps(plan))
        changed["policy"][field] = value
        with pytest.raises(ValidationError):
            MeasurementPlan.model_validate(changed)


def test_csi_and_occupied_destination(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"] = [write_bam(tmp_path, "csi", GOLDEN_ROWS, index_kind="csi")]
    output, _ = _build(tmp_path, catalog, catalog_id, plan, "csi-measurement")
    _, tables = read_measurements(output)
    assert tables["evidence"]["raw_skips"].to_list() == [3]
    before = {
        str(path.relative_to(output)): path.read_bytes()
        for path in output.rglob("*")
        if path.is_file()
    }
    request = tmp_path / "occupied.json"
    request.write_text(json.dumps(plan))
    with pytest.raises(FileExistsError):
        build_measurements(request, catalog, output)
    after = {
        str(path.relative_to(output)): path.read_bytes()
        for path in output.rglob("*")
        if path.is_file()
    }
    assert before == after


def test_internally_resealed_bad_mask_and_external_identity_substitution(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    output, original = _build(tmp_path, catalog, catalog_id, plan)
    frame = pl.read_parquet(output / "evidence.parquet").with_columns(
        pl.lit("[[1,99]]").alias("channel_mask_counts")
    )
    _rewrite_table(output, "evidence", frame)
    with pytest.raises(ValueError, match="Channel totals"):
        read_measurements(output)

    shutil.rmtree(output)
    output, original = _build(tmp_path, catalog, catalog_id, plan, "resealed")
    values = json.loads((output / "manifest.json").read_bytes())
    values["executable"]["git_commit"] = "f" * 40
    manifest = MeasurementManifest.model_validate_json(json.dumps(values))
    substituted = manifest.model_copy(update={"measurement_id": measurement_identity(manifest)})
    (output / "manifest.json").write_text(substituted.model_dump_json())
    verified, _ = read_measurements(output)
    assert substituted.measurement_id != original.measurement_id
    with pytest.raises(ValueError, match="trusted identity"):
        read_measurements(output, expected_id=original.measurement_id)


def test_failed_snapshot_and_failed_write_leave_no_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    original_copy = shutil.copyfile
    original_bam = (tmp_path / "golden.bam").read_bytes()

    def mutating_copy(
        source: str | Path, destination: str | Path, follow_symlinks: bool = True
    ) -> str:
        result = original_copy(str(source), str(destination), follow_symlinks=follow_symlinks)
        if str(source).endswith("golden.bam"):
            Path(source).write_bytes(b"mutated during snapshot")
        return result

    monkeypatch.setattr(shutil, "copyfile", mutating_copy)
    output, _ = _build(tmp_path, catalog, catalog_id, plan, "mutated")
    _, tables = read_measurements(output)
    assert tables["evidence"]["raw_skips"].to_list() == [3]  # original pinned snapshot consumed
    (tmp_path / "golden.bam").write_bytes(original_bam)
    monkeypatch.undo()

    original_write_text = Path.write_text

    def failed_write(
        self: Path,
        data: str,
        encoding: str | None = None,
        errors: str | None = None,
        newline: str | None = None,
    ) -> int:
        if self.name == "manifest.json" and self.parent.name.startswith(".idiffir-measurement-"):
            raise OSError("injected write failure")
        return original_write_text(self, data, encoding=encoding, errors=errors, newline=newline)

    monkeypatch.setattr(Path, "write_text", failed_write)
    with pytest.raises(OSError, match="injected write"):
        _build(tmp_path, catalog, catalog_id, plan, "failed-write")
    assert not (tmp_path / "failed-write").exists()


def test_installed_cli_rejects_substitution_quietly(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    output, manifest = _build(tmp_path, catalog, catalog_id, plan)
    env = dict(os.environ, IDIFFIR_CONSOLE_LOGGING="false")
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.measure",
            "verify",
            str(output),
            "--expected-id",
            "0" * 64,
        ],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert result.returncode == 1
    assert result.stdout == ""
    assert "trusted" not in result.stderr  # sanitized failure text carries no raw exception payload
    assert manifest.measurement_id not in result.stderr


def test_duplicate_population_fields_fail_at_ingress(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    plan["samples"].append(write_bam(tmp_path, "second", [("different", 100, "20M")]))
    from iDiffIR.measurement_contract import MeasurementPlan

    for field in ("sample_id", "library_id", "bam_sha256"):
        changed = json.loads(json.dumps(plan))
        changed["samples"][1][field] = changed["samples"][0][field]
        with pytest.raises(ValidationError, match=f"Duplicate {field}"):
            MeasurementPlan.model_validate_json(json.dumps(changed))


def test_stale_index_and_header_sequence_conflict_fail(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    plan = measurement_plan(tmp_path, catalog_id)
    unrelated = write_bam(tmp_path, "unrelated", [], note="unrelated index")
    plan["samples"][0]["index"] = unrelated["index"]
    plan["samples"][0]["index_sha256"] = unrelated["index_sha256"]
    with pytest.raises(ValueError, match="BAM/index record mismatch"):
        _build(tmp_path, catalog, catalog_id, plan, "stale-index")

    plan = measurement_plan(tmp_path, catalog_id)
    source = tmp_path / "golden.bam"
    conflict = tmp_path / "conflict.bam"
    with (
        pysam.AlignmentFile(str(source), "rb") as old,
        pysam.AlignmentFile(str(conflict), "wb", template=old) as out,
    ):
        for record in old:
            out.write(record)
    # Rewrite the header dictionary without changing the valid record stream.
    with pysam.AlignmentFile(str(conflict), "rb") as old:
        header = old.header.to_dict()
        records = list(old)
    header["SQ"][0]["M5"] = "0" * 32
    with pysam.AlignmentFile(str(conflict), "wb", header=header) as out:
        for record in records:
            out.write(record)
    pysam.index(str(conflict))
    bai = Path(str(conflict) + ".bai")
    plan["samples"][0].update(
        bam=conflict.name,
        bam_sha256=digest(conflict.read_bytes()),
        index=bai.name,
        index_sha256=digest(bai.read_bytes()),
    )
    with pytest.raises(ValueError, match="BAM/FASTA sequence mismatch"):
        _build(tmp_path, catalog, catalog_id, plan, "conflicting-m5")


def test_masked_omitted_full_catalogs_share_only_frozen_family_evidence(tmp_path: Path) -> None:
    rows = [("positive", 92, "8M20N8M"), ("excluded", 32, "1M10N1M")]
    scientific = []
    for name, strands, masked in (
        ("omitted", (), False),
        ("masked", (), True),
        ("full", ("+",), False),
    ):
        catalog, catalog_id = _custom_catalog(
            tmp_path, discovery_rows=rows, strands=strands, masked_annotation=masked
        )
        plan = measurement_plan(tmp_path, catalog_id)
        plan["samples"] = [
            write_bam(
                tmp_path,
                f"measurement-{name}",
                [*GOLDEN_ROWS, ("held-out-only", 192, "8M20N8M")],
            )
        ]
        output, _ = _build(tmp_path, catalog, catalog_id, plan, name)
        _, tables = read_measurements(output)
        assert tables["evidence"].height == 1
        assert tables["evidence"]["start0"].to_list() == [100]
        assert tables["assessments"].height == (2 if name == "full" else 1)
        scientific.append(tables["evidence"].drop(["sample_id", "support", "reason"]).rows())
    assert scientific[0] == scientific[1] == scientific[2]
