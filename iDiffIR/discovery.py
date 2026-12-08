"""Frozen candidate-catalog producer. Published counts are alignment observations."""

from __future__ import annotations

import ctypes
import errno
import json
import os
import shutil
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl

from iDiffIR.annotation import compute_file_sha256
from iDiffIR.discovery_catalog import (
    ORDER,
    SCHEMAS,
    CatalogManifest,
    Executable,
    Row,
    TableReceipt,
    Tables,
    catalog_identity,
    logical_digest,
    read_catalog,
)
from iDiffIR.discovery_contract import DiscoveryPlan, canonical_hash, event_keys
from iDiffIR.discovery_scan import Observations, annotate, scan_library, verify_fasta


def _executable() -> Executable:
    package = Path(__file__).parent
    root = package.parent
    files = sorted(package.glob("discovery*.py"))
    source_sha = canonical_hash([(p.name, compute_file_sha256(p)) for p in files])
    packaged = package / "_build_provenance.json"
    if packaged.is_file():
        values = json.loads(packaged.read_bytes())
    else:
        values = {
            "lock_sha256": compute_file_sha256(root / "uv.lock"),
            "git_commit": None,
            "dirty": None,
        }
        if (root / ".git").exists():

            def git(*args: str) -> str:
                return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()

            values.update(
                git_commit=git("rev-parse", "HEAD"),
                dirty=bool(
                    git(
                        "status",
                        "--porcelain",
                        "--",
                        "iDiffIR",
                        "scripts",
                        "hatch_build.py",
                        "pyproject.toml",
                        "uv.lock",
                    )
                ),
            )
    return Executable(**values, package_version=version("iDiffIR"), source_sha256=source_sha)


def _normalized_plan(plan: DiscoveryPlan) -> DiscoveryPlan:
    contigs = tuple(
        c.model_copy(update={"aliases": tuple(sorted(c.aliases))})
        for c in sorted(plan.reference.contigs, key=lambda c: c.id)
    )
    ref = plan.reference.model_copy(update={"contigs": contigs})
    return plan.model_copy(update={"samples": plan.discovery_samples(), "reference": ref})


def _snapshot(plan: DiscoveryPlan, base: Path, scratch: Path) -> DiscoveryPlan:
    """Scan private copies. Hash checks on the copies bind every scanned byte to the plan."""

    def copy(name: str, target: str) -> str:
        path = scratch / target
        shutil.copyfile(base / name, path)
        return str(path)

    ref = plan.reference.model_copy(update={"fasta": copy(plan.reference.fasta, "reference.fa")})
    samples = tuple(
        s.model_copy(update={"bam": copy(s.bam, f"{i}.bam"), "index": copy(s.index, f"{i}.index")})
        for i, s in enumerate(plan.samples)
    )
    ann = plan.annotation
    if ann:
        suffix = "".join(Path(ann.path).suffixes[-2:])
        ann = ann.model_copy(update={"path": copy(ann.path, "annotation" + suffix)})
    return plan.model_copy(update={"samples": samples, "reference": ref, "annotation": ann})


def _tables(plan: DiscoveryPlan, obs: Observations) -> Tables:
    rows: dict[str, list[Row]] = {k: [] for k in SCHEMAS}
    links = {locus for locus, _, _ in obs.links}
    annotated_coords = {locus[:3] for locus in links}
    contigs = {c.id: c for c in plan.reference.contigs}
    specimen = {s.sample_id: s.specimen_id for s in plan.samples}
    loci = links | {locus for locus, _ in obs.support}
    ids = {
        locus: event_keys(plan.reference.assembly, contigs[locus[0]], locus[1], locus[2], locus[3])
        for locus in loci
    }
    totals: dict[str, list[int]] = {}
    supporters: dict[str, set[str]] = {}
    for (locus, sid), (raw, passing) in obs.support.items():
        key = ids[locus][0]
        sums = totals.setdefault(key, [0, 0])
        sums[0] += raw
        sums[1] += passing
        if passing:
            supporters.setdefault(key, set()).add(specimen[sid])
        rows["support"].append(
            dict(event_id=key, sample_id=sid, raw=raw, passing=passing, short_anchor=raw - passing)
        )
    if plan.annotation:
        for locus, gene, tx in obs.links:
            rows["associations"].append(
                dict(
                    event_id=ids[locus][0],
                    gene_id=gene,
                    transcript_id=tx,
                    annotation_release=plan.annotation.release,
                    relation="transcript_exon_gap",
                )
            )
    for locus, (key, family) in ids.items():
        common: Row = dict(
            event_id=key,
            family_id=family,
            contig=locus[0],
            start0=locus[1],
            end0=locus[2],
            strand=locus[3],
        )
        n, p = totals.get(key, [0, 0])
        ns = len(supporters.get(key, ()))
        ann = locus in links
        qualifies = p >= plan.policy.min_observations and ns >= plan.policy.min_specimens
        reason = (
            "insufficient_observations"
            if p < plan.policy.min_observations
            else ("insufficient_specimens")
        )
        if ann or qualifies:
            reason = "admitted"
            match = (
                "not_assessed"
                if plan.annotation is None
                else (
                    "exact"
                    if ann
                    else "coordinate_only"
                    if locus[:3] in annotated_coords
                    else "absent_from_release"
                )
            )
            rows["events"].append(
                dict(common, annotated=ann, alignment_discovered=qualifies, annotation_match=match)
            )
        rows["audit"].append(
            dict(common, raw=n, passing=p, supporting_specimens=ns, selection=reason)
        )
    return {
        name: pl.DataFrame(values, schema=SCHEMAS[name]).sort(ORDER[name])
        for name, values in rows.items()
    }


def _publish(stage: Path, target: Path) -> None:
    """Atomically install a directory only if its destination is absent."""
    if sys.platform == "win32":
        os.rename(stage, target)
        return
    libc = ctypes.CDLL(None, use_errno=True)
    if sys.platform == "darwin":
        rc = libc.renamex_np(os.fsencode(stage), os.fsencode(target), 4)  # RENAME_EXCL
    elif sys.platform.startswith("linux"):
        rc = libc.renameat2(
            -100, os.fsencode(stage), -100, os.fsencode(target), 1
        )  # RENAME_NOREPLACE
    else:
        raise OSError(errno.ENOTSUP, "Atomic no-replace directory publication is unavailable")
    if rc:
        code = ctypes.get_errno()
        raise OSError(code, os.strerror(code), target)


def build_catalog(request: Path, target: Path) -> CatalogManifest:
    plan = _normalized_plan(DiscoveryPlan.model_validate_json(request.read_bytes()))
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Output already exists: {target}")
    obs = Observations()
    with TemporaryDirectory(prefix="idiffir-discovery-inputs-") as tmp:
        base = Path(tmp)
        snapshot = _snapshot(plan, request.parent, base)
        md5s = verify_fasta(snapshot.reference, base)
        annotate(snapshot, base, obs)
        for sample in snapshot.samples:
            scan_library(snapshot, sample, base, md5s, obs)
    tables = _tables(plan, obs)
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".idiffir-discovery-", dir=target.parent) as temp:
        stage = Path(temp)
        receipts = {}
        for name, frame in tables.items():
            path = stage / f"{name}.parquet"
            frame.write_parquet(path)
            receipts[name] = TableReceipt(
                sha256=compute_file_sha256(path),
                logical_sha256=logical_digest(frame),
                rows=frame.height,
            )
        manifest = CatalogManifest.model_validate(
            {
                "product": "idiffir-discovery",
                "schema_version": "1.0.0",
                "coordinate_system": "0-based-half-open",
                "count_unit": "alignment_record",
                "policy_id": plan.policy.identity(),
                "inputs": plan,
                "executable": _executable(),
                "scanned_contigs": obs.scanned,
                "bam_contig_names": obs.bam_names,
                "annotation_contigs": obs.annotation_contigs,
                "record_audit": obs.record_audit,
                "annotation_audit": obs.annotation_audit,
                "tables": receipts,
                "catalog_id": "0" * 64,
            }
        )
        manifest = manifest.model_copy(update={"catalog_id": catalog_identity(manifest)})
        (stage / "manifest.json").write_text(
            manifest.model_dump_json(indent=2) + "\n", encoding="utf-8"
        )
        read_catalog(stage)
        _publish(stage, target)
    return manifest
