"""Issue #67: finite synthetic observation sufficiency; not a production adapter."""

from __future__ import annotations

import json
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from typing import Literal

import pysam
import pytest
from pydantic import BaseModel, ConfigDict

from iDiffIR.discovery_catalog import Tables, read_catalog
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import MeasurementManifest, MeasurementPlan
from iDiffIR.measurement_producer import build_measurements
from tests.helpers.measurement_fixtures import frozen_catalog, reference, write_bam
from tests.test_measurement_contract import _custom_catalog

type Key = tuple[str, str]
type Hits = tuple[int, ...]
type Scores = tuple[Fraction, ...]
type Assignment = frozenset[Key]
type Block = tuple[int, int, Literal["M", "N", "D"]]
type ReadRow = tuple[str, int, str]

# This bank has two target/left/right triples. Each flank is tested separately.
PAIRS = ((0, 1), (0, 2), (3, 4), (3, 5))


class Unit(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)
    library: str
    name: str
    stratum: str
    selected: bool
    records: tuple[tuple[Block, ...], ...]
    aligned_positions: tuple[int, ...]
    hits: Hits

    @property
    def key(self) -> Key:
        return self.library, self.name


class Fixture(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)
    assembly: str
    coordinate_system: Literal["0-based-half-open"]
    strand: Literal["unstranded"]
    raw_windows: tuple[tuple[int, ...], ...]
    excluded: tuple[int, ...]
    effective_lengths: Hits
    margins: dict[str, int]
    units: tuple[Unit, ...]


@pytest.fixture
def case() -> Fixture:
    return Fixture.model_validate_json(
        (Path(__file__).parent / "fixtures/issue67_projection.json").read_bytes()
    )


def _positions(unit: Unit) -> set[int]:
    # Literal operation intervals, not production CIGAR parsing or identity inference.
    return {
        pos
        for record in unit.records
        for start, end, op in record
        if op == "M"
        for pos in range(start, end)
    }


def _masks(case: Fixture) -> tuple[set[int], ...]:
    return tuple(set(window) - set(case.excluded) for window in case.raw_windows)


def _project(positions: set[int], masks: Sequence[set[int]]) -> Hits:
    return tuple(len(positions & mask) for mask in masks)


def _total(vectors: Iterable[Hits], width: int) -> Hits:
    rows = tuple(vectors)
    return tuple(sum(row[j] for row in rows) for j in range(width))


def _normalize(hits: Hits, totals: Hits, pairs: Sequence[tuple[int, int]]) -> Scores:
    if any(totals[i] <= 0 for pair in pairs for i in pair):
        raise ValueError("undefined share")
    return tuple(Fraction(hits[t], totals[t]) - Fraction(hits[r], totals[r]) for t, r in pairs)


def _legal(units: Sequence[Unit], margins: dict[str, int]) -> tuple[Assignment, ...]:
    groups = {h: tuple(u.key for u in units if u.stratum == h) for h in sorted(margins)}
    if len({u.key for u in units}) != len(units):
        raise ValueError("ambiguous qualified identity")
    if set(groups) != {u.stratum for u in units}:
        raise ValueError("stratum mismatch")
    if any(not 0 <= margins[h] <= len(keys) for h, keys in groups.items()):
        raise ValueError("illegal margin")
    return tuple(
        frozenset(key for selected in choices for key in selected)
        for choices in product(*(combinations(keys, margins[h]) for h, keys in groups.items()))
    )


def _indexed(
    units: Sequence[Unit], rows: dict[Key, Hits], margins: dict[str, int]
) -> dict[Assignment, Scores]:
    # Dense oracle: independently normalize each literal unit, then add selected scores.
    totals = _total(rows.values(), 6)
    per_unit = {key: _normalize(vector, totals, PAIRS) for key, vector in rows.items()}
    return {
        selected: tuple(sum((per_unit[key][j] for key in selected), Fraction(0)) for j in range(4))
        for selected in _legal(units, margins)
    }


def _sparse(rows: dict[Key, Hits]) -> dict[tuple[Key, int], Hits]:
    return {
        (key, k): vector[3 * k : 3 * k + 3]
        for key, vector in rows.items()
        for k in range(2)
        if any(vector[3 * k : 3 * k + 3])
    }


def _expand(roster: Sequence[Unit], entries: dict[tuple[Key, int], Hits]) -> dict[Key, Hits]:
    keys = {u.key for u in roster}
    if len(keys) != len(roster):
        raise ValueError("ambiguous qualified identity")
    if any(key not in keys or k not in (0, 1) for key, k in entries):
        raise ValueError("entry outside roster or bank")
    if any(len(v) != 3 or not any(v) or min(v) < 0 for v in entries.values()):
        raise ValueError("noncanonical hit entry")
    return {
        u.key: entries.get((u.key, 0), (0, 0, 0)) + entries.get((u.key, 1), (0, 0, 0))
        for u in roster
    }


def _class_options(
    classes: Counter[Hits], margin: int, *, weighted: bool
) -> list[tuple[Hits, int]]:
    items = tuple(classes.items())
    result = []
    for k in product(*(range(m + 1) for _, m in items)):
        if sum(k) != margin:
            continue
        vector = tuple(sum(v[j] * n for (v, _), n in zip(items, k, strict=True)) for j in range(6))
        weight = prod(comb(m, n) for (_, m), n in zip(items, k, strict=True))
        result.append((vector, weight if weighted else 1))
    return result


def _compressed_hits(
    units: Sequence[Unit],
    rows: dict[Key, Hits],
    margins: dict[str, int],
    *,
    weighted: bool = True,
) -> Counter[Hits]:
    # Alternative route: aggregate integer class selections, with exact multiplicities.
    classes = {h: Counter(rows[u.key] for u in units if u.stratum == h) for h in sorted(margins)}
    histogram: Counter[Hits] = Counter()
    for choices in product(
        *(_class_options(c, margins[h], weighted=weighted) for h, c in classes.items())
    ):
        hits = _total((v for v, _ in choices), 6)
        histogram[hits] += prod(w for _, w in choices)
    return histogram


def _compressed(
    units: Sequence[Unit], rows: dict[Key, Hits], margins: dict[str, int], *, weighted: bool = True
) -> Counter[Scores]:
    totals = _total(rows.values(), 6)
    histogram: Counter[Scores] = Counter()
    for hits, weight in _compressed_hits(units, rows, margins, weighted=weighted).items():
        histogram[_normalize(hits, totals, PAIRS)] += weight
    return histogram


@dataclass(frozen=True)
class Rank:
    denominator: int
    mean: Fraction
    variance: Fraction
    exceeds: int
    ties: int
    tail: Fraction | None


def _rank(values: Sequence[Fraction], observed: Fraction) -> Rank:
    n = len(values)
    assert n > 0
    mean = sum(values, Fraction(0)) / n
    variance = sum(((x - mean) ** 2 for x in values), Fraction(0)) / n
    distance = abs(observed - mean)
    exceeds = sum(abs(x - mean) >= distance for x in values)
    ties = sum(abs(x - mean) == distance for x in values)
    return Rank(n, mean, variance, exceeds, ties, Fraction(exceeds, n) if variance else None)


def _scalar_ranks(hist: Counter[Scores], observed: Scores) -> tuple[Rank, ...]:
    return tuple(_rank([v[j] for v in hist.elements()], value) for j, value in enumerate(observed))


def test_dense_sparse_joint_round_trip_and_exact_ranks(case: Fixture) -> None:
    masks = _masks(case)
    assert tuple(map(len, masks)) == case.effective_lengths == (2, 2, 2, 2, 2, 1)
    for u in case.units:
        assert _positions(u) == set(u.aligned_positions)
        assert _project(_positions(u), masks) == u.hits
    dense = {u.key: u.hits for u in case.units}
    entries = _sparse(dense)
    reordered = tuple(reversed(case.units))
    expanded = _expand(reordered, dict(reversed(tuple(entries.items()))))
    assert expanded == dense
    assert len(dense) == 6 and len(entries) == 8
    assert sum(not any(v) for v in dense.values()) == 2
    assert len(entries) <= len(dense) * 2
    named = _indexed(case.units, dense, case.margins)
    assert named == _indexed(reordered, expanded, case.margins)
    assert len(named) == 9
    observed = frozenset(u.key for u in case.units if u.selected)
    assert observed == frozenset({("A", "Q"), ("B", "Q")})
    indexed_hits = Counter(_total((dense[k] for k in selected), 6) for selected in named)
    assert indexed_hits == _compressed_hits(reordered, expanded, case.margins)
    assert _total((expanded[k] for k in observed), 6) == (3, 3, 2, 2, 3, 0)
    hist = Counter(named.values())
    assert hist == _compressed(reordered, expanded, case.margins)
    assert sorted(hist.values()) == [1, 1, 1, 2, 2, 2]
    assert named[observed] == (Fraction(0), Fraction(1, 4), Fraction(-1, 4), Fraction(1, 2))
    assert _scalar_ranks(hist, named[observed]) == (
        Rank(9, Fraction(0), Fraction(0), 9, 9, None),
        Rank(9, Fraction(0), Fraction(5, 72), 7, 6, Fraction(7, 9)),
        Rank(9, Fraction(0), Fraction(5, 72), 7, 6, Fraction(7, 9)),
        Rank(9, Fraction(0), Fraction(1, 6), 6, 6, Fraction(2, 3)),
    )
    print(f"joint histogram={sorted(hist.items())}; observed={named[observed]}")


@pytest.mark.parametrize("mutation", ["drop_zero", "class_weights", "cross_template"])
def test_assignment_loss_controls(case: Fixture, mutation: str) -> None:
    dense = {u.key: u.hits for u in case.units}
    expected = Counter(_indexed(case.units, dense, case.margins).values())
    if mutation == "drop_zero":
        roster = tuple(u for u in case.units if any(u.hits))
        actual = _compressed(roster, {u.key: u.hits for u in roster}, case.margins)
        assert sum(actual.values()) == 4
    elif mutation == "class_weights":
        actual = _compressed(case.units, dense, case.margins, weighted=False)
        assert sum(actual.values()) == 6
    else:
        a, b = ("A", "Q"), ("A", "P")
        dense[a], dense[b] = dense[a][:3] + dense[b][3:], dense[b][:3] + dense[a][3:]
        assert _total(dense.values(), 6) == (4, 4, 4, 4, 4, 1)
        actual = _compressed(case.units, dense, case.margins)
        assert sum(actual.values()) == 9
        # Every marginal score law survives, but their joint law does not.
        for j in range(4):
            assert Counter(v[j] for v in actual.elements()) == Counter(
                v[j] for v in expected.elements()
            )
    with pytest.raises(AssertionError, match=mutation):
        assert actual == expected, mutation
    print(
        f"detected {mutation}: intended assignments={sum(expected.values())}, "
        f"mutated={sum(actual.values())}"
    )


@pytest.mark.parametrize("mutation", ["mate_overlap", "deletion", "gap", "mask", "name_only"])
def test_geometry_loss_controls(case: Fixture, mutation: str) -> None:
    a, p, _, b, _, _ = case.units
    masks = _masks(case)
    if mutation == "mate_overlap":
        actual = tuple(
            sum(
                len({x for s, e, op in r if op == "M" for x in range(s, e)} & mask)
                for r in a.records
            )
            for mask in masks
        )
        expected = a.hits
    elif mutation in ("deletion", "gap"):
        unit = b
        operation = "D" if mutation == "deletion" else "N"
        actual = _project(
            _positions(unit)
            | {
                x
                for record in unit.records
                for s, e, op in record
                if op == operation
                for x in range(s, e)
            },
            masks,
        )
        expected = unit.hits
    elif mutation == "mask":
        actual = _project(_positions(p), tuple(map(set, case.raw_windows)))
        expected = p.hits
    else:
        assert a.name == b.name and a.library != b.library
        actual = _project(_positions(a) | _positions(b), masks)
        expected = b.hits
    with pytest.raises(AssertionError, match=mutation):
        assert actual == expected, mutation
    print(f"detected {mutation}: expected={expected}, actual={actual}")


def test_roster_and_undefined_controls(case: Fixture) -> None:
    with pytest.raises(ValueError, match="ambiguous qualified identity"):
        _legal((*case.units, case.units[0]), case.margins)
    with pytest.raises(ValueError, match="entry outside roster"):
        _expand(case.units, {(("A", "unknown"), 0): (1, 0, 0)})
    with pytest.raises(ValueError, match="illegal margin"):
        _legal(case.units, {"S0": 4, "S1": 1})
    with pytest.raises(ValueError, match="undefined share"):
        _normalize((0, 1), (0, 2), ((0, 1),))


@pytest.mark.parametrize(
    ("offsets", "scale", "size", "observed", "variance", "tail", "ties"),
    [
        ((1,) * 6 + (-1,) * 6, 6, 6, Fraction(2, 3), Fraction(1, 11), Fraction(74, 924), 72),
        (
            (1,) * 4 + (-1,) * 4 + (0,) * 4,
            6,
            6,
            Fraction(2, 3),
            Fraction(2, 33),
            Fraction(12, 924),
            12,
        ),
        ((3, 0, 0, -3, 0, 0), 9, 3, Fraction(1, 3), Fraction(1, 15), Fraction(12, 20), 12),
        ((2, 2, -1, -2, -2, 1), 9, 3, Fraction(1, 3), Fraction(1, 15), Fraction(4, 20), 2),
    ],
)
def test_literal_depth_and_moment_counterexamples(
    offsets: tuple[int, ...],
    scale: int,
    size: int,
    observed: Fraction,
    variance: Fraction,
    tail: Fraction,
    ties: int,
) -> None:
    values = [Fraction(sum(picked), scale) for picked in combinations(offsets, size)]
    result = _rank(values, observed)
    assert (result.denominator, result.mean, result.variance, result.tail, result.ties) == (
        comb(len(offsets), size),
        Fraction(0),
        variance,
        tail,
        ties,
    )
    print(result)


def test_blocked_nonzero_center() -> None:
    a, b = (-2, -1, 0, 3), (-1, 0, 2)
    values = [Fraction(sum(x + y)) for x, y in product(combinations(a, 2), combinations(b, 1))]
    assert _rank(values, Fraction(5)) == Rank(
        18, Fraction(1, 3), Fraction(56, 9), 1, 1, Fraction(1, 18)
    )
    assert min(values) == -4 and max(values) == 5


def _case_rows(mixed: bool, condition: Literal["A", "B"]) -> list[ReadRow]:
    # All records lie strictly inside the frozen [100,120) family. Internal N
    # skips are not exact family skips. Conditions have the same named roster.
    target = [(103, "2M")] * (1 if condition == "A" else 5)
    ref = [(111, "2M")] * (5 if condition == "A" else 1)
    geometry = target + ref
    if mixed:
        geometry = [(103, "1M7N1M"), (104, "1M7N1M")] + (
            [(111, "2M")] * 4 if condition == "A" else [(103, "2M")] * 4
        )
    return [(f"read-{i}", start, cigar) for i, (start, cigar) in enumerate(geometry)]


def _measurement_plan(root: Path, catalog_id: str, samples: Sequence[dict[str, object]]) -> Path:
    plan = MeasurementPlan.model_validate_json(
        json.dumps(
            {
                "schema_version": "1.0.0",
                "expected_catalog_id": catalog_id,
                "reference": reference(root),
                "samples": list(samples),
                "policy": {
                    "strand": "unstranded",
                    "count_unit": "alignment_record",
                    "unique_mapping": "nh1",
                    "min_mapq": 20,
                    "min_skip_anchor": 8,
                    "min_boundary_anchor": 1,
                    "min_informative_records": 6,
                },
            }
        )
    )
    path = root / "request.json"
    path.write_text(plan.model_dump_json(), encoding="utf-8")
    return path


def _pinned_build(root: Path, catalog: Path, request: Path) -> tuple[MeasurementManifest, Tables]:
    output = root / "bundle"
    manifest = build_measurements(request, catalog, output)
    pin = root / "expected-id.txt"  # External to the bundle; retained at creation.
    pin.write_text(manifest.measurement_id + "\n", encoding="utf-8")
    return read_measurements(output, expected_id=pin.read_text().strip())


def _bam_hits(path: Path) -> tuple[Hits, ...]:
    # Independent pysam aligned-pair query, not producer scanner or mask counts.
    with pysam.AlignmentFile(str(path), "rb") as stream:
        return tuple(
            sorted(
                _project(
                    {int(r) for _, r in read.get_aligned_pairs(matches_only=True)},
                    ({103, 104}, {111, 112}),
                )
                for read in stream.fetch()
            )
        )


def _build_collision(
    root: Path, catalog: Path, catalog_id: str, mixed: bool
) -> tuple[MeasurementManifest, Tables, tuple[Hits, ...], Scores]:
    root.mkdir()
    conditions: tuple[Literal["A", "B"], ...] = ("A", "B")
    samples = [write_bam(root, c, _case_rows(mixed, c)) for c in conditions]
    manifest, tables = _pinned_build(root, catalog, _measurement_plan(root, catalog_id, samples))
    a, b = _bam_hits(root / "A.bam"), _bam_hits(root / "B.bam")
    expected_a = ((0, 2),) * 5 + ((2, 0),)
    expected_b = ((0, 2),) + ((2, 0),) * 5
    if mixed:
        expected_a = ((0, 2),) * 4 + ((1, 1),) * 2
        expected_b = ((1, 1),) * 2 + ((2, 0),) * 4
    assert (a, b) == (expected_a, expected_b)
    hits = a + b
    totals = _total(hits, 2)
    observed = _normalize(_total(b, 2), totals, ((0, 1),))
    return manifest, tables, hits, observed


def _assert_literal_projection(tables: Tables) -> None:
    evidence = tables["evidence"].sort("sample_id")
    assert (
        evidence.select(
            "start0",
            "end0",
            "aligned_read_bases",
            "covered_bases",
            "informative_records",
            "channel_mask_counts",
            "availability",
            "support",
            "adequacy",
        ).rows()
        == [(100, 120, 12, 4, 0, "[[128,6]]", "present", "insufficient", "insufficient")] * 2
    )
    assert (
        evidence.select(
            "raw_skips",
            "passing_skips",
            "left_crossings",
            "right_crossings",
            "complete_spans",
            "overlapping_deletions",
            "complete_deletions",
        ).rows()
        == [(0,) * 7] * 2
    )
    runs = (
        tables["coverage"]
        .sort("sample_id", "start0")
        .select("sample_id", "start0", "end0", "depth")
        .rows()
    )
    assert runs == [
        (sample, start, end, depth)
        for sample, t, r in (("A", 1, 5), ("B", 5, 1))
        for start, end, depth in (
            (100, 103, 0),
            (103, 105, t),
            (105, 111, 0),
            (111, 113, r),
            (113, 120, 0),
        )
    ]
    assert tables["audit"].sort("sample_id").select("total_records", "eligible").rows() == [
        (6, 6),
        (6, 6),
    ]
    assert tables["assessments"]["strand_specific_channels"].null_count() == 2


def test_actual_producer_scientific_projection_collision(tmp_path: Path) -> None:
    catalog, catalog_id = frozen_catalog(tmp_path)
    pure, p, ph, po = _build_collision(tmp_path / "pure", catalog, catalog_id, False)
    mixed, m, mh, mo = _build_collision(tmp_path / "mixed", catalog, catalog_id, True)
    for table in ("evidence", "coverage", "assessments", "audit"):
        assert p[table].equals(m[table]), table
    # Identity and original provenance MUST differ. No whole-bundle collision.
    assert pure.measurement_id != mixed.measurement_id
    assert (
        p["samples"]
        .drop("bam_sha256", "index_sha256")
        .equals(m["samples"].drop("bam_sha256", "index_sha256"))
    )
    assert p["samples"]["bam_sha256"].to_list() != m["samples"]["bam_sha256"].to_list()
    for path, other in ((tmp_path / "pure", mixed), (tmp_path / "mixed", pure)):
        with pytest.raises(ValueError, match="trusted identity"):
            read_measurements(path / "bundle", expected_id=other.measurement_id)
    _assert_literal_projection(p)
    assert po == mo == (Fraction(2, 3),)
    results = []
    for hits in (ph, mh):
        totals = _total(hits, 2)
        values = [_normalize(_total(z, 2), totals, ((0, 1),))[0] for z in combinations(hits, 6)]
        results.append(_rank(values, po[0]))
    assert results == [
        Rank(924, Fraction(0), Fraction(1, 11), 74, 72, Fraction(74, 924)),
        Rank(924, Fraction(0), Fraction(2, 33), 12, 12, Fraction(12, 924)),
    ]
    print(f"scientific tables equal; pins differ: {pure.measurement_id} / {mixed.measurement_id}")
    print(f"producer-backed exact ranks: {results}")


def test_observation_states_preserve_missing_zero_insufficient_and_unattributed(
    tmp_path: Path,
) -> None:
    catalog, catalog_id = _custom_catalog(tmp_path, strands=("+", "-"), extra_contig=True)
    zero = write_bam(tmp_path, "zero", [])
    missing = write_bam(tmp_path, "missing", [], contig="other")
    weak = write_bam(tmp_path, "weak", [("body", 108, "5M")])
    # The catalog's reference includes the additional contig; preserve that exact plan.
    catalog_manifest, _ = read_catalog(catalog)
    plan = MeasurementPlan.model_validate_json(
        json.dumps(
            {
                "schema_version": "1.0.0",
                "expected_catalog_id": catalog_id,
                "reference": catalog_manifest.inputs.reference.model_dump(mode="json"),
                "samples": [zero, missing, weak],
                "policy": {
                    "strand": "unstranded",
                    "count_unit": "alignment_record",
                    "unique_mapping": "nh1",
                    "min_mapq": 20,
                    "min_skip_anchor": 8,
                    "min_boundary_anchor": 1,
                    "min_informative_records": 6,
                },
            }
        )
    )
    request = tmp_path / "request.json"
    request.write_text(plan.model_dump_json(), encoding="utf-8")
    _, tables = _pinned_build(tmp_path, catalog, request)
    assert tables["evidence"].sort("sample_id").select(
        "sample_id", "availability", "support", "aligned_read_bases", "effective_bases"
    ).rows() == [
        ("missing", "missing_contig", "missing", None, None),
        ("weak", "present", "insufficient", 5, 20),
        ("zero", "present", "observed_zero", 0, 20),
    ]
    assert tables["assessments"]["opposite_strand_ambiguity"].all()
    assert (
        tables["assessments"]["strand_specific_channels"].null_count()
        == tables["assessments"].height
    )
