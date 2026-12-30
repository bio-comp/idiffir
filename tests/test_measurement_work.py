"""Durable operation-count regressions for fixed-density measurement phases."""

from __future__ import annotations

import inspect
from collections import Counter
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, SupportsIndex, overload
from unittest.mock import patch

import polars as pl
import pysam
import pytest

from iDiffIR import measurement_bundle as verifier
from iDiffIR import measurement_producer as producer
from iDiffIR import measurement_scan as scan
from iDiffIR.discovery_catalog import read_catalog
from iDiffIR.discovery_contract import Contig
from iDiffIR.measurement_bundle import read_measurements
from iDiffIR.measurement_contract import MeasurementPlan, Row, Tables
from iDiffIR.measurement_producer import build_measurements
from iDiffIR.measurement_scan import Family, RecordGeometry
from tests.helpers.measurement_scaling import prepare


class CountingFamilies(Sequence[Family]):
    def __init__(self, values: Sequence[Family], visits: list[int]) -> None:
        self._values = values
        self._visits = visits

    def __len__(self) -> int:
        return len(self._values)

    @overload
    def __getitem__(self, index: int) -> Family: ...

    @overload
    def __getitem__(self, index: slice) -> Sequence[Family]: ...

    def __getitem__(self, index: int | slice) -> Family | Sequence[Family]:
        if isinstance(index, slice):
            values = self._values[index]
            self._visits[0] += len(values)
            return CountingFamilies(values, self._visits)
        value = self._values[index]
        self._visits[0] += 1
        return value

    def __iter__(self) -> Iterator[Family]:
        for value in self._values:
            self._visits[0] += 1
            yield value


@dataclass
class WorkCounters:
    calls: Counter[str] = field(default_factory=Counter)
    materialized: Counter[str] = field(default_factory=Counter)
    visits: Counter[str] = field(default_factory=Counter)
    accesses: Counter[str] = field(default_factory=Counter)

    def snapshot(self) -> dict[str, dict[str, int]]:
        return {
            "calls": dict(self.calls),
            "materialized": dict(self.materialized),
            "visits": dict(self.visits),
            "accesses": dict(self.accesses),
        }


class TrackedRow(dict[str, object]):
    def __init__(self, row: dict[str, object], counters: WorkCounters, population: str) -> None:
        super().__init__(row)
        self._counters = counters
        self._population = population

    def __getitem__(self, key: str) -> object:
        self._counters.accesses[self._population] += 1
        return super().__getitem__(key)

    def get(self, key: str, default: object = None) -> object:
        self._counters.accesses[self._population] += 1
        return super().get(key, default)


class TrackedList(list[Row]):
    def __init__(
        self,
        rows: list[Row],
        counters: WorkCounters,
        population: str,
    ) -> None:
        super().__init__(rows)
        self._counters = counters
        self._population = population

    @classmethod
    def wrap(
        cls,
        rows: Sequence[dict[str, object]],
        counters: WorkCounters,
        population: str,
    ) -> TrackedList:
        return cls(
            [TrackedRow(row, counters, population) for row in rows],
            counters,
            population,
        )

    def __iter__(self) -> Iterator[Row]:
        for row in super().__iter__():
            self._counters.visits[self._population] += 1
            yield row

    def __reversed__(self) -> Iterator[Row]:
        for row in super().__reversed__():
            self._counters.visits[self._population] += 1
            yield row

    @overload
    def __getitem__(self, index: SupportsIndex) -> Row: ...

    @overload
    def __getitem__(self, index: slice) -> list[Row]: ...

    def __getitem__(self, index: SupportsIndex | slice) -> Row | list[Row]:
        if isinstance(index, slice):
            values = super().__getitem__(index)
            self._counters.visits[self._population] += len(values)
            return TrackedList(values, self._counters, self._population)
        value = super().__getitem__(index)
        self._counters.visits[self._population] += 1
        return value


def _population(frame: pl.DataFrame) -> str:
    columns = set(frame.columns)
    if {"event_id", "family_id", "annotated"} <= columns:
        return "events"
    if {"family_id", "channel_mask_counts"} <= columns:
        return "evidence"
    if {"event_id", "attribution_status"} <= columns:
        return "assessments"
    return "other"


@contextmanager
def work_counts() -> Iterator[WorkCounters]:
    counters = WorkCounters()
    original_rows = pl.DataFrame.iter_rows
    original_dicts = pl.DataFrame.to_dicts

    def counted_rows(
        frame: pl.DataFrame, *, named: bool = False, buffer_size: int = 512
    ) -> Iterator[object]:
        population = _population(frame)
        counters.calls[population] += 1

        def generate() -> Iterator[object]:
            if named:
                for row in original_rows(frame, named=True, buffer_size=buffer_size):
                    counters.materialized[population] += 1
                    yield TrackedRow(row, counters, population)
            else:
                for record in original_rows(frame, named=False, buffer_size=buffer_size):
                    counters.materialized[population] += 1
                    yield record

        return generate()

    def counted_dicts(frame: pl.DataFrame) -> TrackedList:
        population = _population(frame)
        counters.calls[population] += 1
        rows = original_dicts(frame)
        counters.materialized[population] += len(rows)
        return TrackedList.wrap(rows, counters, population)

    with (
        patch.object(pl.DataFrame, "iter_rows", counted_rows),
        patch.object(pl.DataFrame, "to_dicts", counted_dicts),
    ):
        yield counters


Phase = Literal["build", "verify"]


class BudgetFailure(AssertionError):
    def __init__(
        self, phase: str, counter: str, actual: int, limit: int, counts: WorkCounters
    ) -> None:
        self.phase = phase
        self.counter = counter
        self.actual = actual
        self.limit = limit
        self.counts = counts
        super().__init__(f"{phase} {counter}: actual={actual} limit={limit}")


def _budget(phase: str, name: str, actual: int, limit: int, counts: WorkCounters) -> None:
    if actual > limit:
        raise BudgetFailure(phase, name, actual, limit, counts)


def _check_phase(
    phase: Phase, counts: WorkCounters, events: int, evidence: int, assessments: int
) -> None:
    passes = 2 if phase == "build" else 3
    bounds = [
        ("materialized.events", counts.materialized["events"], passes * events),
        ("calls.events", counts.calls["events"], passes),
        ("accesses.events", counts.accesses["events"], 40 * events),
        ("visits.events", counts.visits["events"], (6 if phase == "build" else 8) * events),
        ("visits.evidence", counts.visits["evidence"], 4 * evidence),
        ("accesses.evidence", counts.accesses["evidence"], 10 * evidence),
    ]
    if phase == "verify":
        bounds.extend(
            [
                ("accesses.assessments", counts.accesses["assessments"], 30 * assessments),
                ("visits.assessments", counts.visits["assessments"], 4 * assessments),
            ]
        )
    for name, actual, limit in bounds:
        _budget(phase, name, actual, limit, counts)


@dataclass
class GuardResult:
    tables: Tables
    sweep: WorkCounters
    build: WorkCounters
    verify: WorkCounters


def _guard(
    root: Path, destination: Path, events: int, expected: Tables | None = None
) -> GuardResult:
    """Measure the actual phases once; readback and parity precede any budget decision."""
    _, catalog_tables = read_catalog(root / "catalog")
    event_count = catalog_tables["events"].height
    assert event_count == events
    records = 0
    paths = sorted(root.glob("sample-*.bam"))
    assert len(paths) == 2
    for path in paths:
        with pysam.AlignmentFile(str(path), "rb") as stream:
            records += sum(1 for _ in stream.fetch(until_eof=True))
    assert records == 2 * events

    visits = [0]
    original_sweep = scan._sweep_contig

    def counted_sweep(
        geometry: RecordGeometry,
        read_start: int,
        read_end: int,
        contig: Contig,
        families: Sequence[Family],
        active: dict[str, scan.FamilyAccumulator],
        next_family: int,
        plan: MeasurementPlan,
        sample_id: str,
        evidence: list[Row],
        coverage: list[Row],
    ) -> int:
        return original_sweep(
            geometry,
            read_start,
            read_end,
            contig,
            CountingFamilies(families, visits),
            active,
            next_family,
            plan,
            sample_id,
            evidence,
            coverage,
        )

    with patch.object(scan, "_sweep_contig", counted_sweep):
        manifest = build_measurements(root / "samples.json", root / "catalog", destination)
    _, tables = read_measurements(destination, expected_id=manifest.measurement_id)
    if expected is not None:
        assert tables.keys() == expected.keys()
        for name, frame in tables.items():
            assert frame.equals(expected[name]), f"same-input output parity: {name}"
    evidence: list[Row] = tables["evidence"].to_dicts()
    assessments: list[Row] = tables["assessments"].to_dicts()
    assert len(evidence) == len(assessments) == 2 * events

    with work_counts() as build:
        built = producer._assessments(catalog_tables, TrackedList.wrap(evidence, build, "evidence"))
    built_frame = pl.DataFrame(built, schema=tables["assessments"].schema)
    assert built_frame.sort("event_id", "sample_id").equals(
        tables["assessments"].sort("event_id", "sample_id")
    ), "assessment construction parity"

    with work_counts() as verify:
        verifier._verify_assessments(
            catalog_tables,
            TrackedList.wrap(evidence, verify, "evidence"),
            TrackedList.wrap(assessments, verify, "assessments"),
        )
    # A valid verification returns normally without altering the persisted tables.
    sweep = WorkCounters()
    sweep.visits["families"] = visits[0]
    print(
        "MEASUREMENT_WORK",
        events,
        {
            "family_entries": visits[0],
            "build": build.snapshot(),
            "verify": verify.snapshot(),
            "readback": True,
            "same_input_parity": expected is not None,
        },
    )
    assert visits[0] > 0
    _budget("sweep", "visits.families", visits[0], 4 * records + 4 * event_count, sweep)
    _check_phase("build", build, event_count, len(evidence), len(assessments))
    _check_phase("verify", verify, event_count, len(evidence), len(assessments))
    return GuardResult(tables, sweep, build, verify)


@pytest.mark.parametrize("events", [10, 100, 1000])
def test_fixed_density_family_and_event_work_is_linear(tmp_path: Path, events: int) -> None:
    root = tmp_path / str(events)
    prepare(root, events, dense=False)
    _guard(root, root / "measurements", events)


def _copying_sweep(
    geometry: RecordGeometry,
    read_start: int,
    read_end: int,
    contig: Contig,
    families: Sequence[Family],
    active: dict[str, scan.FamilyAccumulator],
    next_family: int,
    plan: MeasurementPlan,
    sample_id: str,
    evidence: list[Row],
    coverage: list[Row],
) -> int:
    return _REAL_SWEEP(
        geometry,
        read_start,
        read_end,
        contig,
        list(families),
        active,
        next_family,
        plan,
        sample_id,
        evidence,
        coverage,
    )


_REAL_SWEEP = scan._sweep_contig
_REAL_BUILD = producer._assessments
_REAL_VERIFY = verifier._verify_assessments


def _replacement(phase: Phase, mode: str) -> object:
    """Generate isolated known-bad variants of the exact production function."""
    module = producer if phase == "build" else verifier
    symbol = "_assessments" if phase == "build" else "_verify_assessments"
    real = _REAL_BUILD if phase == "build" else _REAL_VERIFY
    code = inspect.getsource(real)
    key = '    for event in catalog_tables["events"].iter_rows(named=True):'
    if mode == "search":
        if phase == "build":
            old = "states_by_family.get(family_id, [])"
            new = '[(s["sample_id"], s) for s in evidence if s["family_id"] == family_id]'
        else:
            old = 'state = states[(row["family_id"], row["sample_id"])]'
            new = (
                'state = next(s for s in evidence if (s["family_id"], s["sample_id"]) '
                '== (row["family_id"], row["sample_id"]))'
            )
        assert code.count(old) == 1
        code = code.replace(old, new)
    else:
        assert key in code
        prefix = '    source = catalog_tables["events"]\n'
        if mode == "extra":
            replacement = prefix + "    sum(1 for _ in source.iter_rows(named=True))\n" + key
        elif mode == "partial":
            # One real partial pass plus the disjoint remainder: same rows, one extra call.
            replacement = prefix + (
                "    from itertools import chain\n"
                "    first = source.iter_rows(named=True)\n"
                "    head = next(first)\n"
                "    for event in chain((head,), source.slice(1).iter_rows(named=True)):"
            )
        elif mode == "evidence-key":
            replacement = (
                prefix
                + "    first_state = evidence[0]\n"
                + "    for _ in range(source.height ** 2):\n"
                + '        first_state.get("family_id")\n'
                + key
            )
        elif mode == "convert":
            replacement = (
                prefix
                + "    for _ in range(source.height):\n        len(source.to_dicts())\n"
                + key
            )
        elif mode in (
            "cache",
            "iteration",
            "index",
            "slice",
            "slice-reuse",
            "reverse",
            "reverse-slice",
            "bracket",
            "get",
        ):
            replacement = prefix + "    cached = source.to_dicts()\n"
            body = {
                "cache": "",
                "iteration": "    for _ in range(len(cached)):\n        sum(1 for row in cached)\n",
                "index": (
                    "    for _ in range(len(cached)):\n"
                    "        sum(cached[j] is not None for j in range(len(cached)))\n"
                ),
                "slice": "    for _ in range(len(cached)):\n        len(cached[:])\n",
                "slice-reuse": (
                    "    copied = cached[:]\n"
                    "    for _ in range(len(cached)):\n"
                    "        sum(1 for row in copied)\n"
                ),
                "reverse": (
                    "    for _ in range(len(cached)):\n        sum(1 for row in reversed(cached))\n"
                ),
                "reverse-slice": (
                    "    copied = cached[:]\n"
                    "    for _ in range(len(cached)):\n"
                    "        sum(1 for row in reversed(copied))\n"
                ),
                "bracket": (
                    "    for _ in range(len(cached)):\n"
                    "        for row in cached:\n"
                    '            row["event_id"]\n'
                ),
                "get": (
                    "    for _ in range(len(cached)):\n"
                    "        for row in cached:\n"
                    '            row.get("event_id")\n'
                ),
            }[mode]
            replacement += body + "    for event in cached:"
        else:
            body = {
                "evidence-slice": "len(evidence[:])",
                "evidence-reverse": "sum(1 for row in reversed(evidence))",
                "assessment-reverse": "sum(1 for row in reversed(assessments))",
                "assessment-slice": "len(assessments[:])",
                "assessment-iteration": "sum(1 for row in assessments)",
                "assessment-get": 'sum(row.get("event_id") is not None for row in assessments)',
            }[mode]
            replacement = prefix + f"    for _ in range(source.height):\n        {body}\n" + key
        code = code.replace(key, replacement, 1)
    namespace = dict(vars(module))
    exec("from __future__ import annotations\n" + code, namespace)
    candidate: object = namespace[symbol]
    assert callable(candidate)
    return candidate


def _challenge(
    root: Path,
    events: int,
    phase: Phase | Literal["sweep", "combined"],
    mode: str,
    expected_failure: tuple[str, str, int, int],
) -> tuple[GuardResult, BudgetFailure]:
    prepare(root, events, dense=False)
    base = _guard(root, root / "baseline", events)
    methods = (pl.DataFrame.iter_rows, pl.DataFrame.to_dicts)
    production = (producer._assessments, verifier._verify_assessments, scan._sweep_contig)
    with (
        patch.object(
            producer,
            "_assessments",
            _replacement("build", mode) if phase in ("build", "combined") else _REAL_BUILD,
        ),
        patch.object(
            verifier,
            "_verify_assessments",
            _replacement("verify", mode) if phase in ("verify", "combined") else _REAL_VERIFY,
        ),
        patch.object(scan, "_sweep_contig", _copying_sweep if phase == "sweep" else _REAL_SWEEP),
        pytest.raises(BudgetFailure) as failure,
    ):
        _guard(root, root / "mutant", events, base.tables)
    error = failure.value
    assert (error.phase, error.counter, error.actual, error.limit) == expected_failure
    # The ordinary path completes full artifact readback and parity before raising.
    _, actual = read_measurements(root / "mutant")
    assert all(frame.equals(base.tables[name]) for name, frame in actual.items())
    assert (pl.DataFrame.iter_rows, pl.DataFrame.to_dicts) == methods
    assert (producer._assessments, verifier._verify_assessments, scan._sweep_contig) == production
    restored = _guard(root, root / "restored", events, base.tables)
    assert restored.build.snapshot() == base.build.snapshot()
    assert restored.verify.snapshot() == base.verify.snapshot()
    assert restored.sweep.snapshot() == base.sweep.snapshot()
    print(
        "DETECTED", mode, events, str(error), error.counts.snapshot(), "parity=True restored=True"
    )
    return base, error


def test_modeled_full_materialization_exceeds_family_bound(tmp_path: Path) -> None:
    _challenge(
        tmp_path / "family-copy", 100, "sweep", "copy", ("sweep", "visits.families", 20000, 1200)
    )


def test_per_event_evidence_scan_is_detected(tmp_path: Path) -> None:
    _challenge(
        tmp_path / "evidence-scan", 100, "build", "search", ("build", "visits.evidence", 20200, 800)
    )


def test_per_assessment_state_search_is_detected(tmp_path: Path) -> None:
    _challenge(
        tmp_path / "state-search",
        100,
        "verify",
        "search",
        ("verify", "visits.evidence", 20300, 800),
    )


def test_nested_get_access_is_counted(tmp_path: Path) -> None:
    _challenge(tmp_path / "get", 100, "build", "get", ("build", "accesses.events", 11200, 4000))


def test_materialized_event_rescan_exceeds_access_bound(tmp_path: Path) -> None:
    _challenge(
        tmp_path / "bracket", 100, "build", "bracket", ("build", "accesses.events", 11200, 4000)
    )


@pytest.mark.parametrize("phase", ["build", "verify"])
@pytest.mark.parametrize("mode", ["extra", "partial"])
def test_event_scan_budgets(tmp_path: Path, phase: Phase, mode: str) -> None:
    passes = 2 if phase == "build" else 3
    failure = (
        (phase, "materialized.events", (passes + 1) * 100, passes * 100)
        if mode == "extra"
        else (phase, "calls.events", passes + 1, passes)
    )
    _, error = _challenge(tmp_path / "scan", 100, phase, mode, failure)
    assert error.counts.calls["events"] == passes + 1
    assert error.counts.materialized["events"] == (passes + (mode == "extra")) * 100


@pytest.mark.parametrize(
    ("phase", "events", "mode"),
    [("build", events, mode) for events in (10, 1000) for mode in ("iteration", "reverse")]
    + [
        (phase, 100, mode)
        for phase in ("build", "verify")
        for mode in ("iteration", "index", "slice", "slice-reuse", "reverse", "reverse-slice")
    ],
)
def test_pass_preserving_event_reuse(tmp_path: Path, phase: Phase, events: int, mode: str) -> None:
    # A cached one-pass positive has E list visits. Reuse adds E^2; slice reuse
    # additionally copies E members once. Materialization and keys stay identical.
    limit = (6 if phase == "build" else 8) * events
    extra = events * events
    copied = events if mode in ("slice-reuse", "reverse-slice") else 0
    actual = events + extra + copied
    root = tmp_path / "reuse"
    baseline, error = _challenge(root, events, phase, mode, (phase, "visits.events", actual, limit))
    module = producer if phase == "build" else verifier
    symbol = "_assessments" if phase == "build" else "_verify_assessments"
    with patch.object(module, symbol, _replacement(phase, "cache")):
        cached = _guard(root, root / "cached-once", events, baseline.tables)
    normal = baseline.build if phase == "build" else baseline.verify
    positive = cached.build if phase == "build" else cached.verify
    assert positive.visits["events"] == events
    assert error.counts.visits == positive.visits + Counter(events=extra + copied)
    assert error.counts.materialized == positive.materialized == normal.materialized
    assert error.counts.calls == positive.calls == normal.calls
    assert error.counts.accesses == positive.accesses == normal.accesses
    print("REUSE_DELTA", phase, events, mode, extra, "copy", copied)


@pytest.mark.parametrize(
    ("phase", "population", "mode"),
    [
        ("build", "evidence", "evidence-reverse"),
        ("verify", "evidence", "evidence-reverse"),
        ("verify", "assessments", "assessment-reverse"),
    ],
)
def test_reverse_real_input_reuse(tmp_path: Path, phase: Phase, population: str, mode: str) -> None:
    base, error = _challenge(
        tmp_path / "reverse-input", 100, phase, mode, (phase, f"visits.{population}", 20200, 800)
    )
    normal = base.build if phase == "build" else base.verify
    extra = 100 * base.tables[population].height
    assert extra == 20000
    assert error.counts.visits == normal.visits + Counter({population: extra})
    assert error.counts.calls == normal.calls
    assert error.counts.materialized == normal.materialized
    assert error.counts.accesses == normal.accesses


@pytest.mark.parametrize(
    ("phase", "mode", "counter", "actual", "limit"),
    [
        ("build", "convert", "materialized.events", 10200, 200),
        ("build", "evidence-key", "accesses.evidence", 11200, 2000),
        ("verify", "evidence-key", "accesses.evidence", 11200, 2000),
        ("verify", "bracket", "accesses.events", 11700, 4000),
        ("build", "evidence-slice", "visits.evidence", 20200, 800),
        ("verify", "assessment-slice", "visits.assessments", 20200, 800),
        ("verify", "assessment-iteration", "visits.assessments", 20200, 800),
        ("verify", "assessment-get", "accesses.assessments", 23600, 6000),
    ],
)
def test_other_work_controls(
    tmp_path: Path, phase: Phase, mode: str, counter: str, actual: int, limit: int
) -> None:
    _challenge(tmp_path / "other", 100, phase, mode, (phase, counter, actual, limit))


@pytest.mark.parametrize("events", [10, 100, 1000])
def test_combined_scans(tmp_path: Path, events: int) -> None:
    _challenge(
        tmp_path / "combined",
        events,
        "combined",
        "search",
        ("build", "visits.evidence", 2 * events * events + 2 * events, 8 * events),
    )


def test_instrumentation_restored_on_forced_failure(tmp_path: Path) -> None:
    methods = (pl.DataFrame.iter_rows, pl.DataFrame.to_dicts)
    production = (producer._assessments, verifier._verify_assessments, scan._sweep_contig)
    with pytest.raises(RuntimeError, match="forced work failure"):
        with work_counts() as counts:
            rows = TrackedList.wrap([{"event_id": "a"}, {"event_id": "b"}], counts, "events")
            backward = reversed(rows)
            assert next(backward)["event_id"] == "b"
            assert counts.visits["events"] == 1
            raise RuntimeError("forced work failure")
    assert (pl.DataFrame.iter_rows, pl.DataFrame.to_dicts) == methods
    root = tmp_path / "forced"
    prepare(root, 10, dense=False)

    def fail(*args: object, **kwargs: object) -> int:
        raise RuntimeError("forced sweep failure")

    with patch.object(scan, "_sweep_contig", fail):
        with pytest.raises(RuntimeError, match="forced sweep failure"):
            _guard(root, root / "failed", 10)
        assert scan._sweep_contig is fail
    assert (producer._assessments, verifier._verify_assessments, scan._sweep_contig) == production
    _guard(root, root / "restored", 10)


def test_materialized_list_visits_and_slice_reuse_are_visible() -> None:
    frame = pl.DataFrame(
        {
            "event_id": ["a", "b", "c"],
            "family_id": ["a", "b", "c"],
            "annotated": [True, False, True],
        }
    )
    with work_counts() as counts:
        rows = frame.to_dicts()
        assert len(rows) == 3
        assert counts.materialized["events"] == 3
        copied = rows[1:]
        assert len(copied) == 2
        assert counts.visits["events"] == 2
        assert copied[0]["event_id"] == "b"
        assert [row.get("event_id") for row in copied] == ["b", "c"]
        assert counts.visits["events"] == 5
        assert counts.accesses["events"] == 3


def test_exact_streaming_and_real_input_counter_deltas() -> None:
    frame = pl.DataFrame(
        {"event_id": ["a", "b"], "family_id": ["f", "g"], "annotated": [True, False]}
    )
    raw: list[Row] = [{"family_id": "f"}, {"family_id": "g"}, {"family_id": "h"}]
    with work_counts() as counts:
        named = frame.iter_rows(named=True, buffer_size=1)
        assert counts.calls["events"] == 1
        assert counts.materialized["events"] == 0
        row = next(named)
        assert row["event_id"] == "a"
        assert counts.materialized["events"] == 1
        assert counts.accesses["events"] == 1
        assert list(frame.iter_rows(named=False)) == [("a", "f", True), ("b", "g", False)]
        assert counts.calls["events"] == 2
        assert counts.materialized["events"] == 3
        assert counts.visits["events"] == 0
        materialized = frame.to_dicts()
        assert counts.calls["events"] == 3
        assert counts.materialized["events"] == 5
        assert list(materialized) == frame.rows(named=True)
        assert counts.visits["events"] == 2
        assert counts.accesses["events"] == 1
        for population in ("evidence", "assessments"):
            tracked = TrackedList.wrap(raw, counts, population)
            assert tracked[-1].get("family_id") == "h"
            sliced = tracked[::-2]
            assert [item["family_id"] for item in sliced] == ["h", "f"]
            assert sliced[1:][0]["family_id"] == "f"
            assert counts.visits[population] == 7
            assert counts.accesses[population] == 4
            assert counts.materialized[population] == counts.calls[population] == 0
    assert raw == [{"family_id": "f"}, {"family_id": "g"}, {"family_id": "h"}]


@pytest.mark.parametrize("population", ["events", "evidence", "assessments"])
def test_reverse_iteration_is_lazy_and_counts_each_yield(population: str) -> None:
    raw: list[Row] = [{"event_id": "a"}, {"event_id": "b"}, {"event_id": "c"}]
    with work_counts() as counts:
        if population == "events":
            rows = pl.DataFrame(
                {
                    "event_id": ["a", "b", "c"],
                    "family_id": ["a", "b", "c"],
                    "annotated": [False, False, False],
                }
            ).to_dicts()
        else:
            rows = TrackedList.wrap(raw, counts, population)
        first, middle, last = rows[0], rows[1], rows[2]
        assert counts.visits[population] == 3
        before = counts.snapshot()
        assert before["calls"] == ({"events": 1} if population == "events" else {})
        assert before["materialized"] == ({"events": 3} if population == "events" else {})
        assert before["accesses"] == {}

        backward = reversed(rows)
        assert counts.snapshot() == before
        assert next(backward) is last
        assert counts.visits[population] == 4
        assert next(backward) is middle
        assert counts.visits[population] == 5
        assert next(backward) is first
        assert counts.visits[population] == 6
        with pytest.raises(StopIteration):
            next(backward)
        assert list(backward) == []
        assert counts.visits[population] == 6

        portion = rows[::2]
        assert counts.visits[population] == 8
        backward_slice = reversed(portion)
        assert counts.visits[population] == 8
        assert next(backward_slice) is last
        assert counts.visits[population] == 9
        assert next(backward_slice) is first
        assert counts.visits[population] == 10
        with pytest.raises(StopIteration):
            next(backward_slice)
        assert list(reversed(rows[:0])) == []
        assert counts.visits[population] == 10
        assert last["event_id"] == "c"
        assert counts.snapshot() == {
            "calls": before["calls"],
            "materialized": before["materialized"],
            "visits": {population: 10},
            "accesses": {population: 1},
        }
