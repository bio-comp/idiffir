"""Durable operation-count regressions for fixed-density measurement phases."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import SupportsIndex, overload
from unittest.mock import patch

import polars as pl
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
            return values
        self._visits[0] += 1
        return self._values[index]

    def __iter__(self) -> Iterator[Family]:
        for value in self._values:
            self._visits[0] += 1
            yield value


class CountingRow(dict[str, object]):
    def __init__(self, row: dict[str, object], accesses: list[int]) -> None:
        super().__init__(row)
        self._accesses = accesses

    def __getitem__(self, key: str) -> object:
        self._accesses[0] += 1
        return super().__getitem__(key)

    def get(self, key: str, default: object = None) -> object:
        self._accesses[0] += 1
        return super().get(key, default)


@dataclass
class RowCounts:
    calls: int = 0
    rows: int = 0
    accesses: int = 0


@contextmanager
def count_iter_rows() -> Iterator[RowCounts]:
    """Count row materialization and subsequent key access."""
    counts = RowCounts()
    accesses = [0]
    original_rows = pl.DataFrame.iter_rows
    original_dicts = pl.DataFrame.to_dicts

    def wrap(row: dict[str, object]) -> CountingRow:
        return CountingRow(row, accesses)

    def counted(frame: pl.DataFrame, *, named: bool = False) -> Iterator[object]:
        counts.calls += 1
        if named:
            for row in original_rows(frame, named=True):
                counts.rows += 1
                yield wrap(row)
        else:
            for record in original_rows(frame):
                counts.rows += 1
                yield record

    def counted_dicts(frame: pl.DataFrame) -> list[dict[str, object]]:
        return [wrap(row) for row in original_dicts(frame)]

    with (
        patch.object(pl.DataFrame, "iter_rows", counted),
        patch.object(pl.DataFrame, "to_dicts", counted_dicts),
    ):
        try:
            yield counts
        finally:
            counts.accesses = accesses[0]


@dataclass
class WorkCounters:
    materialized: Counter[str] = field(default_factory=Counter)
    visits: Counter[str] = field(default_factory=Counter)
    accesses: Counter[str] = field(default_factory=Counter)

    def snapshot(self) -> dict[str, dict[str, int]]:
        return {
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

    @overload
    def __getitem__(self, index: SupportsIndex) -> Row: ...

    @overload
    def __getitem__(self, index: slice) -> list[Row]: ...

    def __getitem__(self, index: SupportsIndex | slice) -> Row | list[Row]:
        if isinstance(index, slice):
            values = super().__getitem__(index)
            self._counters.visits[self._population] += len(values)
            return TrackedList(values, self._counters, self._population)
        self._counters.visits[self._population] += 1
        return super().__getitem__(index)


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

    def counted_rows(frame: pl.DataFrame, *, named: bool = False) -> Iterator[object]:
        population = _population(frame)
        if named:
            for row in original_rows(frame, named=True):
                counters.materialized[population] += 1
                yield TrackedRow(row, counters, population)
        else:
            for record in original_rows(frame):
                counters.materialized[population] += 1
                yield record

    def counted_dicts(frame: pl.DataFrame) -> list[TrackedRow]:
        population = _population(frame)
        rows = []
        for row in original_dicts(frame):
            counters.materialized[population] += 1
            rows.append(TrackedRow(row, counters, population))
        return rows

    with (
        patch.object(pl.DataFrame, "iter_rows", counted_rows),
        patch.object(pl.DataFrame, "to_dicts", counted_dicts),
    ):
        yield counters


@pytest.mark.parametrize("events", [10, 100, 1000])
def test_fixed_density_family_and_event_work_is_linear(tmp_path: Path, events: int) -> None:
    root = tmp_path / str(events)
    prepare(root, events, dense=False)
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

    scan._sweep_contig = counted_sweep
    try:
        build_measurements(root / "samples.json", root / "catalog", root / "measurements")
    finally:
        scan._sweep_contig = original_sweep
    records = 2 * events
    family_bound = 4 * records + 4 * events
    assert visits[0] <= family_bound
    assert visits[0] > 0

    _, catalog_tables = read_catalog(root / "catalog")
    _, measurement_tables = read_measurements(root / "measurements")
    evidence = measurement_tables["evidence"].to_dicts()
    assessments = measurement_tables["assessments"].to_dicts()

    with work_counts() as build:
        producer._assessments(catalog_tables, TrackedList.wrap(evidence, build, "evidence"))
    build_snapshot = build.snapshot()
    assert build.materialized["events"] <= 3 * events
    assert build.visits["events"] <= 6 * events
    assert build.accesses["events"] <= 40 * events
    assert build.visits["evidence"] <= 8 * events
    assert build.accesses["evidence"] <= 20 * events

    with work_counts() as read:
        verifier._verify_assessments(
            catalog_tables,
            TrackedList.wrap(evidence, read, "evidence"),
            TrackedList.wrap(assessments, read, "assessments"),
        )
    read_snapshot = read.snapshot()
    assert read.materialized["events"] <= 4 * events
    assert read.visits["events"] <= 8 * events
    assert read.accesses["events"] <= 40 * events
    assert read.visits["evidence"] <= 8 * events
    assert read.accesses["evidence"] <= 20 * events
    assert read.visits["assessments"] <= 8 * events
    assert read.accesses["assessments"] <= 60 * events
    print(
        "MEASUREMENT_WORK",
        events,
        {
            "family_entries": visits[0],
            "build": build_snapshot,
            "verify": read_snapshot,
        },
    )


def test_modeled_full_materialization_exceeds_family_bound(tmp_path: Path) -> None:
    root = tmp_path / "materialized"
    prepare(root, 100, dense=False)
    families = [
        Family(str(index), "toy", 100 + 200 * index, 120 + 200 * index) for index in range(100)
    ]
    visits = [0]
    counted = CountingFamilies(families, visits)
    for _ in range(200):
        list(counted)  # the rejected implementation materializes every family per record
    assert visits[0] == 200 * 100
    assert visits[0] > 4 * 200 + 4 * 100


def test_per_event_evidence_scan_is_detected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = tmp_path / "evidence-scan"
    prepare(root, 100, dense=False)
    build_measurements(root / "samples.json", root / "catalog", root / "measurements")
    _, catalog_tables = read_catalog(root / "catalog")
    _, tables = read_measurements(root / "measurements")
    accesses = [0]
    evidence: list[Row] = [CountingRow(row, accesses) for row in tables["evidence"].to_dicts()]
    real = producer._assessments

    def scanning(catalog: Tables, rows: list[Row]) -> list[Row]:
        for event in catalog["events"].iter_rows(named=True):
            for row in rows:
                _ = event["family_id"], row["family_id"]
        return real(catalog, rows)

    monkeypatch.setattr(producer, "_assessments", scanning)
    scanning(catalog_tables, evidence)
    assert accesses[0] > 40 * 100


def test_per_assessment_state_search_is_detected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = tmp_path / "state-search"
    prepare(root, 100, dense=False)
    build_measurements(root / "samples.json", root / "catalog", root / "measurements")
    _, catalog_tables = read_catalog(root / "catalog")
    _, tables = read_measurements(root / "measurements")
    accesses = [0]
    evidence: list[Row] = [CountingRow(row, accesses) for row in tables["evidence"].to_dicts()]
    assessments = tables["assessments"].to_dicts()
    real = verifier._verify_assessments

    def searching(catalog: Tables, rows: list[Row], outputs: list[Row]) -> None:
        for output in outputs:
            match = next(
                row
                for row in rows
                if row["family_id"] == output["family_id"]
                and row["sample_id"] == output["sample_id"]
            )
            _ = match["support"]
        real(catalog, rows, outputs)

    monkeypatch.setattr(verifier, "_verify_assessments", searching)
    searching(catalog_tables, evidence, assessments)
    assert accesses[0] > 40 * 100


def test_nested_get_access_is_counted(tmp_path: Path) -> None:
    root = tmp_path / "get-access"
    prepare(root, 100, dense=False)
    _, catalog_tables = read_catalog(root / "catalog")
    accesses = [0]
    events = [CountingRow(row, accesses) for row in catalog_tables["events"].to_dicts()]
    for event in events:
        for other in events:
            _ = event.get("family_id"), other.get("family_id")
    assert accesses[0] == 2 * 100 * 100


def test_materialized_event_rescan_exceeds_access_bound(tmp_path: Path) -> None:
    root = tmp_path / "events"
    prepare(root, 100, dense=False)
    _, catalog_tables = read_catalog(root / "catalog")
    with count_iter_rows() as counts:
        rows = catalog_tables["events"].to_dicts()
        for event in rows:
            for other in rows:
                if event["family_id"] == other["family_id"]:
                    continue
    assert counts.accesses > 40 * 100
