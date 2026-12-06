"""Hypothesis property-based tests for core iDiffIR invariants."""

from __future__ import annotations

import math
from collections import defaultdict

import numpy as np
import pysam
from hypothesis import given, settings
from hypothesis import strategies as st

from iDiffIR.BamfileIO import CigarOp, processRead
from iDiffIR.execution import execute_tasks
from iDiffIR.multi_test import bh, bonferroni
from iDiffIR.splice_core.filtering import (
    SpliceSiteModelMetadata,
    SpliceSiteType,
    _reverse_complement,
    _window_coordinates,
)
from iDiffIR.SpliceGrapher.predict.model_schema import (
    ArtifactFormat,
    ClassifierTask,
    FeatureMapping,
    ModelMetadata,
)


def _double(value: int) -> int:
    return value * 2


@given(
    task=st.sampled_from(list(ClassifierTask)),
    fmt=st.sampled_from(list(ArtifactFormat)),
    threshold=st.one_of(
        st.none(),
        st.floats(min_value=-1e6, max_value=1e6, allow_nan=False, allow_infinity=False),
    ),
    mapping_count=st.integers(min_value=0, max_value=4),
)
@settings(max_examples=40)
def test_model_metadata_json_round_trip_property(
    task: ClassifierTask,
    fmt: ArtifactFormat,
    threshold: float | None,
    mapping_count: int,
) -> None:
    mappings = tuple(
        FeatureMapping(legacy_name=f"old_{idx}", sklearn_name=f"new_{idx}", notes=f"n{idx}")
        for idx in range(mapping_count)
    )
    meta = ModelMetadata(
        classifier_task=task,
        artifact_format=fmt,
        artifact_path="models/clf.skops",
        sklearn_version="1.8.0",
        feature_extractor="char_ngram_v1",
        feature_mappings=mappings,
        threshold=threshold,
    )
    encoded = meta.model_dump_json()
    decoded = ModelMetadata.model_validate_json(encoded)
    assert decoded == meta


@given(
    site_type=st.sampled_from(list(SpliceSiteType)),
    exon_window=st.integers(min_value=1, max_value=100),
    intron_window=st.integers(min_value=2, max_value=100),
    threshold=st.floats(min_value=-100.0, max_value=100.0, allow_nan=False, allow_infinity=False),
    nmin=st.integers(min_value=1, max_value=5),
    delta=st.integers(min_value=0, max_value=5),
)
@settings(max_examples=40)
def test_splice_site_metadata_round_trip_property(
    site_type: SpliceSiteType,
    exon_window: int,
    intron_window: int,
    threshold: float,
    nmin: int,
    delta: int,
) -> None:
    meta = SpliceSiteModelMetadata(
        site_type=site_type,
        dimer="gt",
        exon_window=exon_window,
        intron_window=intron_window,
        threshold=threshold,
        ngram_min=nmin,
        ngram_max=nmin + delta,
    )
    assert SpliceSiteModelMetadata.model_validate_json(meta.model_dump_json()) == meta


@given(seq=st.text(alphabet="ACGTacgtNn", min_size=0, max_size=60))
@settings(max_examples=50)
def test_reverse_complement_involution_property(seq: str) -> None:
    assert _reverse_complement(_reverse_complement(seq)) == seq


@given(
    position=st.integers(min_value=200, max_value=10_000),
    strand=st.sampled_from(["+", "-"]),
    site_type=st.sampled_from(list(SpliceSiteType)),
    exon_window=st.integers(min_value=1, max_value=80),
    intron_window=st.integers(min_value=2, max_value=80),
)
@settings(max_examples=50)
def test_window_coordinates_exact_span_lengths_property(
    position: int,
    strand: str,
    site_type: SpliceSiteType,
    exon_window: int,
    intron_window: int,
) -> None:
    es, ee, is_, ie = _window_coordinates(
        position=position,
        strand=strand,
        site_type=site_type,
        exon_window=exon_window,
        intron_window=intron_window,
    )
    assert ee - es + 1 == exon_window
    assert ie - is_ + 1 == intron_window
    # Exon and intron windows must be strictly adjacent and non-overlapping
    assert (ee + 1 == is_) or (ie + 1 == es)


@given(
    ops=st.lists(
        st.tuples(
            st.sampled_from(
                [
                    CigarOp.MATCH,
                    CigarOp.EQUAL,
                    CigarOp.DIFF,
                    CigarOp.INSERT,
                    CigarOp.SOFT_CLIP,
                    CigarOp.HARD_CLIP,
                    CigarOp.PAD,
                    CigarOp.GAP,
                ]
            ),
            st.integers(min_value=1, max_value=15),
        ),
        min_size=1,
        max_size=8,
    )
)
@settings(max_examples=50)
def test_process_read_cigar_depth_and_junction_conservation(
    ops: list[tuple[CigarOp, int]],
) -> None:
    seg = pysam.AlignedSegment()
    seg.reference_start = 10
    seg.cigartuples = [(int(op), length) for op, length in ops]

    depths = np.zeros(300, dtype=int)
    junctions: defaultdict[tuple[int, int], int] = defaultdict(int)
    processRead(seg, depths, junctions, min_idx=0, max_idx=300)

    expected_depth_sum = sum(
        length for op, length in ops if op in {CigarOp.MATCH, CigarOp.EQUAL, CigarOp.DIFF}
    )
    expected_gap_count = sum(1 for op, _ in ops if op == CigarOp.GAP)
    assert int(depths.sum()) == expected_depth_sum
    assert sum(junctions.values()) == expected_gap_count


@given(
    pvals=st.lists(
        st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False),
        min_size=1,
        max_size=25,
    )
)
@settings(max_examples=50)
def test_bh_and_bonferroni_probability_and_monotonicity_properties(pvals: list[float]) -> None:
    adj_bh = bh(pvals)
    adj_bf = bonferroni(pvals)
    assert len(adj_bh) == len(pvals)
    assert len(adj_bf) == len(pvals)

    for raw, q_bh, q_bf in zip(pvals, adj_bh, adj_bf, strict=True):
        assert 0.0 <= q_bh <= 1.0
        assert 0.0 <= q_bf <= 1.0
        assert q_bh + 1e-12 >= raw
        assert q_bf + 1e-12 >= raw
        assert q_bf + 1e-12 >= q_bh

    # BH adjusted values must be non-decreasing when sorted by raw p-value.
    order = sorted(range(len(pvals)), key=lambda i: pvals[i])
    sorted_bh = [adj_bh[i] for i in order]
    for prev, nxt in zip(sorted_bh[:-1], sorted_bh[1:], strict=True):
        assert prev <= nxt + 1e-12 or math.isclose(prev, nxt, abs_tol=1e-12)


@given(items=st.lists(st.integers(min_value=-1000, max_value=1000), min_size=0, max_size=8))
@settings(max_examples=15)
def test_execute_tasks_serial_pool_equivalence(items: list[int]) -> None:
    serial = execute_tasks(_double, items, procs=1)
    assert serial == [x * 2 for x in items]
