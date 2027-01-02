"""Independent exact direct and grouped fixed-margin reference calculations."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import comb

type ScoreVector = tuple[Fraction, ...]
type Histogram = dict[tuple[Fraction, ...], int]
type HitPair = tuple[int, int]


@dataclass(frozen=True)
class AssignmentUnit:
    """One exchangeable unit; a cluster contributes all of its rows together."""

    stratum: str
    contribution: ScoreVector
    rows: tuple[int, ...]


@dataclass(frozen=True)
class Moments:
    valid: bool
    reason: str | None
    mean: tuple[Fraction, ...] | None
    covariance: tuple[tuple[Fraction, ...], ...] | None

    @property
    def variances(self) -> tuple[Fraction, ...] | None:
        if self.covariance is None:
            return None
        return tuple(self.covariance[index][index] for index in range(len(self.covariance)))


@dataclass(frozen=True)
class RankResult:
    template: int
    centered_observed: Fraction
    exceedance_count: int
    tie_count: int
    denominator: int
    tail: Fraction | None
    squared_standardized: Fraction | None
    reason: str | None


def _zero(dimension: int) -> ScoreVector:
    return tuple(Fraction(0) for _ in range(dimension))


def _sum_vectors(vectors: Sequence[ScoreVector]) -> ScoreVector:
    if not vectors:
        return ()
    dimension = len(vectors[0])
    return tuple(
        sum((vector[index] for vector in vectors), Fraction(0)) for index in range(dimension)
    )


def _cluster_ids(count: int, clusters: Sequence[str] | None) -> tuple[str, ...]:
    if clusters is None:
        return tuple(str(index) for index in range(count))
    result = tuple(clusters)
    if len(result) != count:
        raise ValueError("length_mismatch")
    return result


def build_assignment_units(
    scores: Sequence[ScoreVector],
    strata: Sequence[str],
    clusters: Sequence[str] | None = None,
) -> tuple[AssignmentUnit, ...]:
    if len(scores) != len(strata):
        raise ValueError("length_mismatch")
    cluster_ids = _cluster_ids(len(scores), clusters)
    cluster_stratum: dict[str, str] = {}
    rows_by_key: dict[tuple[str, str], list[int]] = {}
    order: list[tuple[str, str]] = []
    for row, (stratum, cluster) in enumerate(zip(strata, cluster_ids, strict=True)):
        if cluster_stratum.setdefault(cluster, stratum) != stratum:
            raise ValueError("cluster_spans_strata")
        key = (cluster, stratum)
        if key not in rows_by_key:
            rows_by_key[key] = []
            order.append(key)
        rows_by_key[key].append(row)
    units: list[AssignmentUnit] = []
    for cluster, stratum in order:
        rows = tuple(rows_by_key[(cluster, stratum)])
        units.append(
            AssignmentUnit(
                stratum=stratum,
                contribution=_sum_vectors([scores[row] for row in rows]),
                rows=rows,
            )
        )
    return tuple(units)


def _margin_error(units: tuple[AssignmentUnit, ...], margins: Mapping[str, int]) -> str | None:
    present = {unit.stratum for unit in units}
    if set(margins) - present:
        return "unknown_stratum_margin"
    if present - set(margins):
        return "missing_stratum_margin"
    for stratum in sorted(present):
        margin = margins[stratum]
        if type(margin) is not int:
            return "invalid_margin"
        count = sum(unit.stratum == stratum for unit in units)
        if margin < 0 or margin > count:
            return "no_legal_assignments"
    return None


def _observed_error(
    units: tuple[AssignmentUnit, ...],
    margins: Mapping[str, int],
    cluster_ids: tuple[str, ...],
    observed: Sequence[bool],
    score_count: int,
) -> str | None:
    if len(observed) != score_count:
        return "observed_length_mismatch"
    labels: dict[str, bool] = {}
    for label, cluster in zip(observed, cluster_ids, strict=True):
        if type(label) is not bool:
            return "observed_label_invalid"
        if labels.setdefault(cluster, label) != label:
            return "cluster_label_split"
    for stratum in {unit.stratum for unit in units}:
        count = sum(1 for unit in units if unit.stratum == stratum and observed[unit.rows[0]])
        if count != margins[stratum]:
            return "observed_margin_mismatch"
    return None


def _shape_error(
    scores: Sequence[ScoreVector],
    strata: Sequence[str],
    clusters: Sequence[str] | None,
) -> str | None:
    if not scores and not strata:
        return "empty_support"
    if len(scores) != len(strata):
        return "length_mismatch"
    if clusters is not None and len(clusters) != len(scores):
        return "length_mismatch"
    if not scores or any(len(vector) == 0 for vector in scores):
        return "empty_support"
    dimension = len(scores[0])
    if any(len(vector) != dimension for vector in scores):
        return "score_dimension_mismatch"
    return None


def specification_error(
    scores: Sequence[ScoreVector],
    strata: Sequence[str],
    margins: Mapping[str, int],
    clusters: Sequence[str] | None = None,
    observed: Sequence[bool] | None = None,
) -> str | None:
    shape_error = _shape_error(scores, strata, clusters)
    if shape_error is not None:
        return shape_error
    cluster_ids = _cluster_ids(len(scores), clusters)
    cluster_stratum: dict[str, str] = {}
    for stratum, cluster in zip(strata, cluster_ids, strict=True):
        if cluster_stratum.setdefault(cluster, stratum) != stratum:
            return "cluster_spans_strata"
    units = build_assignment_units(scores, strata, cluster_ids)
    margin_error = _margin_error(units, margins)
    if margin_error is not None:
        return margin_error
    if observed is not None:
        return _observed_error(units, margins, cluster_ids, observed, len(scores))
    return None


def analytic_moments(
    scores: Sequence[ScoreVector],
    strata: Sequence[str],
    margins: Mapping[str, int],
    clusters: Sequence[str] | None = None,
) -> Moments:
    reason = specification_error(scores, strata, margins, clusters)
    if reason is not None:
        return Moments(valid=False, reason=reason, mean=None, covariance=None)
    units = build_assignment_units(scores, strata, clusters)
    dimension = len(scores[0])
    mean = [Fraction(0) for _ in range(dimension)]
    covariance = [[Fraction(0) for _ in range(dimension)] for _ in range(dimension)]
    for stratum in sorted({unit.stratum for unit in units}):
        members = [unit for unit in units if unit.stratum == stratum]
        count = len(members)
        margin = margins[stratum]
        proportion = Fraction(margin, count)
        total = _sum_vectors([unit.contribution for unit in members])
        for index in range(dimension):
            mean[index] += proportion * total[index]
        if 0 < margin < count:
            centre = tuple(value / count for value in total)
            factor = proportion * (1 - proportion) * Fraction(count, count - 1)
            for unit in members:
                deviation = tuple(
                    unit.contribution[index] - centre[index] for index in range(dimension)
                )
                for row in range(dimension):
                    for column in range(dimension):
                        covariance[row][column] += factor * deviation[row] * deviation[column]
    return Moments(
        valid=True,
        reason=None,
        mean=tuple(mean),
        covariance=tuple(tuple(row) for row in covariance),
    )


def direct_histogram(
    scores: Sequence[ScoreVector],
    strata: Sequence[str],
    margins: Mapping[str, int],
    clusters: Sequence[str] | None = None,
) -> Histogram:
    reason = specification_error(scores, strata, margins, clusters)
    if reason is not None:
        raise ValueError(reason)
    units = build_assignment_units(scores, strata, clusters)
    strata_order = list(dict.fromkeys(unit.stratum for unit in units))
    dimension = len(scores[0])
    per_stratum: list[list[ScoreVector]] = []
    for stratum in strata_order:
        members = [unit for unit in units if unit.stratum == stratum]
        margin = margins[stratum]
        choices = (
            [_zero(dimension)]
            if margin == 0
            else [
                _sum_vectors([member.contribution for member in combo])
                for combo in combinations(members, margin)
            ]
        )
        per_stratum.append(choices)
    histogram: Histogram = {}
    for parts in product(*per_stratum):
        key = _sum_vectors(list(parts))
        histogram[key] = histogram.get(key, 0) + 1
    return histogram


def _allocations(
    groups: Sequence[tuple[ScoreVector, int]], margin: int, dimension: int
) -> Iterator[tuple[ScoreVector, int]]:
    if not groups:
        if margin == 0:
            yield tuple(Fraction(0) for _ in range(dimension)), 1
        return
    vector, count = groups[0]
    rest = groups[1:]
    suffix_capacity = sum(group_count for _, group_count in rest)
    for take in range(max(0, margin - suffix_capacity), min(count, margin) + 1):
        for rest_vector, rest_weight in _allocations(rest, margin - take, dimension):
            combined = tuple(
                take * vector[index] + rest_vector[index] for index in range(dimension)
            )
            yield combined, comb(count, take) * rest_weight


def grouped_histogram(
    scores: Sequence[ScoreVector],
    strata: Sequence[str],
    margins: Mapping[str, int],
    clusters: Sequence[str] | None = None,
) -> Histogram:
    reason = specification_error(scores, strata, margins, clusters)
    if reason is not None:
        raise ValueError(reason)
    units = build_assignment_units(scores, strata, clusters)
    strata_order = list(dict.fromkeys(unit.stratum for unit in units))
    per_stratum: list[list[tuple[ScoreVector, int]]] = []
    for stratum in strata_order:
        groups = Counter(unit.contribution for unit in units if unit.stratum == stratum)
        ordered = sorted(groups.items())
        per_stratum.append(list(_allocations(ordered, margins[stratum], len(scores[0]))))
    histogram: Histogram = {}
    for parts in product(*per_stratum):
        key = _sum_vectors([part[0] for part in parts])
        weight = 1
        for _, part_weight in parts:
            weight *= part_weight
        histogram[key] = histogram.get(key, 0) + weight
    return histogram


type IndexedUnit = tuple[str, tuple[int, ...]]


def _indexed_units(
    observations: Sequence[Sequence[HitPair]],
    strata: Sequence[str],
    clusters: Sequence[str] | None,
) -> tuple[int, tuple[IndexedUnit, ...]]:
    if not observations or not strata:
        raise ValueError("empty_support")
    if len(observations) != len(strata):
        raise ValueError("length_mismatch")
    dimension = len(observations[0])
    if dimension == 0 or any(len(unit) != dimension for unit in observations):
        raise ValueError("score_dimension_mismatch")
    for unit in observations:
        for pair in unit:
            if len(pair) != 2 or type(pair[0]) is not int or type(pair[1]) is not int:
                raise ValueError("invalid_hit_count")
            if pair[0] < 0 or pair[1] < 0:
                raise ValueError("invalid_hit_count")
    cluster_ids = _cluster_ids(len(observations), clusters)
    cluster_stratum: dict[str, str] = {}
    rows_by_key: dict[tuple[str, str], list[int]] = {}
    order: list[tuple[str, str]] = []
    for row, (stratum, cluster) in enumerate(zip(strata, cluster_ids, strict=True)):
        if cluster_stratum.setdefault(cluster, stratum) != stratum:
            raise ValueError("cluster_spans_strata")
        key = (cluster, stratum)
        if key not in rows_by_key:
            rows_by_key[key] = []
            order.append(key)
        rows_by_key[key].append(row)
    return dimension, tuple(
        (stratum, tuple(rows_by_key[(cluster, stratum)])) for cluster, stratum in order
    )


def _indexed_margins(units: Sequence[IndexedUnit], margins: Mapping[str, int]) -> None:
    present = {stratum for stratum, _ in units}
    if set(margins) - present:
        raise ValueError("unknown_stratum_margin")
    if present - set(margins):
        raise ValueError("missing_stratum_margin")
    for stratum in present:
        margin = margins[stratum]
        if type(margin) is not int:
            raise ValueError("invalid_margin")
        if margin < 0 or margin > sum(1 for unit_stratum, _ in units if unit_stratum == stratum):
            raise ValueError("no_legal_assignments")


def indexed_histogram(
    observations: Sequence[Sequence[HitPair]],
    strata: Sequence[str],
    margins: Mapping[str, int],
    clusters: Sequence[str] | None = None,
) -> Histogram:
    """Enumerate indexed unit selections from literal hits, dividing after selection.

    This route deliberately builds no per-unit score vector and uses neither the
    grouped allocation calculation nor the direct route's assignments.  Whole
    exchangeable clusters are selected together.
    """
    dimension, units = _indexed_units(observations, strata, clusters)
    _indexed_margins(units, margins)
    pooled_target = [sum(unit[index][0] for unit in observations) for index in range(dimension)]
    pooled_reference = [sum(unit[index][1] for unit in observations) for index in range(dimension)]
    if any(total <= 0 for total in pooled_target) or any(total <= 0 for total in pooled_reference):
        raise ValueError("undefined_share")
    strata_order = list(dict.fromkeys(stratum for stratum, _ in units))
    per_stratum: list[list[ScoreVector]] = []
    for stratum in strata_order:
        members = [rows for unit_stratum, rows in units if unit_stratum == stratum]
        choices: list[ScoreVector] = []
        for selected in combinations(members, margins[stratum]):
            chosen = [row for rows in selected for row in rows]
            choices.append(
                tuple(
                    Fraction(
                        sum(observations[row][index][0] for row in chosen),
                        pooled_target[index],
                    )
                    - Fraction(
                        sum(observations[row][index][1] for row in chosen),
                        pooled_reference[index],
                    )
                    for index in range(dimension)
                )
            )
        per_stratum.append(choices)
    histogram: Histogram = {}
    for parts in product(*per_stratum):
        key = _sum_vectors(list(parts))
        histogram[key] = histogram.get(key, 0) + 1
    return histogram


def scores_from_hits(observations: Sequence[Sequence[HitPair]]) -> tuple[ScoreVector, ...]:
    if not observations:
        raise ValueError("empty_support")
    dimension = len(observations[0])
    if dimension == 0:
        raise ValueError("empty_support")
    totals_t = [0] * dimension
    totals_e = [0] * dimension
    for unit in observations:
        if len(unit) != dimension:
            raise ValueError("score_dimension_mismatch")
        for index, pair in enumerate(unit):
            if len(pair) != 2:
                raise ValueError("invalid_hit_count")
            target, reference = pair
            if type(target) is not int or type(reference) is not int or target < 0 or reference < 0:
                raise ValueError("invalid_hit_count")
            totals_t[index] += target
            totals_e[index] += reference
    if any(total <= 0 for total in (*totals_t, *totals_e)):
        raise ValueError("undefined_share")
    return tuple(
        tuple(
            Fraction(target, totals_t[index]) - Fraction(reference, totals_e[index])
            for index, (target, reference) in enumerate(unit)
        )
        for unit in observations
    )


def observed_contrast(scores: Sequence[ScoreVector], observed: Sequence[bool]) -> ScoreVector:
    if not scores:
        raise ValueError("empty_support")
    if len(scores) != len(observed):
        raise ValueError("length_mismatch")
    dimension = len(scores[0])
    if dimension == 0 or any(len(vector) == 0 for vector in scores):
        raise ValueError("empty_support")
    if any(len(vector) != dimension for vector in scores):
        raise ValueError("score_dimension_mismatch")
    if any(type(label) is not bool for label in observed):
        raise ValueError("observed_label_invalid")
    selected = [score for score, label in zip(scores, observed, strict=True) if label]
    return _sum_vectors(selected) if selected else _zero(dimension)


def inclusive_rank(
    histogram: Histogram,
    template: int,
    observed: Fraction,
    mean: Sequence[Fraction],
    variance: Fraction,
) -> RankResult:
    dimension = len(mean)
    if template < 0 or template >= dimension:
        raise ValueError("template_out_of_range")
    total = sum(histogram.values())
    if total <= 0:
        raise ValueError("empty_support")
    if any(len(vector) != dimension for vector in histogram):
        raise ValueError("score_dimension_mismatch")
    if variance < 0:
        raise ValueError("invalid_variance")
    centred = observed - mean[template]
    exceedance = 0
    ties = 0
    for vector, count in histogram.items():
        absolute = abs(vector[template] - mean[template])
        if absolute >= abs(centred):
            exceedance += count
        if absolute == abs(centred):
            ties += count
    if variance == 0:
        return RankResult(
            template=template,
            centered_observed=centred,
            exceedance_count=exceedance,
            tie_count=ties,
            denominator=total,
            tail=None,
            squared_standardized=None,
            reason="zero_variance",
        )
    return RankResult(
        template=template,
        centered_observed=centred,
        exceedance_count=exceedance,
        tie_count=ties,
        denominator=total,
        tail=Fraction(exceedance, total),
        squared_standardized=centred * centred / variance,
        reason=None,
    )


def histogram_moments(
    histogram: Histogram, dimension: int
) -> tuple[tuple[Fraction, ...], tuple[tuple[Fraction, ...], ...]]:
    total = sum(histogram.values())
    if total <= 0:
        raise ValueError("empty_support")
    if any(len(vector) != dimension for vector in histogram):
        raise ValueError("score_dimension_mismatch")
    mean = tuple(
        sum((count * vector[index] for vector, count in histogram.items()), Fraction(0))
        / Fraction(total)
        for index in range(dimension)
    )
    covariance = tuple(
        tuple(
            sum(
                (
                    count * (vector[row] - mean[row]) * (vector[column] - mean[column])
                    for vector, count in histogram.items()
                ),
                Fraction(0),
            )
            / Fraction(total)
            for column in range(dimension)
        )
        for row in range(dimension)
    )
    return mean, covariance
