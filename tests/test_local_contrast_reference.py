"""Exact fixed-margin local coverage contrasts on literal artificial observations.

For disjoint target/reference masks, template ``k`` and indexed unit ``j``, let
``(t_jk, e_jk)`` be hit counts, ``T_k = sum_j t_jk``, ``C_k = sum_j e_jk`` and
``a_jk = t_jk/T_k - e_jk/C_k``.  A joint assignment gives each indexed unit one
label ``Z_j`` (1 for B) and ``D_k = sum_j Z_j a_jk``.  Within each prespecified
stratum ``h`` exactly ``m_h`` of ``n_h`` indexed units receive B, uniformly and
independently across strata, but the same assignment is used for every template.
Zero-hit units remain in the population and repeated rows are distinct.  When an
exchangeable unit is a cluster, whole clusters receive one label and margins count
clusters.

Let ``p_h = m_h/n_h`` and let ``bar_a_hk`` be the within-stratum mean of ``a``.
The first and second inclusion probabilities for distinct labels in a stratum are
``p_h`` and ``m_h(m_h-1)/(n_h(n_h-1))``.  Hence
``mu_k = sum_h p_h sum_{j in h} a_jk`` and
``Cov(D_k,D_l)`` is the sum over ``0<m_h<n_h`` of
``p_h(1-p_h)n_h/(n_h-1) * sum_j (a_jk-bar_a_hk)(a_jl-bar_a_hl)``.
Deterministic and singleton strata retain their mean and add zero variance.
Inclusive two-sided ranks count ``abs(D-mu) >= abs(D_observed-mu)`` over all legal
assignments, including the observed assignment.

Two routes are checked against one another: direct enumeration of indexed
combinations and a grouped calculation that weights allocations of equal complete
contribution vectors by products of binomial coefficients.  Neither route uses the
other route's assignments, resulting scores, or expected answers.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb
from typing import cast

import pytest

from tests.helpers.local_contrast_reference import (
    Histogram,
    Moments,
    RankResult,
    ScoreVector,
    analytic_moments,
    direct_histogram,
    grouped_histogram,
    histogram_moments,
    inclusive_rank,
    indexed_histogram,
    observed_contrast,
    scores_from_hits,
    specification_error,
)


def _routes(
    scores: tuple[ScoreVector, ...],
    strata: tuple[str, ...],
    margins: dict[str, int],
    clusters: tuple[str, ...] | None = None,
) -> tuple[Histogram, Histogram]:
    direct = direct_histogram(scores, strata, margins, clusters)
    grouped = grouped_histogram(scores, strata, margins, clusters)
    assert direct == grouped
    assert sum(direct.values()) == sum(grouped.values())
    return direct, grouped


def _indexed_check(
    observations: tuple[tuple[tuple[int, int], ...], ...],
    strata: tuple[str, ...],
    margins: dict[str, int],
    clusters: tuple[str, ...] | None = None,
) -> Histogram:
    indexed = indexed_histogram(observations, strata, margins, clusters)
    direct = direct_histogram(scores_from_hits(observations), strata, margins, clusters)
    grouped = grouped_histogram(scores_from_hits(observations), strata, margins, clusters)
    assert indexed == direct == grouped
    return indexed


def _check_moments(
    _scores: tuple[ScoreVector, ...], margins: Moments, histogram: Histogram
) -> None:
    assert margins.valid and margins.reason is None
    assert margins.mean is not None and margins.covariance is not None
    mean, covariance = histogram_moments(histogram, len(margins.mean))
    assert (mean, covariance) == (margins.mean, margins.covariance)


def _rank(
    histogram: Histogram, moments: Moments, observed: ScoreVector, template: int = 0
) -> RankResult:
    assert moments.valid and moments.mean is not None and moments.variances is not None
    return inclusive_rank(
        histogram, template, observed[template], moments.mean, moments.variances[template]
    )


def test_equal_depth_different_grouping() -> None:
    target = {0, 1}
    reference = {2, 3}

    def hits(footprints: list[frozenset[int]]) -> list[tuple[int, int]]:
        return [(len(footprint & target), len(footprint & reference)) for footprint in footprints]

    def depths(footprints: list[frozenset[int]]) -> list[int]:
        return [sum(position in footprint for footprint in footprints) for position in range(4)]

    pure_i = frozenset({0, 1})
    pure_e = frozenset({2, 3})
    mixed_a = frozenset({0, 2})
    mixed_b = frozenset({1, 3})
    designs = [
        ([pure_i] + [pure_e] * 5, [pure_i] * 5 + [pure_e], (74, 72)),
        ([mixed_a, mixed_b] + [pure_e] * 4, [mixed_a, mixed_b] + [pure_i] * 4, (12, 12)),
    ]
    for a_footprints, b_footprints, (exceedance, ties) in designs:
        assert depths(a_footprints) == [1, 1, 5, 5]
        assert depths(b_footprints) == [5, 5, 1, 1]
        observations = tuple((pair,) for pair in hits([*a_footprints, *b_footprints]))
        scores = scores_from_hits(observations)
        strata = ("all",) * 12
        margins = {"all": 6}
        observed_labels = (False,) * 6 + (True,) * 6
        direct, _ = _routes(scores, strata, margins)
        assert _indexed_check(observations, strata, margins) == direct
        moments = analytic_moments(scores, strata, margins)
        _check_moments(scores, moments, direct)
        observed = observed_contrast(scores, observed_labels)
        assert observed == (Fraction(2, 3),)
        rank = _rank(direct, moments, observed)
        assert (rank.exceedance_count, rank.tie_count, rank.denominator) == (
            exceedance,
            ties,
            924,
        )
        assert rank.tail == Fraction(exceedance, 924)
        assert rank.centered_observed == Fraction(2, 3)


def test_equal_variance_different_tails() -> None:
    cases = [
        ((3, 0, 0, -3, 0, 0), (12, 12)),
        ((2, 2, -1, -2, -2, 1), (4, 2)),
    ]
    observed_units: list[tuple[Fraction, ...]] = []
    measured: list[tuple[Fraction, Fraction]] = []
    tails: list[Fraction] = []
    for offsets, (exceedance, ties) in cases:
        observations = tuple(((3 + offset, 3 - offset),) for offset in offsets)
        scores = scores_from_hits(observations)
        strata = ("all",) * 6
        margins = {"all": 3}
        observed_labels = (True, True, True, False, False, False)
        direct, _ = _routes(scores, strata, margins)
        assert _indexed_check(observations, strata, margins) == direct
        moments = analytic_moments(scores, strata, margins)
        _check_moments(scores, moments, direct)
        assert moments.mean == (Fraction(0),)
        assert moments.variances == (Fraction(1, 15),)
        observed = observed_contrast(scores, observed_labels)
        observed_units.append(observed)
        assert observed == (Fraction(1, 3),)
        rank = _rank(direct, moments, observed)
        assert (rank.exceedance_count, rank.tie_count, rank.denominator) == (
            exceedance,
            ties,
            20,
        )
        assert rank.tail == Fraction(exceedance, 20)
        measured.append((observed[0], moments.variances[0]))
        tails.append(rank.tail)
    assert observed_units == [(Fraction(1, 3),), (Fraction(1, 3),)]
    assert measured[0] == measured[1]
    assert tails[0] != tails[1]


def _footprint_depths(pairs: list[tuple[int, int]], *, target: bool) -> list[int]:
    depths = [0] * 40
    for hit_target, hit_reference in pairs:
        if target:
            for position in range(hit_target):
                depths[position] += 1
        else:
            for position in range(40 - hit_reference, 40):
                depths[position] += 1
    return depths


def test_contiguous_footprints_and_length_blocking() -> None:
    a_pairs = [(10, 20), (10, 30), (10, 40)]
    designs = [
        ([(10, 20), (20, 30), (30, 10)], Fraction(4, 20)),
        ([(10, 30), (20, 10), (30, 20)], Fraction(6, 20)),
    ]
    reference_b_target_depths = _footprint_depths(designs[0][0], target=True)
    reference_b_reference_depths = _footprint_depths(designs[0][0], target=False)
    for b_pairs, unblocked_tail in designs:
        assert _footprint_depths(b_pairs, target=True) == reference_b_target_depths
        assert _footprint_depths(b_pairs, target=False) == reference_b_reference_depths
        pairs = [*a_pairs, *b_pairs]
        assert sorted(target + reference for target, reference in pairs) == [
            30,
            30,
            40,
            40,
            50,
            50,
        ]
        observations = tuple((pair,) for pair in pairs)
        scores = scores_from_hits(observations)
        strata = ("all",) * 6
        margins = {"all": 3}
        observed_labels = (False,) * 3 + (True,) * 3
        direct, _ = _routes(scores, strata, margins)
        assert _indexed_check(observations, strata, margins) == direct
        moments = analytic_moments(scores, strata, margins)
        _check_moments(scores, moments, direct)
        assert moments.mean == (Fraction(0),)
        assert moments.variances == (Fraction(106, 3375),)
        observed = observed_contrast(scores, observed_labels)
        assert observed == (Fraction(4, 15),)
        rank = _rank(direct, moments, observed)
        assert rank.tail == unblocked_tail
        assert rank.denominator == 20

        length_strata = tuple(f"length-{target + reference}" for target, reference in pairs)
        blocked_margins = {"length-30": 1, "length-40": 1, "length-50": 1}
        blocked_direct, _ = _routes(scores, length_strata, blocked_margins)
        assert _indexed_check(observations, length_strata, blocked_margins) == blocked_direct
        blocked_moments = analytic_moments(scores, length_strata, blocked_margins)
        _check_moments(scores, blocked_moments, blocked_direct)
        assert blocked_moments.mean == (Fraction(0),)
        assert blocked_moments.variances == (Fraction(16, 405),)
        blocked_rank = _rank(blocked_direct, blocked_moments, observed)
        assert blocked_rank.tail == Fraction(1, 2)
        assert (
            blocked_rank.exceedance_count,
            blocked_rank.tie_count,
            blocked_rank.denominator,
        ) == (4, 4, 8)


def test_blocked_centering_with_hypergeometric_classes() -> None:
    # Each hit is one indexed unit.  Blocks are the two rows below; within each
    # block the A and B target shares are equal, but the blocks have opposite
    # information and very different library masses.
    observations_list: list[tuple[int, int]] = []
    observed_list: list[bool] = []
    strata_list: list[str] = []
    for block, counts in enumerate(((9, 1, 90, 10), (10, 90, 1, 9)), start=1):
        a_target, a_reference, b_target, b_reference = counts
        for _ in range(a_target):
            observations_list.append((1, 0))
            observed_list.append(False)
            strata_list.append(f"block-{block}")
        for _ in range(a_reference):
            observations_list.append((0, 1))
            observed_list.append(False)
            strata_list.append(f"block-{block}")
        for _ in range(b_target):
            observations_list.append((1, 0))
            observed_list.append(True)
            strata_list.append(f"block-{block}")
        for _ in range(b_reference):
            observations_list.append((0, 1))
            observed_list.append(True)
            strata_list.append(f"block-{block}")
    assert Fraction(9, 10) == Fraction(90, 100)
    assert Fraction(10, 100) == Fraction(1, 10)
    observations = tuple((pair,) for pair in observations_list)
    scores = scores_from_hits(observations)
    strata = tuple(strata_list)
    margins = {"block-1": 100, "block-2": 10}
    grouped = grouped_histogram(scores, strata, margins)
    moments = analytic_moments(scores, strata, margins)
    _check_moments(scores, moments, grouped)
    assert moments.mean == (Fraction(36, 55),)
    observed = observed_contrast(scores, tuple(observed_list))
    assert observed == (Fraction(36, 55),)
    rank = _rank(grouped, moments, observed)
    assert rank.centered_observed == 0
    assert rank.squared_standardized == 0
    assert rank.denominator == comb(110, 10) ** 2
    assert rank.tie_count > 0
    # Ignoring the blocks gives a zero mean because the total score is zero;
    # that wrong centring leaves 36/55 rather than the correct U=0.
    pooled_moments = analytic_moments(scores, ("all",) * 220, {"all": 110})
    assert pooled_moments.mean == (Fraction(0),)
    wrong_residual = observed[0] - pooled_moments.mean[0]
    assert wrong_residual == Fraction(36, 55)
    assert wrong_residual != rank.centered_observed

    # Independent exact hypergeometric class histogram.  In block 1, x of the
    # 99 target-hit units and 100-x of the 11 reference-hit units are selected;
    # in block 2, y of 11 target-hit units and 10-y of 99 reference-hit units.
    hypergeometric: Histogram = {}
    for x in range(89, 100):
        for y in range(11):
            # The shares use the pooled target/reference masses (110 each),
            # not the within-block masses that determine the margins.
            value = Fraction(x + y, 110) - Fraction(110 - (x + y), 110)
            assert value == Fraction(x + y - 55, 55)
            weight = comb(99, x) * comb(11, 100 - x) * comb(11, y) * comb(99, 10 - y)
            hypergeometric[(value,)] = hypergeometric.get((value,), 0) + weight
    assert hypergeometric == grouped
    assert sum(hypergeometric.values()) == comb(110, 10) ** 2


def test_seven_unit_two_stratum_extrema() -> None:
    raw = (-2, -1, 0, 3, -1, 0, 2)
    scores = tuple((Fraction(value),) for value in raw)
    strata = ("first",) * 4 + ("second",) * 3
    margins = {"first": 2, "second": 1}
    observed_labels = (False, False, True, True, False, False, True)
    direct, _ = _routes(scores, strata, margins)
    moments = analytic_moments(scores, strata, margins)
    _check_moments(scores, moments, direct)
    assert moments.mean == (Fraction(1, 3),)
    assert moments.variances == (Fraction(56, 9),)
    centred = {vector[0] - Fraction(1, 3): count for vector, count in direct.items()}
    assert min(centred) == Fraction(-13, 3)
    assert max(centred) == Fraction(14, 3)
    assert sum(direct.values()) == 18
    observed = observed_contrast(scores, observed_labels)
    assert observed == (Fraction(5),)
    rank = _rank(direct, moments, observed)
    assert (rank.exceedance_count, rank.tie_count, rank.denominator) == (1, 1, 18)
    assert rank.tail == Fraction(1, 18)
    assert rank.centered_observed == Fraction(14, 3)
    assert rank.squared_standardized == Fraction(7, 2)

    # Independent re-enumeration straight from the raw literal scores.
    legal = [
        frozenset(left) | frozenset(right)
        for left in combinations(range(4), 2)
        for right in combinations(range(4, 7), 1)
    ]
    values = sorted(sum((raw[index] for index in chosen), 0) for chosen in legal)
    assert len(values) == 18
    literal_histogram: Histogram = {}
    for value in values:
        key = (Fraction(value),)
        literal_histogram[key] = literal_histogram.get(key, 0) + 1
    assert direct == literal_histogram
    literal_mean = Fraction(sum(values), 18)
    literal_variance = Fraction(sum((value - literal_mean) ** 2 for value in values), 18)
    assert (literal_mean, literal_variance) == (Fraction(1, 3), Fraction(56, 9))
    observed_value = sum((raw[index] for index in (2, 3, 6)), 0)
    assert observed_value == 5
    literal_tail = sum(
        1 for value in values if abs(value - literal_mean) >= abs(observed_value - literal_mean)
    )
    assert literal_tail == 1


def test_shared_labels_joint_covariance_and_upper_tail() -> None:
    target_one = {0, 1, 2, 3}
    target_two = {0, 1, 2, 4}

    def hit(unit: int, target: set[int]) -> tuple[int, int]:
        return (1, 0) if unit in target else (0, 1)

    observations = tuple((hit(unit, target_one), hit(unit, target_two)) for unit in range(8))
    scores = scores_from_hits(observations)
    # Independent test-local enumeration of all 70 assignments.
    rows: list[tuple[tuple[int, ...], ScoreVector]] = []
    local_counter: Counter[ScoreVector] = Counter()
    for chosen in combinations(range(8), 4):
        value = cast(
            ScoreVector,
            tuple(sum(scores[unit][template] for unit in chosen) for template in range(2)),
        )
        rows.append((chosen, value))
        local_counter[value] += 1
    assert len(rows) == 70
    direct, _ = _routes(scores, ("all",) * 8, {"all": 4})
    assert _indexed_check(observations, ("all",) * 8, {"all": 4}) == direct
    assert direct == dict(local_counter)
    assert sum(direct.values()) == 70
    moments = analytic_moments(scores, ("all",) * 8, {"all": 4})
    _check_moments(scores, moments, direct)
    assert moments.mean == (Fraction(0), Fraction(0))
    assert moments.covariance is not None
    assert moments.covariance[0][1] == Fraction(1, 14)
    assert moments.covariance[1][0] == Fraction(1, 14)

    observed_labels = tuple(unit in target_one for unit in range(8))
    observed = observed_contrast(scores, observed_labels)
    assert observed == (Fraction(1), Fraction(1, 2))
    by_assignment = dict(rows)
    assert by_assignment[(0, 1, 2, 3)] == observed
    assert by_assignment[(4, 5, 6, 7)] == (Fraction(-1), Fraction(-1, 2))
    upper = sum(count for vector, count in direct.items() if vector[0] >= observed[0])
    assert upper == 1 and Fraction(upper, 70) == Fraction(1, 70)
    rank = _rank(direct, moments, observed, template=0)
    assert (rank.exceedance_count, rank.tie_count, rank.denominator) == (2, 2, 70)
    assert rank.tail == Fraction(2, 70)


def _library_totals(
    observations: list[tuple[int, int]], chosen: set[int]
) -> tuple[int, int, int, int]:
    b_target = sum(observations[unit][0] for unit in chosen)
    b_reference = sum(observations[unit][1] for unit in chosen)
    a_target = sum(observations[unit][0] for unit in range(len(observations)) if unit not in chosen)
    a_reference = sum(
        observations[unit][1] for unit in range(len(observations)) if unit not in chosen
    )
    return a_target, a_reference, b_target, b_reference


def test_share_contrast_equivalence_and_reversal() -> None:
    observations = [(0, 1), (0, 2), (1, 0), (1, 4)]
    grouped_observations = tuple((pair,) for pair in observations)
    scores = scores_from_hits(grouped_observations)
    total_target = sum(pair[0] for pair in observations)
    total_reference = sum(pair[1] for pair in observations)
    cases = [
        ({0, 1}, Fraction(-3, 7), Fraction(-1, 3)),
        ({0, 2}, Fraction(5, 14), Fraction(5, 14)),
    ]
    for chosen, expected_d, expected_share in cases:
        labels = tuple(unit in chosen for unit in range(4))
        value = observed_contrast(scores, labels)[0]
        a_target, a_reference, b_target, b_reference = _library_totals(observations, chosen)
        mass_a = a_target + a_reference
        mass_b = b_target + b_reference
        share = Fraction(b_target, mass_b) - Fraction(a_target, mass_a)
        derived = share * Fraction(mass_a * mass_b, total_target * total_reference)
        assert value == expected_d == derived
        assert share == expected_share
    assert abs(cases[0][1]) > abs(cases[1][1])
    assert abs(cases[0][2]) < abs(cases[1][2])

    constant_mass = [(2, 0), (0, 2), (1, 1), (0, 2), (2, 0)]
    constant_scores = scores_from_hits(tuple((pair,) for pair in constant_mass))
    for chosen_tuple in combinations(range(5), 2):
        chosen = set(chosen_tuple)
        labels = tuple(unit in chosen for unit in range(5))
        value = observed_contrast(constant_scores, labels)[0]
        a_target, a_reference, b_target, b_reference = _library_totals(constant_mass, chosen)
        share = Fraction(b_target, b_target + b_reference) - Fraction(
            a_target, a_target + a_reference
        )
        assert value == share * Fraction(24, 25)


def test_bernoulli_conditional_ordering_and_marginal_counterexample() -> None:
    """Condition independent Bernoulli marks on the fixed B count.

    With logit ``alpha_h + theta*w_j`` in stratum ``h``, the unconditioned mass is
    proportional to ``exp(theta*sum_j Z_j*w_j)`` times factors depending only on
    the stratum label totals.  Conditioning on those totals therefore leaves
    ``exp(theta*sum_j Z_j*w_j)``.  The base or sampling factor must be invariant
    on the fixed-margin set and the weights must be prespecified and
    label-invariant.  For fixed positive ``theta`` versus zero, likelihood-ratio
    ordering is by the upper score, inclusively at ties.  This ordering does not
    extend to arbitrary correlated marks or to a mean-only null.
    """
    odds = (1, 2, 4, 8)
    pairs = list(combinations(range(4), 2))
    masses = [odds[left] * odds[right] for left, right in pairs]
    assert pairs == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    assert masses == [2, 4, 8, 8, 16, 32]
    assert sum(masses) == 70
    assert [Fraction(mass, 70) for mass in masses][2:4] == [Fraction(4, 35)] * 2

    correlated = {(1, 1, 0, 0): Fraction(1, 2), (0, 0, 1, 1): Fraction(1, 2)}
    uniform = {
        tuple(1 if unit in chosen else 0 for unit in range(4)): Fraction(1, 6) for chosen in pairs
    }
    for distribution in (correlated, uniform):
        marginals = tuple(
            sum(probability * assignment[unit] for assignment, probability in distribution.items())
            for unit in range(4)
        )
        assert marginals == (Fraction(1, 2),) * 4
    assert correlated[(1, 1, 0, 0)] != uniform[(1, 1, 0, 0)]


CELL_TABLE = (
    (1, Fraction(2, 5), Fraction(1, 100)),
    (10, Fraction(67, 25), Fraction(67, 100)),
    (50, Fraction(1667, 125), Fraction(1667, 100)),
    (100, Fraction(10001, 500), Fraction(10001, 200)),
    (200, Fraction(30001, 2000), Fraction(30001, 400)),
    (500, Fraction(90001, 12500), Fraction(90001, 1000)),
)


@pytest.mark.parametrize(("width", "expected_variance", "expected_ratio"), CELL_TABLE)
def test_adjacent_window_projection_and_covariance(
    width: int, expected_variance: Fraction, expected_ratio: Fraction
) -> None:
    # Direct route: a length-100 footprint starting at s projects onto the
    # +1/w, -1/w contrast.  Poisson starts have rate 1/5.
    direct_numerator = 0
    for start in range(-99, 2 * width):
        first = max(0, min(start + 100, width) - max(start, 0))
        second = max(0, min(start + 100, 2 * width) - max(start, width))
        projection = first - second
        direct_numerator += projection * projection
    direct_variance = Fraction(direct_numerator, 5 * width * width)

    # Independent route: depth covariance at lag d is max(0,100-d)/5.
    covariance_numerator = 0
    for left in range(2 * width):
        left_sign = 1 if left < width else -1
        for right in range(2 * width):
            lag = abs(left - right)
            if lag < 100:
                right_sign = 1 if right < width else -1
                covariance_numerator += left_sign * right_sign * (100 - lag)
    covariance_variance = Fraction(covariance_numerator, 5 * width * width)

    independent_base_variance = Fraction(40, width)
    assert direct_variance == covariance_variance == expected_variance
    assert direct_variance / independent_base_variance == expected_ratio
    assert independent_base_variance != expected_variance


def test_cluster_assignment_uses_whole_exchangeable_units() -> None:
    scores = tuple((Fraction(value),) for value in (1, 2, -1, 0))
    strata = ("all",) * 4
    clusters = ("first", "first", "second", "third")
    direct, _ = _routes(scores, strata, {"all": 1}, clusters)
    assert direct == {
        (Fraction(3),): 1,
        (Fraction(-1),): 1,
        (Fraction(0),): 1,
    }
    moments = analytic_moments(scores, strata, {"all": 1}, clusters)
    _check_moments(scores, moments, direct)
    assert moments.mean == (Fraction(2, 3),)

    cluster_hits = (((1, 0),), ((0, 1),), ((2, 0),), ((0, 3),))
    cluster_labels = ("c1", "c1", "c2", "c3")
    assert _indexed_check(cluster_hits, ("all",) * 4, {"all": 0}, cluster_labels) == {
        (Fraction(0),): 1
    }
    assert (
        _indexed_check(cluster_hits, ("all",) * 4, {"all": 2}, cluster_labels)
        == (_routes(scores_from_hits(cluster_hits), ("all",) * 4, {"all": 2}, cluster_labels)[0])
    )


def test_zero_margin_preserves_template_dimension() -> None:
    for raw, singleton in (
        ((7, 1, -1), 0),
        ((1, -1, 7), 2),
    ):
        scores = tuple((Fraction(value),) for value in raw)
        strata = tuple("singleton" if index == singleton else "rest" for index in range(3))
        margins = {"singleton": 0, "rest": 1}
        direct, _ = _routes(scores, strata, margins)
        assert direct == {(Fraction(-1),): 1, (Fraction(1),): 1}
        assert {len(vector) for vector in direct} == {1}
        moments = analytic_moments(scores, strata, margins)
        _check_moments(scores, moments, direct)
        assert moments.mean == (Fraction(0),)
        assert moments.variances == (Fraction(1),)
        observed_values = {}
        for selected in (index for index in range(3) if index != singleton):
            labels = tuple(index == selected for index in range(3))
            assert specification_error(scores, strata, margins, observed=labels) is None
            observed = observed_contrast(scores, labels)
            assert observed == (Fraction(raw[selected]),)
            observed_values[selected] = observed
        assert set(observed_values.values()) == {(Fraction(-1),), (Fraction(1),)}

        fixed_margins = {"singleton": 1, "rest": 1}
        fixed = analytic_moments(scores, strata, fixed_margins)
        fixed_direct, _ = _routes(scores, strata, fixed_margins)
        _check_moments(scores, fixed, fixed_direct)
        assert set(fixed_direct) == {(Fraction(6),), (Fraction(8),)}
        fixed_observed = {}
        for selected in (index for index in range(3) if index != singleton):
            labels = tuple(index in {singleton, selected} for index in range(3))
            assert specification_error(scores, strata, fixed_margins, observed=labels) is None
            observed = observed_contrast(scores, labels)
            assert observed == (Fraction(raw[singleton] + raw[selected]),)
            fixed_observed[selected] = observed
        assert set(fixed_observed.values()) == {(Fraction(6),), (Fraction(8),)}

        all_a_margins = {"singleton": 0, "rest": 0}
        all_a_labels = (False, False, False)
        assert specification_error(scores, strata, all_a_margins, observed=all_a_labels) is None
        assert observed_contrast(scores, all_a_labels) == (Fraction(0),)
        all_b_margins = {"singleton": 1, "rest": 2}
        all_b_labels = (True, True, True)
        assert specification_error(scores, strata, all_b_margins, observed=all_b_labels) is None
        assert observed_contrast(scores, all_b_labels) == (
            sum((score[0] for score in scores), Fraction(0)),
        )

    singleton_scores = ((Fraction(7),),)
    singleton_direct, _ = _routes(singleton_scores, ("all",), {"all": 0})
    assert singleton_direct == {(Fraction(0),): 1}
    assert observed_contrast(singleton_scores, (False,)) == (Fraction(0),)
    singleton_moments = analytic_moments(singleton_scores, ("all",), {"all": 0})
    rank = _rank(singleton_direct, singleton_moments, (Fraction(0),))
    assert (rank.exceedance_count, rank.tie_count, rank.denominator) == (1, 1, 1)
    assert rank.tail is rank.squared_standardized is None
    assert rank.reason == "zero_variance"

    cluster_scores = ((Fraction(1),), (Fraction(2),), (Fraction(3),))
    clusters = ("c1", "c1", "c2")
    cluster_strata = ("all",) * 3
    assert _routes(cluster_scores, cluster_strata, {"all": 0}, clusters)[0] == {(Fraction(0),): 1}
    assert _routes(cluster_scores, cluster_strata, {"all": 1}, clusters)[0] == {(Fraction(3),): 2}
    cluster_labels = (True, True, False)
    assert (
        specification_error(
            cluster_scores,
            cluster_strata,
            {"all": 1},
            clusters,
            observed=cluster_labels,
        )
        is None
    )
    assert observed_contrast(cluster_scores, cluster_labels) == (Fraction(3),)


def test_observed_contrast_validates_shape_before_summing() -> None:
    with pytest.raises(ValueError, match="empty_support"):
        observed_contrast((), ())
    with pytest.raises(ValueError, match="empty_support"):
        observed_contrast(((),), (False,))
    for scores in (
        ((Fraction(1),), (Fraction(2), Fraction(3))),
        ((Fraction(2), Fraction(3)), (Fraction(1),)),
    ):
        with pytest.raises(ValueError, match="score_dimension_mismatch"):
            observed_contrast(scores, (False, True))
    with pytest.raises(ValueError, match="length_mismatch"):
        observed_contrast(((Fraction(1),),), (True, False))
    with pytest.raises(ValueError, match="observed_label_invalid"):
        observed_contrast(((Fraction(1),),), cast(tuple[bool, ...], (1,)))
    assert observed_contrast(
        ((Fraction(1), Fraction(2)), (Fraction(3), Fraction(4))), (False, False)
    ) == (Fraction(0), Fraction(0))


def test_margin_grid_all_order_and_margin_combinations() -> None:
    singleton = (Fraction(3), Fraction(2))
    others = (
        (Fraction(1), Fraction(-1)),
        (Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(1)),
    )
    legal_assignments = 0
    total_component_ranks = 0
    wrong = (Fraction(901), Fraction(902))
    for ordered in (others + (singleton,), (singleton, *others)):
        singleton_index = ordered.index(singleton)
        strata = tuple("singleton" if index == singleton_index else "rest" for index in range(4))
        for singleton_margin in range(2):
            for rest_margin in range(4):
                margins = {"singleton": singleton_margin, "rest": rest_margin}
                direct, grouped = _routes(ordered, strata, margins)
                assert direct == grouped
                assert all(len(vector) == 2 for vector in direct)
                moments = analytic_moments(ordered, strata, margins)
                _check_moments(ordered, moments, direct)
                legal_labels = [
                    labels
                    for labels in product((False, True), repeat=4)
                    if sum(labels[index] for index in range(4) if strata[index] == "singleton")
                    == singleton_margin
                    and sum(labels[index] for index in range(4) if strata[index] == "rest")
                    == rest_margin
                ]
                assert len(legal_labels) == comb(1, singleton_margin) * comb(3, rest_margin)
                vectors: Histogram = {}
                for labels in legal_labels:
                    assert specification_error(ordered, strata, margins, observed=labels) is None
                    observed = observed_contrast(ordered, labels)
                    expected_vector = tuple(
                        sum(
                            (
                                ordered[index][template]
                                for index, chosen in enumerate(labels)
                                if chosen
                            ),
                            Fraction(0),
                        )
                        for template in range(2)
                    )
                    assert observed == expected_vector
                    assert observed != wrong
                    vectors[observed] = vectors.get(observed, 0) + 1
                assert vectors == direct
                mean, covariance = histogram_moments(vectors, 2)
                assert mean == moments.mean
                assert covariance == moments.covariance
                mean_values = moments.mean
                variances = moments.variances
                assert mean_values is not None
                assert variances is not None
                component_ranks = 0
                for labels in legal_labels:
                    observed = observed_contrast(ordered, labels)
                    for template in range(2):
                        rank = _rank(direct, moments, observed, template)
                        component_ranks += 1
                        assert rank.template == template
                        assert rank.centered_observed == (
                            observed[template] - mean_values[template]
                        )
                        absolute_observed = abs(observed[template] - mean_values[template])
                        exceedance = sum(
                            count
                            for vector, count in direct.items()
                            if abs(vector[template] - mean_values[template]) >= absolute_observed
                        )
                        ties = sum(
                            count
                            for vector, count in direct.items()
                            if abs(vector[template] - mean_values[template]) == absolute_observed
                        )
                        assert (
                            rank.exceedance_count,
                            rank.tie_count,
                            rank.denominator,
                        ) == (exceedance, ties, sum(direct.values()))
                        if variances[template] == 0:
                            assert rank.tail is None
                            assert rank.squared_standardized is None
                            assert rank.reason == "zero_variance"
                        else:
                            assert rank.tail == Fraction(exceedance, sum(direct.values()))
                            assert rank.squared_standardized == (
                                rank.centered_observed
                                * rank.centered_observed
                                / variances[template]
                            )
                            assert rank.reason is None
                assert component_ranks == 2 * len(legal_labels)
                total_component_ranks += component_ranks
                legal_assignments += len(legal_labels)
    assert legal_assignments == 32
    assert total_component_ranks == 64


def test_invalid_specifications_return_reasons_and_withhold_results() -> None:
    one = ((Fraction(1),),)
    assert specification_error((), (), {}) == "empty_support"
    assert specification_error(one, ("all",), {"other": 0}) == "unknown_stratum_margin"
    assert specification_error(one, ("all",), {}) == "missing_stratum_margin"
    assert specification_error(one, ("all",), {"all": 2}) == "no_legal_assignments"
    assert specification_error(one, ("all",), {"all": -1}) == "no_legal_assignments"

    scores = ((Fraction(1),), (Fraction(-1),))
    assert (
        specification_error(scores, ("all", "all"), {"all": 1}, observed=(True, True))
        == "observed_margin_mismatch"
    )
    invalid = analytic_moments(scores, ("all", "all"), {"all": 3})
    assert not invalid.valid
    assert invalid.reason == "no_legal_assignments"
    assert invalid.mean is invalid.covariance is invalid.variances is None

    with pytest.raises(ValueError, match="undefined_share"):
        scores_from_hits((((0, 1),), ((0, 2),)))
    with pytest.raises(ValueError, match="undefined_share"):
        scores_from_hits((((1, 0),), ((2, 0),)))

    constant_scores = ((Fraction(1),),) * 4
    constant_moments = analytic_moments(constant_scores, ("all",) * 4, {"all": 2})
    assert constant_moments.variances == (Fraction(0),)
    constant_histogram = direct_histogram(constant_scores, ("all",) * 4, {"all": 2})
    rank = inclusive_rank(constant_histogram, 0, Fraction(2), (Fraction(2),), Fraction(0))
    assert (rank.exceedance_count, rank.tie_count, rank.denominator) == (6, 6, 6)
    assert rank.tail is rank.squared_standardized is None
    assert rank.reason == "zero_variance"


def test_intentionally_wrong_calculations_are_rejected() -> None:
    # Dropped multiplicities: collapsing the two identical zero-score units in a
    # grouped allocation counts the mixed allocation once instead of twice.
    scores = ((Fraction(0),), (Fraction(0),), (Fraction(1),))
    correct, _ = _routes(scores, ("all",) * 3, {"all": 2})
    wrong_dropped_multiplicity = dict.fromkeys(correct, 1)
    assert correct == {(Fraction(0),): 1, (Fraction(1),): 2}
    assert wrong_dropped_multiplicity != correct
    assert (sum(wrong_dropped_multiplicity.values()), sum(correct.values())) == (2, 3)

    # Strict rather than inclusive ties in the first equal-variance case.
    first_offsets = (3, 0, 0, -3, 0, 0)
    first_scores = scores_from_hits(tuple(((3 + value, 3 - value),) for value in first_offsets))
    strict_histogram = direct_histogram(first_scores, ("all",) * 6, {"all": 3})
    strict_exceedance = sum(
        count for vector, count in strict_histogram.items() if abs(vector[0]) > Fraction(1, 3)
    )
    assert strict_exceedance == 0
    assert Fraction(strict_exceedance, 20) != Fraction(12, 20)

    # Independent template labels give the Cartesian product of the two
    # marginals, whose calculated covariance is zero; one shared label set gives
    # the exact joint covariance 1/14.
    target_one = {0, 1, 2, 3}
    target_two = {0, 1, 2, 4}

    def hit(unit: int, target: set[int]) -> tuple[int, int]:
        return (1, 0) if unit in target else (0, 1)

    shared = tuple((hit(unit, target_one), hit(unit, target_two)) for unit in range(8))
    shared_scores = scores_from_hits(shared)
    shared_moments = analytic_moments(shared_scores, ("all",) * 8, {"all": 4})
    assert shared_moments.covariance is not None
    assert shared_moments.covariance[0][1] == Fraction(1, 14)
    marginals = [
        direct_histogram(
            tuple((score[template],) for score in shared_scores),
            ("all",) * 8,
            {"all": 4},
        )
        for template in range(2)
    ]
    independent: Histogram = {
        (left[0], right[0]): left_count * right_count
        for left, left_count in marginals[0].items()
        for right, right_count in marginals[1].items()
    }
    _, independent_covariance = histogram_moments(independent, 2)
    assert independent_covariance[0][1] == 0

    # Independent bases have variance 40/w. Compare every scale with the exact
    # table and retain both observed error directions.
    wrong_bases = [(width, Fraction(40, width), exact) for width, exact, _ in CELL_TABLE]
    assert all(wrong != exact for _, wrong, exact in wrong_bases)
    assert wrong_bases[0][1] > wrong_bases[0][2]
    assert wrong_bases[2][1] < wrong_bases[2][2]
