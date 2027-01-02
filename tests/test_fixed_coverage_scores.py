"""Finite fixed-score references for #70; not production estimators or tests of biology."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from typing import Literal

import pytest

type Vector = tuple[F, ...]
type Matrix = tuple[Vector, ...]
type Assignment = tuple[int, ...]
type Key = tuple[str, Vector]
type State = Literal["unique", "nonunique", "infeasible", "invalid"]


def dot(a: Vector, b: Vector) -> F:
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(dot(row, vector) for row in matrix)


def variance(weights: Vector, covariance: Matrix) -> F:
    return dot(weights, matvec(covariance, weights))


def identity(n: int) -> Matrix:
    return tuple(tuple(F(i == j) for j in range(n)) for i in range(n))


def ar_covariance(n: int, rho: F) -> Matrix:
    return tuple(tuple(rho ** abs(i - j) for j in range(n)) for i in range(n))


def _pivot(rows: list[list[F]], col: int, start: int) -> bool:
    pivot = next((i for i in range(start, len(rows)) if rows[i][col]), None)
    if pivot is None:
        return False
    rows[start], rows[pivot] = rows[pivot], rows[start]
    rows[start] = [x / rows[start][col] for x in rows[start]]
    for i, row in enumerate(rows):
        if i != start:
            rows[i] = [x - row[col] * y for x, y in zip(row, rows[start], strict=True)]
    return True


def affine_solutions(matrix: Matrix, rhs: Vector) -> tuple[Vector, Matrix] | None:
    """Rational row reduction: one particular solution plus a null-space basis."""
    n = len(matrix[0])
    rows = [list(row) + [b] for row, b in zip(matrix, rhs, strict=True)]
    pivots: list[int] = []
    for col in range(n):
        if _pivot(rows, col, len(pivots)):
            pivots.append(col)
    if any(not any(row[:-1]) and row[-1] for row in rows):
        return None
    particular = [F(0)] * n
    for i, col in enumerate(pivots):
        particular[col] = rows[i][-1]
    basis = []
    for col in range(n):
        if col not in pivots:
            vector = [F(0)] * n
            vector[col] = F(1)
            for i, p in enumerate(pivots):
                vector[p] = -rows[i][col]
            basis.append(tuple(vector))
    return tuple(particular), tuple(basis)


def covariance_is_psd(covariance: Matrix) -> bool:
    """Exact Schur complements; zero pivot needs a zero residual column."""
    n = len(covariance)
    if any(len(row) != n for row in covariance):
        return False
    if any(covariance[i][j] != covariance[j][i] for i in range(n) for j in range(i)):
        return False
    residual = [list(row) for row in covariance]
    for k in range(n):
        pivot = residual[k][k]
        if pivot < 0 or (pivot == 0 and any(residual[k][j] for j in range(k + 1, n))):
            return False
        if pivot:
            for i in range(k + 1, n):
                for j in range(k + 1, n):
                    residual[i][j] -= residual[i][k] * residual[k][j] / pivot
    return True


@dataclass(frozen=True)
class Optimum:
    state: State
    weights: Vector | None = None
    minimum: F | None = None
    directions: Matrix = ()


def fixed_optimum(covariance: Matrix, nuisance: Matrix, target: Vector) -> Optimum:
    """Solve the convex equality-constrained quadratic, without regularization."""
    n = len(target)
    if len(covariance) != n or not covariance_is_psd(covariance):
        return Optimum("invalid")
    constraints = (*nuisance, target)
    rhs = (F(0),) * len(nuisance) + (F(1),)
    if affine_solutions(constraints, rhs) is None:
        return Optimum("infeasible")
    # KKT stationarity: Sigma a - C^T lambda = 0; C a = rhs.
    system = tuple(covariance[i] + tuple(-row[i] for row in constraints) for i in range(n)) + tuple(
        row + (F(0),) * len(constraints) for row in constraints
    )
    solution = affine_solutions(system, (F(0),) * n + rhs)
    assert solution is not None, "feasible PSD quadratic has a constrained minimum"
    point, null = solution
    weights = point[:n]
    directions = tuple(v[:n] for v in null if any(v[:n]))
    return Optimum(
        "nonunique" if directions else "unique",
        weights,
        variance(weights, covariance),
        directions,
    )


def seven_position() -> tuple[Matrix, Matrix, Vector, Vector]:
    nuisance = ((F(1),) * 7, tuple(map(F, range(7))))
    target = tuple(map(F, (0, 0, 1, 1, 1, 0, 0)))
    equal = (F(-1, 4), F(-1, 4), F(1, 3), F(1, 3), F(1, 3), F(-1, 4), F(-1, 4))
    return ar_covariance(7, F(13, 20)), nuisance, target, equal


def signed_response(weights: Vector, template: Vector) -> F:
    return dot(weights, template)


def test_seven_position_optimality_and_reversals() -> None:
    covariance, nuisance, target, equal = seven_position()
    result = fixed_optimum(covariance, nuisance, target)
    expected = tuple(
        F(x)
        for x in (
            "-490/7823",
            "-6843/15646",
            "3691/7823",
            "441/7823",
            "3691/7823",
            "-6843/15646",
            "-490/7823",
        )
    )
    assert result.state == "unique" and result.weights is not None
    matched = result.weights
    # Feasibility independently checked column by column.
    for weights in (matched, equal):
        assert sum(weights) == 0
        assert sum(i * w for i, w in enumerate(weights)) == 0
        assert signed_response(weights, target) == 1
    assert matched == expected
    assert result.minimum == F(5775, 15646)
    assert variance(equal, covariance) == F(2066412761, 4608000000)
    assert result.minimum < variance(equal, covariance)
    # AR(1) innovation representation proves strict curvature: independent
    # innovations have positive variances 1 and 1-rho², and the map is triangular.
    rho = F(13, 20)
    assert 1 - rho**2 == F(231, 400) > 0
    assert covariance == tuple(tuple(rho ** abs(i - j) for j in range(7)) for i in range(7))
    gradient = matvec(covariance, matched)
    assert gradient == tuple(gradient[0] + result.minimum * t for t in target)
    delta = tuple(x - y for x, y in zip(equal, matched, strict=True))
    assert variance(equal, covariance) - result.minimum == variance(delta, covariance) > 0
    center = tuple(F(i == 3) for i in range(7))
    responses = signed_response(matched, center), signed_response(equal, center)
    assert responses == (F(441, 7823), F(1, 3))
    assert responses[0] ** 2 / result.minimum < responses[1] ** 2 / variance(equal, covariance)
    assert variance(matched, identity(7)) == F(102669935, 122398658)
    assert variance(equal, identity(7)) == F(7, 12)
    assert variance(matched, identity(7)) > variance(equal, identity(7))
    assert fixed_optimum(identity(7), nuisance, target).weights == equal


def test_near_confounded_and_confounded() -> None:
    nuisance = ((F(1),) * 3,)
    epsilon = F(1, 1000)
    near = fixed_optimum(identity(3), nuisance, (1 + epsilon, F(1), 1 - epsilon))
    assert near == Optimum("unique", (F(500), F(0), F(-500)), F(500000))
    assert fixed_optimum(identity(3), nuisance, nuisance[0]) == Optimum("infeasible")


def test_singular_direction_and_nonunique_positive_minimum() -> None:
    deterministic = fixed_optimum(((F(1), F(1)),) * 2, ((F(1), F(1)),), (F(1), F(0)))
    assert deterministic == Optimum("unique", (F(1), F(-1)), F(0))
    sigma = ((F(1), F(0), F(0)), (F(0),) * 3, (F(0),) * 3)
    nuisance = ((F(1),) * 3,)
    target = (F(1), F(0), F(0))
    positive = fixed_optimum(sigma, nuisance, target)
    assert positive.state == "nonunique" and positive.minimum == 1
    assert positive.weights is not None and len(positive.directions) == 1
    assert positive.weights[0] == 1 and sum(positive.weights[1:]) == -1
    direction = positive.directions[0]
    assert direction[0] == 0 and direction[1] == -direction[2] != 0
    for step in (-3, 2):
        other = tuple(x + step * d for x, d in zip(positive.weights, direction, strict=True))
        assert sum(other) == 0 and other[0] == 1 and variance(other, sigma) == 1


@pytest.mark.parametrize(
    "sigma",
    [
        ((F(1), F(2)), (F(2), F(1))),
        ((F(0), F(1)), (F(1), F(0))),
        ((F(1), F(0)), (F(1), F(1))),
    ],
)
def test_invalid_covariance(sigma: Matrix) -> None:
    assert fixed_optimum(sigma, ((F(1), F(1)),), (F(1), F(0))) == Optimum("invalid")


@dataclass(frozen=True)
class Unit:
    """One independently assignable unit, potentially a whole cluster."""

    unit_id: int
    stratum: str
    scores: Vector


def roster_assignments(units: tuple[Unit, ...], margins: dict[str, int]) -> tuple[Assignment, ...]:
    blocks = tuple(
        tuple(combinations((u.unit_id for u in units if u.stratum == h), m))
        for h, m in sorted(margins.items())
    )
    return tuple(tuple(sorted(i for block in choice for i in block)) for choice in product(*blocks))


def score(units: tuple[Unit, ...], assignment: Assignment) -> Vector:
    return tuple(
        sum((u.scores[j] for u in units if u.unit_id in assignment), F(0))
        for j in range(len(units[0].scores))
    )


def odds_mass(value: F, odds: F) -> F:
    assert value.denominator == 1
    return odds**value.numerator


def conditional_law(
    units: tuple[Unit, ...], margins: dict[str, int], odds: F
) -> dict[Assignment, F]:
    assignments = roster_assignments(units, margins)
    masses = {z: odds_mass(score(units, z)[0], odds) for z in assignments}
    total = sum(masses.values(), F(0))
    return {z: mass / total for z, mass in masses.items()}


def class_counts(units: tuple[Unit, ...]) -> Counter[Key]:
    return Counter((u.stratum, u.scores) for u in units)


def compressed_law(
    units: tuple[Unit, ...], margins: dict[str, int], odds: F
) -> tuple[tuple[Key, ...], dict[tuple[int, ...], tuple[int, F, Vector]]]:
    counts = class_counts(units)
    keys = tuple(sorted(counts))
    grouped = {}
    for allocation in product(*(range(counts[key] + 1) for key in keys)):
        if any(
            sum(n for key, n in zip(keys, allocation, strict=True) if key[0] == h) != m
            for h, m in margins.items()
        ):
            continue
        multiplicity = prod(comb(counts[key], n) for key, n in zip(keys, allocation, strict=True))
        scores = tuple(
            sum((n * key[1][j] for key, n in zip(keys, allocation, strict=True)), F(0))
            for j in range(len(keys[0][1]))
        )
        grouped[allocation] = (multiplicity, multiplicity * odds_mass(scores[0], odds), scores)
    total = sum((mass for _, mass, _ in grouped.values()), F(0))
    return keys, {
        alloc: (mult, mass / total, scores) for alloc, (mult, mass, scores) in grouped.items()
    }


def lift(
    units: tuple[Unit, ...], margins: dict[str, int], odds: F
) -> dict[Assignment, tuple[F, Vector]]:
    keys, groups = compressed_law(units, margins, odds)
    result = {}
    for z in roster_assignments(units, margins):
        counts = Counter((u.stratum, u.scores) for u in units if u.unit_id in z)
        key = tuple(counts[k] for k in keys)
        multiplicity, probability, scores = groups[key]
        result[z] = probability / multiplicity, scores
    return result


def inclusive_tail(
    scores: dict[Assignment, F],
    law: dict[Assignment, F],
    observed: Assignment,
    *,
    two_sided: bool = False,
) -> F:
    def transform(value: F) -> F:
        return abs(value) if two_sided else value

    cutoff = transform(scores[observed])
    return sum((law[z] for z, value in scores.items() if transform(value) >= cutoff), F(0))


def split_probability(k: int, n: int, p: F) -> F:
    """Conditional on a parent total from independent per-class Poisson rates."""
    return comb(n, k) * p**k * (1 - p) ** (n - k)


def fixed_margin_probability(k: int) -> F:
    return F(comb(4, k) ** 2, comb(8, 4))


def balanced_roster() -> tuple[Unit, ...]:
    return tuple(Unit(i, "all", (F(i < 4), F(1 if i < 4 else -1, 4))) for i in range(8))


def mask_oracle() -> dict[Assignment, int]:
    """Independent bit-mask enumeration (not combinations or scores from candidate)."""
    return {
        tuple(i for i in range(8) if mask & (1 << i)): (mask & 15).bit_count()
        for mask in range(256)
        if mask.bit_count() == 4
    }


def test_distinct_conditioning_schemes() -> None:
    # Independent class Poisson means 2 and 6, parent total=4: p=1/4.
    assert tuple(split_probability(k, 4, F(1, 4)) for k in range(5)) == tuple(
        F(x, 256) for x in (81, 108, 54, 12, 1)
    )
    fair = tuple(split_probability(k, 4, F(1, 2)) for k in range(5))
    fixed = tuple(fixed_margin_probability(k) for k in range(5))
    assert fair == tuple(F(x, 16) for x in (1, 4, 6, 4, 1))
    assert fixed == tuple(F(x, 70) for x in (1, 16, 36, 16, 1))
    assert sum(fair) == sum(fixed) == 1
    assert fixed[-1] == F(1, 70) and fair[-1] == F(1, 16)


def test_full_assignment_likelihood_ordering_and_inclusive_tails() -> None:
    units = balanced_roster()
    margins = {"all": 4}
    oracle = mask_oracle()
    assert len(oracle) == 70
    assert Counter(oracle.values()) == {0: 1, 1: 16, 2: 36, 3: 16, 4: 1}
    null = conditional_law(units, margins, F(1))
    alternative = conditional_law(units, margins, F(2))
    assert null == dict.fromkeys(oracle, F(1, 70))
    assert alternative == {z: F(2**k, 321) for z, k in oracle.items()}
    assert sum(alternative.values()) == sum(null.values()) == 1
    actual = {z: score(units, z)[1] for z in null}
    assert actual == {z: F(k - 2, 2) for z, k in oracle.items()}
    grouped: dict[int, F] = {}
    for z, p in alternative.items():
        grouped[oracle[z]] = grouped.get(oracle[z], F(0)) + p
    assert tuple(grouped[k] for k in range(5)) == tuple(F(x, 321) for x in (1, 32, 144, 128, 16))
    for z, k in oracle.items():
        ratio = alternative[z] / null[z]
        for other, other_k in oracle.items():
            assert (ratio > alternative[other] / null[other]) == (k > other_k)
            assert (ratio == alternative[other] / null[other]) == (k == other_k)
        expected_upper = sum(comb(4, j) ** 2 for j in range(k, 5))
        expected_two = sum(comb(4, j) ** 2 for j in range(5) if abs(j - 2) >= abs(k - 2))
        assert inclusive_tail(actual, null, z) == F(expected_upper, 70)
        assert inclusive_tail(actual, null, z, two_sided=True) == F(expected_two, 70)
    assert inclusive_tail(actual, null, (0, 1, 2, 3)) == F(1, 70)
    assert inclusive_tail(actual, null, (0, 1, 2, 3), two_sided=True) == F(2, 70)


def test_compressed_balanced_all_assignments() -> None:
    units = balanced_roster()
    margins = {"all": 4}
    oracle = mask_oracle()
    keys, groups = compressed_law(units, margins, F(2))
    assert len(keys) == 2 and len(groups) == 5
    assert sum(mult for mult, _, _ in groups.values()) == 70
    for odds, denominator in ((F(1), 70), (F(2), 321)):
        assert lift(units, margins, odds) == {
            z: (odds**k / denominator, (F(k), F(k - 2, 2))) for z, k in oracle.items()
        }


def clustered_roster() -> tuple[Unit, ...]:
    # The first cluster contains two records; the zero-hit cluster is eligible.
    # Scores refer to two label-invariant channels, not separately assigned bases.
    records = (
        (0, "s1", (1, 0)),
        (0, "s1", (0, 1)),
        (1, "s1", (1, 0)),
        (2, "s1", (0, 0)),
        (3, "s1", (0, 0)),
        (4, "s2", (1, 0)),
        (5, "s2", (1, 0)),
        (6, "s2", (0, 0)),
    )
    units = []
    for i in range(7):
        group = tuple((h, v) for j, h, v in records if j == i)
        assert all(h == group[0][0] for h, _ in group)
        units.append(Unit(i, group[0][0], tuple(F(sum(v[j] for _, v in group)) for j in (0, 1))))
    return tuple(units)


def test_compression_full_vector_strata_clusters_and_zeros() -> None:
    units = clustered_roster()
    margins = {"s1": 2, "s2": 1}
    assert len(units) == 7
    assert Counter((u.stratum, u.scores) for u in units) == {
        ("s1", (F(1), F(1))): 1,
        ("s1", (F(1), F(0))): 1,
        ("s1", (F(0), F(0))): 2,
        ("s2", (F(1), F(0))): 2,
        ("s2", (F(0), F(0))): 1,
    }
    expected_scores = {}
    # Direct independently written legal roster check; cluster 0 has two hits but one label.
    for mask in range(128):
        if (mask & 15).bit_count() != 2 or (mask >> 4).bit_count() != 1:
            continue
        z = tuple(i for i in range(7) if mask & (1 << i))
        expected_scores[z] = (F((mask & 51).bit_count()), F(mask & 1))
    assert len(expected_scores) == 18
    total = sum(2 ** s[0].numerator for s in expected_scores.values())
    expected = {z: (F(2 ** s[0].numerator, total), s) for z, s in expected_scores.items()}
    assert lift(units, margins, F(2)) == expected
    assert conditional_law(units, margins, F(2)) == {z: p for z, (p, _) in expected.items()}
    keys, groups = compressed_law(units, margins, F(2))
    assert len(keys) == 5
    assert sum(mult for mult, _, _ in groups.values()) == 18
    assert sum((p for _, p, _ in groups.values()), F(0)) == 1


type Footprints = tuple[frozenset[str], ...]


def depth(footprints: Footprints, z: Assignment) -> tuple[int, ...]:
    return tuple(sum(site in footprints[i] for i in z) for site in ("x1", "x2", "r"))


def footprint_contrast(footprints: Footprints) -> dict[Assignment, F]:
    pooled = depth(footprints, tuple(range(len(footprints))))
    target, reference = sum(pooled[:2]), pooled[2]
    scores = tuple(F(len(f & {"x1", "x2"}), target) - F("r" in f, reference) for f in footprints)
    units = tuple(Unit(i, "all", (s,)) for i, s in enumerate(scores))
    return {z: score(units, z)[0] for z in roster_assignments(units, {"all": 2})}


def test_coverage_collision_different_assignment_laws() -> None:
    joint = tuple(map(frozenset, (("x1", "x2"), (), ("r",), ("r",))))
    separated = tuple(map(frozenset, (("x1",), ("x2",), ("r",), ("r",))))
    assert depth(joint, (0, 1, 2, 3)) == depth(separated, (0, 1, 2, 3)) == (1, 1, 2)
    assert depth(joint, (0, 1)) == depth(separated, (0, 1)) == (1, 1, 0)
    j, s = footprint_contrast(joint), footprint_contrast(separated)
    keys = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    assert j == dict(zip(keys, map(F, ("1", "1/2", "1/2", "-1/2", "-1/2", "-1")), strict=True))
    assert s == dict(zip(keys, map(F, ("1", "0", "0", "0", "0", "-1")), strict=True))
    assert sum(j.values()) == sum(s.values()) == 0
    assert sum(x * x for x in j.values()) / 6 == F(1, 2)
    assert sum(x * x for x in s.values()) / 6 == F(1, 3)
    assert j != s
