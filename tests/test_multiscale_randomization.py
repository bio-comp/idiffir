"""Issue #68 R3: finite multiscale randomization; test-only, not a production estimator.

This module is a finite reference/oracle qualification only. It does not implement
an estimator, production interface, or research-execution path.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from typing import Literal, NotRequired, TypedDict

import pytest
from pydantic import BaseModel, ConfigDict

type Key = tuple[str, str]
type Assignment = frozenset[Key]
type TemplateId = str
type WindowKind = Literal["full", "subdivision", "half_width_shift"]


class UntestableWindow(TypedDict):
    template_id: str
    reason: str
    start: int
    end: int


class ScanInfo(TypedDict):
    considered: int
    reasons: dict[str, str]
    scores: dict[str, Fraction]
    ties: list[str]


class SegInfo(TypedDict):
    considered: int
    reasons: dict[int, str]
    scores: dict[int, Fraction]
    ties: list[int]


class ScaleInfo(TypedDict):
    per_scale_status: dict[str, str]
    obs_ranks: NotRequired[dict[str, int | str]]
    defined_count: NotRequired[int]
    combined_values: NotRequired[list[int | None]]
    maxima: NotRequired[dict[str, Fraction | None]]


class UnavailableJSON(TypedDict):
    unavailable: str


type EncodedNumber = str | UnavailableJSON


class TemplateRow(TypedDict):
    status: str
    D: NotRequired[str]
    mean: NotRequired[str]
    variance: NotRequired[str]
    centered: NotRequired[str]
    std_sq: NotRequired[str | None]
    raw_abs_contrast: NotRequired[str]


class ScanRow(TypedDict):
    value: EncodedNumber
    winner: str | UnavailableJSON
    considered: int


class ScaleRow(TypedDict):
    min_rank: EncodedNumber
    tail: EncodedNumber
    obs_ranks: dict[str, int | str] | None


class SegRow(TypedDict):
    value: EncodedNumber
    split: int | UnavailableJSON
    considered: int


class AssignmentRow(TypedDict):
    assignment: list[Key]
    templates: dict[str, TemplateRow]
    whole_interval_raw: EncodedNumber
    scan: ScanRow
    scale_balanced: ScaleRow
    segmentation: SegRow


class AssignmentTable(TypedDict):
    n_assignments: int
    rows: list[AssignmentRow]


def _measured(value: EncodedNumber) -> Fraction:
    assert isinstance(value, str), value
    return Fraction(value)


class Unit(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)

    library: str
    name: str
    stratum: str
    selected: bool
    positions: tuple[int, ...]
    hits: dict[str, int]
    ref_left: int = 0
    ref_right: int = 0
    ref_union: int = 0

    @property
    def key(self) -> Key:
        return self.library, self.name


class WindowSpec(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)

    template_id: str
    kind: WindowKind
    start: int
    end: int
    scale: int
    source: str


class Flank(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)

    start: int
    end: int


class Event(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)

    start: int
    end: int


class BankFixture(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True, strict=True)

    assembly: str
    coordinate_system: Literal["0-based-half-open"]
    event: Event
    fixed_left_flank: Flank
    fixed_right_flank: Flank
    excluded: tuple[int, ...]
    subdivisions: tuple[int, ...]
    half_width_rule: str
    dedupe_rule: str
    scale_rule: str
    margins: dict[str, int]
    units: tuple[Unit, ...]
    windows: tuple[WindowSpec, ...]
    untestable: tuple[UntestableWindow, ...]


@pytest.fixture
def bank_case() -> BankFixture:
    return BankFixture.model_validate_json(
        (Path(__file__).parent / "fixtures/issue68_multiscale_bank.json").read_bytes()
    )


# --------------------------- R2 geometry (protocol-correct) ---------------------------


def _support(start: int, end: int, excluded: set[int]) -> tuple[int, ...]:
    return tuple(p for p in range(start, end) if p not in excluded)


def build_bank(
    start: int,
    end: int,
    excluded: set[int],
    subdivisions: list[int],
) -> tuple[list[WindowSpec], list[UntestableWindow]]:
    """Build deterministic finite bank per IDIR-MSI-001 geometry.

    For event [s,e), L=e-s, k in subdivisions:
      unshifted: [s+floor(i*L/k), s+floor((i+1)*L/k)), i=0..k-1
      shifted:   [s+floor((2*i+1)*L/(2*k)), s+floor((2*i+3)*L/(2*k))), i=0..k-2
    Endpoints use exact integer arithmetic (no floor(width) before shifting).
    Retain full, then each scale's unshifted then shifted windows in order.
    Dedupe/remove-empty by effective masked support deterministically.
    Scale is effective masked support length.
    """
    length = end - start
    raw: list[tuple[WindowKind, str, int, int, str]] = []
    raw.append(("full", f"full:{start}-{end}", start, end, "full"))
    for k in subdivisions:
        for i in range(k):
            a = start + (i * length) // k
            b = start + ((i + 1) * length) // k
            raw.append(("subdivision", f"sub{k}:{i}:{a}-{b}", a, b, f"subdivision/{k}/{i}"))
        for i in range(k - 1):
            a = start + ((2 * i + 1) * length) // (2 * k)
            b = start + ((2 * i + 3) * length) // (2 * k)
            # shifted windows are same nominal width and must be wholly inside event
            if a < start or b > end:
                continue
            raw.append(
                (
                    "half_width_shift",
                    f"sub{k}:shift{i}:{a}-{b}",
                    a,
                    b,
                    f"subdivision/{k}/shift/{i}",
                )
            )

    seen: set[tuple[int, ...]] = set()
    kept: list[WindowSpec] = []
    untestable: list[UntestableWindow] = []
    for kind, template_id, a, b, source in raw:
        sup = _support(a, b, excluded)
        if len(sup) == 0:
            untestable.append(
                {
                    "template_id": template_id,
                    "reason": "empty_after_mask",
                    "start": a,
                    "end": b,
                }
            )
            continue
        if sup in seen:
            untestable.append(
                {
                    "template_id": template_id,
                    "reason": "duplicate_support",
                    "start": a,
                    "end": b,
                }
            )
            continue
        seen.add(sup)
        kept.append(
            WindowSpec(
                template_id=template_id,
                kind=kind,
                start=a,
                end=b,
                scale=len(sup),
                source=source,
            )
        )
    return kept, untestable


def _individual_flank_hits(
    positions: set[int], left: set[int], right: set[int]
) -> tuple[int, int, int]:
    return len(positions & left), len(positions & right), len(positions & (left | right))


def project_hits(
    positions: set[int], windows: list[WindowSpec], excluded: set[int]
) -> dict[str, int]:
    out: dict[str, int] = {}
    for w in windows:
        out[w.template_id] = len(positions & set(_support(w.start, w.end, excluded)))
    return out


# --------------------------- assignment/oracle primitives ---------------------------


def _stratified_assignments(units: tuple[Unit, ...], margins: dict[str, int]) -> list[Assignment]:
    groups = {h: tuple(u.key for u in units if u.stratum == h) for h in sorted(margins)}
    if len({u.key for u in units}) != len(units):
        raise ValueError("ambiguous qualified identity")
    if set(groups) != {u.stratum for u in units}:
        raise ValueError("stratum mismatch")
    for h, keys in groups.items():
        m = margins[h]
        if not 0 <= m <= len(keys):
            raise ValueError("illegal margin")
    out: list[Assignment] = []
    for choices in product(*(combinations(groups[h], margins[h]) for h in sorted(groups))):
        out.append(frozenset(k for part in choices for k in part))
    return out


def _all_assignments_by_bitmask(
    units: tuple[Unit, ...], margins: dict[str, int]
) -> list[Assignment]:
    """Independent assignment enumeration by bitmask roster filtered by margins."""
    keys = [u.key for u in units]
    by_stratum = {u.key: u.stratum for u in units}
    out: list[Assignment] = []
    n = len(keys)
    for mask in range(1 << n):
        picked = [keys[i] for i in range(n) if (mask >> i) & 1]
        ok = True
        for h, m in margins.items():
            if sum(1 for k in picked if by_stratum[k] == h) != m:
                ok = False
                break
        if ok:
            out.append(frozenset(picked))
    return out


@dataclass(frozen=True)
class Unavailable:
    reason: str


@dataclass(frozen=True)
class AvailableNumber:
    value: Fraction


@dataclass(frozen=True)
class RankResult:
    denominator: int
    mean: Fraction
    variance: Fraction
    observed: Fraction
    centered: Fraction
    standardized_sq: Fraction | Unavailable
    exceeds: int | None
    ties: int | None
    tail: Fraction | Unavailable


def _empirical_moments(
    per_unit: Mapping[Key, Fraction | None],
    assignments: Sequence[Assignment],
) -> tuple[list[Fraction] | None, Fraction | None, Fraction | None]:
    """Empirical exact moments over the complete assignment enumeration."""
    per: dict[Key, Fraction] = {}
    for key, value in per_unit.items():
        if value is None:
            return None, None, None
        per[key] = value
    vals = [sum((per[k] for k in a), Fraction(0)) for a in assignments]
    n = len(vals)
    mu = sum(vals, Fraction(0)) / Fraction(n, 1)
    var = sum(((v - mu) ** 2 for v in vals), Fraction(0)) / Fraction(n, 1)
    return vals, mu, var


def _formula_moments_stratified(
    per_unit: dict[Key, Fraction],
    units: tuple[Unit, ...],
    margins: dict[str, int],
) -> tuple[Fraction, Fraction]:
    """Independent cross-check formula (protocol/#66) - used only for equivalence check."""
    groups: dict[str, list[Key]] = {h: [] for h in sorted(margins)}
    for u in units:
        groups[u.stratum].append(u.key)
    mean = Fraction(0)
    var = Fraction(0)
    for h, keys in groups.items():
        n = len(keys)
        m = margins[h]
        vals = [per_unit[k] for k in keys]
        bar = sum(vals, Fraction(0)) / Fraction(n, 1)
        mean += Fraction(m, 1) * bar
        if m == 0 or m == n or n == 1:
            continue
        p = Fraction(m, n)
        ss = sum(((v - bar) ** 2 for v in vals), Fraction(0))
        var += p * (Fraction(1, 1) - p) * Fraction(n, n - 1) * ss
    return mean, var


def _rank_inclusive(
    values: Sequence[Fraction], observed: Fraction, mean: Fraction, var: Fraction
) -> RankResult:
    centered_obs = observed - mean
    dist = abs(centered_obs)
    exceeds = sum(1 for v in values if abs(v - mean) >= dist)
    ties = sum(1 for v in values if abs(v - mean) == dist)
    if var == 0:
        return RankResult(
            denominator=len(values),
            mean=mean,
            variance=var,
            observed=observed,
            centered=centered_obs,
            standardized_sq=Unavailable("zero_variance"),
            exceeds=None,
            ties=None,
            tail=Unavailable("zero_variance"),
        )
    return RankResult(
        denominator=len(values),
        mean=mean,
        variance=var,
        observed=observed,
        centered=centered_obs,
        standardized_sq=(centered_obs * centered_obs) / var,
        exceeds=exceeds,
        ties=ties,
        tail=Fraction(exceeds, len(values)),
    )


@dataclass(frozen=True)
class TemplateOracle:
    template_id: str
    start: int
    end: int
    scale: int
    support: tuple[int, ...]
    per_unit_target_hits: dict[Key, int]
    per_unit_ref_union_hits: dict[Key, int]
    total_target: int
    total_ref_union: int
    per_unit_contrast: dict[Key, Fraction | None]
    availability: str  # "ok" or reason


@dataclass(frozen=True)
class BankOracle:
    case: BankFixture
    assignments: list[Assignment]
    observed: Assignment
    templates: dict[str, TemplateOracle]
    template_order: list[str]


def _build_bank_oracle(case: BankFixture) -> BankOracle:
    # Independent assignment enumeration (bitmask roster filtered by margins)
    assignments = _all_assignments_by_bitmask(case.units, dict(case.margins))
    # cross-check with combinatorial product
    assignments2 = _stratified_assignments(case.units, dict(case.margins))
    assert sorted(sorted(a) for a in assignments) == sorted(sorted(a) for a in assignments2)

    left = set(range(case.fixed_left_flank.start, case.fixed_left_flank.end))
    right = set(range(case.fixed_right_flank.start, case.fixed_right_flank.end))
    flank_union = left | right

    # refs from literal positions
    refs: dict[Key, int] = {}
    for u in case.units:
        refs[u.key] = len(set(u.positions) & flank_union)

    templates: dict[str, TemplateOracle] = {}
    order: list[str] = []
    for w in case.windows:
        sup = _support(w.start, w.end, set(case.excluded))
        target_hits = {u.key: len(set(u.positions) & set(sup)) for u in case.units}
        total_t = sum(target_hits.values())
        total_e = sum(refs.values())
        if total_t <= 0 and total_e <= 0:
            reason = "zero_target_and_reference_mass"
            per: dict[Key, Fraction | None] = {k: None for k in target_hits}
        elif total_t <= 0:
            reason = "zero_target_mass"
            per = {k: None for k in target_hits}
        elif total_e <= 0:
            reason = "zero_reference_mass"
            per = {k: None for k in target_hits}
        else:
            reason = "ok"
            per = {
                k: Fraction(target_hits[k], total_t) - Fraction(refs[k], total_e)
                for k in target_hits
            }
        templates[w.template_id] = TemplateOracle(
            template_id=w.template_id,
            start=w.start,
            end=w.end,
            scale=w.scale,
            support=sup,
            per_unit_target_hits=target_hits,
            per_unit_ref_union_hits=refs,
            total_target=total_t,
            total_ref_union=total_e,
            per_unit_contrast=per,
            availability=reason,
        )
        order.append(w.template_id)

    observed = frozenset(u.key for u in case.units if u.selected)
    assert observed in assignments
    return BankOracle(
        case=case,
        assignments=assignments,
        observed=observed,
        templates=templates,
        template_order=order,
    )


def _template_assignment_values(
    oracle: BankOracle, template_id: str
) -> tuple[list[Fraction] | None, Fraction | None, Fraction | None, str]:
    t = oracle.templates[template_id]
    if t.availability != "ok":
        return None, None, None, t.availability
    vals, mu, var = _empirical_moments(t.per_unit_contrast, oracle.assignments)
    assert vals is not None and mu is not None and var is not None
    if var == 0:
        return vals, mu, var, "zero_variance"
    return vals, mu, var, "ok"


def _scan_for_assignment(
    oracle: BankOracle, a: Assignment
) -> tuple[Fraction | Unavailable, str | Unavailable, ScanInfo]:
    """Ordinary finite scan: max squared centered standardized contrast over valid templates."""
    idx = oracle.assignments.index(a)
    best_val: Fraction | None = None
    best_id: str | None = None
    considered = 0
    reasons: dict[str, str] = {}
    scores: dict[str, Fraction] = {}
    for tid in oracle.template_order:
        vals, mu, var, status = _template_assignment_values(oracle, tid)
        reasons[tid] = status
        if status != "ok":
            continue
        assert vals is not None and mu is not None and var is not None
        considered += 1
        score = ((vals[idx] - mu) * (vals[idx] - mu)) / var
        scores[tid] = score
        # deterministic tie: keep first encountered in bank order? or max only.
        # tie does not occur in this fixture; but be explicit.
        if best_val is None or score > best_val:
            best_val = score
            best_id = tid
        elif score == best_val:
            # deterministic tie: keep lexicographically smallest template_id? No, keep first by bank order.  # noqa: E501
            pass
    if best_val is None or best_id is None:
        return (
            Unavailable("all_templates_unavailable"),
            Unavailable("all_templates_unavailable"),
            {"considered": considered, "reasons": reasons, "scores": scores, "ties": []},
        )
    return (
        best_val,
        best_id,
        {
            "considered": considered,
            "reasons": reasons,
            "scores": scores,
            "ties": [tid for tid in oracle.template_order if scores.get(tid) == best_val],
        },
    )


def _scale_balanced_for_assignment(  # noqa: C901
    oracle: BankOracle,
    a: Assignment,
) -> tuple[Fraction | Unavailable, Fraction | Unavailable, ScaleInfo]:
    idx = oracle.assignments.index(a)
    scales: dict[int, list[str]] = {}
    for tid in oracle.template_order:
        w = oracle.templates[tid]
        scales.setdefault(w.scale, []).append(tid)

    per_scale_values: dict[int, list[Fraction | None]] = {}
    per_scale_status: dict[str, str] = {}
    for s, tids in scales.items():
        vals_s: list[Fraction | None] = []
        any_ok = False
        for i in range(len(oracle.assignments)):
            best: Fraction | None = None
            for tid in tids:
                tvals, mu, var, status = _template_assignment_values(oracle, tid)
                if status != "ok":
                    continue
                any_ok = True
                assert tvals is not None and mu is not None and var is not None
                score = ((tvals[i] - mu) * (tvals[i] - mu)) / var
                if best is None or score > best:
                    best = score
            vals_s.append(best)
        per_scale_values[s] = vals_s
        per_scale_status[str(s)] = "ok" if any_ok else "all_templates_unavailable"

    if not per_scale_values or all(v is None for vals in per_scale_values.values() for v in vals):
        return (
            Unavailable("all_scales_unavailable"),
            Unavailable("all_scales_unavailable"),
            {"per_scale_status": per_scale_status},
        )

    # within-scale inclusive rank count (smaller = more extreme), None treated as unavailable rank = N+? No.  # noqa: E501
    # But assignment requires reasoned unavailability for all-invalid/undefined; no fabricated numeric.  # noqa: E501
    # If a scale is untestable for observed? we'll handle per-scale.
    obs_ranks: dict[str, int | Unavailable] = {}
    for scale_key, vals in per_scale_values.items():
        ov = vals[idx]
        if ov is None:
            obs_ranks[str(scale_key)] = Unavailable("scale_unavailable")
        else:
            obs_ranks[str(scale_key)] = sum(1 for v in vals if v is not None and v >= ov)

    if any(isinstance(v, Unavailable) for v in obs_ranks.values()):
        # Observed has unavailable scale - cannot produce a valid calibrated combined statistic.
        return (
            Unavailable("observed_scale_unavailable"),
            Unavailable("observed_scale_unavailable"),
            {
                "obs_ranks": {
                    k: (str(v) if isinstance(v, Unavailable) else v) for k, v in obs_ranks.items()
                },
                "per_scale_status": per_scale_status,
            },
        )

    obs_rank_ints = {k: v for k, v in obs_ranks.items() if isinstance(v, int)}
    encoded_ranks: dict[str, int | str] = dict(obs_rank_ints)
    combined_obs = min(obs_rank_ints.values())

    combined_vals: list[int | None] = []
    for i in range(len(oracle.assignments)):
        ranks_i: list[int] = []
        any_unavail = False
        for _scale_key, vals in per_scale_values.items():
            vi = vals[i]
            if vi is None:
                any_unavail = True
                break
            ranks_i.append(sum(1 for v in vals if v is not None and v >= vi))
        if any_unavail:
            combined_vals.append(None)
        else:
            combined_vals.append(min(ranks_i))

    # Calibrate only over assignments with defined combined statistic.
    defined = [v for v in combined_vals if v is not None]
    if not defined:
        return (
            Unavailable("all_scales_unavailable"),
            Unavailable("all_scales_unavailable"),
            {
                "obs_ranks": encoded_ranks,
                "per_scale_status": per_scale_status,
            },
        )
    # If observed is defined but some others undefined, that's a validity issue for calibration.
    if any(v is None for v in combined_vals):
        return (
            Unavailable("some_assignments_unavailable_for_scale_calibration"),
            Unavailable("some_assignments_unavailable_for_scale_calibration"),
            {
                "obs_ranks": encoded_ranks,
                "per_scale_status": per_scale_status,
                "defined_count": len(defined),
            },
        )

    assert all(v is not None for v in combined_vals)
    tail = Fraction(
        sum(1 for v in combined_vals if v is not None and v <= combined_obs), len(combined_vals)
    )
    return (
        Fraction(combined_obs, 1),
        tail,
        {
            "obs_ranks": encoded_ranks,
            "per_scale_status": per_scale_status,
            "combined_values": combined_vals,
            "maxima": {str(k): v[idx] for k, v in per_scale_values.items()},
        },
    )


def _segmentation_for_assignment(
    oracle: BankOracle,
    a: Assignment,
) -> tuple[Fraction | Unavailable, int | Unavailable, SegInfo]:
    case = oracle.case
    start = case.event.start
    end = case.event.end
    mask = set(case.excluded)
    left_flank = set(range(case.fixed_left_flank.start, case.fixed_left_flank.end))
    right_flank = set(range(case.fixed_right_flank.start, case.fixed_right_flank.end))
    flank_union = left_flank | right_flank
    idx = oracle.assignments.index(a)

    best_val: Fraction | None = None
    best_c: int | None = None
    considered = 0
    reasons: dict[int, str] = {}
    scores: dict[int, Fraction] = {}
    for c in range(start + 1, end):
        left_sup = tuple(p for p in range(start, c) if p not in mask)
        right_sup = tuple(p for p in range(c, end) if p not in mask)
        if not left_sup or not right_sup:
            reasons[c] = "empty_support"
            continue

        # compute per-unit contrasts from literal positions
        def side(
            vals_sup: tuple[int, ...],
        ) -> tuple[list[Fraction] | None, Fraction | None, Fraction | None, str]:
            total_t = 0
            total_e = 0
            per: dict[Key, Fraction | None] = {}
            sup_set = set(vals_sup)
            for u in case.units:
                t = len(set(u.positions) & sup_set)
                e = len(set(u.positions) & flank_union)
                total_t += t
                total_e += e
                per[u.key] = Fraction(t, 1)  # placeholder
            if total_t <= 0 or total_e <= 0:
                return None, None, None, "zero_mass"
            for u in case.units:
                t = len(set(u.positions) & sup_set)
                e = len(set(u.positions) & flank_union)
                per[u.key] = Fraction(t, total_t) - Fraction(e, total_e)
            vals, mu, var = _empirical_moments(per, oracle.assignments)
            assert vals is not None and mu is not None and var is not None
            if var == 0:
                return vals, mu, var, "zero_variance"
            return vals, mu, var, "ok"

        lvals, lmu, lvar, lstatus = side(left_sup)
        rvals, rmu, rvar, rstatus = side(right_sup)
        if lstatus != "ok" or rstatus != "ok":
            reasons[c] = f"left:{lstatus};right:{rstatus}"
            continue
        assert lvals is not None and lmu is not None and lvar is not None
        assert rvals is not None and rmu is not None and rvar is not None
        considered += 1
        score = ((lvals[idx] - lmu) ** 2 / lvar) + ((rvals[idx] - rmu) ** 2 / rvar)
        scores[c] = score
        if best_val is None or score > best_val:
            best_val = score
            best_c = c
        # tie: keep first (smaller c), deterministic
        reasons[c] = "ok"
    if best_val is None or best_c is None:
        return (
            Unavailable("all_splits_unavailable"),
            Unavailable("all_splits_unavailable"),
            {
                "considered": considered,
                "reasons": reasons,
                "scores": scores,
                "ties": [],
            },
        )
    return (
        best_val,
        best_c,
        {
            "considered": considered,
            "reasons": reasons,
            "scores": scores,
            "ties": [c for c, score in scores.items() if score == best_val],
        },
    )


# --------------------------- F01: geometry ---------------------------


def test_bank_geometry_hits_and_witnesses(bank_case: BankFixture) -> None:
    case = bank_case
    kept, untestable = build_bank(
        case.event.start, case.event.end, set(case.excluded), list(case.subdivisions)
    )

    # exact expected bank
    assert [(w.start, w.end, w.kind, w.source, w.scale, w.template_id) for w in kept] == [
        (w.start, w.end, w.kind, w.source, w.scale, w.template_id) for w in case.windows
    ]
    assert untestable == list(case.untestable)

    # counts
    raw_total = 1 + sum(k + (k - 1) for k in case.subdivisions)
    assert raw_total == 26
    assert len(kept) == 19
    assert len(untestable) == 7

    # required present shifted windows / supports
    supports = {w.template_id: _support(w.start, w.end, set(case.excluded)) for w in kept}
    assert supports["sub2:shift0:4-9"] == (4, 5, 6, 8)
    assert supports["sub4:shift0:3-5"] == (3, 4)
    assert supports["sub4:shift2:8-10"] == (8, 9)
    assert supports["sub8:2:4-5"] == (4,)

    # witnesses
    assert any(
        u["reason"] == "duplicate_support" and u["template_id"] == "sub8:shift0:2-3"
        for u in untestable
    )
    assert any(
        u["reason"] == "empty_after_mask" and u["template_id"] == "sub8:4:7-8" for u in untestable
    )

    # fixed flanks and refs from literal positions
    left = set(range(case.fixed_left_flank.start, case.fixed_left_flank.end))
    right = set(range(case.fixed_right_flank.start, case.fixed_right_flank.end))
    for u in case.units:
        pos = set(u.positions)
        assert _individual_flank_hits(pos, left, right) == (u.ref_left, u.ref_right, u.ref_union), (
            u.key
        )
        projected = project_hits(pos, kept, set(case.excluded))
        assert projected == dict(u.hits)

    # scale is effective masked support length
    for w in kept:
        assert w.scale == len(_support(w.start, w.end, set(case.excluded)))

    # no overlap between fixed flanks and event/mask effect on refs is independent
    assert left.isdisjoint(range(case.event.start, case.event.end))
    assert right.isdisjoint(range(case.event.start, case.event.end))


def _raw_contrast_for_assignment(
    oracle: BankOracle, template_id: str, a: Assignment
) -> Fraction | Unavailable:
    vals, mu, _var, status = _template_assignment_values(oracle, template_id)
    if status in ("zero_target_mass", "zero_reference_mass", "zero_target_and_reference_mass"):
        return Unavailable(status)
    assert vals is not None and mu is not None
    idx = oracle.assignments.index(a)
    return abs(vals[idx] - mu)


def _full_assignment_table(oracle: BankOracle) -> AssignmentTable:
    rows: list[AssignmentRow] = []
    for a in oracle.assignments:
        # per-template
        trows: dict[str, TemplateRow] = {}
        for tid in oracle.template_order:
            vals, mu, var, status = _template_assignment_values(oracle, tid)
            if vals is None or mu is None or var is None:
                trows[tid] = {"status": status}
                continue
            idx = oracle.assignments.index(a)
            d = vals[idx]
            centered = d - mu
            trows[tid] = {
                "status": status,
                "D": str(d),
                "mean": str(mu),
                "variance": str(var),
                "centered": str(centered),
                "std_sq": str((centered * centered) / var) if var != 0 else None,
                "raw_abs_contrast": str(abs(centered)),
            }
        # raw whole interval
        raw = _raw_contrast_for_assignment(oracle, "full:2-12", a)
        raw_encoded: EncodedNumber = (
            str(raw) if isinstance(raw, Fraction) else UnavailableJSON(unavailable=raw.reason)
        )
        # scan
        scan_val, scan_id, scan_info = _scan_for_assignment(oracle, a)
        scan_row: ScanRow = {
            "value": str(scan_val)
            if isinstance(scan_val, Fraction)
            else UnavailableJSON(unavailable=scan_val.reason),
            "winner": scan_id
            if isinstance(scan_id, str)
            else UnavailableJSON(unavailable=scan_id.reason),
            "considered": scan_info["considered"],
        }
        # scale balanced
        sb_rank, sb_tail, sb_info = _scale_balanced_for_assignment(oracle, a)
        scale_row: ScaleRow = {
            "min_rank": str(sb_rank)
            if isinstance(sb_rank, Fraction)
            else UnavailableJSON(unavailable=sb_rank.reason),
            "tail": str(sb_tail)
            if isinstance(sb_tail, Fraction)
            else UnavailableJSON(unavailable=sb_tail.reason),
            "obs_ranks": sb_info.get("obs_ranks"),
        }
        # segmentation
        seg_val, seg_c, seg_info = _segmentation_for_assignment(oracle, a)
        seg_row: SegRow = {
            "value": str(seg_val)
            if isinstance(seg_val, Fraction)
            else UnavailableJSON(unavailable=seg_val.reason),
            "split": seg_c if isinstance(seg_c, int) else UnavailableJSON(unavailable=seg_c.reason),
            "considered": seg_info["considered"],
        }
        rows.append(
            {
                "assignment": sorted(a),
                "templates": trows,
                "whole_interval_raw": raw_encoded,
                "scan": scan_row,
                "scale_balanced": scale_row,
                "segmentation": seg_row,
            }
        )
    return {"n_assignments": len(oracle.assignments), "rows": rows}


def test_full_assignment_indexed_oracle_table_and_procedures(bank_case: BankFixture) -> None:  # noqa: C901
    case = bank_case
    oracle = _build_bank_oracle(case)
    assert len(oracle.assignments) == 9

    # independent enumeration matches bitmask+combinatorial
    # (done in _build_bank_oracle) and observed is present
    obs = oracle.observed
    assert obs == frozenset({("A", "a0"), ("B", "b0")})

    # formula-based path matches empirical moments for every template
    for tid in oracle.template_order:
        t = oracle.templates[tid]
        vals, mu, var, status = _template_assignment_values(oracle, tid)
        if status not in ("ok", "zero_variance"):
            continue
        assert vals is not None and mu is not None and var is not None
        # formula cross-check
        per_f = {k: (v if v is not None else Fraction(0)) for k, v in t.per_unit_contrast.items()}
        mu_f, var_f = _formula_moments_stratified(per_f, case.units, dict(case.margins))
        assert mu == mu_f
        assert var == var_f

    # templates with no target mass are kept as windows (support non-empty/unique) but unavailable
    unavailable_templates = [
        tid for tid in oracle.template_order if _template_assignment_values(oracle, tid)[3] != "ok"
    ]
    assert set(unavailable_templates) == {"sub8:0:2-3", "sub8:shift3:6-7"}
    for tid in unavailable_templates:
        vals, mu, var, status = _template_assignment_values(oracle, tid)
        assert status == "zero_target_mass"
        assert vals is None

    # class-weighted compression (independent route) matches indexed distribution for available template D values  # noqa: E501
    windows = [tid for tid in oracle.template_order if tid not in unavailable_templates]
    units = list(case.units)
    margins = dict(case.margins)
    groups: dict[str, Counter[tuple[int, ...]]] = {}
    for h in sorted(margins):
        groups[h] = Counter()
    for u in units:
        key = tuple(
            [oracle.templates[w].per_unit_target_hits[u.key] for w in windows]
            + [oracle.templates[windows[0]].per_unit_ref_union_hits[u.key]]
        )
        groups[u.stratum][key] += 1

    def class_options(
        class_counts: Counter[tuple[int, ...]], margin: int
    ) -> list[tuple[tuple[int, ...], int]]:
        items = list(class_counts.items())
        out: list[tuple[tuple[int, ...], int]] = []
        from math import comb

        for ks in product(*(range(cn + 1) for _, cn in items)):
            if sum(ks) != margin:
                continue
            wgt = 1
            for (_, cn), k in zip(items, ks, strict=False):
                wgt *= comb(cn, k)
            vec = tuple(
                sum(v[i] * k for (v, _), k in zip(items, ks, strict=False))
                for i in range(len(items[0][0]))
            )
            out.append((vec, wgt))
        return out

    compressed: Counter[tuple[Fraction, ...]] = Counter()
    for choices in product(*(class_options(groups[h], margins[h]) for h in sorted(groups))):
        weight = 1
        vec = [0] * (len(windows) + 1)
        for part_vec, part_w in choices:
            weight *= part_w
            for i, v in enumerate(part_vec):
                vec[i] += v
        scores_vec = []
        for i, w in enumerate(windows):
            target_total = oracle.templates[w].total_target
            e = oracle.templates[w].total_ref_union
            scores_vec.append(Fraction(vec[i], target_total) - Fraction(vec[-1], e))
        compressed[tuple(scores_vec)] += weight
    indexed: Counter[tuple[Fraction, ...]] = Counter()
    for a in oracle.assignments:
        score_vector: list[Fraction] = []
        for w in windows:
            vals, _, _, status = _template_assignment_values(oracle, w)
            assert vals is not None and status == "ok"
            score_vector.append(vals[oracle.assignments.index(a)])
        indexed[tuple(score_vector)] += 1
    assert compressed == indexed
    assert sum(compressed.values()) == 9

    # complete per-assignment expectations for the corrected bank
    obs_idx = oracle.assignments.index(obs)
    table = _full_assignment_table(oracle)
    assert table["n_assignments"] == 9

    # observed row
    obs_row = table["rows"][obs_idx]
    assert [list(x) for x in obs_row["assignment"]] == [["A", "a0"], ["B", "b0"]]
    assert obs_row["whole_interval_raw"] == "1/10"
    assert obs_row["scan"]["value"] == "18/5"
    assert obs_row["scan"]["winner"] == "sub8:2:4-5"
    assert obs_row["scale_balanced"]["min_rank"] == "1"
    assert obs_row["scale_balanced"]["tail"] == "1/9"
    assert obs_row["scale_balanced"]["obs_ranks"] == {
        "9": 3,
        "5": 1,
        "4": 1,
        "3": 1,
        "2": 2,
        "1": 1,
    }
    assert obs_row["segmentation"]["value"] == "333072/64753"
    assert obs_row["segmentation"]["split"] == 6

    # tails over all assignments
    scan_tails = []
    raw_tails = []
    seg_tails = []
    for row in table["rows"]:
        scan_tails.append(row["scan"]["value"])
        raw_tails.append(row["whole_interval_raw"])
        seg_tails.append(row["segmentation"]["value"])
    # compute tails independently
    scan_vals = [_measured(r["scan"]["value"]) for r in table["rows"]]
    obs_scan = scan_vals[obs_idx]
    assert Fraction(sum(1 for v in scan_vals if v >= obs_scan), 9) == Fraction(1, 9)

    raw_vals = [_measured(r["whole_interval_raw"]) for r in table["rows"]]
    assert Fraction(sum(1 for v in raw_vals if v >= raw_vals[obs_idx]), 9) == Fraction(1, 3)

    seg_vals = [_measured(r["segmentation"]["value"]) for r in table["rows"]]
    assert Fraction(sum(1 for v in seg_vals if v >= seg_vals[obs_idx]), 9) == Fraction(1, 9)

    # scale balanced calibrated tail (min rank; extreme is <=)
    sb_ranks = []
    for _i, a in enumerate(oracle.assignments):  # noqa: B007
        sb_rank, _, _ = _scale_balanced_for_assignment(oracle, a)
        assert isinstance(sb_rank, Fraction)
        sb_ranks.append(sb_rank)
    assert Fraction(sum(1 for v in sb_ranks if v <= sb_ranks[obs_idx]), 9) == Fraction(1, 9)

    # winner changes across assignments (label-dependent selection)
    scan_winners = [r["scan"]["winner"] for r in table["rows"]]
    assert all(isinstance(w, str) for w in scan_winners)
    scan_winners = [w for w in scan_winners if isinstance(w, str)]
    assert len(set(scan_winners)) > 1
    assert "sub8:2:4-5" in scan_winners

    # segmentation splits change across assignments
    seg_splits = [r["segmentation"]["split"] for r in table["rows"]]
    assert all(isinstance(c, int) for c in seg_splits)
    seg_splits = [c for c in seg_splits if isinstance(c, int)]
    assert len(set(seg_splits)) > 1
    assert 6 in seg_splits


def test_reasoned_unavailability_and_zero_mass_vs_zero_variance(bank_case: BankFixture) -> None:
    case = bank_case

    # all-invalid: zero reference mass by moving fixed flanks away from all positions
    bad = case.model_copy(
        update={
            "fixed_left_flank": Flank(start=100, end=102),
            "fixed_right_flank": Flank(start=102, end=104),
            "units": tuple(
                u.model_copy(update={"ref_union": 0, "ref_left": 0, "ref_right": 0})
                for u in case.units
            ),
        }
    )
    oracle = _build_bank_oracle(bad)
    obs = oracle.observed
    raw = _raw_contrast_for_assignment(oracle, "full:2-12", obs)
    assert isinstance(raw, Unavailable)
    assert raw.reason == "zero_reference_mass"

    scan_val, scan_id, _ = _scan_for_assignment(oracle, obs)
    assert isinstance(scan_val, Unavailable)
    assert scan_val.reason == "all_templates_unavailable"
    assert isinstance(scan_id, Unavailable)

    sb_rank, sb_tail, _ = _scale_balanced_for_assignment(oracle, obs)
    assert isinstance(sb_rank, Unavailable)
    assert isinstance(sb_tail, Unavailable)

    seg_val, seg_c, _ = _segmentation_for_assignment(oracle, obs)
    assert isinstance(seg_val, Unavailable)
    assert isinstance(seg_c, Unavailable)

    # zero target mass only: event in a region with no unit positions
    bad2 = case.model_copy(
        update={
            "event": Event(start=50, end=60),
            "excluded": (),
            "windows": (
                WindowSpec(
                    template_id="full:50-60", kind="full", start=50, end=60, scale=10, source="full"
                ),
            ),
        }
    )
    oracle2 = _build_bank_oracle(bad2)
    raw2 = _raw_contrast_for_assignment(oracle2, "full:50-60", oracle2.observed)
    assert isinstance(raw2, Unavailable)
    assert raw2.reason == "zero_target_mass"

    # zero variance / deterministic statistic
    zero_var_units = (
        Unit(
            library="A",
            name="z1",
            stratum="S",
            selected=True,
            positions=(3,),
            hits={"t": 1, "__ref__t": 1},
        ),
        Unit(
            library="A",
            name="z2",
            stratum="S",
            selected=False,
            positions=(4,),
            hits={"t": 1, "__ref__t": 1},
        ),
    )
    assignments = _stratified_assignments(zero_var_units, {"S": 1})
    per = {("A", "z1"): Fraction(0), ("A", "z2"): Fraction(0)}  # t/T-e/E = 1/2-1/2
    vals, mu, var = _empirical_moments(per, assignments)
    assert vals == [Fraction(0), Fraction(0)]
    assert mu == Fraction(0)
    assert var == Fraction(0)
    r = _rank_inclusive(vals, Fraction(0), mu, var)
    assert isinstance(r.tail, Unavailable)
    assert r.tail.reason == "zero_variance"
    assert isinstance(r.standardized_sq, Unavailable)

    # valid exact zero contrast with positive denominators remains measurable zero
    units4 = (
        Unit(
            library="A",
            name="u1",
            stratum="S",
            selected=True,
            positions=(1,),
            hits={"t": 1, "__ref__t": 0},
        ),
        Unit(
            library="A",
            name="u2",
            stratum="S",
            selected=True,
            positions=(2,),
            hits={"t": 0, "__ref__t": 1},
        ),
        Unit(
            library="A",
            name="u3",
            stratum="S",
            selected=False,
            positions=(3,),
            hits={"t": 1, "__ref__t": 0},
        ),
        Unit(
            library="A",
            name="u4",
            stratum="S",
            selected=False,
            positions=(4,),
            hits={"t": 0, "__ref__t": 1},
        ),
    )
    as4 = _all_assignments_by_bitmask(units4, {"S": 2})
    per4 = {
        ("A", "u1"): Fraction(1, 2),
        ("A", "u2"): Fraction(-1, 2),
        ("A", "u3"): Fraction(1, 2),
        ("A", "u4"): Fraction(-1, 2),
    }
    vals4, mu4, var4 = _empirical_moments(per4, as4)
    assert vals4 is not None and mu4 is not None and var4 is not None
    assert mu4 == Fraction(0)
    assert var4 > 0
    a_zero = frozenset({("A", "u1"), ("A", "u2")})
    d_zero = sum((per4[k] for k in a_zero), Fraction(0))
    assert d_zero == Fraction(0)
    rr = _rank_inclusive(vals4, d_zero, mu4, var4)
    assert isinstance(rr.tail, Fraction)
    assert rr.centered == Fraction(0)
    assert rr.standardized_sq == Fraction(0)  # measurable zero, not unavailable


# --------------------------- F03: Holm ---------------------------


@dataclass(frozen=True)
class HolmMember:
    event_id: str
    p_value: Fraction | Unavailable
    rejected: bool
    threshold: Fraction | None
    reason: str


def holm_step_down_frozen_family(
    members: Sequence[tuple[str, Fraction | Unavailable]],
    alpha: Fraction,
) -> list[HolmMember]:
    """Frozen-family Holm step-down.

    - family size m is the total number of members (including unavailable).
    - unavailable members are non-rejections with explicit reasons.
    - valid p-values are sorted ascending; deterministic tie by original order.
    - stop after first non-rejection.
    """
    m = len(members)
    indexed = list(enumerate(members))
    valid = [(i, eid, p) for i, (eid, p) in indexed if isinstance(p, Fraction)]
    valid.sort(key=lambda x: (x[2], x[0]))
    invalid = {i for i, (_eid, p) in indexed if not isinstance(p, Fraction)}

    rejected_valid: set[int] = set()
    active = True
    thresholds: dict[int, Fraction] = {}
    for rank, (i, _eid, valid_p) in enumerate(valid, start=1):
        thr = alpha / Fraction(m - rank + 1, 1)
        thresholds[i] = thr
        if active and valid_p <= thr:
            rejected_valid.add(i)
        else:
            active = False

    out: list[HolmMember] = []
    for i, (eid, p) in indexed:
        if i in invalid:
            reason = p.reason if isinstance(p, Unavailable) else "unavailable"
            out.append(
                HolmMember(
                    event_id=eid,
                    p_value=p,
                    rejected=False,
                    threshold=None,
                    reason=f"untestable_non_rejection:{reason}",
                )
            )
        else:
            assert isinstance(p, Fraction)
            thr = thresholds[i]
            rej = i in rejected_valid
            out.append(
                HolmMember(
                    event_id=eid,
                    p_value=p,
                    rejected=rej,
                    threshold=thr,
                    reason="rejected" if rej else "not_rejected",
                )
            )
    return out


def test_holm_frozen_family_unavailable_member() -> None:
    members: list[tuple[str, Fraction | Unavailable]] = [
        ("evt_a", Fraction(1, 40)),
        ("evt_b", Unavailable("zero_variance")),
        ("evt_c", Fraction(1, 3)),
    ]
    res = holm_step_down_frozen_family(members, Fraction(1, 20))
    assert len(res) == 3
    assert res[0].event_id == "evt_a"
    assert res[0].rejected is False
    assert res[0].threshold == Fraction(1, 60)  # alpha/m = (1/20)/3
    assert res[1].event_id == "evt_b"
    assert res[1].rejected is False
    assert "untestable_non_rejection" in res[1].reason
    assert res[2].event_id == "evt_c"
    assert res[2].rejected is False

    # positive step-down witness: rejects a prefix and stops
    members2 = [
        ("e1", Fraction(1, 100)),
        ("e2", Fraction(1, 50)),
        ("e3", Fraction(1, 10)),
    ]
    res2 = holm_step_down_frozen_family(members2, Fraction(1, 20))
    assert [r.rejected for r in res2] == [True, True, False]
    assert res2[0].threshold == Fraction(1, 60)
    assert res2[1].threshold == Fraction(1, 40)
    assert res2[2].threshold == Fraction(1, 20)

    # mapping preserved
    assert [r.event_id for r in res2] == ["e1", "e2", "e3"]
    prefix = holm_step_down_frozen_family(
        [("first", Fraction(1, 100)), ("stop", Fraction(1, 30)), ("later", Fraction(1, 25))],
        Fraction(1, 20),
    )
    assert [r.rejected for r in prefix] == [True, False, False]
    assert prefix[2].threshold == Fraction(1, 20)
    assert prefix[2].p_value == Fraction(1, 25)
    tied = holm_step_down_frozen_family(
        [("z", Fraction(1, 40)), ("a", Fraction(1, 40))], Fraction(1, 20)
    )
    assert [(r.event_id, r.threshold, r.rejected) for r in tied] == [
        ("z", Fraction(1, 40), True),
        ("a", Fraction(1, 20), True),
    ]


# --------------------------- F03: mixed-null + directional ---------------------------


def test_mixed_null_holm_cannot_repair_invalid_marginal() -> None:
    # Reuse the 10-unit block structure from R1 concept but compute by independent oracle.
    units = (
        Unit(
            library="B1",
            name="t0",
            stratum="S",
            selected=False,
            positions=(0,),
            hits={"b1": 1, "__ref__b1": 0, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="t1",
            stratum="S",
            selected=False,
            positions=(1,),
            hits={"b1": 1, "__ref__b1": 0, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="t2",
            stratum="S",
            selected=False,
            positions=(2,),
            hits={"b1": 1, "__ref__b1": 0, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="r0",
            stratum="S",
            selected=False,
            positions=(10,),
            hits={"b1": 0, "__ref__b1": 1, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="r1",
            stratum="S",
            selected=False,
            positions=(11,),
            hits={"b1": 0, "__ref__b1": 1, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="r2",
            stratum="S",
            selected=False,
            positions=(12,),
            hits={"b1": 0, "__ref__b1": 1, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B2",
            name="t0",
            stratum="S",
            selected=True,
            positions=(20,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 1, "__ref__b2": 0},
        ),
        Unit(
            library="B2",
            name="t1",
            stratum="S",
            selected=True,
            positions=(21,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 1, "__ref__b2": 0},
        ),
        Unit(
            library="B2",
            name="r0",
            stratum="S",
            selected=False,
            positions=(30,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 0, "__ref__b2": 1},
        ),
        Unit(
            library="B2",
            name="r1",
            stratum="S",
            selected=False,
            positions=(31,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 0, "__ref__b2": 1},
        ),
    )
    margins = {"S": 5}
    assignments = _all_assignments_by_bitmask(units, margins)
    assert len(assignments) == 252

    def per_unit(template: str, ref: str) -> dict[Key, Fraction]:
        total_t = sum(u.hits[template] for u in units)
        total_e = sum(u.hits[ref] for u in units)
        return {
            u.key: Fraction(u.hits[template], total_t) - Fraction(u.hits[ref], total_e)
            for u in units
        }

    b1 = per_unit("b1", "__ref__b1")
    b2 = per_unit("b2", "__ref__b2")
    vals1, mu1, var1 = _empirical_moments(b1, assignments)
    vals2, mu2, var2 = _empirical_moments(b2, assignments)
    assert vals1 is not None and vals2 is not None and mu1 is not None and mu2 is not None
    assert var1 is not None and var2 is not None
    assert mu1 == 0 and mu2 == 0
    assert var1 == Fraction(5, 27)
    assert var2 == Fraction(5, 18)

    observed = frozenset({("B1", "t0"), ("B1", "t1"), ("B1", "t2"), ("B2", "t0"), ("B2", "t1")})
    obs_idx = assignments.index(observed)
    obs_scan = max((vals1[obs_idx] - mu1) ** 2 / var1, (vals2[obs_idx] - mu2) ** 2 / var2)
    assert obs_scan == Fraction(27, 5)
    scan_vals = _joint_scan_values(vals1, vals2, mu1, mu2, var1, var2)
    assert Fraction(sum(1 for v in scan_vals if v >= obs_scan), 252) == Fraction(12, 252)

    # Conditioned true-null local block1
    b2_targets = frozenset({("B2", "t0"), ("B2", "t1")})
    b2_refs = frozenset({("B2", "r0"), ("B2", "r1")})
    conditioned = [a for a in assignments if b2_targets.issubset(a) and a.isdisjoint(b2_refs)]
    assert len(conditioned) == 20

    # Promoted complete-null local p-value (WRONG): full-scan tail of each conditioned assignment
    promoted = []
    for a in conditioned:
        i = assignments.index(a)
        promoted.append(Fraction(sum(1 for v in scan_vals if v >= scan_vals[i]), 252))
    # actual computed: 1/21 twice, 4/21 eighteen times (all > 1/20 except the two 1/21)
    assert promoted.count(Fraction(1, 21)) == 2
    assert all(p == Fraction(4, 21) for p in promoted if p != Fraction(1, 21))

    # Distinct promotion: evaluate the same max-scan null at the local score,
    # not at the observed global maximum.
    local_promoted = [
        Fraction(sum(v >= (vals1[assignments.index(a)] - mu1) ** 2 / var1 for v in scan_vals), 252)
        for a in conditioned
    ]
    assert Counter(local_promoted) == {Fraction(1, 21): 2, Fraction(1): 18}
    assert Counter(promoted) == {Fraction(1, 21): 2, Fraction(4, 21): 18}

    # Valid local p-values for block1 under local margin
    block1_units = tuple(u for u in units if u.library == "B1")
    block1_assignments = _stratified_assignments(block1_units, {"S": 3})
    assert len(block1_assignments) == 20
    b1_only = {u.key: b1[u.key] for u in block1_units}
    b1_vals_local, b1_mu_local, b1_var_local = _empirical_moments(b1_only, block1_assignments)
    assert b1_vals_local is not None and b1_mu_local is not None
    assert b1_mu_local == Fraction(0)
    assert b1_var_local == Fraction(1, 5)
    b1_local_scores = [abs(v - b1_mu_local) for v in b1_vals_local]  # centered absolute contrast
    valid = []
    for a in conditioned:
        a1 = frozenset(x for x in a if x[0] == "B1")
        idx = block1_assignments.index(a1)
        obs = b1_local_scores[idx]
        valid.append(Fraction(sum(1 for v in b1_local_scores if v >= obs), 20))
    assert valid.count(Fraction(1, 10)) == 2
    assert all(p == Fraction(1, 1) for p in valid if p != Fraction(1, 10))
    assert min(valid) == Fraction(1, 10)  # no rejection at 0.05 possible? 1/10 > 1/20

    # Distinctly alternative event with valid p=1/100 under its own null.
    # 100 equally likely assignments/ranks, unique most extreme.
    alt_null_p_values = [Fraction(1, 100)] + [Fraction(i, 100) for i in range(2, 101)]
    # under null, each rank is equally likely; observed extreme gives p=1/100.
    assert min(alt_null_p_values) == Fraction(1, 100)
    # validity under null: P(p <= alpha) <= alpha
    for alpha in alt_null_p_values:
        assert Fraction(sum(1 for p in alt_null_p_values if p <= alpha), 100) <= alpha
    # stipulated alternative: observed is the extreme assignment => p=1/100
    alt_observed_p = Fraction(1, 100)

    # Enumerate joint law over 20 conditioned allocations; alternative is independent and observed extreme.  # noqa: E501
    alpha = Fraction(1, 20)
    true_null_rejections_promoted = 0
    true_null_rejections_valid = 0
    for p_promoted, p_valid in zip(promoted, valid, strict=False):
        # actual Holm with promoted marginal
        res_promoted = holm_step_down_frozen_family(
            [("alt_global_max", alt_observed_p), ("b1", p_promoted)], alpha
        )
        # alternative is rejected first
        assert res_promoted[0].rejected is True
        assert res_promoted[0].threshold == Fraction(1, 40)
        # local threshold for second is alpha
        assert res_promoted[1].threshold == Fraction(1, 20)
        if res_promoted[1].rejected:
            true_null_rejections_promoted += 1

        res_valid = holm_step_down_frozen_family(
            [("alt_global_max", alt_observed_p), ("b1", p_valid)], alpha
        )
        assert res_valid[0].rejected is True
        if res_valid[1].rejected:
            true_null_rejections_valid += 1

    assert true_null_rejections_promoted == 2
    assert Fraction(true_null_rejections_promoted, 20) == Fraction(2, 20)
    assert true_null_rejections_valid == 0
    assert Fraction(true_null_rejections_valid, 20) == Fraction(0, 1)

    # The second invalid target is evaluated in its own explicitly named family.
    # Alternative event has a separate, fixed 100-rank null law and stipulated
    # extreme assignment under the alternative; joint mixed law has 20 outcomes.
    local_rejections = valid_rejections = 0
    for invalid_p, valid_p in zip(local_promoted, valid, strict=True):
        wrong = holm_step_down_frozen_family(
            [("alt_local_score", alt_observed_p), ("b1", invalid_p)], alpha
        )
        right = holm_step_down_frozen_family(
            [("alt_local_score", alt_observed_p), ("b1", valid_p)], alpha
        )
        assert wrong[0].event_id == right[0].event_id == "alt_local_score"
        assert wrong[0].threshold == right[0].threshold == Fraction(1, 40)
        assert wrong[0].rejected and right[0].rejected
        assert wrong[1].threshold == right[1].threshold == Fraction(1, 20)
        local_rejections += int(wrong[1].rejected)
        valid_rejections += int(right[1].rejected)
    assert local_rejections == 2 and valid_rejections == 0
    assert sum(p <= alpha for p in local_promoted) == sum(p <= alpha for p in promoted) == 2
    assert sum(p <= alpha for p in valid) == 0

    # Do not claim (1/21,1/3) rejects under actual Holm
    bad_pair = holm_step_down_frozen_family([("a", Fraction(1, 21)), ("b", Fraction(1, 3))], alpha)
    assert [r.rejected for r in bad_pair] == [False, False]


def test_eight_unit_joint_scan_control() -> None:
    # 8 units, one stratum, margin 4. 70 assignments.
    unit_list: list[Unit] = []
    t1_target = {0, 1, 2, 3}
    t2_target = {0, 1, 2, 4}
    for i in range(8):
        unit_list.append(
            Unit(
                library="L",
                name=f"u{i}",
                stratum="S",
                selected=(i in {0, 1, 2, 3}),
                positions=(i,),
                hits={
                    "t1": 1 if i in t1_target else 0,
                    "__ref__t1": 0 if i in t1_target else 1,
                    "t2": 1 if i in t2_target else 0,
                    "__ref__t2": 0 if i in t2_target else 1,
                },
            )
        )
    units = tuple(unit_list)
    margins = {"S": 4}
    assignments = _all_assignments_by_bitmask(units, margins)
    assert len(assignments) == 70
    # bitmask route == combinatorial
    keys = [u.key for u in units]
    by_mask = [
        frozenset(keys[i] for i in range(8) if (mask >> i) & 1)
        for mask in range(1 << 8)
        if bin(mask).count("1") == 4
    ]
    assert sorted(sorted(a) for a in by_mask) == sorted(sorted(a) for a in assignments)

    def per(t: str, ref: str) -> dict[Key, Fraction]:
        T = sum(u.hits[t] for u in units)
        E = sum(u.hits[ref] for u in units)
        return {u.key: Fraction(u.hits[t], T) - Fraction(u.hits[ref], E) for u in units}

    p1 = per("t1", "__ref__t1")
    p2 = per("t2", "__ref__t2")
    v1, mu1, var1 = _empirical_moments(p1, assignments)
    v2, mu2, var2 = _empirical_moments(p2, assignments)
    assert v1 is not None and v2 is not None and mu1 is not None and mu2 is not None
    assert var1 is not None and var2 is not None
    assert mu1 == 0 and mu2 == 0
    assert var1 == Fraction(1, 7)
    assert var2 == Fraction(1, 7)
    # cross-covariance empirical
    cov = sum(
        ((v1[i] - mu1) * (v2[i] - mu2) for i in range(len(assignments))), Fraction(0)
    ) / Fraction(len(assignments), 1)
    assert cov == Fraction(1, 14)

    obs = frozenset(u.key for u in units if u.selected)
    obs_i = assignments.index(obs)
    assert v1[obs_i] == Fraction(1, 1)
    assert v2[obs_i] == Fraction(1, 2)

    # single window tail
    r1 = _rank_inclusive(v1, v1[obs_i], mu1, var1)
    assert r1.exceeds == 2 and r1.tail == Fraction(2, 70)

    # joint scan
    scan_vals = _joint_scan_values(v1, v2, mu1, mu2, var1, var2)
    _compare_joint_integer_reference(
        units,
        assignments,
        v1,
        v2,
        scan_vals,
        4,
        ({0, 1, 2, 3}, {4, 5, 6, 7}),
        ({0, 1, 2, 4}, {3, 5, 6, 7}),
    )
    obs_scan = scan_vals[obs_i]
    assert obs_scan == Fraction(7, 1)
    assert Fraction(sum(1 for v in scan_vals if v >= obs_scan), 70) == Fraction(4, 70)
    assert isinstance(r1.tail, Fraction)
    assert r1.tail <= Fraction(1, 20)
    assert Fraction(sum(1 for v in scan_vals if v >= obs_scan), 70) > Fraction(1, 20)

    # fixed filter predeclared t1 only
    assert r1.tail == Fraction(2, 70)

    # separate-template shuffles break joint assignment
    bad_joint = [max(((d1 - mu1) ** 2 / var1), ((d2 - mu2) ** 2 / var2)) for d1 in v1 for d2 in v2]
    assert len(bad_joint) == 4900
    bad_tail = Fraction(sum(1 for v in bad_joint if v >= obs_scan), 4900)
    assert bad_tail == Fraction(276, 4900)


def test_ten_unit_complete_null_conditioned_and_holm() -> None:
    units = (
        Unit(
            library="B1",
            name="t0",
            stratum="S",
            selected=False,
            positions=(0,),
            hits={"b1": 1, "__ref__b1": 0, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="t1",
            stratum="S",
            selected=False,
            positions=(1,),
            hits={"b1": 1, "__ref__b1": 0, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="t2",
            stratum="S",
            selected=False,
            positions=(2,),
            hits={"b1": 1, "__ref__b1": 0, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="r0",
            stratum="S",
            selected=False,
            positions=(10,),
            hits={"b1": 0, "__ref__b1": 1, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="r1",
            stratum="S",
            selected=False,
            positions=(11,),
            hits={"b1": 0, "__ref__b1": 1, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B1",
            name="r2",
            stratum="S",
            selected=False,
            positions=(12,),
            hits={"b1": 0, "__ref__b1": 1, "b2": 0, "__ref__b2": 0},
        ),
        Unit(
            library="B2",
            name="t0",
            stratum="S",
            selected=True,
            positions=(20,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 1, "__ref__b2": 0},
        ),
        Unit(
            library="B2",
            name="t1",
            stratum="S",
            selected=True,
            positions=(21,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 1, "__ref__b2": 0},
        ),
        Unit(
            library="B2",
            name="r0",
            stratum="S",
            selected=False,
            positions=(30,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 0, "__ref__b2": 1},
        ),
        Unit(
            library="B2",
            name="r1",
            stratum="S",
            selected=False,
            positions=(31,),
            hits={"b1": 0, "__ref__b1": 0, "b2": 0, "__ref__b2": 1},
        ),
    )
    margins = {"S": 5}
    assignments = _all_assignments_by_bitmask(units, margins)
    assert len(assignments) == 252

    def per(template: str, ref: str, us: tuple[Unit, ...] = units) -> dict[Key, Fraction]:
        T = sum(u.hits[template] for u in us)
        E = sum(u.hits[ref] for u in us)
        return {u.key: Fraction(u.hits[template], T) - Fraction(u.hits[ref], E) for u in us}

    p1 = per("b1", "__ref__b1")
    p2 = per("b2", "__ref__b2")
    v1, mu1, var1 = _empirical_moments(p1, assignments)
    v2, mu2, var2 = _empirical_moments(p2, assignments)
    assert v1 is not None and v2 is not None and mu1 is not None and mu2 is not None
    assert var1 is not None and var2 is not None
    assert var1 == Fraction(5, 27)
    assert var2 == Fraction(5, 18)
    obs = frozenset({("B1", "t0"), ("B1", "t1"), ("B1", "t2"), ("B2", "t0"), ("B2", "t1")})
    obs_i = assignments.index(obs)
    obs_scan = max((v1[obs_i] - mu1) ** 2 / var1, (v2[obs_i] - mu2) ** 2 / var2)
    scan_vals = _joint_scan_values(v1, v2, mu1, mu2, var1, var2)
    _compare_joint_integer_reference(
        units, assignments, v1, v2, scan_vals, 5, ({0, 1, 2}, {3, 4, 5}), ({6, 7}, {8, 9})
    )
    assert Fraction(sum(1 for v in scan_vals if v >= obs_scan), 252) == Fraction(12, 252)

    # conditioned local block1
    b2_targets = frozenset({("B2", "t0"), ("B2", "t1")})
    b2_refs = frozenset({("B2", "r0"), ("B2", "r1")})
    conditioned = [a for a in assignments if b2_targets.issubset(a) and a.isdisjoint(b2_refs)]
    assert len(conditioned) == 20
    # invalid reuse of complete-null cutoff -> 2/20 reject
    local_exceeds_invalid = sum(
        1 for a in conditioned if ((v1[assignments.index(a)] - mu1) ** 2 / var1) >= obs_scan
    )
    assert Fraction(local_exceeds_invalid, 20) == Fraction(2, 20)

    # valid local margin
    block1_units = tuple(u for u in units if u.library == "B1")
    b1_local_as = _stratified_assignments(block1_units, {"S": 3})
    assert len(b1_local_as) == 20
    b1_only = {u.key: p1[u.key] for u in block1_units}
    b1v, b1mu, b1var = _empirical_moments(b1_only, b1_local_as)
    assert b1v is not None and b1mu is not None and b1var is not None
    assert b1var == Fraction(1, 5)
    b1_obs = sum(
        (b1_only[k] for k in frozenset({("B1", "t0"), ("B1", "t1"), ("B1", "t2")})), Fraction(0)
    )
    r = _rank_inclusive(b1v, b1_obs, b1mu, b1var)
    assert r.tail == Fraction(2, 20)
    # minimum attainable two-sided inclusive p is 2/20
    all_tails = []
    for val in b1v:
        rr = _rank_inclusive(b1v, val, b1mu, b1var)
        assert isinstance(rr.tail, Fraction)
        all_tails.append(rr.tail)
    assert min(all_tails) == Fraction(2, 20)


def test_directional_conjunction_nonuniform_and_partial_null() -> None:
    # Canonical 20-unit example (literal observations)
    units = ((4, 1, 1), (1, 4, 1), (1, 1, 4)) + ((2, 2, 2),) * 17
    assert len(units) == 20
    # component scores derived from observations (body-left, body-right raw difference)
    bl = [Fraction(b - left, 1) for b, left, _r in units]
    br = [Fraction(b - right, 1) for b, _l, right in units]

    def one_sided(values: Sequence[Fraction], obs: Fraction, side: str) -> Fraction:
        if side == "positive":
            return Fraction(sum(1 for v in values if v >= obs), len(values))
        return Fraction(sum(1 for v in values if v <= obs), len(values))

    obs_bl, obs_br = bl[0], br[0]
    p_l_pos = one_sided(bl, obs_bl, "positive")
    p_r_pos = one_sided(br, obs_br, "positive")
    p_l_neg = one_sided(bl, obs_bl, "negative")
    p_r_neg = one_sided(br, obs_br, "negative")
    assert p_l_pos == Fraction(1, 20)
    assert p_r_pos == Fraction(1, 20)
    p_positive_conjunction, p_negative_conjunction, p_two_dir = _directional_conjunction(
        p_l_pos, p_r_pos, p_l_neg, p_r_neg
    )
    assert p_negative_conjunction == Fraction(1)
    assert p_positive_conjunction == Fraction(1, 20)
    assert p_two_dir == Fraction(1, 10)
    assert p_positive_conjunction <= Fraction(1, 20)
    assert p_two_dir > Fraction(1, 20)

    # nonuniform law
    alt_p = [Fraction(1, 5), Fraction(1, 5), Fraction(1, 5)] + [Fraction(2, 85)] * 17
    assert sum(alt_p, Fraction(0)) == 1
    # equal means
    for probs in ([Fraction(1, 20)] * 20, alt_p):
        assert sum(p * Fraction(u[0], 1) for p, u in zip(probs, units, strict=False)) == Fraction(
            2, 1
        )
        assert sum(p * Fraction(u[1], 1) for p, u in zip(probs, units, strict=False)) == Fraction(
            2, 1
        )
        assert sum(p * Fraction(u[2], 1) for p, u in zip(probs, units, strict=False)) == Fraction(
            2, 1
        )
        assert sum(p * s for p, s in zip(probs, bl, strict=False)) == 0
        assert sum(p * s for p, s in zip(probs, br, strict=False)) == 0

    # positive rejection region under uniform null
    rej_pos = [
        _directional_conjunction(
            one_sided(bl, bl[i], "positive"),
            one_sided(br, br[i], "positive"),
            one_sided(bl, bl[i], "negative"),
            one_sided(br, br[i], "negative"),
        )[0]
        <= Fraction(1, 20)
        for i in range(20)
    ]
    assert rej_pos == [True] + [False] * 19
    rej_prob_pos = sum(p for p, r in zip(alt_p, rej_pos, strict=False) if r)
    assert rej_prob_pos == Fraction(1, 5)

    # two-direction rejection probability at 0.05 is zero in this fixture
    rej_two = []
    for i in range(20):
        _, _, two = _directional_conjunction(
            one_sided(bl, bl[i], "positive"),
            one_sided(br, br[i], "positive"),
            one_sided(bl, bl[i], "negative"),
            one_sided(br, br[i], "negative"),
        )
        rej_two.append(two <= Fraction(1, 20))
    assert rej_two[0] is False
    rej_prob_two = sum(p for p, r in zip(alt_p, rej_two, strict=False) if r)
    assert rej_prob_two == Fraction(0, 1)
    assert rej_prob_two != rej_prob_pos


def test_full_assignment_keyed_mapping_catches_swap(bank_case: BankFixture) -> None:
    case = bank_case
    oracle = _build_bank_oracle(case)
    table = _full_assignment_table(oracle)
    # Full keyed mapping (independent oracle expected values). A swap of two non-observed
    # assignments preserves observed/multiset/winner-set but must fail this mapping.
    expected = {
        (("A", "a0"), ("B", "b0")): {
            "raw": "1/10",
            "scan": "18/5",
            "winner": "sub8:2:4-5",
            "sb_rank": "1",
            "sb_tail": "1/9",
            "seg": "333072/64753",
            "split": 6,
        },
        (("A", "a1"), ("B", "b0")): {
            "raw": "1/40",
            "scan": "225/106",
            "winner": "sub4:shift0:3-5",
            "sb_rank": "3",
            "sb_tail": "8/9",
            "seg": "17577/5017",
            "split": 9,
        },
        (("A", "a2"), ("B", "b0")): {
            "raw": "1/40",
            "scan": "225/106",
            "winner": "sub4:shift0:3-5",
            "sb_rank": "3",
            "sb_tail": "8/9",
            "seg": "17577/5017",
            "split": 9,
        },
        (("A", "a0"), ("B", "b1")): {
            "raw": "1/30",
            "scan": "24/7",
            "winner": "sub4:0:2-4",
            "sb_rank": "2",
            "sb_tail": "4/9",
            "seg": "1776/371",
            "split": 4,
        },
        (("A", "a1"), ("B", "b1")): {
            "raw": "13/120",
            "scan": "507/206",
            "winner": "full:2-12",
            "sb_rank": "2",
            "sb_tail": "4/9",
            "seg": "153/53",
            "split": 11,
        },
        (("A", "a2"), ("B", "b1")): {
            "raw": "13/120",
            "scan": "507/206",
            "winner": "full:2-12",
            "sb_rank": "2",
            "sb_tail": "4/9",
            "seg": "153/53",
            "split": 11,
        },
        (("A", "a0"), ("B", "b2")): {
            "raw": "1/12",
            "scan": "162/101",
            "winner": "sub2:shift0:4-9",
            "sb_rank": "4",
            "sb_tail": "1",
            "seg": "50724/11713",
            "split": 10,
        },
        (("A", "a1"), ("B", "b2")): {
            "raw": "1/120",
            "scan": "5/2",
            "winner": "sub4:shift1:5-8",
            "sb_rank": "3",
            "sb_tail": "8/9",
            "seg": "60597/64753",
            "split": 6,
        },
        (("A", "a2"), ("B", "b2")): {
            "raw": "1/120",
            "scan": "5/2",
            "winner": "sub4:shift1:5-8",
            "sb_rank": "3",
            "sb_tail": "8/9",
            "seg": "60597/64753",
            "split": 6,
        },
    }
    got: dict[tuple[Key, ...], dict[str, str | int]] = {}
    for row in table["rows"]:
        k = tuple(row["assignment"])
        raw = row["whole_interval_raw"]
        scan_value = row["scan"]["value"]
        winner = row["scan"]["winner"]
        rank = row["scale_balanced"]["min_rank"]
        tail = row["scale_balanced"]["tail"]
        seg_value = row["segmentation"]["value"]
        split = row["segmentation"]["split"]
        assert isinstance(raw, str) and isinstance(scan_value, str) and isinstance(winner, str)
        assert isinstance(rank, str) and isinstance(tail, str) and isinstance(seg_value, str)
        assert isinstance(split, int)
        got[k] = {
            "raw": raw,
            "scan": scan_value,
            "winner": winner,
            "sb_rank": rank,
            "sb_tail": tail,
            "seg": seg_value,
            "split": split,
        }
    assert got == expected

    # explicit R2 swap mutant pair (non-observed, distinct outputs)
    a = (("A", "a1"), ("B", "b0"))
    b = (("A", "a0"), ("B", "b1"))
    assert a != b
    assert got[a] != got[b]
    swapped = dict(got)
    swapped[a], swapped[b] = swapped[b], swapped[a]
    # observed unchanged, multiset unchanged, winner set unchanged
    obs = (("A", "a0"), ("B", "b0"))
    assert swapped[obs] == expected[obs]
    assert sorted(swapped.values(), key=str) == sorted(expected.values(), key=str)
    assert {v["winner"] for v in swapped.values()} == {v["winner"] for v in expected.values()}
    # but keyed mapping differs (this is what catches the mutant)
    assert swapped != expected


# R3: independently derive the full finite assignment map from literal footprints.
@dataclass(frozen=True)
class ReferenceValues:
    hits: dict[Key, int]
    reference_hits: dict[Key, int]
    values: dict[Assignment, Fraction]
    mean: Fraction | None
    variance: Fraction | None
    reason: str

    def squared(self, label: Assignment) -> Fraction:
        assert self.mean is not None and self.variance is not None and self.variance > 0
        return (self.values[label] - self.mean) ** 2 / self.variance


def _reference_values(
    footprints: dict[Key, set[int]],
    target: set[int],
    reference: set[int],
    labels: Sequence[Assignment],
) -> ReferenceValues:
    # Direct selected mass, not addition of the tested per-unit score vector.
    t = {key: len(p & target) for key, p in footprints.items()}
    r = {key: len(p & reference) for key, p in footprints.items()}
    T, E = sum(t.values()), sum(r.values())
    if not T or not E:
        reason = (
            "zero_target_and_reference_mass"
            if not T and not E
            else "zero_target_mass"
            if not T
            else "zero_reference_mass"
        )
        return ReferenceValues(t, r, {}, None, None, reason)
    values = {
        label: Fraction(sum(t[key] for key in label), T) - Fraction(sum(r[key] for key in label), E)
        for label in labels
    }
    mean = sum(values.values(), Fraction(0)) / len(labels)
    # E[D²] − E[D]², rather than candidate's centered-squares implementation.
    var = sum((v * v for v in values.values()), Fraction(0)) / len(labels) - mean * mean
    return ReferenceValues(t, r, values, mean, var, "ok" if var else "zero_variance")


def _reference_bank(case: BankFixture) -> tuple[dict[str, set[int]], list[UntestableWindow]]:
    start, end = case.event.start, case.event.end
    span = end - start
    intervals = [(f"full:{start}-{end}", start, end)]
    for divisions in case.subdivisions:
        for shift in (Fraction(0), Fraction(1, 2)):
            for i in range(divisions - int(shift > 0)):
                a = start + int(Fraction(span, divisions) * (i + shift))
                b = start + int(Fraction(span, divisions) * (i + shift + 1))
                index = str(i) if shift == 0 else f"shift{i}"
                intervals.append((f"sub{divisions}:{index}:{a}-{b}", a, b))
    kept: dict[str, set[int]] = {}
    rejected: list[UntestableWindow] = []
    for name, a, b in intervals:
        sup = set(range(a, b)).difference(case.excluded)
        if not sup or sup in kept.values():
            rejected.append(
                {
                    "template_id": name,
                    "start": a,
                    "end": b,
                    "reason": "duplicate_support" if sup else "empty_after_mask",
                }
            )
        else:
            kept[name] = sup
    return kept, rejected


type RankEvidence = tuple[Fraction, Fraction, Fraction, Fraction, Fraction, int, int, Fraction]


def _reference_rank(values: ReferenceValues, label: Assignment) -> RankEvidence:
    assert values.mean is not None and values.variance is not None
    d = values.values[label]
    centered = d - values.mean
    dist = abs(centered)
    magnitudes = [abs(v - values.mean) for v in values.values.values()]
    exceed = len([v for v in magnitudes if v >= dist])
    tied = magnitudes.count(dist)
    return (
        d,
        values.mean,
        values.variance,
        centered,
        values.squared(label),
        exceed,
        tied,
        Fraction(exceed, len(magnitudes)),
    )


@dataclass(frozen=True)
class FullReference:
    table: AssignmentTable
    templates: dict[str, ReferenceValues]
    labels: list[Assignment]
    scale_scores: dict[Assignment, dict[str, Fraction]]
    scan_scores: dict[Assignment, dict[str, Fraction]]
    split_scores: dict[Assignment, dict[int, Fraction]]
    covariances: dict[tuple[str, str], Fraction]


def _independent_full_reference(case: BankFixture) -> FullReference:
    footprints = {(unit.library, unit.name): set(unit.positions) for unit in case.units}
    roster = {
        h: [(u.library, u.name) for u in case.units if u.stratum == h] for h in sorted(case.margins)
    }
    labels = [
        frozenset(k for group in choice for k in group)
        for choice in product(*(combinations(keys, case.margins[h]) for h, keys in roster.items()))
    ]
    left = set(range(case.fixed_left_flank.start, case.fixed_left_flank.end))
    right = set(range(case.fixed_right_flank.start, case.fixed_right_flank.end))
    reference = left.union(right)
    supports, dropped = _reference_bank(case)
    assert dropped == list(case.untestable)
    assert len(supports) == 19 and len(labels) == 9
    tables = {
        name: _reference_values(footprints, sup, reference, labels)
        for name, sup in supports.items()
    }
    scan_scores = {
        label: {
            name: table.squared(label) for name, table in tables.items() if table.reason == "ok"
        }
        for label in labels
    }
    scales = sorted({len(s) for s in supports.values()})
    scale_scores = {
        label: {
            str(scale): max(v for name, v in scores.items() if len(supports[name]) == scale)
            for scale in scales
        }
        for label, scores in scan_scores.items()
    }
    ranks = {
        label: {
            scale: sum(1 for other in labels if scale_scores[other][scale] >= score)
            for scale, score in scale_scores[label].items()
        }
        for label in labels
    }
    min_ranks = {label: min(rs.values()) for label, rs in ranks.items()}
    split_scores: dict[Assignment, dict[int, Fraction]] = {label: {} for label in labels}
    for c in range(case.event.start + 1, case.event.end):
        t1 = _reference_values(
            footprints, set(range(case.event.start, c)) - set(case.excluded), reference, labels
        )
        t2 = _reference_values(
            footprints, set(range(c, case.event.end)) - set(case.excluded), reference, labels
        )
        if t1.reason == t2.reason == "ok":
            for label in labels:
                split_scores[label][c] = t1.squared(label) + t2.squared(label)
    rows: list[AssignmentRow] = []
    for label in labels:
        templates: dict[str, TemplateRow] = {}
        for name, ref in tables.items():
            if ref.reason != "ok":
                templates[name] = {"status": ref.reason}
                continue
            d, mean, var, centered, sq, _, _, _ = _reference_rank(ref, label)
            templates[name] = {
                "status": "ok",
                "D": str(d),
                "mean": str(mean),
                "variance": str(var),
                "centered": str(centered),
                "std_sq": str(sq),
                "raw_abs_contrast": str(abs(centered)),
            }
        full = tables["full:2-12"]
        assert full.mean is not None
        scan = scan_scores[label]
        split = split_scores[label]
        max_scan, max_split = max(scan.values()), max(split.values())
        rank = min_ranks[label]
        encoded_ranks: dict[str, int | str] = dict(ranks[label])
        rows.append(
            {
                "assignment": sorted(label),
                "templates": templates,
                "whole_interval_raw": str(abs(full.values[label] - full.mean)),
                "scan": {
                    "value": str(max_scan),
                    "winner": next(name for name, value in scan.items() if value == max_scan),
                    "considered": len(scan),
                },
                "scale_balanced": {
                    "min_rank": str(rank),
                    "tail": str(Fraction(sum(r <= rank for r in min_ranks.values()), len(labels))),
                    "obs_ranks": encoded_ranks,
                },
                "segmentation": {
                    "value": str(max_split),
                    "split": next(c for c, v in split.items() if v == max_split),
                    "considered": len(split),
                },
            }
        )
    covariances: dict[tuple[str, str], Fraction] = {}
    for name, x in tables.items():
        if x.mean is None:
            continue
        for other, y in tables.items():
            if y.mean is None:
                continue
            covariances[name, other] = (
                sum((x.values[a] * y.values[a] for a in labels), Fraction(0)) / len(labels)
                - x.mean * y.mean
            )
    return FullReference(
        {"n_assignments": len(labels), "rows": rows},
        tables,
        labels,
        scale_scores,
        scan_scores,
        split_scores,
        covariances,
    )


def test_complete_independent_assignment_table(bank_case: BankFixture) -> None:
    expected = _independent_full_reference(bank_case)
    actual_oracle = _build_bank_oracle(bank_case)
    actual = _full_assignment_table(actual_oracle)
    expected_rows = {tuple(row["assignment"]): row for row in expected.table["rows"]}
    actual_rows = {tuple(row["assignment"]): row for row in actual["rows"]}
    assert actual["n_assignments"] == expected.table["n_assignments"] == 9
    assert set(actual_rows) == set(expected_rows)
    assert len(actual["rows"]) == len(actual_rows)
    for key, reference_row in expected_rows.items():
        assert actual_rows[key] == reference_row, ("assignment table", key)
    # Compare independent per-template numerator, denominator, assignment ranks and covariance.
    actual_values: dict[str, tuple[list[Fraction], Fraction, Fraction]] = {}
    left = set(range(bank_case.fixed_left_flank.start, bank_case.fixed_left_flank.end))
    right = set(range(bank_case.fixed_right_flank.start, bank_case.fixed_right_flank.end))
    for unit in bank_case.units:
        assert unit.ref_left == len(set(unit.positions) & left)
        assert unit.ref_right == len(set(unit.positions) & right)
        assert unit.ref_union == len(set(unit.positions) & (left | right))
    for name, ref in expected.templates.items():
        actual_template = actual_oracle.templates[name]
        assert actual_template.per_unit_target_hits == ref.hits
        assert actual_template.per_unit_ref_union_hits == ref.reference_hits
        assert actual_template.total_target == sum(ref.hits.values())
        assert actual_template.total_ref_union == sum(ref.reference_hits.values())
        values, mu, var, reason = _template_assignment_values(actual_oracle, name)
        assert reason == ref.reason
        if ref.mean is None:
            assert (values, mu, var) == (None, None, None)
            continue
        assert values is not None and mu is not None and var is not None
        actual_values[name] = values, mu, var
        for label in expected.labels:
            rank = _rank_inclusive(values, values[actual_oracle.assignments.index(label)], mu, var)
            assert (
                rank.observed,
                rank.mean,
                rank.variance,
                rank.centered,
                rank.standardized_sq,
                rank.exceeds,
                rank.ties,
                rank.tail,
            ) == _reference_rank(ref, label), (label, name)
    for (x, y), cov in expected.covariances.items():
        xv, xm, _ = actual_values[x]
        yv, ym, _ = actual_values[y]
        actual_cov = sum(
            ((a - xm) * (b - ym) for a, b in zip(xv, yv, strict=True)), Fraction(0)
        ) / len(xv)
        assert actual_cov == cov, (x, y)
    for label in expected.labels:
        scan_value, _, scan_detail = _scan_for_assignment(actual_oracle, label)
        ref_scan = expected.scan_scores[label]
        assert scan_detail["scores"] == ref_scan
        assert scan_detail["ties"] == [
            n for n, v in ref_scan.items() if v == max(ref_scan.values())
        ]
        scale_rank, _, scale_detail = _scale_balanced_for_assignment(actual_oracle, label)
        assert scale_detail["maxima"] == expected.scale_scores[label]
        assert isinstance(scale_rank, Fraction)
        seg_value, _, seg_detail = _segmentation_for_assignment(actual_oracle, label)
        ref_split = expected.split_scores[label]
        assert seg_detail["scores"] == ref_split
        assert seg_detail["ties"] == [
            c for c, v in ref_split.items() if v == max(ref_split.values())
        ]
        # Procedure-specific inclusive tails for each label; reference law built independently.
        for field in ("scan", "segmentation"):
            actual_scores = [
                _measured(row["scan"]["value"] if field == "scan" else row["segmentation"]["value"])
                for row in actual_rows.values()
            ]
            score = scan_value if field == "scan" else seg_value
            assert isinstance(score, Fraction)
            ref_scores = [
                max(v.values())
                for v in (
                    expected.scan_scores if field == "scan" else expected.split_scores
                ).values()
            ]
            assert sum(v >= score for v in actual_scores) == sum(
                v >= max((ref_scan if field == "scan" else ref_split).values()) for v in ref_scores
            )
        raw = _measured(actual_rows[tuple(sorted(label))]["whole_interval_raw"])
        ref_full = expected.templates["full:2-12"]
        assert ref_full.mean is not None
        dist = abs(ref_full.values[label] - ref_full.mean)
        assert sum(
            _measured(row["whole_interval_raw"]) >= raw for row in actual_rows.values()
        ) == sum(abs(v - ref_full.mean) >= dist for v in ref_full.values.values())


def test_unequal_margin_empirical_centering() -> None:
    units = tuple(
        Unit(
            library="L",
            name=f"u{i}",
            stratum="A" if i < 2 else "B",
            selected=i == 0,
            positions=(i,),
            hits={"T": int(i == 0), "R": int(i != 0)},
        )
        for i in range(3)
    )
    assignments = _stratified_assignments(units, {"A": 1, "B": 0})
    per = {u.key: Fraction(u.hits["T"]) - Fraction(u.hits["R"], 2) for u in units}
    values, mean, variance = _empirical_moments(per, assignments)
    assert values == [Fraction(1), Fraction(-1, 2)]
    assert mean == Fraction(1, 4)
    assert variance == Fraction(9, 16)
    result = _rank_inclusive(values, Fraction(1), mean, variance)
    assert result.centered == Fraction(3, 4)
    assert result.standardized_sq == 1 and result.tail == 1 and result.ties == 2
    fixed = _stratified_assignments(units, {"A": 1, "B": 1})
    fixed_values, fixed_mean, fixed_var = _empirical_moments(per, fixed)
    assert fixed_values == [Fraction(1, 2), Fraction(-1)]
    assert fixed_mean == Fraction(-1, 4) and fixed_var == Fraction(9, 16)
    assert _formula_moments_stratified(per, units, {"A": 1, "B": 1}) == (fixed_mean, fixed_var)


def _directional_conjunction(
    left_pos: Fraction, right_pos: Fraction, left_neg: Fraction, right_neg: Fraction
) -> tuple[Fraction, Fraction, Fraction]:
    pos = max(left_pos, right_pos)
    neg = max(left_neg, right_neg)
    return pos, neg, min(Fraction(1), 2 * min(pos, neg))


@dataclass(frozen=True)
class FictionalObservation:
    body: int
    left: int
    right: int
    body_exposure: int = 1
    left_exposure: int = 1
    right_exposure: int = 1


def _relative_contrasts(row: FictionalObservation) -> tuple[Fraction, Fraction, Fraction]:
    body = Fraction(row.body, row.body_exposure)
    left = Fraction(row.left, row.left_exposure)
    right = Fraction(row.right, row.right_exposure)
    pooled = Fraction(row.left + row.right, row.left_exposure + row.right_exposure)
    return body - left, body - right, body - pooled


def _component_effect(
    rows: tuple[FictionalObservation, ...], selected: int
) -> tuple[Fraction, Fraction, Fraction]:
    contrasts = [_relative_contrasts(row) for row in rows]
    others = [v for i, v in enumerate(contrasts) if i != selected]
    chosen = contrasts[selected]
    a, b, c = (chosen[k] - sum((v[k] for v in others), Fraction(0)) / len(others) for k in range(3))
    return a, b, c


def _one_sided_rank(null: Sequence[Fraction], observed: Fraction) -> tuple[Fraction, Fraction]:
    return (
        Fraction(sum(v >= observed for v in null), len(null)),
        Fraction(sum(v <= observed for v in null), len(null)),
    )


type ComponentEffects = tuple[Fraction, Fraction, Fraction]
type DirectionalPValues = tuple[
    Fraction, Fraction, Fraction, Fraction, Fraction, Fraction, Fraction
]


@dataclass(frozen=True)
class DirectionalOrbit:
    selected: int
    observations: tuple[FictionalObservation, ...]
    effect: ComponentEffects
    reference: tuple[ComponentEffects, ...]
    ranks: tuple[int, int, int, int]
    p_values: DirectionalPValues


def _observable_directional_orbit(
    rows: tuple[FictionalObservation, ...], selected: int
) -> DirectionalOrbit:
    """Hold observed counts/exposures fixed and relabel one whole cluster B."""
    effect = _component_effect(rows, selected)
    reference = tuple(_component_effect(rows, j) for j in range(len(rows)))
    left_reference = tuple(e[0] for e in reference)
    right_reference = tuple(e[1] for e in reference)
    lp, ln = _one_sided_rank(left_reference, effect[0])
    rp, rn = _one_sided_rank(right_reference, effect[1])
    pos, neg, both = _directional_conjunction(lp, rp, ln, rn)
    n = len(reference)
    ranks = (int(lp * n), int(rp * n), int(ln * n), int(rn * n))
    return DirectionalOrbit(
        selected, rows, effect, reference, ranks, (lp, rp, ln, rn, pos, neg, both)
    )


def _partial_null_orbits(
    null_side: Literal["left", "right"], change_sign: Literal[-1, 1]
) -> list[DirectionalOrbit]:
    # Fictional potential-outcome schedule: four clusters, one B uniformly.
    # Body and the true-null flank are invariant to assignment for each unit.
    baseline = tuple(
        FictionalObservation(20, left, right, 2, 2, 2)
        for left, right in [(8, 8), (10, 10), (12, 12), (14, 14)]
    )
    # Baseline potential outcomes establish truth and invariance only. They
    # must not enter the operational rank calculation for the changing flank.
    baseline_reference = tuple(_component_effect(baseline, i) for i in range(4))
    law: list[DirectionalOrbit] = []
    true_component = 0 if null_side == "left" else 1
    for i, row in enumerate(baseline):
        # Positive relative change means the changed flank decreases.
        change = -change_sign * 8
        treated = FictionalObservation(
            row.body,
            row.left + (change if null_side == "right" else 0),
            row.right + (change if null_side == "left" else 0),
            row.body_exposure,
            row.left_exposure,
            row.right_exposure,
        )
        observed = tuple(treated if j == i else r for j, r in enumerate(baseline))
        orbit = _observable_directional_orbit(observed, i)
        # Known sharp-null component is invariant under other-flank change
        # throughout the entire realized-data orbit, not just at the observed B.
        assert tuple(e[true_component] for e in orbit.reference) == tuple(
            e[true_component] for e in baseline_reference
        )
        assert orbit.effect[true_component] == baseline_reference[i][true_component]
        changed_component = 1 - true_component
        assert (
            orbit.effect[changed_component] - baseline_reference[i][changed_component]
            == change_sign * 4
        )
        assert orbit.effect[2] - baseline_reference[i][2] == change_sign * 2
        assert all(x.body == y.body for x, y in zip(observed, baseline, strict=True))
        law.append(orbit)
    return law


def _partial_null_law(
    null_side: Literal["left", "right"], change_sign: Literal[-1, 1]
) -> list[DirectionalPValues]:
    return [row.p_values for row in _partial_null_orbits(null_side, change_sign)]


def _independent_directional_orbit(
    null_side: Literal["left", "right"], change_sign: Literal[-1, 1], selected: int
) -> DirectionalOrbit:
    # Independent literal inputs and direct normalized contrasts. Compute the
    # fixed-margin B-minus-A statistic as (4*q_B - sum(q))/3; neither the
    # candidate contrast/effect, rank, conjunction nor reference is called.
    counts = [
        (20, 8, 8, 2, 2, 2),
        (20, 10, 10, 2, 2, 2),
        (20, 12, 12, 2, 2, 2),
        (20, 14, 14, 2, 2, 2),
    ]
    body_hits, left_hits, right_hits, be, le, re = counts[selected]
    counts[selected] = (
        body_hits,
        left_hits - 8 * change_sign if null_side == "right" else left_hits,
        right_hits - 8 * change_sign if null_side == "left" else right_hits,
        be,
        le,
        re,
    )
    contrasts = [
        (
            Fraction(body_hits, be) - Fraction(left_hits, le),
            Fraction(body_hits, be) - Fraction(right_hits, re),
            Fraction(body_hits, be) - Fraction(left_hits + right_hits, le + re),
        )
        for body_hits, left_hits, right_hits, be, le, re in counts
    ]
    left_total = sum(q[0] for q in contrasts)
    right_total = sum(q[1] for q in contrasts)
    pooled_total = sum(q[2] for q in contrasts)
    reference = tuple(
        (
            (4 * contrasts[j][0] - left_total) / 3,
            (4 * contrasts[j][1] - right_total) / 3,
            (4 * contrasts[j][2] - pooled_total) / 3,
        )
        for (j,) in combinations(range(4), 1)
    )
    effect = reference[selected]
    ranks = (
        sum(e[0] >= effect[0] for e in reference),
        sum(e[1] >= effect[1] for e in reference),
        sum(e[0] <= effect[0] for e in reference),
        sum(e[1] <= effect[1] for e in reference),
    )
    lp, rp, ln, rn = (Fraction(n, 4) for n in ranks)
    pos = lp if lp >= rp else rp
    neg = ln if ln >= rn else rn
    doubled = 2 * (pos if pos <= neg else neg)
    return DirectionalOrbit(
        selected,
        tuple(FictionalObservation(*row) for row in counts),
        effect,
        reference,
        ranks,
        (lp, rp, ln, rn, pos, neg, min(Fraction(1), doubled)),
    )


def _assert_observable_directional_orbits(
    null_side: Literal["left", "right"],
    change_sign: Literal[-1, 1],
    law: list[DirectionalPValues],
) -> None:
    actual = _partial_null_orbits(null_side, change_sign)
    expected = [_independent_directional_orbit(null_side, change_sign, i) for i in range(4)]
    assert len(actual) == len(expected) == 4
    for row, ref, p in zip(actual, expected, law, strict=True):
        context = (null_side, change_sign, ref.selected)
        assert (row.selected, row.observations) == (ref.selected, ref.observations), context
        assert row.effect == ref.effect, ("observed statistic", context)
        assert len(row.reference) == 4 and row.reference[row.selected] == row.effect, (
            "observed assignment must belong to its own realized-data orbit",
            context,
        )
        assert row.reference == ref.reference, ("component permutation reference", context)
        assert row.ranks == ref.ranks, ("inclusive component ranks", context)
        assert row.p_values == ref.p_values == p, ("observable component p-values", context)
        assert all(Fraction(1, 4) <= v <= 1 for v in row.p_values[:4]), context
    # Compare exact finite rejection counts for every component, conjunction
    # and adjusted p-value, at every attainable threshold and nominal alpha.
    thresholds = {Fraction(1, 20), Fraction(0), *(p for row in expected for p in row.p_values)}
    for a in sorted(thresholds):
        for column in range(7):
            assert sum(row.p_values[column] <= a for row in actual) == sum(
                row.p_values[column] <= a for row in expected
            ), (null_side, change_sign, a, column)


@pytest.mark.parametrize("null_side", ["left", "right"])
@pytest.mark.parametrize("change_sign", [-1, 1])
def test_partial_null_observation_law(
    null_side: Literal["left", "right"], change_sign: Literal[-1, 1]
) -> None:
    law = _partial_null_law(null_side, change_sign)
    _assert_observable_directional_orbits(null_side, change_sign, law)
    assert len(law) == 4
    side_pos, side_neg = (0, 2) if null_side == "left" else (1, 3)
    assert Counter(row[side_pos] for row in law) == Counter(Fraction(i, 4) for i in range(1, 5))
    assert Counter(row[side_neg] for row in law) == Counter(Fraction(i, 4) for i in range(1, 5))
    # One true component under each directional conjunction; count exactly at
    # every attainable threshold including two-direction Bonferroni thresholds.
    for a in sorted(
        {
            Fraction(0),
            Fraction(1, 20),
            *(Fraction(i, 4) for i in range(1, 5)),
            *(row[6] for row in law),
        }
    ):
        positive_component = sum(row[side_pos] <= a for row in law)
        negative_component = sum(row[side_neg] <= a for row in law)
        positive = sum(row[4] <= a for row in law)
        negative = sum(row[5] <= a for row in law)
        both = sum(row[6] <= a for row in law)
        assert positive_component == negative_component == int(4 * a)
        assert positive <= positive_component and negative <= negative_component
        assert Fraction(both, 4) <= a
        for lp, rp, ln, rn, pos, neg, both_p in law:
            assert pos == max(lp, rp) and neg == max(ln, rn)
            assert both_p == min(Fraction(1), 2 * min(pos, neg))
    # Discriminating exact counts at nontrivial attainable levels.
    assert sum(row[4] <= Fraction(1, 4) for row in law) == int(change_sign == 1)
    assert sum(row[5] <= Fraction(1, 4) for row in law) == int(change_sign == -1)
    assert sum(row[6] <= Fraction(1, 2) for row in law) == 1
    assert sum(row[6] <= Fraction(1, 20) for row in law) == 0


def _relative_direction(left: Fraction, right: Fraction) -> str:
    if left > 0 and right > 0:
        return "positive"
    if left < 0 and right < 0:
        return "negative"
    return "discordant"


def _attribution(
    left: Fraction, right: Fraction, valid_reference: bool, adjusted_p: Fraction | None
) -> str:
    if not valid_reference or adjusted_p is None or adjusted_p > Fraction(1, 20):
        return "descriptive_only"
    if _relative_direction(left, right) == "discordant":
        return "descriptive_only"
    return "relative_conjunction"


def test_drifting_flanks_descriptive_only() -> None:
    a = FictionalObservation(10, 5, 5)
    opposing = FictionalObservation(10, 2, 8)
    concordant = FictionalObservation(10, 2, 2)
    for changed, expected in [
        (opposing, (Fraction(3), Fraction(-3), Fraction(0))),
        (concordant, (Fraction(3), Fraction(3), Fraction(3))),
    ]:
        assert changed.body == a.body
        result = _component_effect((a, changed), 1)
        assert result == expected
        assert _attribution(result[0], result[1], False, None) == "descriptive_only"
    assert _relative_direction(Fraction(3), Fraction(-3)) == "discordant"
    assert _relative_direction(Fraction(3), Fraction(3)) == "positive"
    assert _attribution(Fraction(3), Fraction(-3), True, Fraction(1, 100)) == "descriptive_only"
    assert _attribution(Fraction(3), Fraction(3), True, Fraction(1, 100)) == "relative_conjunction"
    assert _attribution(Fraction(3), Fraction(3), True, Fraction(1, 10)) == "descriptive_only"


def _joint_scan_values(
    v1: Sequence[Fraction],
    v2: Sequence[Fraction],
    mu1: Fraction,
    mu2: Fraction,
    var1: Fraction,
    var2: Fraction,
) -> list[Fraction]:
    return [max((x - mu1) ** 2 / var1, (y - mu2) ** 2 / var2) for x, y in zip(v1, v2, strict=True)]


def _compare_joint_integer_reference(
    units: tuple[Unit, ...],
    assignments: Sequence[Assignment],
    v1: Sequence[Fraction],
    v2: Sequence[Fraction],
    scan: Sequence[Fraction],
    margin: int,
    first: tuple[set[int], set[int]],
    second: tuple[set[int], set[int]],
) -> None:
    literal_labels = [set(c) for c in combinations(range(len(units)), margin)]
    expected_labels = [frozenset(units[i].key for i in label) for label in literal_labels]

    def contrasts(target: set[int], reference: set[int]) -> list[Fraction]:
        return [
            Fraction(len(a & target), len(target)) - Fraction(len(a & reference), len(reference))
            for a in literal_labels
        ]

    x, y = contrasts(*first), contrasts(*second)
    ex = sum(x, Fraction(0)) / len(x)
    ey = sum(y, Fraction(0)) / len(y)
    vx = sum((v * v for v in x), Fraction(0)) / len(x) - ex * ex
    vy = sum((v * v for v in y), Fraction(0)) / len(y) - ey * ey
    expected = {
        label: (a, b, max((a - ex) ** 2 / vx, (b - ey) ** 2 / vy))
        for label, a, b in zip(expected_labels, x, y, strict=True)
    }
    assert len(scan) == len(assignments) == len(expected)
    actual = {a: (x, y, z) for a, x, y, z in zip(assignments, v1, v2, scan, strict=True)}
    assert actual == expected
    for a, (_, _, s) in expected.items():
        assert Fraction(sum(v >= actual[a][2] for v in scan), len(scan)) == Fraction(
            sum(v[2] >= s for v in expected.values()), len(expected)
        )


@dataclass(frozen=True)
class NestedRow:
    name: str
    cluster: str
    target: int
    reference: int


def _cluster_allocations(rows: tuple[NestedRow, ...]) -> list[frozenset[str]]:
    cluster_names = tuple(dict.fromkeys(row.cluster for row in rows))
    units = tuple(
        Unit(library="cluster", name=name, stratum="S", selected=i == 0, positions=(), hits={})
        for i, name in enumerate(cluster_names)
    )
    assignments = _stratified_assignments(units, {"S": 1})
    return [
        frozenset(r.name for r in rows if ("cluster", r.cluster) in label) for label in assignments
    ]


def test_nested_cluster_and_cancelling_region_controls() -> None:
    nested = (
        NestedRow("r1", "C1", 1, 0),
        NestedRow("r2", "C1", 1, 0),
        NestedRow("r3", "C2", 0, 1),
        NestedRow("r4", "C2", 0, 1),
    )
    labels = _cluster_allocations(nested)
    assert labels == [frozenset({"r1", "r2"}), frozenset({"r3", "r4"})]

    def score(selected: frozenset[str]) -> Fraction:
        return Fraction(sum(row.target for row in nested if row.name in selected), 2) - Fraction(
            sum(row.reference for row in nested if row.name in selected), 2
        )

    assert [score(a) for a in labels] == [1, -1]
    read_units = tuple(
        Unit(
            library="L",
            name=r.name,
            stratum="S",
            selected=i < 2,
            positions=(),
            hits={"T": r.target, "R": r.reference},
        )
        for i, r in enumerate(nested)
    )
    wrong = [
        frozenset(name for _, name in a) for a in _stratified_assignments(read_units, {"S": 2})
    ]
    assert len(wrong) == 6 and frozenset({"r1", "r3"}) in wrong
    assert Counter(score(a) for a in wrong) == {Fraction(1): 1, Fraction(0): 4, Fraction(-1): 1}
    # Whole body sums cancel while two subregions carry genuine opposite signs.
    units = tuple(
        Unit(
            library="L",
            name=f"u{i}",
            stratum="S",
            selected=i < 2,
            positions=(i,),
            hits={"left": int(i < 2), "right": int(i >= 2), "ref": 1},
        )
        for i in range(4)
    )
    assignments = _stratified_assignments(units, {"S": 2})
    obs = frozenset(u.key for u in units if u.selected)
    left = {u.key: Fraction(u.hits["left"], 2) - Fraction(u.hits["ref"], 4) for u in units}
    right = {u.key: Fraction(u.hits["right"], 2) - Fraction(u.hits["ref"], 4) for u in units}
    lv, lm, lvar = _empirical_moments(left, assignments)
    rv, rm, rvar = _empirical_moments(right, assignments)
    assert lv is not None and rv is not None and lm is not None and rm is not None
    assert lvar is not None and rvar is not None
    idx = assignments.index(obs)
    assert (lv[idx], rv[idx]) == (Fraction(1, 2), Fraction(-1, 2))
    full = {key: (left[key] + right[key]) / 2 for key in left}
    fv, fm, fvar = _empirical_moments(full, assignments)
    assert fv == [Fraction(0)] * 6 and fm == 0 and fvar == 0
    assert _rank_inclusive(lv, lv[idx], lm, lvar).tail == Fraction(1, 3)
    assert _rank_inclusive(rv, rv[idx], rm, rvar).tail == Fraction(1, 3)


def test_projection_contract_scope_and_roster() -> None:
    from pydantic import ValidationError

    from iDiffIR.measurement_contract import MeasurementPolicy
    from tests import test_projection_contract as projection

    case = projection.Fixture.model_validate_json(
        (Path(__file__).parent / "fixtures/issue67_projection.json").read_bytes()
    )
    masks = tuple(set(w) - set(case.excluded) for w in case.raw_windows)
    assert case.assembly == "fixture:toy-v1" and case.coordinate_system == "0-based-half-open"
    assert case.strand == "unstranded"
    assert tuple(map(len, masks)) == case.effective_lengths
    roster: dict[Key, tuple[int, ...]] = {}
    for unit in case.units:
        positions = {
            p for record in unit.records for a, b, op in record if op == "M" for p in range(a, b)
        }
        assert tuple(sorted(positions)) == unit.aligned_positions
        actual = projection._project(projection._positions(unit), masks)
        assert actual == tuple(len(positions & m) for m in masks) == unit.hits
        roster[unit.key] = actual
    assert len(roster) == 6 and sum(not any(v) for v in roster.values()) == 2
    assert roster[("B", "Q")] == roster[("B", "P")]
    assert projection._expand(case.units, projection._sparse(roster)) == roster
    assert len(projection._indexed(case.units, roster, case.margins)) == 9
    policy = {
        "strand": "unstranded",
        "count_unit": "alignment_record",
        "unique_mapping": "nh1",
        "min_mapq": 20,
        "min_skip_anchor": 8,
        "min_boundary_anchor": 1,
        "min_informative_records": 6,
    }
    assert MeasurementPolicy.model_validate(policy).count_unit == "alignment_record"
    with pytest.raises(ValidationError, match="alignment_record"):
        MeasurementPolicy.model_validate({**policy, "count_unit": "fragment"})
    # Two different whole-observation groupings yield equal per-base depths.
    # Thus even exact projection depth cannot identify fragment history.
    separate = [{0, 1}, {2, 3}]
    mixed = [{0, 2}, {1, 3}]
    assert [sum(p in row for row in separate) for p in range(4)] == [
        sum(p in row for row in mixed) for p in range(4)
    ]
    assert [len(row & {0, 1}) for row in separate] != [len(row & {0, 1}) for row in mixed]
