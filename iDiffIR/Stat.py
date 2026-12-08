#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    Author: Michael Hamilton, Colorado State University, 2016
#    Contact: <mike.hamilton7@gmail.com>
"""Historical differential intron-retention and exon-skipping statistics for iDiffIR.

Preserves the exact historical estimator formulas, common-junction intersection,
pseudocount optimization grid ``aVals``, multiple-testing families (``BH``,
``BF``, ``QV``), and the verified Python 3 junction-iterator fix, while adding
strict typing and explicit per-event tested/untested/unassessable status tracking.
"""

from __future__ import annotations

import math
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import chain
from typing import Protocol

import numpy
import numpy.typing as npt
from scipy.stats import gmean
from scipy.stats import norm as sNorm

from iDiffIR.BamfileIO import DepthArray, JunctionCounts, getDepthsFromBamfiles
from iDiffIR.config import AssessmentReason
from iDiffIR.execution import execute_tasks
from iDiffIR.IntronModel import ExonModel, IntronModel
from iDiffIR.multi_test import bh, bonferroni, qvalues

sys.setrecursionlimit(10000)

EPS: float = 1e-5
FloatArray = npt.NDArray[numpy.float64]


class StatNamespace(Protocol):
    """Minimal configuration interface required by statistical routines."""

    factor1bamfiles: list[str]
    factor2bamfiles: list[str]
    krange: Sequence[int]
    coverage: float
    dexpThresh: float
    procs: int
    multTest: str
    verbose: bool


@dataclass(frozen=True)
class _IRGeneWorkerOutcome:
    gene_id: str
    tested: bool
    gene_status_reason: AssessmentReason
    event_status_reasons: list[AssessmentReason]
    serr: float = 0.0
    f1_norm: float = 1.0
    f2_norm: float = 1.0
    f1_exp: float = 0.0
    f2_exp: float = 0.0
    gene_exp: float = 0.0
    ir_exp: list[float | None] | None = None
    ir_fc: list[float | None] | None = None
    ir_tested: list[bool] | None = None
    ir_stat: list[list[float] | None] | None = None
    ir_arat1: list[float | None] | None = None
    ir_arat2: list[float | None] | None = None
    ir_rrat1: list[float | None] | None = None
    ir_rrat2: list[float | None] | None = None


@dataclass(frozen=True)
class _SEGeneWorkerOutcome:
    gene_id: str
    tested: bool
    gene_status_reason: AssessmentReason
    event_status_reasons: list[AssessmentReason]
    serr: float = 0.0
    f1_norm: float = 1.0
    f2_norm: float = 1.0
    f1_exp: float = 0.0
    f2_exp: float = 0.0
    gene_exp: float = 0.0
    se_exp: list[float | None] | None = None
    se_fc: list[float | None] | None = None
    se_tested: list[bool] | None = None
    se_stat: list[list[float] | None] | None = None


@dataclass(frozen=True)
class _SingleIntronEval:
    tested: bool
    reason: AssessmentReason
    ir_exp: float | None
    ir_fc: float | None
    ir_stat: list[float] | None
    ir_arat1: float | None
    ir_arat2: float | None
    ir_rrat1: float | None
    ir_rrat2: float | None


@dataclass(frozen=True)
class _SingleSEEval:
    tested: bool
    reason: AssessmentReason
    se_exp: float | None
    se_fc: float | None
    se_stat: list[float] | None


def _cosine_similarity(vec1: FloatArray, vec2: FloatArray) -> float:
    denom = EPS + float(numpy.linalg.norm(vec1)) * float(numpy.linalg.norm(vec2))
    return float(numpy.dot(vec1, vec2)) / denom


def _evaluate_intron_event(
    gene: IntronModel,
    idx: int,
    f1_depths: DepthArray,
    f2_depths: DepthArray,
    f1_juncs: list[JunctionCounts],
    f2_juncs: list[JunctionCounts],
    all_jcts: set[tuple[int, int]],
    f1_lnorm: Sequence[float],
    f2_lnorm: Sequence[float],
    f1_expr: FloatArray,
    f2_expr: FloatArray,
    a_vals: range,
    coverage_thresh: float,
) -> _SingleIntronEval:
    s, e = gene.introns[idx]
    sr, er = gene.intronsR[idx]
    ls, le = gene.exons[idx]
    rs, re = gene.exons[idx + 1]

    if s + 1 >= e or ls + 1 >= le or rs + 1 >= re:
        return _SingleIntronEval(
            tested=False,
            reason=AssessmentReason.INVALID_FLANKING_SPAN,
            ir_exp=None,
            ir_fc=None,
            ir_stat=None,
            ir_arat1=None,
            ir_arat2=None,
            ir_rrat1=None,
            ir_rrat2=None,
        )

    f1_int = numpy.array(
        [f1_depths[i][(s + 1) : e] * f1_lnorm[i] for i in range(len(f1_lnorm))]
    ).mean(0)
    f2_int = numpy.array(
        [f2_depths[i][(s + 1) : e] * f2_lnorm[i] for i in range(len(f2_lnorm))]
    ).mean(0)
    f1_int_r = numpy.array(
        [(f1_depths[i][(s + 1) : e] - 1) * f1_lnorm[i] for i in range(len(f1_lnorm))]
    ).mean(0)
    f2_int_r = numpy.array(
        [(f2_depths[i][(s + 1) : e] - 1) * f2_lnorm[i] for i in range(len(f2_lnorm))]
    ).mean(0)
    f1_int_exp = numpy.array([(f1_depths[i][(s + 1) : e] - 1).mean() for i in range(len(f1_lnorm))])
    f2_int_exp = numpy.array([(f2_depths[i][(s + 1) : e] - 1).mean() for i in range(len(f2_lnorm))])

    arat1 = float(numpy.mean(f1_int_exp / f1_expr))
    arat2 = float(numpy.mean(f2_int_exp / f2_expr))

    # Materialize common junctions encompassing intron so every replicate and factor reads them.
    ir_jcts = [sj for sj in all_jcts if sj[0] <= s + 1 and sj[1] >= e - 1]
    ir_jcts1 = numpy.array(
        [sum(f1_juncs[i].get(sj, 0) for sj in ir_jcts) for i in range(len(f1_lnorm))]
    )
    ir_jcts2 = numpy.array(
        [sum(f2_juncs[i].get(sj, 0) for sj in ir_jcts) for i in range(len(f2_lnorm))]
    )
    ir_jcts1_a = numpy.array(
        [max(float(f1_int_exp[i]), float(ir_jcts1[i])) + EPS for i in range(len(ir_jcts1))]
    )
    ir_jcts2_a = numpy.array(
        [max(float(f2_int_exp[i]), float(ir_jcts2[i])) + EPS for i in range(len(ir_jcts2))]
    )
    rrat1 = float(numpy.mean(f1_int_exp / ir_jcts1_a))
    rrat2 = float(numpy.mean(f2_int_exp / ir_jcts2_a))

    f1_exon_l = numpy.array(
        [(f1_depths[i][ls:le] - 1) * f1_lnorm[i] for i in range(len(f1_lnorm))]
    ).mean(0)
    f1_exon_r = numpy.array(
        [(f1_depths[i][rs:re] - 1) * f1_lnorm[i] for i in range(len(f1_lnorm))]
    ).mean(0)
    f2_exon_l = numpy.array(
        [(f2_depths[i][ls:le] - 1) * f2_lnorm[i] for i in range(len(f2_lnorm))]
    ).mean(0)
    f2_exon_r = numpy.array(
        [(f2_depths[i][rs:re] - 1) * f2_lnorm[i] for i in range(len(f2_lnorm))]
    ).mean(0)

    f1_int_m = float(numpy.mean(f1_int))
    f2_int_m = float(numpy.mean(f2_int))

    f1_lss = numpy.asarray(list(f1_exon_l[-10:]) + list(f1_int_r[:11]), dtype=numpy.float64) + 1.0
    f1_rss = numpy.asarray(list(f1_int_r[-10:]) + list(f1_exon_r[:11]), dtype=numpy.float64) + 1.0
    f2_lss = numpy.asarray(list(f2_exon_l[-10:]) + list(f2_int_r[:11]), dtype=numpy.float64) + 1.0
    f2_rss = numpy.asarray(list(f2_int_r[-10:]) + list(f2_exon_r[:11]), dtype=numpy.float64) + 1.0
    cos_l = _cosine_similarity(f1_lss, f2_lss)
    cos_r = _cosine_similarity(f1_rss, f2_rss)

    tested, reason = _check_ir_eligibility(
        gene=gene,
        sr=sr,
        er=er,
        f1_int_r=f1_int_r,
        f2_int_r=f2_int_r,
        coverage_thresh=coverage_thresh,
    )
    if not tested:
        return _SingleIntronEval(
            tested=False,
            reason=reason,
            ir_exp=None,
            ir_fc=None,
            ir_stat=None,
            ir_arat1=arat1,
            ir_arat2=arat2,
            ir_rrat1=rrat1,
            ir_rrat2=rrat2,
        )

    numer = [float(numpy.log2(2**a + f1_int_m * gene.f1Norm)) for a in a_vals]
    denom = [float(numpy.log2(2**a + f2_int_m * gene.f2Norm)) for a in a_vals]
    ir_fc = float(numpy.log2(f1_int_m * gene.f1Norm + EPS)) - float(
        numpy.log2(f2_int_m * gene.f2Norm + EPS)
    )
    ir_exp = 0.5 * (
        float(numpy.log2(f1_int_m * gene.f1Norm + EPS))
        + float(numpy.log2(f2_int_m * gene.f2Norm + EPS))
    )
    length_weight = float(numpy.log2(e - s + 1))
    cos_sum = cos_l + cos_r
    ir_stat = [((numer[i] - denom[i]) * length_weight) / cos_sum for i in range(len(numer))]
    return _SingleIntronEval(
        tested=True,
        reason=AssessmentReason.TESTED,
        ir_exp=ir_exp,
        ir_fc=ir_fc,
        ir_stat=ir_stat,
        ir_arat1=arat1,
        ir_arat2=arat2,
        ir_rrat1=rrat1,
        ir_rrat2=rrat2,
    )


def _check_ir_eligibility(
    *,
    gene: IntronModel,
    sr: int,
    er: int,
    f1_int_r: FloatArray,
    f2_int_r: FloatArray,
    coverage_thresh: float,
) -> tuple[bool, AssessmentReason]:
    for ov_start, ov_end in gene.overlap:
        if min(ov_end, er) - max(sr, ov_start) > 0.25 * (er - sr + 1):
            return False, AssessmentReason.ANTISENSE_GENE_OVERLAP
    f1_cov = float(numpy.sum(f1_int_r >= 1)) / float(len(f1_int_r))
    f2_cov = float(numpy.sum(f2_int_r >= 1)) / float(len(f2_int_r))
    if max(f1_cov, f2_cov) < coverage_thresh:
        return False, AssessmentReason.BELOW_COVERAGE_THRESHOLD
    if gene.f1Norm < gene.f2Norm and f2_cov < f1_cov:
        return False, AssessmentReason.ASYMMETRIC_DE_COVERAGE_FILTER
    if gene.f2Norm < gene.f1Norm and f1_cov < f2_cov:
        return False, AssessmentReason.ASYMMETRIC_DE_COVERAGE_FILTER
    return True, AssessmentReason.TESTED


def _compute_single_gene_ir(
    task: tuple[IntronModel, StatNamespace, Sequence[float], Sequence[float]],
) -> _IRGeneWorkerOutcome:
    """Execute IR statistics for one ``(gene, nspace, f1LNorm, f2LNorm)`` tuple."""
    gene, nspace, f1_lnorm, f2_lnorm = task
    f1_depths, f2_depths, f1_juncs, f2_juncs = getDepthsFromBamfiles(
        gene, nspace.factor1bamfiles, nspace.factor2bamfiles
    )
    junction_sets = [set(x.keys()) for x in f1_juncs] + [set(x.keys()) for x in f2_juncs]
    all_jcts = set.intersection(*junction_sets) if junction_sets else set()
    a_vals = range(nspace.krange[0], nspace.krange[1] + 1)

    if len(gene.introns) == 0:
        return _IRGeneWorkerOutcome(gene.gid, False, AssessmentReason.GENE_NO_INTRONS, [])
    if float(numpy.sum(f1_depths.mean(0))) == 0.0 or float(numpy.sum(f2_depths.mean(0))) == 0.0:
        return _IRGeneWorkerOutcome(
            gene.gid,
            False,
            AssessmentReason.ZERO_CONDITION_EXPRESSION,
            [AssessmentReason.ZERO_CONDITION_EXPRESSION] * len(gene.introns),
        )

    serr, f1_norm, f2_norm, f1_exp, f2_exp, f1_expr, f2_expr, _fc = computeSE(
        gene, f1_depths, f2_depths, f1_lnorm, f2_lnorm
    )
    if max(f1_norm, f2_norm) > nspace.dexpThresh:
        return _IRGeneWorkerOutcome(
            gene.gid,
            False,
            AssessmentReason.DIFFERENTIAL_GENE_EXPRESSION_EXCEEDED,
            [AssessmentReason.DIFFERENTIAL_GENE_EXPRESSION_EXCEEDED] * len(gene.introns),
            serr=serr,
            f1_norm=f1_norm,
            f2_norm=f2_norm,
            f1_exp=f1_exp,
            f2_exp=f2_exp,
            gene_exp=gene.geneExp,
        )

    f1_depths = f1_depths + 1
    f2_depths = f2_depths + 1
    gene.serr = serr
    gene.f1Norm = f1_norm
    gene.f2Norm = f2_norm
    gene.f1exp = f1_exp
    gene.f2exp = f2_exp

    evals = [
        _evaluate_intron_event(
            gene=gene,
            idx=k,
            f1_depths=f1_depths,
            f2_depths=f2_depths,
            f1_juncs=f1_juncs,
            f2_juncs=f2_juncs,
            all_jcts=all_jcts,
            f1_lnorm=f1_lnorm,
            f2_lnorm=f2_lnorm,
            f1_expr=f1_expr,
            f2_expr=f2_expr,
            a_vals=a_vals,
            coverage_thresh=nspace.coverage,
        )
        for k in range(len(gene.introns))
    ]
    reasons = [item.reason for item in evals]
    any_tested = any(item.tested for item in evals)
    return _IRGeneWorkerOutcome(
        gene_id=gene.gid,
        tested=any_tested,
        gene_status_reason=(
            AssessmentReason.TESTED if any_tested else AssessmentReason.NO_ELIGIBLE_INTRONS
        ),
        event_status_reasons=reasons,
        serr=serr,
        f1_norm=f1_norm,
        f2_norm=f2_norm,
        f1_exp=f1_exp,
        f2_exp=f2_exp,
        gene_exp=gene.geneExp,
        ir_exp=[item.ir_exp for item in evals],
        ir_fc=[item.ir_fc for item in evals],
        ir_tested=[item.tested for item in evals],
        ir_stat=[item.ir_stat for item in evals],
        ir_arat1=[item.ir_arat1 for item in evals],
        ir_arat2=[item.ir_arat2 for item in evals],
        ir_rrat1=[item.ir_rrat1 for item in evals],
        ir_rrat2=[item.ir_rrat2 for item in evals],
    )


def _evaluate_se_event(
    gene: ExonModel,
    event: tuple[tuple[int, int], tuple[int, int], tuple[int, int]],
    f1_depths: DepthArray,
    f2_depths: DepthArray,
    f1_lnorm: Sequence[float],
    f2_lnorm: Sequence[float],
    a_vals: range,
    coverage_thresh: float,
    dexp_thresh: float,
) -> _SingleSEEval:
    left_exon, skipped_exon, right_exon = event
    ls, le = left_exon
    s, e = skipped_exon
    e += 1
    rs, re = right_exon
    if ls + 1 >= le or s + 1 >= e or rs + 1 >= re:
        return _SingleSEEval(False, AssessmentReason.INVALID_FLANKING_SPAN, None, None, None)

    f1_se = numpy.array([f1_depths[i][s:e] * f1_lnorm[i] for i in range(len(f1_lnorm))]).mean(0)
    f2_se = numpy.array([f2_depths[i][s:e] * f2_lnorm[i] for i in range(len(f2_lnorm))]).mean(0)
    f1_se_r = numpy.array(
        [(f1_depths[i][s:e] - 1) * f1_lnorm[i] for i in range(len(f1_lnorm))]
    ).mean(0)
    f2_se_r = numpy.array(
        [(f2_depths[i][s:e] - 1) * f2_lnorm[i] for i in range(len(f2_lnorm))]
    ).mean(0)
    f1_exon_l = numpy.array([f1_depths[i][ls:le] * f1_lnorm[i] for i in range(len(f1_lnorm))]).mean(
        0
    )
    f1_exon_r = numpy.array([f1_depths[i][rs:re] * f1_lnorm[i] for i in range(len(f1_lnorm))]).mean(
        0
    )
    f2_exon_l = numpy.array([f2_depths[i][ls:le] * f2_lnorm[i] for i in range(len(f2_lnorm))]).mean(
        0
    )
    f2_exon_r = numpy.array([f2_depths[i][rs:re] * f2_lnorm[i] for i in range(len(f2_lnorm))]).mean(
        0
    )

    if len(f1_se) == 0:
        return _SingleSEEval(False, AssessmentReason.EMPTY_SE_SPAN, None, None, None)

    f1_se_m = float(numpy.mean(f1_se))
    f2_se_m = float(numpy.mean(f2_se))
    f1_lss = numpy.asarray(list(f1_exon_l[-10:]) + list(f1_se[:11]), dtype=numpy.float64)
    f1_rss = numpy.asarray(list(f1_se[-10:]) + list(f1_exon_r[:11]), dtype=numpy.float64)
    f2_lss = numpy.asarray(list(f2_exon_l[-10:]) + list(f2_se[:11]), dtype=numpy.float64)
    f2_rss = numpy.asarray(list(f2_se[-10:]) + list(f2_exon_r[:11]), dtype=numpy.float64)
    f1_cov = float(numpy.sum(f1_se_r > 0)) / float(len(f1_se_r))
    f2_cov = float(numpy.sum(f2_se_r > 0)) / float(len(f2_se_r))

    if f1_cov < coverage_thresh and f2_cov < coverage_thresh:
        return _SingleSEEval(False, AssessmentReason.BELOW_COVERAGE_THRESHOLD, None, None, None)

    if gene.f1Norm < gene.f2Norm and (
        max(gene.f1Norm, gene.f2Norm) > dexp_thresh
        or float(numpy.sum(f2_lss > 1)) / float(len(f2_lss)) < 1.0
        or float(numpy.sum(f2_rss > 1)) / float(len(f2_rss)) < 1.0
    ):
        return _SingleSEEval(
            False, AssessmentReason.ASYMMETRIC_DE_BOUNDARY_FILTER, None, None, None
        )
    if gene.f2Norm < gene.f1Norm and (
        max(gene.f1Norm, gene.f2Norm) > dexp_thresh
        or float(numpy.sum(f1_lss > 1)) / float(len(f1_lss)) < 1.0
        or float(numpy.sum(f1_rss > 1)) / float(len(f1_rss)) < 1.0
    ):
        return _SingleSEEval(
            False, AssessmentReason.ASYMMETRIC_DE_BOUNDARY_FILTER, None, None, None
        )

    numer = [float(numpy.log2(2**a + f1_se_m * gene.f1Norm)) for a in a_vals]
    denom = [float(numpy.log2(2**a + f2_se_m * gene.f2Norm)) for a in a_vals]
    se_fc = float(numpy.log2(f1_se_m * gene.f1Norm + EPS)) - float(
        numpy.log2(f2_se_m * gene.f2Norm + EPS)
    )
    se_exp = 0.5 * (
        float(numpy.log2(f1_se_m * gene.f1Norm + EPS))
        + float(numpy.log2(f2_se_m * gene.f2Norm + EPS))
    )
    se_stat = [(numer[i] - denom[i]) / gene.serr for i in range(len(numer))]
    return _SingleSEEval(True, AssessmentReason.TESTED, se_exp, se_fc, se_stat)


def _compute_single_gene_se(
    task: tuple[ExonModel, StatNamespace, Sequence[float], Sequence[float]],
) -> _SEGeneWorkerOutcome:
    """Execute SE statistics for one ``(gene, nspace, f1LNorm, f2LNorm)`` tuple."""
    gene, nspace, f1_lnorm, f2_lnorm = task
    f1_depths, f2_depths, _f1_juncs, _f2_juncs = getDepthsFromBamfiles(
        gene, nspace.factor1bamfiles, nspace.factor2bamfiles
    )
    se_nodes = gene.flavorDict.get("SE", [])
    a_vals = range(nspace.krange[0], nspace.krange[1] + 1)

    if not se_nodes:
        return _SEGeneWorkerOutcome(gene.gid, False, AssessmentReason.GENE_NO_SE_EVENTS, [])
    if float(numpy.sum(f1_depths.mean(0))) == 0.0 or float(numpy.sum(f2_depths.mean(0))) == 0.0:
        return _SEGeneWorkerOutcome(
            gene.gid,
            False,
            AssessmentReason.ZERO_CONDITION_EXPRESSION,
            [AssessmentReason.ZERO_CONDITION_EXPRESSION] * len(se_nodes),
        )

    f1_depths = f1_depths + 1
    f2_depths = f2_depths + 1
    serr, f1_norm, f2_norm, f1_exp, f2_exp, _f1_cr, _f2_cr, _fc = computeSE(
        gene, f1_depths, f2_depths, f1_lnorm, f2_lnorm
    )
    gene.serr = serr
    gene.f1Norm = f1_norm
    gene.f2Norm = f2_norm
    gene.f1exp = f1_exp
    gene.f2exp = f2_exp

    evals = [
        _evaluate_se_event(
            gene=gene,
            event=event,
            f1_depths=f1_depths,
            f2_depths=f2_depths,
            f1_lnorm=f1_lnorm,
            f2_lnorm=f2_lnorm,
            a_vals=a_vals,
            coverage_thresh=nspace.coverage,
            dexp_thresh=nspace.dexpThresh,
        )
        for event in se_nodes
    ]
    any_tested = any(item.tested for item in evals)
    return _SEGeneWorkerOutcome(
        gene_id=gene.gid,
        tested=any_tested,
        gene_status_reason=(
            AssessmentReason.TESTED if any_tested else AssessmentReason.NO_ELIGIBLE_SE_EVENTS
        ),
        event_status_reasons=[item.reason for item in evals],
        serr=serr,
        f1_norm=f1_norm,
        f2_norm=f2_norm,
        f1_exp=f1_exp,
        f2_exp=f2_exp,
        gene_exp=gene.geneExp,
        se_exp=[item.se_exp for item in evals],
        se_fc=[item.se_fc for item in evals],
        se_tested=[item.tested for item in evals],
        se_stat=[item.se_stat for item in evals],
    )


def _adjust_pvalues(pvals: Sequence[float], mult_test: str) -> list[float]:
    if mult_test == "BH":
        return bh(pvals)
    if mult_test == "BF":
        return bonferroni(pvals)
    if mult_test == "QV":
        return qvalues(pvals)[0]
    raise ValueError(f"Unsupported multiple testing adjustment method: '{mult_test}'")


class DegenerateNullInferenceError(ValueError):
    """Raised when zero-variance population statistics make historical Z-scores undefined.

    Preserves structured diagnostic metadata without fabricating a nominal
    p-value or a biological negative.
    """

    def __init__(
        self,
        message: str,
        *,
        label: str,
        tested_events: int,
        pseudocount: int,
        observed_statistic: float,
        mean: float,
        std: float,
        reason: str = AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL,
    ) -> None:
        super().__init__(message)
        self.label = label
        self.tested_events = tested_events
        self.pseudocount = pseudocount
        self.observed_statistic = observed_statistic
        self.mean = mean
        self.std = std
        self.reason = reason


def _mark_degenerate_null_events(
    tested_flags: list[list[bool]],
    event_reasons: list[list[str]] | None,
    z_out: list[list[list[float]]],
    p_out: list[list[list[float]]],
    q_out: list[list[list[float]]],
) -> None:
    for g_idx, flags in enumerate(tested_flags):
        for e_idx, is_tested in enumerate(flags):
            if e_idx < len(z_out[g_idx]):
                z_out[g_idx][e_idx].clear()
                p_out[g_idx][e_idx].clear()
                q_out[g_idx][e_idx].clear()
            if not is_tested:
                continue
            if event_reasons is not None and e_idx < len(event_reasons[g_idx]):
                event_reasons[g_idx][e_idx] = AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL
            flags[e_idx] = False


def _score_population_for_pseudocount(
    tested_flags: list[list[bool]],
    stat_matrix: list[list[list[float] | None]],
    z_out: list[list[list[float]]],
    p_out: list[list[list[float]]],
    q_out: list[list[list[float]]],
    *,
    aidx: int,
    pseudocount: int,
    mult_test: str,
    label: str,
    event_reasons: list[list[str]] | None = None,
) -> None:
    values = [
        float(stat_vec[aidx])
        for flags, stats in zip(tested_flags, stat_matrix, strict=True)
        for is_tested, stat_vec in zip(flags, stats, strict=True)
        if is_tested and stat_vec is not None
    ]
    if not values:
        return
    # Exact mathematical constant-population check (no arbitrary epsilon or rounded-std reliance):
    # IEEE 754 floating-point mean/variance rounding can produce nonzero numpy.std() even when
    # every observed statistic is identical (e.g. [0.1, 0.1, 0.1] -> std ~ 1.3878e-17).
    first_val = values[0]
    is_exact_constant = math.isfinite(first_val) and all(v == first_val for v in values)
    mu = first_val if is_exact_constant else float(numpy.mean(values))
    sigma = 0.0 if is_exact_constant else float(numpy.std(values))
    if is_exact_constant or sigma == 0.0:
        _mark_degenerate_null_events(tested_flags, event_reasons, z_out, p_out, q_out)
        raise DegenerateNullInferenceError(
            f"Cannot compute Z-scores for zero-variance {label} statistic population "
            f"(tested_events={len(values)}, pseudocount={pseudocount}).",
            label=label,
            tested_events=len(values),
            pseudocount=pseudocount,
            observed_statistic=first_val,
            mean=mu,
            std=sigma,
        )

    pvals: list[float] = []
    for g_idx, (flags, stats) in enumerate(zip(tested_flags, stat_matrix, strict=True)):
        for e_idx, (is_tested, stat_vec) in enumerate(zip(flags, stats, strict=True)):
            if is_tested and stat_vec is not None:
                z_val = zscore(stat_vec[aidx], mu, sigma)
                pval = min(1.0, float(2.0 * sNorm.cdf(-abs(z_val), loc=0.0, scale=1.0)))
                z_out[g_idx][e_idx].append(z_val)
                p_out[g_idx][e_idx].append(pval)
                pvals.append(pval)
            else:
                z_out[g_idx][e_idx].append(0.0)
                p_out[g_idx][e_idx].append(2.0)

    qvals = _adjust_pvalues(pvals, mult_test)
    cursor = 0
    for g_idx, flags in enumerate(tested_flags):
        for e_idx, is_tested in enumerate(flags):
            if is_tested:
                q_out[g_idx][e_idx].append(qvals[cursor])
                cursor += 1
            else:
                q_out[g_idx][e_idx].append(2.0)


def testIR(geneRecords: Sequence[IntronModel], aVals: Sequence[int], nspace: StatNamespace) -> None:
    """Hypothesis testing using Z-scores of the modified log-fold-change IR statistic."""
    tested_genes = [gene for gene in geneRecords if gene.IRGTested]
    for aidx, pseudocount in enumerate(aVals):
        try:
            _score_population_for_pseudocount(
                [g.IRTested for g in tested_genes],
                [g.IRstat for g in tested_genes],
                [g.IRZ for g in tested_genes],
                [g.IRPvals for g in tested_genes],
                [g.IRQvals for g in tested_genes],
                aidx=aidx,
                pseudocount=pseudocount,
                mult_test=nspace.multTest,
                label="IR",
                event_reasons=[g.ir_event_status_reasons for g in tested_genes],
            )
        except DegenerateNullInferenceError:
            for gene in tested_genes:
                gene.IRGTested = False
                gene.ir_gene_status_reason = AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL
            raise


def computeIRStatistics(
    geneRecords: Sequence[IntronModel],
    nspace: StatNamespace,
    validChroms: set[str] | frozenset[str],
    f1LNorm: Sequence[float],
    f2LNorm: Sequence[float],
) -> None:
    """Compute differential intron-retention statistics across all valid genes."""
    if nspace.verbose:
        sys.stderr.write("Computing differential splicing scores...\n")

    a_vals = list(range(nspace.krange[0], nspace.krange[1] + 1))
    tasks = [(gene, nspace, f1LNorm, f2LNorm) for gene in geneRecords if gene.chrom in validChroms]
    outcomes = execute_tasks(
        _compute_single_gene_ir,
        tasks,
        procs=nspace.procs,
        task_label="compute_ir_statistics",
    )
    by_gid = {outcome.gene_id: outcome for outcome in outcomes}

    for gene in geneRecords:
        outcome = by_gid.get(gene.gid)
        if outcome is None:
            gene.IRGTested = False
            gene.ir_gene_status_reason = AssessmentReason.CHROM_NOT_IN_VALID_BAMS
            gene.ir_event_status_reasons = [AssessmentReason.CHROM_NOT_IN_VALID_BAMS] * len(
                gene.introns
            )
            continue

        gene.serr = outcome.serr
        gene.f1Norm = outcome.f1_norm
        gene.f2Norm = outcome.f2_norm
        gene.f1exp = outcome.f1_exp
        gene.f2exp = outcome.f2_exp
        gene.geneExp = outcome.gene_exp
        gene.ir_gene_status_reason = outcome.gene_status_reason
        gene.ir_event_status_reasons = list(outcome.event_status_reasons)

        if outcome.tested and outcome.ir_tested is not None:
            gene.IRexp = list(outcome.ir_exp or [])
            gene.IRfc = list(outcome.ir_fc or [])
            gene.IRTested = list(outcome.ir_tested)
            gene.IRstat = list(outcome.ir_stat or [])
            gene.IRArat1 = list(outcome.ir_arat1 or [])
            gene.IRArat2 = list(outcome.ir_arat2 or [])
            gene.IRRrat1 = list(outcome.ir_rrat1 or [])
            gene.IRRrat2 = list(outcome.ir_rrat2 or [])
            gene.IRGTested = True
            gene.IRQvals = [[] for _ in gene.introns]
            gene.IRZ = [[] for _ in gene.introns]
            gene.IRPvals = [[] for _ in gene.introns]
        else:
            gene.IRGTested = False
            if outcome.ir_arat1 is not None:
                gene.IRArat1 = list(outcome.ir_arat1)
                gene.IRArat2 = list(outcome.ir_arat2 or [])
                gene.IRRrat1 = list(outcome.ir_rrat1 or [])
                gene.IRRrat2 = list(outcome.ir_rrat2 or [])

    testIR(geneRecords, a_vals, nspace)


def testSE(geneRecords: Sequence[ExonModel], aVals: Sequence[int], nspace: StatNamespace) -> None:
    """Hypothesis testing using Z-scores of the modified log-fold-change SE statistic."""
    tested_genes = [gene for gene in geneRecords if gene.SEGTested]
    for aidx, pseudocount in enumerate(aVals):
        try:
            _score_population_for_pseudocount(
                [g.SETested for g in tested_genes],
                [g.SEstat for g in tested_genes],
                [g.SEZ for g in tested_genes],
                [g.SEPvals for g in tested_genes],
                [g.SEQvals for g in tested_genes],
                aidx=aidx,
                pseudocount=pseudocount,
                mult_test=nspace.multTest,
                label="SE",
                event_reasons=[g.se_event_status_reasons for g in tested_genes],
            )
        except DegenerateNullInferenceError:
            for gene in tested_genes:
                gene.SEGTested = False
                gene.se_gene_status_reason = AssessmentReason.DEGENERATE_ZERO_VARIANCE_NULL
            raise


def computeSEStatistics(
    geneRecords: Sequence[ExonModel],
    nspace: StatNamespace,
    validChroms: set[str] | frozenset[str],
    f1LNorm: Sequence[float],
    f2LNorm: Sequence[float],
) -> None:
    """Compute differential exon-skipping statistics across all valid genes."""
    if nspace.verbose:
        sys.stderr.write("Computing differential splicing scores...\n")

    a_vals = list(range(nspace.krange[0], nspace.krange[1] + 1))
    tasks = [(gene, nspace, f1LNorm, f2LNorm) for gene in geneRecords if gene.chrom in validChroms]
    outcomes = execute_tasks(
        _compute_single_gene_se,
        tasks,
        procs=nspace.procs,
        task_label="compute_se_statistics",
    )
    by_gid = {outcome.gene_id: outcome for outcome in outcomes}

    for gene in geneRecords:
        outcome = by_gid.get(gene.gid)
        se_count = len(gene.flavorDict.get("SE", []))
        if outcome is None:
            gene.SEGTested = False
            gene.se_gene_status_reason = AssessmentReason.CHROM_NOT_IN_VALID_BAMS
            gene.se_event_status_reasons = [AssessmentReason.CHROM_NOT_IN_VALID_BAMS] * se_count
            continue

        gene.serr = outcome.serr
        gene.f1Norm = outcome.f1_norm
        gene.f2Norm = outcome.f2_norm
        gene.f1exp = outcome.f1_exp
        gene.f2exp = outcome.f2_exp
        gene.geneExp = outcome.gene_exp
        gene.se_gene_status_reason = outcome.gene_status_reason
        gene.se_event_status_reasons = list(outcome.event_status_reasons)

        if outcome.tested and outcome.se_tested is not None:
            gene.SEexp = list(outcome.se_exp or [])
            gene.SEfc = list(outcome.se_fc or [])
            gene.SETested = list(outcome.se_tested)
            gene.SEstat = list(outcome.se_stat or [])
            gene.SEGTested = True
            gene.SEQvals = [[] for _ in gene.flavorDict.get("SE", [])]
            gene.SEZ = [[] for _ in gene.flavorDict.get("SE", [])]
            gene.SEPvals = [[] for _ in gene.flavorDict.get("SE", [])]
        else:
            gene.SEGTested = False

    testSE(geneRecords, a_vals, nspace)


def computeSE(
    gene: IntronModel,
    f1EV: DepthArray,
    f2EV: DepthArray,
    f1LNorm: Sequence[float],
    f2LNorm: Sequence[float],
) -> tuple[float, float, float, float, float, FloatArray, FloatArray, float]:
    """Compute historical gene-wise geometric standard error and expression normalization."""
    f1_exon_exp = [
        [float((f1EV[i][s : (e + 1)] * f1LNorm[i]).mean()) + EPS for s, e in gene.exonsI]
        for i in range(len(f1EV))
    ]
    f1_rep_exps = [float(numpy.mean(x)) for x in f1_exon_exp]
    mexp1 = max(f1_rep_exps)
    f1_rep_scales = [mexp1 / x for x in f1_rep_exps]

    f1_c = (
        numpy.array(
            [
                [float((f1EV[i][s : (e + 1)] * f1LNorm[i]).mean()) for s, e in gene.exonsI]
                for i in range(len(f1EV))
            ],
            dtype=numpy.float64,
        ).mean(0)
        + EPS
    )
    f1_cr: FloatArray = (
        numpy.array(
            [
                float(
                    numpy.array(
                        [float(numpy.median(f1EV[i][s : (e + 1)])) for s, e in gene.exonsI],
                        dtype=numpy.float64,
                    ).mean()
                )
                for i in range(len(f1EV))
            ],
            dtype=numpy.float64,
        )
        + EPS
    )

    f2_exon_exp = [
        [float((f2EV[i][s : (e + 1)] * f2LNorm[i]).mean()) + EPS for s, e in gene.exonsI]
        for i in range(len(f2EV))
    ]
    f2_rep_exps = [float(numpy.mean(x)) for x in f2_exon_exp]
    mexp2 = max(f2_rep_exps)
    f2_rep_scales = [mexp2 / x for x in f2_rep_exps]

    f2_c = (
        numpy.array(
            [
                [float((f2EV[i][s : (e + 1)] * f2LNorm[i]).mean()) for s, e in gene.exonsI]
                for i in range(len(f2EV))
            ],
            dtype=numpy.float64,
        ).mean(0)
        + EPS
    )
    f2_cr: FloatArray = (
        numpy.array(
            [
                float(
                    numpy.array(
                        [float(numpy.median(f2EV[i][s : (e + 1)])) for s, e in gene.exonsI],
                        dtype=numpy.float64,
                    ).mean()
                )
                for i in range(len(f2EV))
            ],
            dtype=numpy.float64,
        )
        + EPS
    )

    f1_flat = (
        numpy.array(
            list(
                chain.from_iterable(
                    [
                        numpy.array(f1_exon_exp[i], dtype=numpy.float64) * f1_rep_scales[i]
                        for i in range(len(f1_exon_exp))
                    ]
                )
            ),
            dtype=numpy.float64,
        )
        + EPS
    )
    f2_flat = (
        numpy.array(
            list(
                chain.from_iterable(
                    [
                        numpy.array(f2_exon_exp[i], dtype=numpy.float64) * f2_rep_scales[i]
                        for i in range(len(f2_exon_exp))
                    ]
                )
            ),
            dtype=numpy.float64,
        )
        + EPS
    )

    up = float(max(f1_c.sum(), f2_c.sum()))
    fc = float(numpy.log2(f1_c.mean() / f2_c.mean()))
    f1_exp = float(f1_c.mean())
    f2_exp = float(f2_c.mean())
    f1_norm = up / float(f1_c.sum())
    f2_norm = up / float(f2_c.sum())

    geomean1 = float(gmean(f1_flat))
    geomean2 = float(gmean(f2_flat))
    gene.geneExp = float(numpy.mean([f1_exp, f2_exp]))
    geostd1 = float(
        2.0 ** numpy.sqrt(numpy.sum(numpy.log2(f1_flat / geomean1) ** 2) / len(f1_flat))
    )
    geostd2 = float(
        2.0 ** numpy.sqrt(numpy.sum(numpy.log2(f2_flat / geomean2) ** 2) / len(f2_flat))
    )
    serr = float(numpy.sqrt(0.5 * (geostd1**2 + geostd2**2)))
    return serr, f1_norm, f2_norm, f1_exp, f2_exp, f1_cr, f2_cr, fc


def zscore(x: float, mu: float = 0.0, sigma: float = 1.0) -> float:
    """Compute the standardized Z-score ``(x - mu) / sigma``."""
    return (float(x) - float(mu)) / float(sigma)
