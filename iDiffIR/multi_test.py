#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    Author: Michael Hamilton, Colorado State University, 2015
"""Multiple-testing adjustment helpers for iDiffIR."""

from __future__ import annotations

from collections.abc import Sequence

import matplotlib
import numpy as np
import numpy.typing as npt
from scipy.interpolate import splev, splrep

matplotlib.use("agg")
import matplotlib.pyplot as plt
from matplotlib import rc

rc("text", usetex=False)


def bonferroni(pvalues: Sequence[float]) -> list[float]:
    """Apply Bonferroni adjustment preserving input order."""
    total = len(pvalues)
    return [min(float(p) * total, 1.0) for p in pvalues]


def bh(pvalues: Sequence[float]) -> list[float]:
    """Apply Benjamini-Hochberg adjustment preserving input order."""
    m = len(pvalues)
    if m == 0:
        return []
    order = np.argsort(np.asarray(pvalues, dtype=np.float64))
    sorted_p = sorted(float(p) for p in pvalues)
    adj: list[float] = [0.0] * m
    adj[m - 1] = min(1.0, sorted_p[m - 1] / (1.0 + (m - 1)) * m)

    for i in range(m - 2, -1, -1):
        adj[i] = min(sorted_p[i] / (1.0 + i) * m, adj[i + 1])

    result: list[float] = [0.0] * m
    for i in range(m):
        result[int(order[i])] = adj[i]
    return result


def qvalues(
    pvalues: Sequence[float],
    splineDF: int = 3,
    qplot: bool = False,
) -> tuple[list[float], npt.NDArray[np.float64], float]:
    """Compute historical Storey-Tibshirani q-values for ``pvalues``."""
    m = len(pvalues)
    if m == 0:
        return [], np.asarray([], dtype=np.float64), 1.0

    p = np.asarray(sorted(float(val) for val in pvalues), dtype=np.float64)
    order = np.argsort(np.asarray(pvalues, dtype=np.float64))

    # Estimate proportion of truly null tests (historical spline estimator preserved).
    lams = np.arange(0, 0.95, 0.05)
    pi0s = [float(np.mean(p >= li)) / (1.0 - float(li)) for li in lams]
    spi0 = splrep(lams, pi0s, k=splineDF)
    preds = np.asarray(splev(np.arange(0, 1.05, 0.05), spi0), dtype=np.float64)

    pi0 = min(1.0, float(splev(float(np.max(lams)), spi0)))

    qvals: list[float] = [0.0] * m
    qvals[m - 1] = min(pi0 * float(p[m - 1]), 1.0)

    for i in range(m - 2, -1, -1):
        qvals[i] = min(qvals[i + 1], pi0 * m * float(p[i]) / float(i + 1))

    if qplot:
        plt.figure()
        plt.plot(lams, pi0s, ".")
        plt.plot(lams, preds[:-2], "-")
        plt.savefig("lamdas.pdf")
        plt.close()

    result: list[float] = [0.0] * m
    for i in range(m):
        result[int(order[i])] = qvals[i]
    return result, preds, pi0
