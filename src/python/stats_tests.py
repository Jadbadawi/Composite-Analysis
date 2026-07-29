"""Welch t-tests with Holm-Bonferroni correction across laminate groups.

The statistical half of the argument. With four laminate families there are six
pairwise comparisons, so raw p-values overstate significance; the reported
conclusion depends on the corrected ones. This module implements both, so the
difference is visible rather than asserted.

Mirrors ``src/matlab/welch_holm_significance_tests.m``.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Dict, List, Mapping, Sequence, Tuple

import numpy as np
from scipy import stats

__all__ = ["WelchResult", "welch_ttest", "holm_adjust", "pairwise_welch_holm"]


@dataclass(frozen=True)
class WelchResult:
    """One Welch two-sample comparison."""

    group_a: str
    group_b: str
    n_a: int
    n_b: int
    mean_a: float
    mean_b: float
    t_stat: float
    df: float
    p_raw: float


def welch_ttest(a: Sequence[float], b: Sequence[float]) -> Tuple[float, float, float]:
    """Two-sided Welch (unequal-variance) t-test.

    Returns ``(t, df, p)``. Welch is used rather than Student's because the
    laminate groups have both unequal variances and unequal sample sizes.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]

    if a.size < 2 or b.size < 2:
        raise ValueError("each group needs at least two observations")

    va, vb = a.var(ddof=1), b.var(ddof=1)
    na, nb = a.size, b.size

    se2 = va / na + vb / nb
    if se2 == 0:
        raise ValueError("both groups have zero variance; t is undefined")

    t = (a.mean() - b.mean()) / np.sqrt(se2)
    # Welch-Satterthwaite degrees of freedom.
    df = se2**2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p = 2.0 * stats.t.sf(abs(t), df)
    return float(t), float(df), float(p)


def holm_adjust(p_values: Sequence[float]) -> List[float]:
    """Holm-Bonferroni step-down adjustment.

    Sort ascending, scale the i-th smallest of ``m`` by ``m - i``, then enforce
    monotonicity so an adjusted value is never smaller than one before it. Values
    are capped at 1. Returns adjusted p-values in the **input** order.

    Holm controls the family-wise error rate without assuming independence, and is
    uniformly more powerful than plain Bonferroni.
    """
    p = np.asarray(p_values, dtype=float)
    m = p.size
    if m == 0:
        return []

    order = np.argsort(p)
    adjusted_sorted = np.empty(m)

    running_max = 0.0
    for i, idx in enumerate(order):
        scaled = (m - i) * p[idx]
        running_max = max(running_max, scaled)
        adjusted_sorted[i] = min(running_max, 1.0)

    adjusted = np.empty(m)
    adjusted[order] = adjusted_sorted
    return [float(v) for v in adjusted]


def pairwise_welch_holm(
    groups: Mapping[str, Sequence[float]],
    group_order: Sequence[str] | None = None,
) -> Dict[str, object]:
    """All pairwise Welch tests across ``groups``, with Holm correction.

    Returns the per-comparison results, the Holm-adjusted p-values, and both raw
    and adjusted p-value matrices laid out in ``group_order`` for heatmapping.
    """
    names = list(group_order) if group_order is not None else list(groups)
    missing = [n for n in names if n not in groups]
    if missing:
        raise KeyError(f"group_order names not present in groups: {missing}")

    comparisons: List[WelchResult] = []
    for a_name, b_name in itertools.combinations(names, 2):
        t, df, p = welch_ttest(groups[a_name], groups[b_name])
        a = np.asarray(groups[a_name], dtype=float)
        b = np.asarray(groups[b_name], dtype=float)
        comparisons.append(
            WelchResult(
                group_a=a_name,
                group_b=b_name,
                n_a=int(np.sum(~np.isnan(a))),
                n_b=int(np.sum(~np.isnan(b))),
                mean_a=float(np.nanmean(a)),
                mean_b=float(np.nanmean(b)),
                t_stat=t,
                df=df,
                p_raw=p,
            )
        )

    p_adj = holm_adjust([c.p_raw for c in comparisons])

    n = len(names)
    index = {name: i for i, name in enumerate(names)}
    raw_matrix = np.full((n, n), np.nan)
    adj_matrix = np.full((n, n), np.nan)
    for comp, padj in zip(comparisons, p_adj):
        i, j = index[comp.group_a], index[comp.group_b]
        raw_matrix[i, j] = raw_matrix[j, i] = comp.p_raw
        adj_matrix[i, j] = adj_matrix[j, i] = padj

    return {
        "group_order": names,
        "comparisons": comparisons,
        "p_holm": p_adj,
        "p_raw_matrix": raw_matrix,
        "p_holm_matrix": adj_matrix,
    }
