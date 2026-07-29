"""Tests for the statistics in src/python/stats_tests.py.

The reported conclusion -- that most pairwise differences do not survive correction
for multiple comparisons -- rests entirely on the Holm step. These tests pin the Holm
implementation against hand-computed values and check that the pipeline gives fixed
results on the small sample dataset.
"""

from __future__ import annotations

import numpy as np
import pytest

import stats_tests


# --------------------------------------------------------------------------------------
# Holm-Bonferroni
# --------------------------------------------------------------------------------------

def test_holm_adjust_hand_computed():
    """Worked by hand: m=4, sorted p = 0.005, 0.011, 0.02, 0.04.

    Scale factors 4, 3, 2, 1 give 0.020, 0.033, 0.040, 0.040; the last value is
    raised to 0.040 by the monotonicity constraint rather than left at its own 0.040.
    """
    p = [0.005, 0.011, 0.02, 0.04]
    adjusted = stats_tests.holm_adjust(p)
    assert adjusted == pytest.approx([0.020, 0.033, 0.040, 0.040], abs=1e-12)


def test_holm_adjust_enforces_monotonicity():
    """A small later p-value must not end up below an earlier adjusted one."""
    p = [0.01, 0.0101, 0.0102]
    adjusted = stats_tests.holm_adjust(p)
    assert adjusted[0] <= adjusted[1] <= adjusted[2]
    # 3*0.01 = 0.03, then 2*0.0101 = 0.0202 which is lower, so it is raised to 0.03.
    assert adjusted[1] == pytest.approx(0.03)


def test_holm_adjust_preserves_input_order():
    """Adjusted values come back aligned to the input, not sorted."""
    p = [0.04, 0.005, 0.02, 0.011]
    adjusted = stats_tests.holm_adjust(p)
    assert adjusted == pytest.approx([0.040, 0.020, 0.040, 0.033], abs=1e-12)


def test_holm_adjust_caps_at_one():
    assert all(v <= 1.0 for v in stats_tests.holm_adjust([0.5, 0.6, 0.9]))


def test_holm_single_comparison_is_unchanged():
    """With one test there is nothing to correct for."""
    assert stats_tests.holm_adjust([0.03]) == pytest.approx([0.03])


def test_holm_is_never_more_lenient_than_raw():
    p = [0.001, 0.01, 0.03, 0.2, 0.7]
    adjusted = stats_tests.holm_adjust(p)
    assert all(a >= r for a, r in zip(adjusted, p))


def test_holm_empty_input():
    assert stats_tests.holm_adjust([]) == []


# --------------------------------------------------------------------------------------
# Welch t-test
# --------------------------------------------------------------------------------------

def test_welch_identical_groups_gives_zero_t():
    t, _, p = stats_tests.welch_ttest([1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 3.0, 4.0])
    assert t == pytest.approx(0.0)
    assert p == pytest.approx(1.0)


def test_welch_matches_scipy():
    """Cross-check against scipy's own Welch implementation."""
    from scipy import stats as sps

    a = [12.9, 13.5, 12.8, 15.6, 17.2]
    b = [10.2, 11.4, 10.9, 11.3, 12.0]
    t, df, p = stats_tests.welch_ttest(a, b)
    ref = sps.ttest_ind(a, b, equal_var=False)
    assert t == pytest.approx(ref.statistic)
    assert p == pytest.approx(ref.pvalue)
    assert df == pytest.approx(ref.df)


def test_welch_is_symmetric_in_sign():
    a = [1.0, 2.0, 3.0]
    b = [4.0, 5.0, 6.5]
    t1, _, p1 = stats_tests.welch_ttest(a, b)
    t2, _, p2 = stats_tests.welch_ttest(b, a)
    assert t1 == pytest.approx(-t2)
    assert p1 == pytest.approx(p2)


def test_welch_ignores_nan_values():
    t_clean, _, p_clean = stats_tests.welch_ttest([1.0, 2.0, 3.0], [5.0, 6.0, 7.0])
    t_nan, _, p_nan = stats_tests.welch_ttest([1.0, 2.0, 3.0, np.nan], [5.0, 6.0, 7.0])
    assert t_clean == pytest.approx(t_nan)
    assert p_clean == pytest.approx(p_nan)


def test_welch_requires_two_observations():
    with pytest.raises(ValueError):
        stats_tests.welch_ttest([1.0], [1.0, 2.0, 3.0])


def test_welch_rejects_zero_variance_in_both_groups():
    with pytest.raises(ValueError):
        stats_tests.welch_ttest([2.0, 2.0, 2.0], [2.0, 2.0, 2.0])


# --------------------------------------------------------------------------------------
# Pairwise pipeline, fixed results on a small dataset
# --------------------------------------------------------------------------------------

SMALL = {
    "a": [1.0, 1.1, 0.9, 1.05, 0.95],
    "b": [2.0, 2.1, 1.9, 2.05, 1.95],
    "c": [1.02, 1.08, 0.98, 1.04, 0.96],
}


def test_pairwise_produces_all_combinations():
    result = stats_tests.pairwise_welch_holm(SMALL)
    assert len(result["comparisons"]) == 3
    assert len(result["p_holm"]) == 3


def test_pairwise_is_deterministic():
    """Same input, same numbers -- twice."""
    first = stats_tests.pairwise_welch_holm(SMALL)
    second = stats_tests.pairwise_welch_holm(SMALL)
    assert first["p_holm"] == pytest.approx(second["p_holm"])


def test_pairwise_separates_clearly_different_groups():
    """a vs b differ by a full unit on tight variance; a vs c do not."""
    result = stats_tests.pairwise_welch_holm(SMALL, group_order=["a", "b", "c"])
    by_pair = {
        (c.group_a, c.group_b): p
        for c, p in zip(result["comparisons"], result["p_holm"])
    }
    assert by_pair[("a", "b")] < 0.001
    assert by_pair[("a", "c")] > 0.05


def test_pairwise_matrix_is_symmetric_with_nan_diagonal():
    result = stats_tests.pairwise_welch_holm(SMALL, group_order=["a", "b", "c"])
    for key in ("p_raw_matrix", "p_holm_matrix"):
        m = result[key]
        assert np.all(np.isnan(np.diag(m)))
        off = ~np.isnan(m)
        assert np.allclose(m[off], m.T[off])


def test_pairwise_respects_group_order():
    result = stats_tests.pairwise_welch_holm(SMALL, group_order=["c", "b", "a"])
    assert result["group_order"] == ["c", "b", "a"]


def test_pairwise_rejects_unknown_group_name():
    with pytest.raises(KeyError):
        stats_tests.pairwise_welch_holm(SMALL, group_order=["a", "nope"])


def test_holm_is_stricter_than_raw_on_real_pipeline():
    """The whole point of the correction, asserted on actual output."""
    result = stats_tests.pairwise_welch_holm(SMALL)
    for comp, p_holm in zip(result["comparisons"], result["p_holm"]):
        assert p_holm >= comp.p_raw
