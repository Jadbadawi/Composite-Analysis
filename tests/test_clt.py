"""Tests for the laminate mechanics in src/python/clt.py.

These cover the checks the analysis actually relies on: that a symmetric stack has no
extension-bending coupling, that the ABD matrices are symmetric, that blocking leaves
in-plane stiffness untouched (the premise of the whole study), and that a benchmark
laminate still reproduces stored reference values.
"""

from __future__ import annotations

import numpy as np
import pytest

import clt


# --------------------------------------------------------------------------------------
# Symmetry properties
# --------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", list(clt.LAYUPS))
def test_symmetric_laminate_has_zero_b_matrix(name):
    """All four architectures are symmetric, so B must vanish.

    Checked relative to A, because B carries different units and an absolute
    tolerance would be meaningless.
    """
    A, B, _ = clt.abd_matrices(clt.LAYUPS[name])
    assert np.abs(B).max() / np.abs(A).max() < 1e-12


@pytest.mark.parametrize("name", list(clt.LAYUPS))
def test_abd_matrices_are_symmetric(name):
    """A, B and D are symmetric by construction; catch an indexing slip in Qbar."""
    A, B, D = clt.abd_matrices(clt.LAYUPS[name])
    for M, label in ((A, "A"), (B, "B"), (D, "D")):
        assert np.allclose(M, M.T, atol=1e-9), f"{label} is not symmetric"


def test_unsymmetric_laminate_has_nonzero_b_matrix():
    """Guard against the B-matrix test passing vacuously."""
    A, B, _ = clt.abd_matrices([0.0, 90.0])
    assert np.abs(B).max() / np.abs(A).max() > 1e-3


@pytest.mark.parametrize("name", list(clt.LAYUPS))
def test_laminate_thickness(name):
    """32 plies at 0.03 mm gives a 0.96 mm laminate."""
    thetas = clt.LAYUPS[name]
    assert len(thetas) == 32
    assert clt.laminate_thickness(thetas) == pytest.approx(0.96)


# --------------------------------------------------------------------------------------
# The premise of the study
# --------------------------------------------------------------------------------------

@pytest.mark.parametrize("dispersed,blocked", [
    ("QI dispersed", "QI blocked"),
    ("DD dispersed", "DD blocked"),
])
def test_blocking_preserves_in_plane_stiffness(dispersed, blocked):
    """Blocking regroups plies without changing ply proportions.

    The A matrix therefore has to be identical, which is what makes any measured
    strength difference a stacking effect rather than a stiffness effect. If this
    ever fails, the layup definitions no longer describe stiffness-matched laminates
    and the comparison in the README is invalid.
    """
    A_disp, _, _ = clt.abd_matrices(clt.LAYUPS[dispersed])
    A_blk, _, _ = clt.abd_matrices(clt.LAYUPS[blocked])
    assert np.allclose(A_disp, A_blk, rtol=1e-12)


def test_blocking_changes_bending_stiffness():
    """Blocking does change D -- moving plies away from the mid-plane matters."""
    _, _, D_disp = clt.abd_matrices(clt.LAYUPS["QI dispersed"])
    _, _, D_blk = clt.abd_matrices(clt.LAYUPS["QI blocked"])
    assert not np.allclose(D_disp, D_blk, rtol=1e-3)


def test_quasi_isotropic_layup_is_nearly_isotropic_in_plane():
    """A [45/0/-45/90] family should give Ex close to Ey."""
    A, _, _ = clt.abd_matrices(clt.LAYUPS["QI dispersed"])
    m = clt.in_plane_moduli(A, clt.laminate_thickness(clt.LAYUPS["QI dispersed"]))
    assert m["Ex"] == pytest.approx(m["Ey"], rel=1e-9)


def test_dd_layup_is_also_balanced():
    """The DD family is stiffness-matched to QI in x, by design."""
    thetas = clt.LAYUPS["DD dispersed"]
    A, _, _ = clt.abd_matrices(thetas)
    m = clt.in_plane_moduli(A, clt.laminate_thickness(thetas))
    assert m["Ex"] == pytest.approx(m["Ey"], rel=1e-9)


# --------------------------------------------------------------------------------------
# Benchmark laminate against stored reference values
# --------------------------------------------------------------------------------------

def test_reduced_stiffness_reference_values():
    """Q for TC33/K51, computed by hand from the documented properties."""
    Q = clt.reduced_stiffness(clt.TC33_K51)
    mat = clt.TC33_K51
    denom = 1.0 - mat.nu12 * mat.nu21
    assert Q[0, 0] == pytest.approx(mat.E1 / denom)
    assert Q[1, 1] == pytest.approx(mat.E2 / denom)
    assert Q[0, 1] == pytest.approx(mat.nu12 * mat.E2 / denom)
    assert Q[2, 2] == pytest.approx(mat.G12)
    # nu21 from reciprocity.
    assert mat.nu21 == pytest.approx(0.30 * 6110.0 / 95300.0)


def test_transformation_at_zero_degrees_is_identity():
    Q = clt.reduced_stiffness(clt.TC33_K51)
    assert np.allclose(clt.transformed_stiffness(Q, 0.0), Q)


def test_transformation_at_ninety_degrees_swaps_axes():
    Q = clt.reduced_stiffness(clt.TC33_K51)
    Qb = clt.transformed_stiffness(Q, 90.0)
    assert Qb[0, 0] == pytest.approx(Q[1, 1])
    assert Qb[1, 1] == pytest.approx(Q[0, 0])
    assert Qb[0, 2] == pytest.approx(0.0, abs=1e-6)


def test_unidirectional_laminate_recovers_ply_moduli():
    """A 0-degree laminate must return E1 and E2 exactly."""
    thetas = [0.0] * 8
    A, _, _ = clt.abd_matrices(thetas)
    m = clt.in_plane_moduli(A, clt.laminate_thickness(thetas))
    assert m["Ex"] == pytest.approx(clt.TC33_K51.E1, rel=1e-9)
    assert m["Ey"] == pytest.approx(clt.TC33_K51.E2, rel=1e-9)
    assert m["nu_xy"] == pytest.approx(clt.TC33_K51.nu12, rel=1e-9)


# Regression value, produced by this implementation and cross-checked against the
# physics asserted above (in-plane isotropy, stiffness matching across stacking style,
# exact recovery of E1/E2 for a UD laminate). It pins the number so an unintended
# change to the transformation or ABD assembly is caught.
#
# All four architectures share it, which is the stiffness-matching premise restated:
# 25% of plies at each of four angles gives the same A matrix regardless of order.
BENCHMARK_EX_MPA = {
    "QI dispersed": 35781.0103,
    "DD dispersed": 35781.0103,
    "QI blocked": 35781.0103,
    "DD blocked": 35781.0103,
}


@pytest.mark.parametrize("name,expected", BENCHMARK_EX_MPA.items())
def test_benchmark_laminate_reproduces_stored_modulus(name, expected):
    thetas = clt.LAYUPS[name]
    A, _, _ = clt.abd_matrices(thetas)
    m = clt.in_plane_moduli(A, clt.laminate_thickness(thetas))
    assert m["Ex"] == pytest.approx(expected, rel=1e-4)


# --------------------------------------------------------------------------------------
# Hashin failure criteria
# --------------------------------------------------------------------------------------

def test_hashin_fibre_tension_at_allowable_gives_unity():
    fi = clt.hashin_2d(clt.TC33_K51.Xt, 0.0, 0.0)
    assert fi["FI_total"] == pytest.approx(1.0)
    assert fi["mode"] == "fibre_tension"


def test_hashin_matrix_tension_at_allowable_gives_unity():
    fi = clt.hashin_2d(0.0, clt.TC33_K51.Yt, 0.0)
    assert fi["FI_total"] == pytest.approx(1.0)
    assert fi["mode"] == "matrix_tension"


def test_hashin_selects_compression_modes_for_negative_stress():
    fi = clt.hashin_2d(-clt.TC33_K51.Xc, -10.0, 0.0)
    assert np.isnan(fi["fibre_tension"])
    assert not np.isnan(fi["fibre_compression"])
    assert np.isnan(fi["matrix_tension"])
    assert not np.isnan(fi["matrix_compression"])


def test_hashin_shear_only_loads_both_tension_modes():
    """Pure shear activates the tension-side modes, both carrying the shear term."""
    fi = clt.hashin_2d(0.0, 0.0, clt.TC33_K51.S)
    assert fi["fibre_tension"] == pytest.approx(1.0)
    assert fi["matrix_tension"] == pytest.approx(1.0)


def test_first_ply_failure_load_factor_scales_stress():
    """LF = 1/sqrt(FI), so scaling the applied stress by LF should give FI = 1."""
    thetas = clt.LAYUPS["QI dispersed"]
    first = clt.first_ply_failure(thetas, 500.0)
    scaled = clt.first_ply_failure(thetas, first["failure_stress_MPa"])
    assert scaled["FI_max"] == pytest.approx(1.0, rel=1e-6)


def test_first_ply_failure_is_matrix_dominated_in_qi():
    """The 90-degree ply fails first in QI -- the mechanism the SEM confirmed."""
    result = clt.first_ply_failure(clt.LAYUPS["QI dispersed"], 500.0)
    assert result["critical_mode"] == "matrix_tension"
    assert abs(result["critical_theta"]) == pytest.approx(90.0)


# --------------------------------------------------------------------------------------
# O'Brien energy release rate
# --------------------------------------------------------------------------------------

def test_obrien_g_is_zero_when_stiffness_unchanged():
    g = clt.obrien_g(500.0, 0.96, 35000.0, 35000.0)
    assert g["G_total_N_per_mm"] == pytest.approx(0.0)


def test_obrien_g_scales_with_stress_squared():
    a = clt.obrien_g(250.0, 0.96, 35000.0, 30000.0)["G_total_N_per_mm"]
    b = clt.obrien_g(500.0, 0.96, 35000.0, 30000.0)["G_total_N_per_mm"]
    assert b / a == pytest.approx(4.0)


def test_obrien_g_scales_with_interface_count():
    one = clt.obrien_g(500.0, 0.96, 35000.0, 30000.0, n_interfaces=1)
    two = clt.obrien_g(500.0, 0.96, 35000.0, 30000.0, n_interfaces=2)
    assert two["G_total_N_per_mm"] == pytest.approx(2.0 * one["G_total_N_per_mm"])


def test_obrien_unit_conversion():
    g = clt.obrien_g(500.0, 0.96, 35000.0, 30000.0)
    assert g["G_total_J_per_m2"] == pytest.approx(1000.0 * g["G_total_N_per_mm"])


def test_deactivating_surface_plies_reduces_stiffness():
    """The reduced laminate must be softer, or O'Brien G comes out negative."""
    thetas = clt.LAYUPS["QI dispersed"]
    h = clt.laminate_thickness(thetas)
    A_full, _, _ = clt.abd_matrices(thetas)
    A_red, _, _ = clt.abd_matrices(thetas, inactive=clt.inactive_first_last(len(thetas), 1))
    assert clt.in_plane_moduli(A_red, h)["Ex"] < clt.in_plane_moduli(A_full, h)["Ex"]


def test_inactive_mask_shape_is_validated():
    with pytest.raises(ValueError):
        clt.abd_matrices([0.0, 90.0], inactive=[True, False, True])


def test_inactive_first_last_rejects_impossible_request():
    with pytest.raises(ValueError):
        clt.inactive_first_last(4, 3)
