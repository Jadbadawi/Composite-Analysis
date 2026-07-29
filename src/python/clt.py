"""Classical Laminate Theory for the thin-ply QI vs Double-Double study.

A Python implementation of the laminate mechanics in
``src/matlab/clt_hashin_obrien.m``: ABD matrices, ply stresses, 2D Hashin
first-ply-failure and the O'Brien free-edge energy release rate.

It exists so the central calculation is runnable and testable without a MATLAB
licence. The formulas deliberately mirror the MATLAB implementation term for term
-- ``Q_reduced`` and ``hashin2D_planeStress`` in particular -- so the two can be
cross-checked against each other. The MATLAB script remains the version that
produced the reported results.

Units follow the MATLAB throughout: stresses and moduli in MPa, lengths in mm.
That makes ``A`` N/mm, ``B`` N, ``D`` N*mm and the O'Brien ``G`` N/mm.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Sequence, Tuple

import numpy as np

__all__ = [
    "Material",
    "TC33_K51",
    "LAYUPS",
    "PLY_THICKNESS_MM",
    "SPECIMEN_WIDTH_MM",
    "reduced_stiffness",
    "transformed_stiffness",
    "abd_matrices",
    "inactive_first_last",
    "laminate_thickness",
    "in_plane_moduli",
    "ply_stresses_from_midplane_strain",
    "hashin_2d",
    "first_ply_failure",
    "obrien_g",
]


@dataclass(frozen=True)
class Material:
    """Orthotropic lamina properties in the material (1-2) axes, MPa."""

    E1: float
    E2: float
    G12: float
    nu12: float
    Xt: float
    Xc: float
    Yt: float
    Yc: float
    S: float
    name: str = ""

    @property
    def nu21(self) -> float:
        """Minor Poisson ratio, from the reciprocity relation."""
        return self.nu12 * self.E2 / self.E1


#: TC33/K51 spread-tow thin-ply prepreg, as characterised for this project.
#:
#: ``Xt``, ``Yt`` and ``S`` come from the project's own characterisation table.
#: ``Xc`` and ``Yc`` are **rough placeholders** -- compression allowables were never
#: measured for this material, and the MATLAB source says so. Every result that
#: depends on a compressive mode inherits that uncertainty; under the unnotched
#: tension loading studied here the compressive modes are not the critical ones.
TC33_K51 = Material(
    E1=95300.0,
    E2=6110.0,
    G12=2470.0,
    nu12=0.30,
    Xt=1507.0,
    Xc=1200.0,  # placeholder, not measured
    Yt=35.2,
    Yc=140.0,  # placeholder, not measured
    S=57.9,
    name="TC33/K51 spread-tow thin ply",
)

#: Cured ply thickness, mm.
PLY_THICKNESS_MM = 0.03

#: Coupon width, mm.
SPECIMEN_WIDTH_MM = 16.2


def _repeat_symmetric(half: Sequence[float]) -> list:
    """Mirror a half-stack to give a symmetric laminate."""
    return list(half) + list(reversed(list(half)))


_QI_QUARTER = [45.0, 0.0, -45.0, 90.0]
_DD_QUARTER = [67.5, 22.5, -22.5, -67.5]

#: The four 32-ply architectures, as stacking sequences from one face to the other.
#:
#: Dispersed laminates repeat the 4-ply block four times, then mirror.
#: Blocked laminates group four plies of each angle, then mirror -- so the in-plane
#: A matrix is unchanged and any strength difference is a stacking effect.
LAYUPS: Dict[str, list] = {
    "QI dispersed": _repeat_symmetric(_QI_QUARTER * 4),
    "DD dispersed": _repeat_symmetric(_DD_QUARTER * 4),
    "QI blocked": _repeat_symmetric([a for a in _QI_QUARTER for _ in range(4)]),
    "DD blocked": _repeat_symmetric([a for a in _DD_QUARTER for _ in range(4)]),
}


def reduced_stiffness(mat: Material) -> np.ndarray:
    """Plane-stress reduced stiffness ``Q`` in the material axes (3x3, MPa)."""
    denom = 1.0 - mat.nu12 * mat.nu21
    return np.array(
        [
            [mat.E1 / denom, mat.nu12 * mat.E2 / denom, 0.0],
            [mat.nu12 * mat.E2 / denom, mat.E2 / denom, 0.0],
            [0.0, 0.0, mat.G12],
        ]
    )


def transformed_stiffness(Q: np.ndarray, theta_deg: float) -> np.ndarray:
    """Rotate ``Q`` into the laminate axes by ``theta_deg`` (3x3, MPa)."""
    t = np.radians(theta_deg)
    c, s = np.cos(t), np.sin(t)
    c2, s2 = c * c, s * s
    c4, s4 = c2 * c2, s2 * s2
    Q11, Q12, Q22, Q66 = Q[0, 0], Q[0, 1], Q[1, 1], Q[2, 2]

    Qb = np.empty((3, 3))
    Qb[0, 0] = Q11 * c4 + 2.0 * (Q12 + 2.0 * Q66) * s2 * c2 + Q22 * s4
    Qb[0, 1] = (Q11 + Q22 - 4.0 * Q66) * s2 * c2 + Q12 * (s4 + c4)
    Qb[1, 1] = Q11 * s4 + 2.0 * (Q12 + 2.0 * Q66) * s2 * c2 + Q22 * c4
    Qb[0, 2] = (Q11 - Q12 - 2.0 * Q66) * s * c**3 + (Q12 - Q22 + 2.0 * Q66) * s**3 * c
    Qb[1, 2] = (Q11 - Q12 - 2.0 * Q66) * s**3 * c + (Q12 - Q22 + 2.0 * Q66) * s * c**3
    Qb[2, 2] = (Q11 + Q22 - 2.0 * Q12 - 2.0 * Q66) * s2 * c2 + Q66 * (s4 + c4)

    # Qbar is symmetric.
    Qb[1, 0] = Qb[0, 1]
    Qb[2, 0] = Qb[0, 2]
    Qb[2, 1] = Qb[1, 2]
    return Qb


def laminate_thickness(thetas: Sequence[float], t_ply: float = PLY_THICKNESS_MM) -> float:
    """Total cured thickness, mm."""
    return len(thetas) * t_ply


def _ply_interfaces(n_plies: int, t_ply: float) -> np.ndarray:
    """Through-thickness ply boundary coordinates ``z``, mm, from -h/2 to +h/2."""
    h = n_plies * t_ply
    return np.linspace(-h / 2.0, h / 2.0, n_plies + 1)


def inactive_first_last(n_plies: int, k: int) -> np.ndarray:
    """Boolean mask marking the outermost ``k`` plies on each face as inactive.

    This is how the reduced (delaminated) laminate is built for the O'Brien
    calculation: total thickness is unchanged, but the surface plies that
    delamination has separated no longer carry in-plane load. Matches
    ``inactive_first_last_1`` and ``inactive_first_last_4`` in the MATLAB.
    """
    if 2 * k > n_plies:
        raise ValueError(f"cannot deactivate {k} plies per face of a {n_plies}-ply laminate")
    mask = np.zeros(n_plies, dtype=bool)
    if k > 0:
        mask[:k] = True
        mask[-k:] = True
    return mask


def abd_matrices(
    thetas: Sequence[float],
    mat: Material = TC33_K51,
    t_ply: float = PLY_THICKNESS_MM,
    inactive: Sequence[bool] | None = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the laminate ``(A, B, D)`` matrices for a stacking sequence.

    ``A`` is extensional (N/mm), ``B`` extension-bending coupling (N) and ``D``
    bending (N*mm). For a symmetric laminate ``B`` is zero to numerical precision.

    ``inactive`` optionally marks plies that contribute no stiffness, keeping the
    ply coordinates -- and therefore the total thickness -- unchanged. That is the
    constant-thickness reduced laminate used for the O'Brien energy release rate.
    """
    Q = reduced_stiffness(mat)
    z = _ply_interfaces(len(thetas), t_ply)

    if inactive is None:
        inactive = np.zeros(len(thetas), dtype=bool)
    else:
        inactive = np.asarray(inactive, dtype=bool)
        if inactive.size != len(thetas):
            raise ValueError("inactive mask length must match the number of plies")

    A = np.zeros((3, 3))
    B = np.zeros((3, 3))
    D = np.zeros((3, 3))
    for k, theta in enumerate(thetas):
        if inactive[k]:
            continue
        Qb = transformed_stiffness(Q, theta)
        z0, z1 = z[k], z[k + 1]
        A += Qb * (z1 - z0)
        B += Qb * (z1**2 - z0**2) / 2.0
        D += Qb * (z1**3 - z0**3) / 3.0
    return A, B, D


def in_plane_moduli(A: np.ndarray, h: float) -> Dict[str, float]:
    """Smeared in-plane laminate moduli from the ``A`` matrix.

    Uses the in-plane compliance ``a = inv(A)``, so ``Ex = 1 / (h * a11)``. This is
    the ``Ex_lam`` the MATLAB reports and the quantity the O'Brien calculation needs.
    """
    a = np.linalg.inv(A)
    return {
        "Ex": 1.0 / (h * a[0, 0]),
        "Ey": 1.0 / (h * a[1, 1]),
        "Gxy": 1.0 / (h * a[2, 2]),
        "nu_xy": -a[0, 1] / a[0, 0],
    }


def ply_stresses_from_midplane_strain(
    thetas: Sequence[float],
    eps0: np.ndarray,
    mat: Material = TC33_K51,
) -> np.ndarray:
    """Ply stresses in **material** axes for a uniform mid-plane strain.

    ``eps0`` is ``[eps_x, eps_y, gamma_xy]`` in laminate axes. Membrane loading only,
    which is the load case for these unnotched tension coupons.

    Returns an ``(n_plies, 3)`` array of ``[sigma_1, sigma_2, tau_12]`` in MPa.
    """
    Q = reduced_stiffness(mat)
    eps0 = np.asarray(eps0, dtype=float)
    out = np.empty((len(thetas), 3))

    for k, theta in enumerate(thetas):
        t = np.radians(theta)
        c, s = np.cos(t), np.sin(t)
        # Strain transformation, laminate -> material axes (engineering shear strain).
        T_eps = np.array(
            [
                [c * c, s * s, c * s],
                [s * s, c * c, -c * s],
                [-2.0 * c * s, 2.0 * c * s, c * c - s * s],
            ]
        )
        out[k, :] = Q @ (T_eps @ eps0)
    return out


def hashin_2d(s1: float, s2: float, t12: float, mat: Material = TC33_K51) -> Dict[str, float]:
    """2D Hashin plane-stress failure indices.

    Mirrors ``hashin2D_planeStress`` in the MATLAB. Only the modes appropriate to
    the sign of each stress component are evaluated; the others are ``nan``.

    Returns the four indices plus ``FI_total`` (the governing one) and ``mode``.
    """
    F_ft = F_fc = F_mt = F_mc = float("nan")

    if s1 >= 0.0:
        F_ft = (s1 / mat.Xt) ** 2 + (t12 / mat.S) ** 2
    else:
        F_fc = (s1 / mat.Xc) ** 2

    if s2 >= 0.0:
        F_mt = (s2 / mat.Yt) ** 2 + (t12 / mat.S) ** 2
    else:
        F_mc = (
            (s2 / (2.0 * mat.S)) ** 2
            + (((mat.Yc / (2.0 * mat.S)) ** 2 - 1.0) * (s2 / mat.Yc))
            + (t12 / mat.S) ** 2
        )

    modes = {
        "fibre_tension": F_ft,
        "fibre_compression": F_fc,
        "matrix_tension": F_mt,
        "matrix_compression": F_mc,
    }
    active = {k: v for k, v in modes.items() if not np.isnan(v)}
    governing = max(active, key=active.get)

    result = dict(modes)
    result["FI_total"] = active[governing]
    result["mode"] = governing
    return result


def first_ply_failure(
    thetas: Sequence[float],
    applied_stress: float,
    mat: Material = TC33_K51,
    t_ply: float = PLY_THICKNESS_MM,
) -> Dict[str, object]:
    """First-ply-failure under uniaxial membrane stress ``applied_stress`` (MPa).

    The laminate is loaded in x only. Ply stresses are evaluated in material axes,
    Hashin indices computed per ply, and the load factor to failure taken as
    ``LF = 1 / sqrt(FI_max)`` -- the same scaling the MATLAB uses, valid because
    every Hashin term here is quadratic in stress except the linear
    matrix-compression term.
    """
    h = laminate_thickness(thetas, t_ply)
    A, _, _ = abd_matrices(thetas, mat, t_ply)

    # Uniaxial membrane force resultant, N/mm.
    N = np.array([applied_stress * h, 0.0, 0.0])
    eps0 = np.linalg.solve(A, N)

    stresses = ply_stresses_from_midplane_strain(thetas, eps0, mat)

    per_ply = []
    for k, (s1, s2, t12) in enumerate(stresses):
        fi = hashin_2d(s1, s2, t12, mat)
        fi["ply"] = k + 1
        fi["theta"] = thetas[k]
        fi["sigma_1"] = s1
        fi["sigma_2"] = s2
        fi["tau_12"] = t12
        per_ply.append(fi)

    critical = max(per_ply, key=lambda d: d["FI_total"])
    fi_max = critical["FI_total"]
    load_factor = 1.0 / np.sqrt(fi_max) if fi_max > 0 else float("inf")

    return {
        "thickness_mm": h,
        "eps0": eps0,
        "Ex_lam": in_plane_moduli(A, h)["Ex"],
        "per_ply": per_ply,
        "critical_ply": critical["ply"],
        "critical_theta": critical["theta"],
        "critical_mode": critical["mode"],
        "FI_max": fi_max,
        "load_factor": load_factor,
        "failure_stress_MPa": applied_stress * load_factor,
    }


def obrien_g(
    sigma: float,
    thickness_mm: float,
    E_lam: float,
    E_star: float,
    n_interfaces: int = 2,
) -> Dict[str, float]:
    """O'Brien free-edge delamination energy release rate.

    ``G_one = (sigma^2 * T / 2) * (1/E_star - 1/E_lam)``, in N/mm, exactly as the
    MATLAB computes it. ``E_star`` is the modulus of the reduced (delaminated)
    laminate and must be lower than ``E_lam`` for ``G`` to be positive.

    ``n_interfaces`` scales the result; 2 corresponds to both free surfaces
    delaminating together, which is the assumption used in the reported analysis.

    Returned values are given both in N/mm and in J/m^2 (1 N/mm = 1000 J/m^2).
    """
    g_one = (sigma**2 * thickness_mm / 2.0) * (1.0 / E_star - 1.0 / E_lam)
    g_total = n_interfaces * g_one
    return {
        "G_one_interface_N_per_mm": g_one,
        "G_total_N_per_mm": g_total,
        "G_one_interface_J_per_m2": 1000.0 * g_one,
        "G_total_J_per_m2": 1000.0 * g_total,
        "n_interfaces": n_interfaces,
    }
