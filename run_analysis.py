#!/usr/bin/env python3
"""Reproducible entry point for the thin-ply QI vs Double-Double analysis.

Runs the representative chain end to end, from the included sample data through to
regenerated figures:

    1. Load the sample dataset.
    2. Build ABD matrices for all four laminate architectures.
    3. Run Hashin first-ply-failure and the O'Brien energy release rate.
    4. Run the principal statistical comparison (pairwise Welch + Holm).
    5. Regenerate the main figures.

Outputs are written under ``results/reproduced/`` so they never overwrite the
reported figures and tables in ``results/figures/`` and ``results/tables/``.

    python run_analysis.py
    python run_analysis.py --quantity failure_stress_MPa
    python run_analysis.py --no-figures

The reported results were produced by the MATLAB in ``src/matlab/``; this script is
the runnable, testable version of the same calculation. See README.md.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT / "src" / "python"))

import clt  # noqa: E402
import stats_tests  # noqa: E402

SAMPLE_CSV = REPO_ROOT / "data" / "sample" / "failure_data_synthetic.csv"
OUTPUT_DIR = REPO_ROOT / "results" / "reproduced"

GROUP_ORDER = ["QI dispersed", "DD dispersed", "QI blocked", "DD blocked"]

#: Applied membrane stress used for the first-ply-failure sweep, MPa. Nominal --
#: results scale by the load factor, so the absolute value only sets the reference.
REFERENCE_STRESS_MPA = 500.0

#: Delamination interfaces assumed in the O'Brien calculation. 2 corresponds to both
#: free surfaces delaminating together, as in the reported analysis.
OBRIEN_INTERFACES = 2


def load_sample(path: Path = SAMPLE_CSV) -> dict:
    """Load the sample failure dataset, skipping the provenance comment header."""
    if not path.exists():
        raise FileNotFoundError(f"sample data not found: {path}")

    rows = []
    with path.open(encoding="utf-8") as fh:
        header = None
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(",")
            if header is None:
                header = parts
                continue
            rows.append(dict(zip(header, parts)))

    data: dict = {}
    for row in rows:
        entry = data.setdefault(
            row["laminate"], {"failure_stress_MPa": [], "failure_strain_pct": []}
        )
        entry["failure_stress_MPa"].append(float(row["failure_stress_MPa"]))
        entry["failure_strain_pct"].append(float(row["failure_strain_pct"]))
    return data


def report_laminate_mechanics() -> dict:
    """Steps 2 and 3: ABD matrices, Hashin FPF and O'Brien G per architecture."""
    print("=" * 74)
    print("LAMINATE MECHANICS")
    print("=" * 74)
    print(f"Material: {clt.TC33_K51.name}")
    print(
        f"  E1={clt.TC33_K51.E1:.0f}  E2={clt.TC33_K51.E2:.0f}  "
        f"G12={clt.TC33_K51.G12:.0f} MPa   ply t={clt.PLY_THICKNESS_MM} mm"
    )
    print("  NOTE: Xc and Yc are unmeasured placeholders (see src/python/clt.py)")
    print()

    results = {}
    for name in GROUP_ORDER:
        thetas = clt.LAYUPS[name]
        A, B, D = clt.abd_matrices(thetas)
        h = clt.laminate_thickness(thetas)
        moduli = clt.in_plane_moduli(A, h)
        fpf = clt.first_ply_failure(thetas, REFERENCE_STRESS_MPA)

        # B should vanish for a symmetric stack. Report it relative to A so the
        # number is meaningful rather than just "small".
        b_ratio = np.abs(B).max() / np.abs(A).max()

        results[name] = {
            "A": A,
            "B": B,
            "D": D,
            "thickness_mm": h,
            "moduli": moduli,
            "fpf": fpf,
            "b_ratio": b_ratio,
        }

        print(f"{name}  ({len(thetas)} plies, h = {h:.2f} mm)")
        print(
            f"  Ex = {moduli['Ex']:8.1f} MPa    Ey = {moduli['Ey']:8.1f} MPa"
            f"    nu_xy = {moduli['nu_xy']:.4f}"
        )
        print(f"  max|B| / max|A|            = {b_ratio:.3e}  (symmetric => ~0)")
        print(
            f"  Hashin FPF at {REFERENCE_STRESS_MPA:.0f} MPa: "
            f"FI = {fpf['FI_max']:.4f}, ply {fpf['critical_ply']} "
            f"({fpf['critical_theta']:+.1f} deg), mode = {fpf['critical_mode']}"
        )
        print(f"  Predicted failure stress    = {fpf['failure_stress_MPa']:.1f} MPa")
        print()

    print("-" * 74)
    print("O'Brien free-edge energy release rate")
    print("-" * 74)
    print("The reduced laminate keeps the same total thickness but treats the")
    print("delaminated surface plies as carrying no in-plane load: one ply per face")
    print("for the dispersed stacks, four for the blocked stacks, matching the")
    print("firstLast1 / firstLast4 cases in src/matlab/clt_hashin_obrien.m.")
    print(f"Applied stress {REFERENCE_STRESS_MPA:.0f} MPa, {OBRIEN_INTERFACES} interfaces.\n")

    obrien = {}
    for name in GROUP_ORDER:
        thetas = clt.LAYUPS[name]
        n_removed = 4 if "blocked" in name else 1
        mask = clt.inactive_first_last(len(thetas), n_removed)

        A_red, _, _ = clt.abd_matrices(thetas, inactive=mask)
        h = results[name]["thickness_mm"]
        e_lam = results[name]["moduli"]["Ex"]
        e_star = clt.in_plane_moduli(A_red, h)["Ex"]

        g = clt.obrien_g(REFERENCE_STRESS_MPA, h, e_lam, e_star, OBRIEN_INTERFACES)
        obrien[name] = g
        print(
            f"  {name:<15} E_lam = {e_lam:8.1f}  E* = {e_star:8.1f} MPa   "
            f"G_total = {g['G_total_J_per_m2']:7.1f} J/m^2"
        )

    print()
    print("Reported per-interface values for the real laminates were 45-254 J/m^2,")
    print("against an expected Gc of roughly 200-500 J/m^2 for this system.")
    print()
    results["_obrien"] = obrien
    return results


def report_statistics(data: dict, quantity: str) -> dict:
    """Step 4: the principal statistical comparison."""
    print("=" * 74)
    print(f"STATISTICAL COMPARISON -- {quantity}")
    print("=" * 74)

    groups = {name: data[name][quantity] for name in GROUP_ORDER if name in data}
    result = stats_tests.pairwise_welch_holm(groups, group_order=list(groups))

    print(f"{'comparison':<32}{'n':>7}{'t':>9}{'p raw':>10}{'p Holm':>10}")
    print("-" * 74)
    for comp, p_holm in zip(result["comparisons"], result["p_holm"]):
        label = f"{comp.group_a} vs {comp.group_b}"
        flag = " *" if p_holm < 0.05 else ""
        print(
            f"{label:<32}{comp.n_a:>3}/{comp.n_b:<3}{comp.t_stat:>9.3f}"
            f"{comp.p_raw:>10.4f}{p_holm:>10.4f}{flag}"
        )

    n_total = len(result["comparisons"])
    n_raw = sum(1 for c in result["comparisons"] if c.p_raw < 0.05)
    n_holm = sum(1 for p in result["p_holm"] if p < 0.05)
    print("-" * 74)
    print(f"Significant at 0.05:  raw {n_raw}/{n_total}   Holm-adjusted {n_holm}/{n_total}")
    if n_raw > n_holm:
        print(f"{n_raw - n_holm} comparison(s) lose significance once corrected for")
        print(f"{n_total} tests -- which is why the correction is applied.")
    else:
        print("No comparison changed status here; on the real dataset several do.")
    print()
    return result


def regenerate_figures(mechanics: dict, stats_result: dict, data: dict, quantity: str) -> list:
    """Step 5: regenerate the main figures."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed -- skipping figures. pip install -r requirements.txt")
        return []

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    written = []

    # 1. Holm-adjusted p-value heatmap.
    names = stats_result["group_order"]
    mat = stats_result["p_holm_matrix"]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    im = ax.imshow(np.ma.masked_invalid(mat), vmin=0.0, vmax=1.0, cmap="viridis")
    ax.set_xticks(range(len(names)), names, rotation=30, ha="right")
    ax.set_yticks(range(len(names)), names)
    for i in range(len(names)):
        for j in range(len(names)):
            if i == j:
                ax.text(j, i, "—", ha="center", va="center", color="white")
            elif not np.isnan(mat[i, j]):
                star = "*" if mat[i, j] < 0.05 else ""
                ax.text(
                    j, i, f"{mat[i, j]:.3f}{star}", ha="center", va="center",
                    color="white" if mat[i, j] < 0.5 else "black", fontsize=9,
                )
    ax.set_title(f"Holm-adjusted pairwise p-values\n{quantity} (SAMPLE DATA)")
    fig.colorbar(im, ax=ax)
    fig.tight_layout()
    path = OUTPUT_DIR / "holm_pvalue_heatmap.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    written.append(path)

    # 2. Group means with scatter.
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    for i, name in enumerate(names):
        vals = np.asarray(data[name][quantity], dtype=float)
        ax.bar(i, vals.mean(), yerr=vals.std(ddof=1), width=0.6,
               color="#4477aa", edgecolor="black", capsize=5, zorder=2)
        ax.scatter(np.full(vals.size, i), vals, color="black", s=18, zorder=3)
    ax.set_xticks(range(len(names)), names, rotation=20, ha="right")
    ax.set_ylabel(quantity)
    ax.set_title(f"{quantity} by laminate architecture (SAMPLE DATA)")
    ax.grid(axis="y", alpha=0.3, zorder=1)
    fig.tight_layout()
    path = OUTPUT_DIR / "group_means.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    written.append(path)

    # 3. Laminate stiffness comparison.
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ex = [mechanics[n]["moduli"]["Ex"] / 1000.0 for n in GROUP_ORDER]
    ey = [mechanics[n]["moduli"]["Ey"] / 1000.0 for n in GROUP_ORDER]
    x = np.arange(len(GROUP_ORDER))
    ax.bar(x - 0.2, ex, 0.4, label="$E_x$", color="#4477aa", edgecolor="black")
    ax.bar(x + 0.2, ey, 0.4, label="$E_y$", color="#cc6677", edgecolor="black")
    ax.set_xticks(x, GROUP_ORDER, rotation=20, ha="right")
    ax.set_ylabel("Laminate modulus (GPa)")
    ax.set_title("In-plane stiffness from the ABD matrices")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    path = OUTPUT_DIR / "laminate_stiffness.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    written.append(path)

    print("=" * 74)
    print("FIGURES")
    print("=" * 74)
    for p in written:
        try:
            label = p.relative_to(REPO_ROOT)
        except ValueError:
            # Output redirected outside the repository, e.g. by a test.
            label = p
        print(f"  wrote {label}")
    print()
    return written


def main(argv: list | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--quantity",
        default="failure_strain_pct",
        choices=["failure_strain_pct", "failure_stress_MPa"],
        help="which measured quantity to compare statistically",
    )
    parser.add_argument("--no-figures", action="store_true", help="skip figure regeneration")
    args = parser.parse_args(argv)

    data = load_sample()
    print()
    print("!" * 74)
    print("Running on SYNTHETIC sample data (data/sample/). Numbers printed below")
    print("are NOT experimental results. See data/sample/README.md.")
    print("!" * 74)
    print()

    mechanics = report_laminate_mechanics()
    stats_result = report_statistics(data, args.quantity)
    if not args.no_figures:
        regenerate_figures(mechanics, stats_result, data, args.quantity)

    print("Done.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
