# Composite Analysis — Thin-Ply QI vs Double-Double Laminates

Experimental and numerical study of the unnotched tensile behaviour of thin-ply,
stiffness-equivalent **Quasi-Isotropic (QI)** and **Double-Double (DD)** laminates,
covering free-edge interlaminar stresses, ply blocking, and tensile failure mechanisms.

Undergraduate research project (AENG30017), Department of Aerospace Engineering,
University of Bristol, 2025–2026. Supervisor: Prof. Michael R. Wisnom.

## Research question

Conventional-thickness DD laminates carry a well-documented unnotched tensile penalty
relative to stiffness-equivalent QI laminates, usually attributed to elevated free-edge
stresses, earlier matrix cracking and delamination. This project asks whether that penalty
is **intrinsic to the DD architecture** or merely a consequence of **matrix- and
interface-dominated damage mechanisms that thin plies suppress** — and whether the same
suppression applies to the classical strength penalty of ply blocking.

## What was done

Four 32-ply laminates were manufactured from TC33/K51 spread-tow thin-ply prepreg
(0.03 mm ply thickness) and tested in unnotched tension with video-gauge strain measurement:

![Laminate architectures](figures/00-laminate-architectures.png)

*The four architectures. Blocking groups four plies of the same angle together while
preserving the in-plane stiffness of the dispersed equivalent, so any strength difference
is a stacking effect rather than a stiffness effect.*

| Laminate | Layup |
|---|---|
| QI dispersed | `[45/0/-45/90]4s` |
| DD dispersed | `[67.5/22.5/-22.5/-67.5]4s` |
| QI blocked | `[45×4/0×4/-45×4/90×4]s` |
| DD blocked | `[67.5×4/22.5×4/-22.5×4/-67.5×4]s` |

Each is 32 plies at 0.03 mm, so a 0.96 mm laminate. The blocked stacks contain the same
proportion of each orientation as their dispersed counterparts, so their **A** matrices are
identical — asserted in `tests/test_clt.py`. That is what makes any strength difference
attributable to stacking rather than to stiffness.

Four lines of evidence were combined:

1. **Tensile testing** — failure force, failure strain, ultimate tensile stress, elastic modulus
2. **Classical Laminate Theory** — baseline strength prediction via ABD matrices, with
   fibre-tension and Hashin failure criteria
3. **3D ply-by-ply Abaqus FE model** — free-edge interlaminar stresses (S13, S23, S33)
   at the central same-angle interface
4. **O'Brien energy release rate** — relative driving force for free-edge delamination
5. **SEM fractography** — dominant damage mechanisms on the fracture surfaces

### Manufacturing and testing

![Manufacturing process](figures/01-manufacturing-process.jpg)

Panels were laid up by hand, vacuum-bagged and autoclave-cured, then cut into untabbed
coupons.

<img src="figures/02-tensile-test-rig.jpg" width="330" align="right" />

Testing used an **Instron 1342** with a **video-gauge** for non-contact strain measurement,
which avoids the local stiffening and stress concentration a bonded extensometer or strain
gauge would introduce on a 32-ply thin-ply coupon.

Coupons were run **untabbed** after preliminary tabbed tests failed prematurely at the tab
ends. This helped, but did not fully solve the problem — see the caveat below.

<br clear="right" />

## 3D free-edge finite element model

The FE work is the numerical half of the argument: if DD really does carry an intrinsic
penalty, it should show up as a more severe free-edge stress state than QI at matched
in-plane stiffness.

![FE model, boundary conditions and extraction path](figures/03-fe-model-bcs-path.png)

*A ply-by-ply 3D model of the coupon strip. One end is fully fixed, the other pulled to
`Ux = 1 mm`; interlaminar stresses are read along the marked **path** across the width at
mid-length, far enough from both ends that the grip constraint has died out.*

Every one of the 32 plies is meshed discretely through the thickness — the free-edge
problem is a ply-scale effect, so smearing the laminate into an equivalent shell would
delete the very thing being measured:

![Mesh detail](figures/04-fe-mesh-detail.png)

### What is being extracted, and where

![Interlaminar stress components](figures/05-interlaminar-components.png)

*The three interlaminar components at the central same-angle interface — `S33 = σzz`
(peel), `S13 = σxz` and `S23 = σyz` (interlaminar shear). The interface of interest is the
90°/90° pair in QI and the 67.5°/67.5° pair in DD.*

### Results

| | |
|---|---|
| ![Free-edge S33, all four laminates](figures/06-free-edge-s33.png) | ![QI blocked S33 profile](figures/07-free-edge-profile-qi.png) |
| **All four laminates** — `\|S33\|` across the coupon width. The interior is essentially stress-free; everything happens in the last ~1 mm at each edge. | **QI blocked, single laminate** — the same picture in signed form: flat through the interior, then a steep excursion right at the free edge. |

Two things come out of this. QI and DD develop **genuinely different free-edge stress
states despite matched in-plane stiffness** — so the architectures are not interchangeable
at the ply scale even when the ABD matrices say they are. And **blocking raises the local
magnitudes** in both families, which is the conventional explanation for the blocking
strength penalty.

Feeding these fields into the **O'Brien energy release rate** gave per-interface values of
**45–254 J/m²**, sitting within or below the expected critical range for this system
(Gc ≈ 200–500 J/m²) for three of the four laminates. So the free-edge stresses are real and
architecture-dependent, but for the most part **not large enough to drive delamination
first** — which is the crux of the whole result.

## `CLA.m` — the CLT calculator

The core script. Given material properties, ply thickness and a stacking sequence it:

- builds the **ABD matrix** for each laminate (`build_ABD_constantT`)
- runs a **fibre-tension-only first-ply-failure** check (`run_CLT_tensionOnly`)
- runs a **full 2D Hashin FPF** analysis across all four modes — fibre tension/compression,
  matrix tension/compression (`run_CLT_HashinFPF`, `hashin2D_planeStress`), with load
  scaling `LF = 1/sqrt(FI)`
- back-calculates **local fibre-direction strain ε₁** at the measured experimental failure
  strain (`run_CLT_expE1_from_ex`)
- computes **O'Brien energy release rates** for free-edge delamination
- compares FULL against REDUCED (constant-thickness) laminate models
- exports timestamped results to `data analysis/CLT_Hashin_OBrien_Results_*.xlsx`

Material properties (TC33/K51) and experimental mean failure strains are set in the
configuration block at the top of the file.

### What it says about the coupons

The most useful output is the back-calculated local ply strain — it converts a laminate-level
measurement into something comparable against the material's own fibre allowable:

| | |
|---|---|
| ![Critical local ply strain at failure](figures/08-clt-critical-ply-strain.png) | ![Failure stress vs reference](figures/09-failure-stress-vs-ref.png) |
| **Critical local ply ε₁₁ at failure** — QI reaches 1.42 % against a 1.5 % reference (↓5 %), DD only 1.16 % (↓23 %). | **Failure stress** — QI 13 % below its reference value, DD 25 % below. |

Both laminates underperform their references, and **DD underperforms by more**. Taken alone
that looks like the classic DD penalty. It isn't: the shortfall tracks the grip-failure
problem below, and the four laminates are statistically indistinguishable when compared
against *each other* rather than against literature values.

## Key findings

- All four laminates failed at **similar global strains (1.41–1.53 %) and stresses
  (496–538 MPa)**; blocked DD gave the highest mean, but the QI–DD difference did not
  survive Holm correction for multiple comparisons.
- The FE model confirmed QI and DD develop **distinct free-edge stress states despite
  matched in-plane stiffness**, and that blocking raises local stress magnitudes.
- Per-interface O'Brien energy release rates (**45–254 J/m²**) sat within or below the
  expected critical range for this system (Gc ≈ 200–500 J/m²) for three of four laminates,
  so **free-edge delamination was not the controlling mechanism**.
- SEM showed fibre fracture across all four DD orientations and matrix-dominated separation
  at the 90° ply in QI — consistent with **thin-ply suppression of the damage modes that
  conventionally penalise DD architectures**.

| | |
|---|---|
| ![Mean stress-strain, QI vs DD](figures/10-stress-strain-qi-vs-dd.png) | ![Holm-adjusted p-value heatmap](figures/12-holm-pvalue-heatmap.png) |
| **Mean stress–strain response** — the two architectures track each other almost exactly to failure, DD sitting marginally higher. Shaded bands are the scatter across specimens. | **Holm-adjusted Welch p-values, failure strain** — after correcting for multiple comparisons only one pair (dispersed DD vs blocked DD) clears 0.05. |

That second plot is the one that decides the question. Raw pairwise tests throw up
differences; once Holm correction is applied for the number of comparisons actually being
made, almost all of them disappear.

### Fractography

![SEM fractography](figures/11-sem-fractography.jpg)

*QI (top) and DD (bottom): full fracture surfaces on the left, magnified cross-sections
across the ply orientations on the right.*

The mechanism is visible directly. QI shows **matrix-dominated separation localised at the
90° ply** — a single weak orientation doing the failing. DD shows **fibre fracture across
all four orientations**, with damage distributed rather than concentrated at one ply. That
is exactly what the thin-ply-suppression hypothesis predicts: with no weak matrix-dominated
ply to fail first, the DD architecture loses the mechanism that normally penalises it.

> **Caveat:** every coupon failed near the grips, so results are interpreted **comparatively**
> rather than as intrinsic gauge-section strengths.

## Repository layout

```
run_analysis.py          Reproducible entry point — see below
requirements.txt         Python dependencies

src/
  matlab/                MATLAB analysis, as used for the reported results
    clt_hashin_obrien.m      CLT + Hashin FPF + O'Brien G  ◄ the main calculator
    free_edge_signed_stress.m    Signed free-edge stress profiles
    interlaminar_stress_plots.m  S13/S23/S33 peak and mean comparisons
    welch_holm_significance_tests.m  Computes the Welch + Holm statistics
    welch_holm_pvalue_heatmaps.m     Plots them as heatmaps
    clt_vs_experiment_peak_stress.m  CLT prediction against measurement
    tensile_curve_batch_reader.m     Per-specimen curve reader and exporter
    mean_stress_strain_qi_vs_dd.m    Mean stress–strain comparison figure
    peak_analogue_analysis.m         Peak load extraction
    repo_root.m                      Path helper, so scripts run from anywhere
    third-party/                     Not my code — see its README
  python/
    clt.py                   CLT, Hashin and O'Brien in Python
    stats_tests.py           Welch t-tests with Holm correction
    extract_odb_interlaminar.ipynb   Abaqus ODB extraction

tests/                   Automated checks on the above (65 tests)

data/                    All datasets, with provenance — see data/README.md
  tensile-tests/           Raw per-coupon Instron + video-gauge exports
  abaqus-extracted/        Free-edge stress fields read from the ODB
  sem-metadata/            SEM acquisition settings
  sample/                  Small synthetic set for the reproducible path

models/
  abaqus/                  eLamX-exported shell section deck
  elamx/                   eLamX laminate model

results/
  figures/                 Generated figures, grouped by what they show
  tables/                  Reported tables, incl. the final CLT run

figures/                 The curated figures used in this README
manufacturing/images/    Layup, bagging, cure and defect photography
docs/                    final-report.pdf, poster.pdf, references/
archive/                 Superseded scripts, drafts and earlier solver runs
```

## Reproducing the analysis

The reported numbers were produced by the **MATLAB** in `src/matlab/`. Because that needs
a licence, the central calculation — ABD matrices, Hashin first-ply-failure, O'Brien
energy release rate and the Holm-corrected statistics — is also implemented in Python and
is runnable with no licensed software:

```bash
python -m pip install -r requirements.txt
python run_analysis.py
```

That loads the included sample data, builds the ABD matrices for all four architectures,
runs the failure criteria and the O'Brien calculation, performs the pairwise
Welch + Holm comparison, and writes figures to `results/reproduced/`.

> The sample dataset in `data/sample/` is **synthetic** and clearly labelled as such. It
> exists so the pipeline runs deterministically and the tests can assert exact numbers.
> Statistics printed by `run_analysis.py` are *not* the reported experimental results —
> those are in `results/tables/` and in the [final report](docs/final-report.pdf).

### Tests

```bash
python -m pytest
```

The suite checks the properties the analysis depends on, rather than just that the code
runs — that a symmetric laminate really does give a zero **B** matrix, that **A** is
genuinely unchanged by blocking (the stiffness-matching premise the whole comparison
rests on), that a unidirectional laminate recovers `E1` and `E2` exactly, that Hashin
returns unity at each allowable, and that the Holm implementation matches hand-computed
adjusted p-values.

### Requirements

| For | Needs |
|---|---|
| `run_analysis.py`, `tests/` | Python 3.9+, `numpy`, `scipy`, `matplotlib`, `pytest` |
| `src/matlab/clt_hashin_obrien.m` | MATLAB, base only |
| `src/matlab/welch_holm_significance_tests.m` | MATLAB + Statistics and Machine Learning Toolbox |
| `src/python/extract_odb_interlaminar.ipynb` | Python + Jupyter, run against an Abaqus ODB |
| The FE model | Abaqus/CAE (solver output not tracked) |

## Notes on tracked content

Literature PDFs, Abaqus solver binaries (`.odb`, `.cae`, `.dat`, …) and raw `.tif`
microscopy scans are excluded via `.gitignore` to keep the repository a reasonable size.
Source code, experimental data, generated figures and the final report are tracked.

Figures in `figures/` are either existing repository plots or panels cropped from
[`docs/final-report.pdf`](docs/final-report.pdf).

**Compression allowables were never measured** for this material. `Xc` and `Yc` in the
CLT configuration are rough placeholders, and any result depending on a compressive
failure mode inherits that uncertainty. Under the unnotched tension studied here the
compressive modes are not critical, but the placeholder values should not be reused.

Blocked-laminate experimental data was generated by **Jason Wong**. The derived tables
are included here for comparative analysis and remain credited to him; his raw
per-specimen measurements are **not** published, so blocked-laminate results can be
inspected but not recomputed from this repository alone.

## Licence

Code is MIT; data, figures and written analysis are CC BY-NC 4.0. Third-party material —
one reference MATLAB script, the bibliography, and Jason Wong's data — is excluded from
both. See [LICENSE](LICENSE) for the exact split, and [CITATION.cff](CITATION.cff) to cite
the work.

This was an assessed undergraduate project (AENG30017, University of Bristol) and is
published for portfolio purposes. Please do not submit any part of it as your own work.
