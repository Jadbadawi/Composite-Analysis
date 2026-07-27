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

| Laminate | Layup |
|---|---|
| QI dispersed | `[45/0/-45/90]4s` |
| DD dispersed | `[67.5/22.5/-22.5/-67.5]4s` |
| QI blocked | blocked equivalent |
| DD blocked | blocked equivalent |

Four lines of evidence were combined:

1. **Tensile testing** — failure force, failure strain, ultimate tensile stress, elastic modulus
2. **Classical Laminate Theory** — baseline strength prediction via ABD matrices, with
   fibre-tension and Hashin failure criteria
3. **3D ply-by-ply Abaqus FE model** — free-edge interlaminar stresses (S13, S23, S33)
   at the central same-angle interface
4. **O'Brien energy release rate** — relative driving force for free-edge delamination
5. **SEM fractography** — dominant damage mechanisms on the fracture surfaces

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

> **Caveat:** every coupon failed near the grips, so results are interpreted **comparatively**
> rather than as intrinsic gauge-section strengths.

## Repository layout

```
CLA.m                                  Main CLT stress calculator + failure criteria (1030 lines)
firsttry.m                             Early CLT implementation
ttest.m                                Welch t-tests on laminate families
FelipeMartinez_ABDmatrix_Calculation.m Reference ABD matrix implementation

data analysis/
  freeedge.m                           Free-edge interlaminar stress post-processing
  peakstressfromcltandexperiment.m     CLT vs experiment peak-stress comparison
  stat.m                               Welch + Holm-corrected significance testing
  jad/, jason/                         Raw tensile test data and per-specimen plots
  CLT_Hashin_OBrien_Results_*.xlsx     Timestamped solver output
  *_heatmap.png                        Holm / raw p-value comparison heatmaps

Abaqus/
  plottingoutofplane.m                 FE out-of-plane stress plotting
  pythin.ipynb                         ODB data extraction
  outofplanedata*.xlsx                 Extracted S13/S23/S33 fields
  Mean_S*.pdf, Peak_S*.pdf             Interlaminar stress comparison figures

Pics of manufactring/                  Layup, debulking and bagging process photos
Jad_Final_Report.pdf                   Final report
Final poster.pdf                       Project poster
```

### `CLA.m` — the main calculator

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

## Requirements

- **MATLAB** (no toolboxes beyond base required for `CLA.m`; `stat.m` uses Statistics and
  Machine Learning Toolbox)
- **Abaqus/CAE** for the FE model (solver output is not tracked — see below)
- **Python + Jupyter** for `Abaqus/pythin.ipynb`

## Notes on tracked content

Literature PDFs, Abaqus solver binaries (`.odb`, `.cae`, `.dat`, …) and raw `.tif`
microscopy scans are excluded via `.gitignore` to keep the repository a reasonable size.
Source code, experimental data, generated figures and the final report are tracked.

Blocked-laminate experimental data was generated by **Jason Wong** and is included here
for comparative analysis only.
