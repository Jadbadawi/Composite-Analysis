# Archive

Superseded material, kept for traceability rather than reuse. **Nothing here is part of the
current analysis** — the maintained code lives in [`../src/`](../src/) and the reported
outputs in [`../results/`](../results/).

## `early-scripts/`

| File | What it is | Why it is archived |
|---|---|---|
| `dd_quad_stiffness_equivalence.m` | Matches the in-plane **A** matrix of a Double-Double layup to a quasi-isotropic quad layup, to pick stiffness-equivalent stacking sequences. | Header records **`Author: ChatGPT`** — generated code, not the author's own work, and superseded by the ABD implementation in `src/matlab/clt_hashin_obrien.m`. Kept because it documents how the stiffness-matched layups were originally chosen. |
| `tensile_curves_earlier_version.m` | Per-specimen tensile curve reader and plot exporter. | An earlier, less general version of `src/matlab/tensile_curve_batch_reader.m`, which handles varying header positions and missing strain columns. Retained in case a result needs tracing back to the version that produced it. |

## `solver-output/`

Timestamped `CLT_Hashin_OBrien_Results_*.xlsx` exports from repeated runs of the CLT
calculator during the project. Only the final run is promoted to
[`../results/tables/`](../results/tables/); the rest are kept so intermediate numbers
quoted in drafts can still be located.

## `draft-figures/`

Earlier renders and variant versions of figures whose final form is in
[`../figures/`](../figures/) or [`../results/figures/`](../results/figures/). Same data,
different formatting — kept only so figure provenance is checkable.

## `draft-documents/`

Working documents and earlier poster drafts.
