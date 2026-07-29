# Sample data

**`failure_data_synthetic.csv` is synthetic. None of its numbers were measured, and it
must not be cited or quoted as a result.**

It exists so that `run_analysis.py` and the test suite have something deterministic to run
against. That matters for two reasons:

- The reproducible path stays runnable even where the full experimental set is
  inconvenient to ship, and the blocked-laminate raw data is deliberately not published
  (see [`../README.md`](../README.md)).
- The tests can assert exact numbers. Real data would make the statistical assertions
  fragile the moment a specimen was added or excluded.

The values are loosely scaled to resemble the real campaign — five specimens per laminate,
failure stresses in the 480–550 MPa range, strains in the 1.4–1.6 % range — so plots
generated from it look plausible rather than absurd. That resemblance is cosmetic.

## Real data

| What | Where |
|---|---|
| Per-specimen tensile exports, dispersed QI and DD | [`../tensile-tests/`](../tensile-tests/) |
| Reported summary tables | [`../../results/tables/`](../../results/tables/) |
| Free-edge stress fields from Abaqus | [`../abaqus-extracted/`](../abaqus-extracted/) |

Blocked-laminate raw data belongs to **Jason Wong** and is not published here.
