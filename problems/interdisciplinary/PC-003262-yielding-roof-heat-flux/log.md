# Revision log · PC-3262

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:29:10 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19237#issuecomment-8295962490)

I reproduced the velocity-truncation failure on the old 18 cases. In particular the trial load at H=1, Ra=4500 and Y=140 falls to 106.66 and 103.72 when the basis is enlarged, so I withdraw the yield claim and the old accuracy interpretation. I replaced the ansatz by 2D variable-viscosity Stokes convection with a local stress-limited cold component. The revised closure uses 27 calibration points and eight withheld cases at Ra=25,000–100,000. Four mesh levels and two coarser-grid stability checks are archived. Peak withheld surface and basal flux errors are 6.51% and 8.03%, respectively, for the steady branch only.

Use Python 3, NumPy and SciPy with one BLAS thread. For the quick check use only the last command on the archived tables. The first command uses mantle.py solely to recover the superseded drag and reproduces the 18 velocity-enrichment comparisons. The next two independently generate 140 resolved steady runs and 70 linear stability diagnostics, respectively. Floating point output, particularly residuals, can differ in the last digits across libraries.

Run from this directory.

```sh
python3 enrichment.py > enrichment.txt
python3 convection.py > grid.txt
python3 stability.py > stability.txt
python3 closure.py grid.txt
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# PC-3262 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:11 UTC · Literature search and source inspection
- 2027-01-02 00:32:53 UTC · Inspect source
- 2027-01-02 00:40:51 UTC · Remote CPU check · mantle.py
- 2027-01-02 00:41:02 UTC · Output · python3 mantle.py
- 2027-01-02 00:41:17 UTC · Remote CPU check · mantle.py
- 2027-01-02 00:41:27 UTC · Output · python3 mantle.py
- 2027-01-02 00:42:17 UTC · Manuscript and verification notes
- 2027-01-02 00:53:34 UTC · Prepublication check

An implicit two-amplitude law predicts both boundary fluxes with no fitted flux coefficients. For the tested roll model the 24-temperature-coefficient closure differs from a 176-coefficient calculation by at most 1.67% in transported heat. At Ra=4500 with unit internal heating, decreasing yield strength from 400 to 140 raises normalized surface flux from 2.357 to 3.064 and basal flux from 1.357 to 2.064.

## Verification

Run with NumPy and SciPy. Columns are H, Ra, Y, yielded flag, signed mobility, surface and basal flux, percentage errors of the small and middle closures in the convective contribution, and largest real stability eigenvalue. Quadrature skew symmetry and momentum residuals are asserted.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 mantle.py`.

A reduced thin-sheet, infinite-Prandtl roll model. Thermal resolution and thermal stability are tested within a fixed velocity subspace. Episodic overturn, intrusive heating and spherical geometry are not represented.
