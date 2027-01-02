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
