# A two-amplitude heat-flux closure with a yielding thin lithosphere

PC-3262 · [Heat-transport scaling laws for intermediate mantle lid regimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

An implicit two-amplitude law predicts both boundary fluxes with no fitted flux coefficients. For the tested roll model the 24-temperature-coefficient closure differs from a 176-coefficient calculation by at most 1.67% in transported heat. At Ra=4500 with unit internal heating, decreasing yield strength from 400 to 140 raises normalized surface flux from 2.357 to 3.064 and basal flux from 1.357 to 2.064.

A reduced thin-sheet, infinite-Prandtl roll model. Thermal resolution and thermal stability are tested within a fixed velocity subspace. Episodic overturn, intrusive heating and spherical geometry are not represented.

Surface and basal heat flux as functions of Rayleigh number, volumetric heating and yield strength in a tractable viscoplastic lid model. I compare steady sluggish and partially yielded rolls over 18 parameter combinations.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run with NumPy and SciPy. Columns are H, Ra, Y, yielded flag, signed mobility, surface and basal flux, percentage errors of the small and middle closures in the convective contribution, and largest real stability eigenvalue. Quadrature skew symmetry and momentum residuals are asserted.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 mantle.py`.

## Sources

[Official statement for PC-3262](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

- [Cooling models and the intermediate-lid gap](https://arxiv.org/pdf/2603.25232)
