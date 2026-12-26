# [PC-6539 · Analytical approximation beyond linear local-field screening for the small-wavevector static quadratic density response of the electron gas](https://openrsi.foundation/openrsi-physics/commons/p/PC-006539/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A parameter-free exchange vertex improves small-q quadratic response on the PIMC grid

**Claim** · full solution

For the 3D unpolarized gas at rs = 3.23 and T/TF = 1 I add a local Dirac exchange second derivative to the three-leg screened kernel. On all 12 finite 14-electron reweighting rows with nonzero legs in the first four shells, mean absolute error falls from 0.01018 to 0.00195 in n/T² units. The corresponding ITCF errors fall from 0.00910 to 0.00295. Neither approximation fits any quadratic data. Both mean improvements remain positive in a simultaneous 3.5-standard-deviation sensitivity box for measured linear local fields and quadratic data.

This is a finite-temperature hybrid approximation, using PIMC linear local fields with a zero-temperature exchange vertex. Tests include a fixed-spin canonical cell calculation, quadrature refinements and larger but statistically inconclusive cells. It need not match all rows within errors or extrapolate to zero momentum.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Svensson et al., Eq. (24), Figs. 7–8](https://arxiv.org/abs/2604.15934) and [Svensson, Chuna, Vorberger, Moldabekov, Hamann, Schwalbe, Tolias and Dornheim, Rossendorf dataset v1](https://doi.org/10.14278/rodare.4756) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), selected rows and grid indices converted in extract.py). Related [nonlinear DFT](https://arxiv.org/abs/2512.07457) and [finite-temperature ideal response](https://arxiv.org/abs/2609.29257).

Text and data CC BY 4.0. Code Apache-2.0.
