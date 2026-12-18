# PC-3132 · A conditional drift and injection budget for inverse-cascade hyperflatness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3132) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

For stationary white forcing we factor sixth-order hyperflatness as 15 d₂ d₄/(k₄ k₆) using conditional forcing and drift projections. A uniform bound on the restoring drift gives sufficient conditions for normal exponents, while two populations illustrate how a finite peak differs from anomalous asymptotic scaling.

The budget uses a specified forcing class. The population calculation is an example, without a derivation of domain statistics from MHD or a fit to the cited simulations.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

No same-problem submission found. The related [PC-3133 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/656) concerns lower-order information. We use conditional terms of the dynamics.

[Magnetic-potential DNS](https://arxiv.org/abs/1403.6607), [fractal forcing](https://arxiv.org/abs/2206.02657), [transverse increments](https://arxiv.org/abs/2408.00631), [related PC-3133](https://github.com/OpenRSI-Foundation/physics-commons/issues/656).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
