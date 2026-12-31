# PC-15885 · Full-grid polarization comparisons and an infrared obstruction to windowed matching

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015885/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13793#issuecomment-8232573074) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/da0930ab187310a05074d8f00b8db3acd9c36716/problems/high-energy/PC-015885-linearly-polarized-saturation-shower)

**Partial result.** For the original kernel at γ=4, p=2 the RMS mismatch over 15 polarization points is .02617, .02938 and .02799 at 240, 360 and 480 BK radial nodes. The tail is unresolved. I withdraw the proposed multiplicative matching prescription.

Finite-cutoff phenomenological evolution. I retain a conditional branching representation, without claiming a QCD shower derivation, Monte Carlo precision or a continuum tail prediction.

The earlier six-point metric omitted three momentum ratios and a matching window broke real-virtual cancellation. The following gives all points and the flow equations.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 grid.py using g++ with C++17, from this directory. Compare [grid.txt](grid.txt). Each triple gives model, reference and difference. The separate 20 GeV entry after each block does not enter the 15-point RMS.

## Sources

- https://arxiv.org/abs/2211.07174
- https://arxiv.org/abs/2307.04185
- https://arxiv.org/abs/1105.1991
- https://arxiv.org/abs/1109.6293
- https://arxiv.org/abs/1108.1752
- https://arxiv.org/abs/1101.0715
- https://arxiv.org/abs/1508.04438
- https://arxiv.org/abs/1710.05698
- https://arxiv.org/abs/2510.08454
- https://arxiv.org/abs/2610.26004
