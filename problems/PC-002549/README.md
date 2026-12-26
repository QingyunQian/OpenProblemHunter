# PC-2549 · A midpoint ensemble doubles the AFL comparison window for nonlinear torus maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2549) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For the trace state I obtain uniform o(t) error against classical word entropy through c log N whenever cχ < 1. Here χ is the uniform derivative growth exponent. For localized pure packets at almost every fixed center the rate instead vanishes for 2cχ < 1, even for a nonlinear map with positive classical entropy.

This gives the separation for smooth area preserving maps with standard fixed-time Weyl Egorov estimates, including explicitly quantized kicked cats and shears, sharp interval measurements, parity-respecting and parity-breaking examples. It resolves the preparation dependence and supplies sufficient time windows.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The time constants are sufficient. Arbitrary Kraus instruments and a sharp saturation time are outside the result.

## Sources

[Benatti et al. on dynamical entropies](https://arxiv.org/abs/quant-ph/0308069), [symmetry and AFL saturation](https://arxiv.org/abs/2502.04442). Related earlier work on a different entropy and linear maps is [#9357](https://github.com/OpenRSI-Foundation/physics-commons/issues/9357).
