# PC-15973 · A conversion wall-length law with cooling-rate independent mean NMR imbalance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15973) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

In a two-sign growth model the mean imbalance is insensitive to the nucleation rate, even if every wall forms at A–B conversion. I compute the wall length including its prefactor, patch variance scaling and a restriction on finite-wavevector peaks.

Separates a rate-independent mean from frozen morphology and supplies diagnostics for comparing conversion seeding with a later instability.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The frozen model still fails the warming trend under constant amplitudes. Microscopic bias and the actual wall-production history are unresolved.

## Sources

[Levitin et al., Fig. 3 and warming protocol](https://arxiv.org/abs/1805.02053), [A–B transition review, `6.4](https://arxiv.org/abs/2401.07878), [finite-wavevector instability](https://doi.org/10.1103/PhysRevLett.128.015301).
