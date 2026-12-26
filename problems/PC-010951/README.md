# PC-10951 · A recoil floor and finite-energy dissipators with fixed DP contrast

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10951) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For finite-rate translation-covariant jump feedback preserving the real initial DP fringe loss at all momenta and separations, the asymptotic point-particle rms momentum is at least sqrt(pi) hbar/(2 R0). A second bound tolerates a uniform contrast error. I construct CPTP models with finite limiting kinetic energy for both free point particles and rigid translations.

How low can dissipation drive the energy while preserving the localization kernel? The proof allows arbitrary imbalance between opposite kicks within the stated class.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The point-particle contrast requirement is stronger than macroscopic matching. The rigid result freezes all internal coordinates. This does not settle experimental compatibility or exclude colored models.

## Sources

[Linear-friction model](https://arxiv.org/abs/2301.07661), [levitated damping comparison](https://arxiv.org/abs/2401.04665). The probabilistic step uses the geometric drift and small-set criterion in Meyn and Tweedie, Markov Chains and Stochastic Stability, second edition.
