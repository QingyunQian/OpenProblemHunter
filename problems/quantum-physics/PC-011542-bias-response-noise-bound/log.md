# Research log for PC-11542

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Bias reversal exchanges the reservoir weights, preserving the finite response magnitude. The equilibrium part of the rate is controlled by the derivative of the integrated window, so no monotonicity assumption on the product of Lorentzians is needed. The common nonequilibrium part is bounded below directly by the signal.

## Verification

I read the supplemental definitions of the greater propagator, reservoir occupations, linewidth and current. They give e/π in the current and both frequency signs in the transverse rate. Expanding the two convex mixtures gives the same nonnegative cross term. The finite-difference Cauchy–Schwarz norm is exact. The zero-temperature and vanishing-tunnel-element exception is retained.

## Scope

This tests the model with a one-sided inequality in measurable quantities. No reverse-bias data are inferred. Other sources of detector-induced linewidth and multilevel or interacting detectors could change the result.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011542/)

[1] Haldar et al., [Coherence of an Electronic Two-Level System under Continuous Charge Sensing by a Quantum Dot Detector](https://arxiv.org/pdf/2406.11383), main text, Fig. 1(d), and supplementary Sec. II, especially Eqs. (S.15)–(S.22), Table I and Fig. S.4.

## Prior work on this problem

Haldar et al. predicted the polarity effect from numerical curves. I found no earlier solution under either problem number spelling.
