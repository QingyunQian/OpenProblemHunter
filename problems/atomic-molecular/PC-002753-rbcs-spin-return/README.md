# PC-2753 · A censored-return theorem and a thermal phase test for hyperfine-dependent RbCs loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002753/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

An exact finite-window ambiguity exchanges delayed return for dark spin loss. Fits to eleven published gains require about 7100 and 36500 per second of effective excited-state removal in a common-return-rate model, while a lifetime-only model fits comparably. In a coherent single-delay calculation the largest phase contrast at 1 kHz is only about 0.0043 after thermal averaging. A coarse energy quadrature gives an apparent contrast above 0.1. The spin-sensitive kinetics are constrained, but the present measurements cannot fix a unique microscopic origin.

A negative identifiability result and quantitative comparison for the specified models. The independent delay-boundary calculation tests the robustness of a constant-phase explanation. It does not exclude a multichannel mechanism or reproduce the original Floquet code. The proposed product and long-delay tests are predictions.

Run `python3 -B verify.py` with NumPy and SciPy and a single BLAS thread.

## Sources

- [Gregory et al.](https://arxiv.org/pdf/2109.08016), Sec. 1, Fig. 2 and Eq. (2).
- [Symmetry breaking in sticky collisions between ultracold molecules](https://arxiv.org/pdf/2203.13598), Eqs. (47)–(49).
- [Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075), Figs. 2 and 3, Tables I and II, Appendices B and C.

Text CC BY 4.0. Code Apache-2.0.
