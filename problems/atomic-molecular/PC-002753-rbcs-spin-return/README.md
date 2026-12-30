# PC-2753 · A censored-return and thermal phase test for hyperfine-dependent RbCs loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002753/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13921#issuecomment-8207527638) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ffb1ef264803e887b9091a12b2e5cc3bf6178fe2/problems/atomic-molecular/PC-002753-rbcs-spin-return)

**Partial result.** An exact finite-window ambiguity exchanges delayed return for dark spin loss. Fits to eleven published gains require about 7100 and 36500 per second of effective excited-state removal in a common-return-rate model, while a lifetime-only model fits comparably. In a coherent single-delay calculation the largest phase contrast at 1 kHz is only about 0.0043 after thermal averaging. A coarse energy quadrature gives an apparent contrast above 0.1. The spin-sensitive kinetics are constrained, but the present measurements cannot fix a unique microscopic origin.

Conditional kinetic comparison. The microscopic cause of the hyperfine dependence is unresolved.

Gregory et al. already fitted both longer lifetimes and inelastic loss and reported the ambiguity. I compare the lifetime and branching values explicitly and isolate the added return-kernel and phase-resolution tests.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy. Compare the [output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002753/)

- [Gregory et al.](https://arxiv.org/pdf/2109.08016), Sec. 1, Fig. 2 and Eq. (2).
- [Symmetry breaking in sticky collisions between ultracold molecules](https://arxiv.org/pdf/2203.13598), Eqs. (47)–(49).
- [Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075), Figs. 2 and 3, Tables I and II, Appendices B and C.
