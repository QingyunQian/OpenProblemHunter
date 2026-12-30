# PC-12967 · Renewal dynamics for near-Zipf ranks and a head-turnover bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012967/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13450#issuecomment-8228124770) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/interdisciplinary/PC-012967-lexical-flux)

**Partial result.** Renewal yields exponent g/(b−1) and at b=2 at most t K(K+1)/(n+1) expected losses from a protected top K. Surviving bulk rank xn typically moves to xn/(1+tx) before block exchange. Large upward jumps remain, unlike centered rank-independent relative jumps. There is no context- or niche-dependent drift.

A stochastic construction. The rate ratio, amount of mixing and time unit have no independent corpus calibration. The requested niche-specific dynamics remain unresolved.

The renewal step alone has a conditional binomial transition law. The large biased bulk jumps identified in review survive bounded exchanges.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy. The [output](check.txt) gives a fixed-seed stochastic check, not the proof.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012967/)

- [Piantadosi (2014)](https://sites.socsci.uci.edu/~lpearl/courses/readings/Piantadosi2014InPress_ZipfsLaw.pdf) on changing frequencies and context dependence.
- [Pechenick, Danforth and Dodds](https://arxiv.org/pdf/1503.03512), especially Figures 4 and 5, for the English-fiction frequency and flux slopes.
- [Cocho et al.](https://arxiv.org/abs/1505.03783) for rank diversity and the three regimes.
- [Ruck et al.](https://arxiv.org/abs/1703.10698) for neutral copying with turnover and [Quijano, Dale and Sindi](https://arxiv.org/abs/2107.09948) for multilingual tests of rank stability.

Text and data CC BY 4.0. Code Apache-2.0.
