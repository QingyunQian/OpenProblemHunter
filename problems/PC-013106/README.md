# PC-13106 · Growing mean XEB for a specific single-site design on a logarithmic-depth fSim grid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13106) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** For independent Clifford–Rₓ(π/4)–Clifford gates the sign sampler gives mean (1+q^d)^n−1 with q = (1+2√2)/9. The argument also treats Haar gates. For the experimental √X, √Y, √W alphabet every r(U) vanishes and this sampler has mean zero.

The result leaves the experimental gate-set hardness exponent open.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Motivating question](https://arxiv.org/abs/2603.09901), [Barak, Chou and Gao](https://arxiv.org/abs/2005.02421), [Limitations of Linear Cross-Entropy](https://doi.org/10.1103/PRXQuantum.5.010334).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9590#issuecomment-8111121905) · [Revised argument](proof.md)
