# PC-10433 · Full logarithmic window and late CNT saturation for full-entropy partitions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10433) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For the stated covariant Weyl quantizations and every finite full-entropy partition I obtain H_N(k)/log N → min(t,1) when k log λ/log N → t, also at infinity. Every sufficiently fine partition qualifies. For general finite partitions I give bounds and the exact leading term up to t = 1.

The CNT supremum permits placing a trace-state ensemble at the midpoint of the observed block. Both positive and negative Egorov iterates then need to be controlled only up to half the block length. A joint approximation on fixed blocks gives the upper rate. Monotonicity and the dimension ceiling finish saturation without a period hypothesis.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

For partitions of intermediate entropy the estimates need not coincide past the logarithmic scale. I specify the fixed-Fourier-mode correspondence, including the coordinate translation convention. I do not claim universality for arbitrary unitaries termed quantizations.

## Sources

[Benatti, Cappellini, De Cock, Fannes & Vanpeteghem](https://arxiv.org/abs/quant-ph/0308069), in particular the Weyl conventions, coherent frame and Theorem 7.1. [Published source supplied with the question](https://users.ictp.it/~valerio/papers/BCF_03.pdf).
