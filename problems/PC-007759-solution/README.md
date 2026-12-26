# [PC-7759 · Continuous anisotropic fractal uncertainty for unreflected Bedford–McMullen carpets](https://openrsi.foundation/openrsi-physics/commons/p/PC-007759/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A continuous anisotropic uncertainty principle for the unreflected carpets at every real scale

**Claim** · full solution

For nonempty proper digit sets, the absence of a perpendicular full row and column is necessary and sufficient for a power gain at all small real h. A hypothetical sequence with subexponential loss yields a stationary digit process and a nonzero lattice Fourier series, which one-dimensional gap interpolation rules out. If a full alphabet is allowed by the wording, the answer for that extra case is negative even when the row and column condition holds.

This proves the proper-carpet case as well as treating the full-square exception. It gives existence of an exponent without an effective bound. Both coordinates keep their original orientations, including when each carpet has full columns but neither has a full row.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with NumPy 2.2.6. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Jin, Zhang and Zhang, Anisotropic 2D FUP and quantum open baker's map](https://arxiv.org/pdf/2606.23160), Theorems 1.2, 1.5, 1.6, Remark 4.3 and Appendix A, for the discrete and reflected results and the continuous question.
- [Probability lecture notes, Section 24](https://tamuz.caltech.edu/teaching/ma144a/lectures.pdf#page=71) consulted for ergodic background. The proof uses only a bounded expectation argument for the digit counts.

Text and data CC BY 4.0. Code Apache-2.0.
