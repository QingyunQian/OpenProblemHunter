# [PC-5451 · Mechanism of the dimensionally growing short-time negative dip of the non-Gaussian parameter in mode-coupling theory](https://openrsi.foundation/openrsi-physics/commons/p/PC-005451/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A negative concavity contribution to the short-time non-Gaussian dip in Brownian MCT

**Claim** · full solution

I separate the fourth-moment deviation into three exact memory responses. Slowing of the mean-square displacement produces a nonpositive contribution, opposed by an angular curvature term. The MK calculation changes sign from d=3 to 4 and deepens through d=20 at a common scaled lag. A structured hard-sphere control is already negative in d=3. A growing-cutoff high-dimensional limit gives an explicit negative function.

This addresses the mechanism in the overdamped equations of the source. The analytic limit specifies the density, wave-number and time scaling. The calculation distinguishes the finite-time excursion from the first cutoff Taylor coefficient and from later negative quartic moments. The comparisons use a common scaled lag, without assuming a dimension-monotonicity theorem for arbitrary density or an unregulated zero-time expansion.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3, single-threaded BLAS. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Simple fluctuations in simple glass formers](https://arxiv.org/pdf/2408.06933), Eqs. (6)–(9), (14)–(18), (21), Fig. 2 and the appendix for the memory equations and the reported dip.
- [Franosch and Voigtmann](https://arxiv.org/abs/cond-mat/0202238) for Brownian complete monotonicity and [Schmid and Schilling](https://arxiv.org/abs/1003.4559) for high-dimension scaling.
- [Tagged-particle dynamics in a hard-sphere system](https://arxiv.org/abs/cond-mat/0406036) and [hard-sphere direct correlations](https://research.ibm.com/publications/direct-correlation-function-hard-sphere-fluid) for background on the structured control.

Text and data CC BY 4.0. Code Apache-2.0.
