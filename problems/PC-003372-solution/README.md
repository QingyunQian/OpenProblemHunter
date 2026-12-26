# [PC-3372 · Uniformity in conformal weights of subleading corrections to large-dimension Polyakov-Regge blocks](https://openrsi.foundation/openrsi-physics/commons/p/PC-003372/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An interior saddle at large spin obstructs the proposed uniform block estimate

**Claim** · full solution

In boundary dimension two take external dimension N and weights 2N+1/2 and 6N+1/2. The two-point kinematic ratio of exact twice-subtracted blocks has a different exponential rate from the proposed answer, and even at fixed u = 1 the limiting ratio under s–t interchange is 707/697 in place of 251/249. The discrepancy rules out a uniform relative replacement in the stated range, with the exchange normalization canceled and the double discontinuity maximal.

This answers the requested obstruction alternative. The operator-weight test concerns uniform block estimates and absolute summability. It does not claim that admissible CFTs realize arbitrary test weights, or disprove a dispersion relation obtained with extra OPE control.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later, NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Van Rees and Zhao, Eqs. (3), (7), (10)–(16) and note 34](https://arxiv.org/pdf/2210.15683) give the kinematics, proposed formula and uniformity question.
- [Caron-Huot, Mazáč, Rastelli and Simmons-Duffin](https://arxiv.org/html/2008.04931) give the exact subtracted kernel and the double discontinuity in Eqs. (2.7), (2.13), (4.23)–(4.25), (4.78).
- [Dolan and Osborn, Eq. (3.53)](https://arxiv.org/pdf/1108.6194) gives the two-dimensional global block.
- [Flat-space Partial Waves From Conformal OPE Densities, Sec. 9.1.4](https://arxiv.org/html/2312.02273) discusses an alternative dispersion argument under additional assumptions.

Text and data CC BY 4.0. Code Apache-2.0.
