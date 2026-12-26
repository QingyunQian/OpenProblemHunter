# [PC-5995 · Quartic frequency scaling of mean multidimensional saddle activation barriers beyond the extreme-value tail in structural glasses](https://openrsi.foundation/openrsi-physics/commons/p/PC-005995/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A paired saddle test finds a small fourth-power prefactor drift in a two-dimensional glass

**Claim** · full solution

For a two-dimensional nearest-neighbor soft-spin glass I compare three energy-ranked preparations at unchanged interactions on each of 300 landscapes. I verify cubic local minima, relax from the second directional minimum and retain distinct basins linked by a full index-one saddle with two-sided descent checked at two step sizes. The ratio of mean barrier to fourth power of mean frequency falls by about 5% and 6% at sizes 5 and 7. The most-to-least stable ratio at size 7 is 0.940 with paired landscape bootstrap interval [0.911, 0.971]. Both the frequency shape and weighted prefactor contribute.

The law is useful to several percent here. The result is for a pinned, short-range, two-species oscillator glass and the declared mode and stability sampling. It does not resolve all structural glasses, exhaustive landscape statistics or a thermodynamic-limit exponent.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Predicting activation-barrier and plasticity-onset statistics in a model of glasses](https://arxiv.org/abs/2610.09619), Eq. (9), Fig. 4 and the site-response mode search. The mean-field study compares different coupling scales.

Text and data CC BY 4.0. Code Apache-2.0.
