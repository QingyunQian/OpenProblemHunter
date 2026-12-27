# PC-1567 · A moving transmission threshold distinguishes onset from persistent microcavity loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1567) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A matched single-mode scattering calculation gives a 50 percent transmission wave number of 2.959 inverse micrometres at 25 nm. At 35 nm the threshold rises to 3.521 and transmission at 3 falls below 0.000074 across the tested shoulder widths.

Explains the onset scale and excludes a persistent cutoff from ordinary transmission in the calibrated wall and encounter model.

Partial mechanism test. Neither the actual high-wall profile nor the competing out-of-mode losses are measured here. A 50 ps interval is used only as a time-scale comparison.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Box measurements and Eq. S1](https://arxiv.org/abs/2112.12787), [structural characterization](https://arxiv.org/abs/2211.05096).
