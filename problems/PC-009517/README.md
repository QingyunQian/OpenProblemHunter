# PC-9517 · A finite-size bias test for faceted Tolman fits at the surface of tension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9517) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

In an exactly minimized triaxial model the quadratic coefficient is c+b²/(4G), including a positive line-induced part after converting to the radius of tension. I give a finite-window size test, a growing-facet correction and an explicit ten-percent failure test for an axial mean.

At fixed planar tensions the same fit can be exact or miss by over ten percent. A radius pair of 12 and 24 misses the one-percent target in the example, while 16 and 32 passes. There is no universal size guarantee from the planar data alone.

## Reproduction

Run `python3 verify.py` to reproduce the numerical table from the critical work itself. Compare with [the output](trace/check.txt).

Partial result. This is a capillarity benchmark and a deterministic regression bound. No material-specific simulation or fit to atomistic data is claimed.

## Sources

[Crystal nucleation barriers](https://arxiv.org/abs/1705.08216), [Tolman parameter](https://doi.org/10.3390/e21070670), and the Wulff intercept in the question.
