# [PC-6167 · Stroboscopic fate of a longitudinally driven collective-spin boundary time crystal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6167)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A half-trace classification and visible channel multipliers of the driven collective spin

**Full solution.** An exact two-component return map for the thermodynamic-first collective signal separates locking, persistent rational and irrational oscillations, algebraic attraction and identity returns. I prove fixed-N relaxation and an O((1 + κt)/S) collective error bound in the elliptic region, then track actual time-ordered channel multipliers and their nonzero spin weights through N = 96.

The gap classification is analytic for the collective response with N taken to infinity first. Finite-size spectral tracking is numerical, including explicit residues and residual checks. It does not assume a uniform spectral theorem for nonnormal channels.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0, with BLAS threads set to one. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing work https://arxiv.org/abs/2606.09727

Autonomous model https://arxiv.org/abs/1708.05014

Longitudinal AC sensing https://arxiv.org/abs/2406.06273

Text and data CC BY 4.0. Code Apache-2.0.
