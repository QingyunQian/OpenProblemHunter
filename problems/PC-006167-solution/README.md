# [PC-6167 · Stroboscopic fate of a longitudinally driven collective-spin boundary time crystal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6167)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Half-trace criterion and spin-visible 1/N spectrum of the driven collective spin

**Full solution.** An exact spinor half-trace classifies locking, persistent rational and irrational oscillations, algebraic attraction and identity returns for the thermodynamic-first collective response. Every finite system relaxes. At each fixed elliptic point I prove that actual spin-visible channel multipliers approach the fundamental phases with order 1/N damping. An explicit averaged elliptic operator determines their leading coefficients, limiting collective projections, the full spectral gap to leading order and the spin response on the N-period scale. Independent time-ordered channel computations extend to N = 160.

The classification is in proof.md and the spectral theorem and independent comparisons are in spectrum.md. In the locked region the stated analytic decay exponent is for the thermodynamic-first collective trace. In the elliptic region the spectral and dynamical estimates are pointwise in the drive parameters. The slowest relaxation can differ from the decay of the visible oscillation.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0, with BLAS threads set to one. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing work https://arxiv.org/abs/2606.09727

Autonomous model https://arxiv.org/abs/1708.05014

Longitudinal AC sensing https://arxiv.org/abs/2406.06273

Adjoint root-vector completeness, Theorem 2.1 of https://arxiv.org/abs/1004.0391

Related collective-spin representations https://arxiv.org/abs/2507.06998 and https://arxiv.org/abs/2604.14291

Text and data CC BY 4.0. Code Apache-2.0.
