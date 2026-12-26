# [PC-5449 · Closed variational marginal-complexity scheme for spiked random landscapes with outlier Hessian eigenvalues](https://openrsi.foundation/openrsi-physics/commons/p/PC-005449/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A signal-curvature variational principle for bulk-marginal minima of mixed spherical fields

**Claim** · full solution

I derive the annealed count exponent at prescribed energy and overlap, resolved also by the Hessian curvature along the signal. At a bulk edge touching zero, a destabilizing dimensionless spike r > 1 costs (r²−1)/4 − (r−1) + (log r)/2 per degree of freedom. The curvature selected among minima is 1/r in bulk-width units, even when the unfiltered projected curvature 2−r is positive.

The count is the first-moment Kac–Rice complexity in shrinking macroscopic windows, with a positive definite Hessian at finite size. It covers mixed isotropic fields and smooth signal potentials, including the deterministic-shift pure case. It makes no claim that annealed and quenched complexities agree. The pure spiked-tensor determinant cost has precedents cited below.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Kent-Dobias, marginal-optimum conditioning, conclusion](https://arxiv.org/pdf/2407.02082) and [minimal supersymmetry breaking, §§2.2.9–2.2.11](https://arxiv.org/pdf/2606.28298) for the marginality and signal question.
- [Ben Arous, Mei, Montanari and Nica](https://arxiv.org/pdf/1711.05424), [Ros et al.](https://arxiv.org/abs/1804.02686) and [Piccolo, §§1–2](https://arxiv.org/pdf/2312.12323) for earlier spiked landscapes, the rank perturbation and extrema complexity.
- [Topological exploration of empirical risk landscapes](https://arxiv.org/abs/2602.17779) for the distinction between finite index and a true minimum in a different model.

Text and data CC BY 4.0. Code Apache-2.0.
