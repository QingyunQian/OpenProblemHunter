# PC-5450 · A uniform negative-curvature region for random homogeneous residuals with offsets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005450/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14351#issuecomment-8211921723) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c987478aaf818521a33e12dc6b4338041dd40009/problems/statistical/PC-005450-quenched-frsb-marginal-complexity)

**Partial result.** For fixed degree p and aspect ratio strictly below 4(p−1)c_p / [p ξ₀+4(p−1)c_p], with high probability every positive-residual configuration has negative spherical curvature in a tangent direction. A separate numerical audit gives Model B complexity about 1.38e−8 at the k=16 endpoint.

I retain a sufficient no-positive-minimum region for a constant plus pure-degree covariance and finite-hierarchy diagnostics. Neither the general full-RSB complexity formula nor the dynamics or an exact threshold is established.

The previous fixed-point argument left a uniformity gap. A joint net over positions and residual directions and a rank estimate give a simultaneous bound even as e decreases to zero. The revised computation reports endpoint attempts separately from interior solves and selects restarts on residual alone.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B verify_all.py with one BLAS thread. Compare [verification_output.txt](verification_output.txt), especially the residuals and endpoints available. Cross-version differences in continuation are possible. A missing or poorly resolved endpoint gives no conclusion at that level. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2407.02082
- https://arxiv.org/abs/2407.02092
- https://arxiv.org/abs/2606.28298
- https://arxiv.org/abs/2208.11730
- https://arxiv.org/abs/2207.06161
- https://arxiv.org/abs/2306.13326
- https://arxiv.org/abs/2405.01735
