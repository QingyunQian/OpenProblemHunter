# PC-3871 · Sharp pre-retreat threshold bounds with a lagging climate response and an indistinguishable pair of histories

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Diagnosing Greenland ice-sheet threshold exceedance before a macroscopic transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-003871/)

**Partial result**

A bounded-curvature equilibrium curve with lag feedback gives an explicit feasible interval for the fixed-forcing fold. The interval is sharp for pointwise balance constraints. Even exact continuous ramp records can be identical for two coupled models with opposite threshold labels. Any binary alarm has worst-case error at least one half on this pair. I give a decision with abstention outside this ambiguity and distinguish its error rate from missed alarms.

The bounds require a calibrated class of response curves. A held-out coupled-model evaluation and transfer to the real record have not been performed. The result is neither an empirical false-alarm estimate nor a determination of Greenland's current state.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003871/)

[Coupled hysteresis study](https://egusphere.copernicus.org/preprints/2026/egusphere-2026-6194/) and [Petrini et al.](https://tc.copernicus.org/articles/19/63/2025/) for model context. [Taylor, Hendrickx and Glineur](https://arxiv.org/abs/1502.05666) for the interpolation framework.

## Prior work on this problem

Coupled-model studies already show the lag between threshold crossing and visible ice loss. The value-slope inequalities used here are a one-dimensional case of smooth strongly convex interpolation. The new application includes unknown response coefficients, both hold outcomes and a ramp realizing identical full records.
