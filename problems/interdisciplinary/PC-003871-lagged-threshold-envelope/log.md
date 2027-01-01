# Research log for PC-3871

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Correct the observed transient loss by its kinetic and lag terms before interpreting it as an equilibrium constraint. Adjacent interpolation inequalities eliminate the unknown curve between observations. The unobserved branch admits sharp curvature extensions, which can retain identical observed histories despite different held-forcing limits.

## Verification

The hold dynamics is cooperative, with positive determinant and negative trace on the increasing branch. The excess curvature integral is fixed by the adjacent slopes and its first moment by the values. Placing the curvature at opposite ends gives both feasibility bounds. A constant post-record curvature realizes each endpoint of the threshold interval. I checked the common linear ramp and the two opposite hold outcomes. Wrong decisive calls and missed alarms with abstentions have different guarantees.

## Scope

The bounds require a calibrated class of response curves. A held-out coupled-model evaluation and transfer to the real record have not been performed. The result is neither an empirical false-alarm estimate nor a determination of Greenland's current state.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003871/)

[Coupled hysteresis study](https://egusphere.copernicus.org/preprints/2026/egusphere-2026-6194/) and [Petrini et al.](https://tc.copernicus.org/articles/19/63/2025/) for model context. [Taylor, Hendrickx and Glineur](https://arxiv.org/abs/1502.05666) for the interpolation framework.

## Prior work on this problem

Coupled-model studies already show the lag between threshold crossing and visible ice loss. The value-slope inequalities used here are a one-dimensional case of smooth strongly convex interpolation. The new application includes unknown response coefficients, both hold outcomes and a ramp realizing identical full records.
