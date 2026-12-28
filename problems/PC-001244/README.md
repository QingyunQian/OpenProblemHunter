# PC-1244 · Vacancy reconstruction with absolute occupancy and a calibrated slow lift

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1244) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Full solution.** Full-rank prepared gratings, atomic ratios and independently calibrated absolute occupancy reconstruct D. Slow data plus a fast rate leave c−1 unknown entries. Metric completion requires a calibrated invariant lift, including its order-x_Va occupancy response. The zero-response approximation fails.

I give an explicit angular error test for the metric route and withdraw the relative-marker alternative. Without adequate calibration the missing direction remains undetermined.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9779#issuecomment-8113065997) discusses the limitation and motivates this revision.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Lee et al.](https://arxiv.org/abs/2609.31240), [diffusion in multi-principal-element alloys](https://arxiv.org/abs/2603.24228).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9779#issuecomment-8113065997) · [Revised argument](proof.md)
