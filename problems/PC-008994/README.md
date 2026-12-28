# PC-8994 · Stationary generator bounds for an active wall at fixed particle number

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8994) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** For the specified finite generator, residual extrema enclose stationary wall pressure. The sign of the torque correction follows by continuity near the noninteracting passive reference at fixed particle number.

The calculation does not give a cheaper interior-state prediction or determine the effect of repulsion.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9707#issuecomment-8112488750) identifies [Fantuzzi et al.](https://arxiv.org/abs/1512.05599) for the auxiliary-function method. The specialization is to the stated finite wall observable and its limiting sign.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Pressure in active matter](https://doi.org/10.1088/1674-1056/ae030c), [Solon et al.](https://arxiv.org/abs/1412.3952), [intrinsic pressure balance](https://arxiv.org/abs/2507.14644).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9707#issuecomment-8112488750) · [Revised argument](proof.md)
