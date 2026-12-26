# PC-8994 · Two-sided wall pressure certificates and an interacting torque response

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8994) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The wall pressure is both a supremum of minimum residuals and an infimum of maximum residuals of the microscopic generator. A degree and grid hierarchy encloses it to arbitrary accuracy without sampling a wall distribution. A weak aligning torque toward the right wall increases its load for a whole open set of repulsive interacting gases.

The known force balance alone leaves a propulsion average undetermined. The dual construction removes that unknown input and also bounds changes with stiffness or torque. A normalized Poisson problem gives the susceptibility.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Finite overdamped, uniformly diffusive suspensions with smooth or Lipschitz interactions in a periodic strip, soft wall layers and normal backing reflection. Complexity can grow rapidly with particle number. No universal equation of state is claimed.

## Sources

[Pressure in active matter](https://doi.org/10.1088/1674-1056/ae030c), [Solon et al.](https://arxiv.org/abs/1412.3952), [intrinsic pressure balance](https://arxiv.org/abs/2507.14644).
