# Research log for PC-6467

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Subtracting the smooth core isolates a difference of stress tensors with small twist. Conservation makes meridional pressure an integral of one null component. Positive weights then control transport to the equator. Rotation averages allow a test in the weak limit even if finite-rank stresses oscillate.

## Verification

The meridional conservation law gives $(s^3p)'=s^2 c a$ on both hemispheres, reversing orientation at the south pole. I checked the kernel on the constant function, the twist weights and the sign of the smoothed spin rotation factor. The great-circle example saturates the exponent without asserting microscopic realizability.

## Scope

The proof applies at fixed coupling. The hypotheses concern the difference of stress tensors, so positivity for the full state alone is insufficient. I have not established the needed inequalities or the existence and entropy dominance of the proposed core-plus-gas phase in finite-coupling ABJM.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/)

- [PC-6467](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/) for charges and limits.
- [Grey Galaxies as an endpoint of the Kerr-AdS superradiant instability](https://arxiv.org/abs/2305.08922) for the Einstein gas calculation and competing revolving states.
- [Anand et al., Semi-universality of CFT entropy at large spin](https://arxiv.org/abs/2512.00158) for the near-light-speed canonical scaling and its microcanonical counterpart. In the one-spin scaling there the twist grows on the square-root spin scale. The argument here treats fixed nonzero total twist divided by $N^2$, subtracting a proposed core.
