# PC-6467 · A null-stress criterion and sharp concentration rate for the equatorial part of a rotating CFT state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Grey Galaxy dominance and equatorial stress in planar ABJM at finite coupling](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/)

**Partial result**

An exact cylinder Ward identity writes excess energy minus spin as a weighted sum of three null contractions. For uniformly bounded tensor total variation, if the excess has limiting charges E = J > 0, vanishing integrated negative parts of these contractions after angular smoothing in the stated order of limits is equivalent to a chiral equatorial delta of weight E comprising the entire excess. The finite-resolution estimate has optimal square-root scaling. No pointwise dominant energy condition or free gas description is needed.

The proof applies at fixed coupling. The hypotheses concern the difference of stress tensors, so positivity for the full state alone is insufficient. I have not established the needed inequalities or the existence and entropy dominance of the proposed core-plus-gas phase in finite-coupling ABJM.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/)

- [PC-6467](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/) for charges and limits.
- [Grey Galaxies as an endpoint of the Kerr-AdS superradiant instability](https://arxiv.org/abs/2305.08922) for the Einstein gas calculation and competing revolving states.
- [Anand et al., Semi-universality of CFT entropy at large spin](https://arxiv.org/abs/2512.00158) for the near-light-speed canonical scaling and its microcanonical counterpart. In the one-spin scaling there the twist grows on the square-root spin scale. The argument here treats fixed nonzero total twist divided by $N^2$, subtracting a proposed core.
