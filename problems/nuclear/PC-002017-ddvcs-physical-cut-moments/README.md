# PC-2017 · Sharp physical-cut stability for isovector proton moments from two DDVCS skewnesses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Model-independent extraction of the proton quark gravitational form factors A_q(t) and J_q(t)](https://openrsi.foundation/openrsi-physics/commons/p/PC-002017/)

**Full solution**

At leading twist and Born hard matching, complex proton-minus-neutron double deeply virtual Compton amplitudes on an interior physical interval control both A(u−d) and J(u−d) without a profile ansatz. With bounded momentum-weighted variation the modulus is of order the cube root of the amplitude error for my specified interval. I prove upper bounds and matching powers in the signed polynomiality class, and give a separate all-scale flavor null test.

This answers the question for a stated flavor and idealized measurement range at a common factorization scale. It is a deterministic precision theorem, not a fit or a claim of current experimental coverage. It assumes control of the complex amplitude over intervals and a variation budget. Matching, isospin and power uncertainties must enter the amplitude tolerance. Sharpness is for the stated signed class, without certifying positivity or dynamical realizability of each extremal GPD.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002017/)

- [Official PC-002017](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/100.json), [subthreshold result #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415), [fixed-order spacelike shadows #3434](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434).
- [Deja et al., DDVCS amplitudes and kinematics](https://arxiv.org/abs/2303.13668), [proton form-factor review](https://arxiv.org/abs/2303.08347), [shadow GPD phenomenology](https://arxiv.org/abs/2303.12006).

## Prior work on this problem

[Submission #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415) treats finitely many subthreshold points and a zero-skewness lattice example. [Submission #3434](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434) on PC-9950 studies continuum shadows for ordinary spacelike DVCS. My measurement variable varies independently of skewness on the physical cut. I obtain a sharp noise exponent there and separate the D-term with two nonzero skewnesses. The exponent and proof do not use the finite-node subthreshold alternation formula.
