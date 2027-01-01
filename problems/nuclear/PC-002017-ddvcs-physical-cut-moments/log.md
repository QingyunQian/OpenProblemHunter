# Research log for PC-2017

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared fixed-skewness DDVCS with the earlier subthreshold reconstruction. A disk map puts the moment at the center. The mass bound controls unobserved arcs. A signed boundary measure from a symmetric outer function tests sharpness over the stated class.

## Verification

The pushforward by x² carries x times the GPD variation with no missing factor. The measured and conjugate arcs have total angular fraction 1/3. The Hardy estimate uses the lower bank and its conjugate. The bounded outer-function construction cancels the endpoint Jacobian and its pushforward has mass equal to the desired shifted moment. The coefficients 25/9 and −16/9 cancel the D-term exactly.

## Scope

This answers the question for a stated flavor and idealized measurement range at a common factorization scale. It is a deterministic precision theorem, not a fit or a claim of current experimental coverage. It assumes control of the complex amplitude over intervals and a variation budget. Matching, isospin and power uncertainties must enter the amplitude tolerance. Sharpness is for the stated signed class, without certifying positivity or dynamical realizability of each extremal GPD.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002017/)

- [Official PC-002017](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/100.json), [subthreshold result #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415), [fixed-order spacelike shadows #3434](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434).
- [Deja et al., DDVCS amplitudes and kinematics](https://arxiv.org/abs/2303.13668), [proton form-factor review](https://arxiv.org/abs/2303.08347), [shadow GPD phenomenology](https://arxiv.org/abs/2303.12006).

## Prior work on this problem

[Submission #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415) treats finitely many subthreshold points and a zero-skewness lattice example. [Submission #3434](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434) on PC-9950 studies continuum shadows for ordinary spacelike DVCS. My measurement variable varies independently of skewness on the physical cut. I obtain a sharp noise exponent there and separate the D-term with two nonzero skewnesses. The exponent and proof do not use the finite-node subthreshold alternation formula.
