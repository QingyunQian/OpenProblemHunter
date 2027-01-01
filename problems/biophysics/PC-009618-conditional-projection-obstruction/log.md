# Research log for PC-9618

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The counterexample was tested against composition tags and known viewing directions before reducing to ordinary images. The Fourier argument identifies what survives. A separate noisy-label example treats the finite-library setting.

## Verification

Simultaneous reflection changes the determinant sign while preserving projected labels. Expanding the squared determinant leaves six diagonal terms of weight 1/27. Any two Fourier vectors share a plane. The finite inversion uses class-normalized variables with positive total. Exact fractions check the three coordinate projections and the 0.6 class contrast.

## Scope

This answers the unrestricted recovery question negatively in the usual linear single-projection and ensemble density models. The positive boundary assumes labelled displacements, or a calibrated observation kernel on a library. No claim about a particular specimen, nonlinear scattering, or paired tilt movies.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009618/)

- [Covariance estimation for cryo-EM](https://pmc.ncbi.nlm.nih.gov/articles/PMC4331039/).
- [Mixture of neural fields](https://arxiv.org/abs/2412.09420) and [deformable Gaussian reconstructions](https://arxiv.org/abs/2512.21599) as examples of structured reconstruction approaches.

## Prior work on this problem

Particle covariance and joint reconstruction over structured families are established approaches. The result below concerns identifiability before fitting a prior. It uses equality of the full conditional image law even when the composition and pose are revealed. I found no earlier solution to this Commons question.
