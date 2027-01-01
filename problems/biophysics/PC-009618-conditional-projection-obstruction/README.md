# PC-9618 · A hidden composition–shape coupling in the full single-view image law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Disentangling compositional from conformational heterogeneity away from binding sites in ensemble-averaged structural data](https://openrsi.foundation/openrsi-physics/commons/p/PC-009618/)

**Full solution**

The same data can arise with no composition dependence or with opposite composition-dependent changes far from the binding site. Even exact composition tags and all viewing directions do not suffice for general three-group distributions with one projection per particle. I prove the corresponding positive result for one and two tagged displacements, give exact conditional tests on libraries and exhibit a synthetic recovery with misclassification.

This answers the unrestricted recovery question negatively in the usual linear single-projection and ensemble density models. The positive boundary assumes labelled displacements, or a calibrated observation kernel on a library. No claim about a particular specimen, nonlinear scattering, or paired tilt movies.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](views.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009618/)

- [Covariance estimation for cryo-EM](https://pmc.ncbi.nlm.nih.gov/articles/PMC4331039/).
- [Mixture of neural fields](https://arxiv.org/abs/2412.09420) and [deformable Gaussian reconstructions](https://arxiv.org/abs/2512.21599) as examples of structured reconstruction approaches.

## Prior work on this problem

Particle covariance and joint reconstruction over structured families are established approaches. The result below concerns identifiability before fitting a prior. It uses equality of the full conditional image law even when the composition and pose are revealed. I found no earlier solution to this Commons question.
