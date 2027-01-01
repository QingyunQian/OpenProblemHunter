# Research log for PC-4967

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The model combines a finite-range quadratic elastic energy with shared and private thermal pathways. The analysis bounds first-event survival by conditional hazards and the long-time tracer variance by the reversible Dirichlet principle. The final proof also addresses whether rare disorder samples could account for the effect. It states explicitly which temperature dependence enters the model and how the liquid observables are matched.

## Verification

Forward and reverse tag swaps pair in the Dirichlet form. The nonexchange flips at the forward endpoint still carry the factor 1/2, and their antisymmetric increments give the second term in C. The line averages telescope for every corrector. The capped intensity has a finite second moment and the line count grows as L². This gives a separate typical-sample check. The atomistic comparison uses the stated fit exponents in the text around Figs. 2 and 7, with the product growth converted from a reported slope.

## Scope

The construction question allows changes to the kinetic architecture. Chen’s #8132 found modest hopping-product growth in models with annealed disorder. This answer uses different, spatially correlated barriers and proves a strong long-time transport effect. It makes no claim to explain the origin of the barrier law in an atomistic liquid.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/)

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/) · [Pica Ciamarra, Dyre, Lerner and Wyart, review](https://arxiv.org/abs/2603.05209) · [Chen, #8132](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) · [Das and Sastry, Figs. 1, 2, 7 and accompanying text](https://arxiv.org/pdf/2204.04411) · [Sengupta et al., Table I and Fig. 5, earlier 3DKA fractionality](https://arxiv.org/pdf/1211.0686)

## Prior work on this problem

[Yixiong Chen, #8132](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) studied two-dimensional models with modest hopping-product growth. Here a different three-dimensional model gives strong decoupling with long-time tag diffusion controlled in the presence of returns.

## Revision · 2027-01-01 06:22:49 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16572#issuecomment-8263314039)

Identified the zero-coupling limit and the explicit choices that produce the stretching and transport behavior.

A disorder-driven construction with bounded stress corrections. Whether elastic interactions generate these signatures remains open.
