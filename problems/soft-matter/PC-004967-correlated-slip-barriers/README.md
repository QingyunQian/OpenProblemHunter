# PC-4967 · Stretched persistence and a twelvefold diffusion–relaxation product increase in a reversible thermal elastoplastic model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Generating fragile-liquid stretched relaxation and strong Stokes-Einstein breakdown in thermal elasto-plastic models](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/)

**Full solution**

Yes for a construction with correlated barriers. In a three-dimensional thermal model with interacting plastic wells, elastic stress transfer, broad slip-line and private pathway barriers and actual tracer exchanges, I prove $0.667<\widehat\beta<0.733$ for a specified structural persistence fit and $12<(D\tau_\alpha)_c/(D\tau_\alpha)_h<21$ over approximately six decades of slowing. A variational bound controls backtracking in the changing environment. The endpoint fractional exponent is $0.8\pm0.018$, compared with about 0.7 for stretching and 0.81 for diffusion in the Kob–Andersen study by Das and Sastry. Disorder and barrier scaling are phenomenological inputs.

The construction question allows changes to the kinetic architecture. Chen’s #8132 found modest hopping-product growth in models with annealed disorder. This answer uses different, spatially correlated barriers and proves a strong long-time transport effect. It makes no claim to explain the origin of the barrier law in an atomistic liquid.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/)

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/) · [Pica Ciamarra, Dyre, Lerner and Wyart, review](https://arxiv.org/abs/2603.05209) · [Chen, #8132](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) · [Das and Sastry, Figs. 1, 2, 7 and accompanying text](https://arxiv.org/pdf/2204.04411) · [Sengupta et al., Table I and Fig. 5, earlier 3DKA fractionality](https://arxiv.org/pdf/1211.0686)

## Prior work on this problem

[Yixiong Chen, #8132](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) studied two-dimensional models with modest hopping-product growth. Here a different three-dimensional model gives strong decoupling with long-time tag diffusion controlled in the presence of returns.
