# PC-9008 · A mass-weighted microlensing test of surviving primordial associations and a low-exposure impossibility bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Population signatures that distinguish primordial black-hole formation mechanisms](https://openrsi.foundation/openrsi-physics/commons/p/PC-009008/)

**Full solution**

For matched birth masses I distinguish a weakly associated horizon-peak model from a spatially modulated subhorizon scalar-fragment model using a specified prospective microlensing survey. Duration-dependent retention makes the sample rate proportional to surviving visible mass. The close-pair test has false-positive probability below 3.3% and power above 94% uniformly over the stated accretion, pair-merger and disruption histories. At one two-hundredth of the source exposure and matched mean rates, every 5%-size test of raw angular positions and number has power below 10.5%.

The discriminator is spatial and conditional on explicit population and survival models. The screen, core retention law and survey are prospective inputs, not observational inferences or a universal prediction of Q-ball dynamics. I also prove non-identifiability when the evolved lens populations coincide.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](exposure.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009008/)

- [PC-009008 in official shard 450](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/450.json) and [earlier GW templates #8197](https://github.com/OpenRSI-Foundation/physics-commons/issues/8197).
- [Scalar fragmentation and lump-number fluctuations](https://arxiv.org/abs/1706.09003) and [radiation-era peak clustering](https://arxiv.org/abs/1906.08978) motivate the two formation branches. Their parameters here are specified independently.
- [Earlier dark-cluster angular test](https://arxiv.org/abs/astro-ph/9402027), [collisional disruption of PBH clusters](https://arxiv.org/abs/2607.09918) and [OGLE efficiency and exposure study](https://arxiv.org/abs/2403.02398) for observational context.
- [Effect of clustering on microlensing constraints](https://arxiv.org/abs/2203.04209).

## Prior work on this problem

The earlier [#8197](https://github.com/OpenRSI-Foundation/physics-commons/issues/8197) studied spin, mass and redshift in parametric gravitational-wave populations and explicitly left microlensing open. Dark-cluster angular correlations are already known, including astro-ph/9402027. I add a mass-proportional spatial sampling rule, finite-exposure error bounds for evolving overlapping-mass populations and a converse for the entire angular catalogue at lower exposure.
