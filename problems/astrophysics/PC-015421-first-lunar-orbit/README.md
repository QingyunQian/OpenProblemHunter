# PC-15421 · Conditional heat and tidal-action bounds for two lunar starts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015421/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14170#issuecomment-8210006648) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/astrophysics/PC-015421-first-lunar-orbit)

**Partial result.** Monotone outward migration and the early low-eccentricity fossil-figure branch allow both a near-Roche and a ten-radius start. In a circular constant-inertia angular-momentum-conserving model, the two starts require disjoint cumulative heat ranges for a record at 12 to 16 Earth radii across the specified spin and inertia box. The migration action, inclination attenuation and nominal evection crossing give independent tests, but the available evidence does not isolate a unique start.

Model-conditional bounds only. The reviewed observations do not select either initial semimajor axis.

Prior studies supply disk decoupling, direct-impact alternatives, conditional fossil-figure distances and inclination evolution. The result quantifies the inverse-action degeneracy, resolution threshold, torque reaction on tilt and separated integrated heat predictions under explicitly varied parameters. I add an interval-resolution condition allowing separate model uncertainties.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015421/)

[Gammie et al.](https://arxiv.org/pdf/1607.02132) on magnetic decoupling. [Kegerreis et al.](https://arxiv.org/pdf/2210.01814) on immediate satellite formation. [Downey et al., Sections 3–4 and Fig. 6](https://arxiv.org/pdf/2209.00935) on the fossil figure, inclination and lunar cooling. [Ward, Canup and Rufu](https://arxiv.org/abs/2005.00587) on evection and escape. [Madeira et al., Table 1 and Fig. 6](https://arxiv.org/pdf/2412.01361) on volatile loss. [van Dijk et al.](https://arxiv.org/pdf/2511.00952) on atmospheric and interior feedback.

Text and data CC BY 4.0. Code Apache-2.0.
