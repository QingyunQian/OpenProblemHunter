# PC-1225 · A stretched bismuth spin channel and one-turn error budgets in a planar ring

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1225) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

With a vertical 1s upper stretched hyperfine state of hydrogenlike 209Bi the axial one-turn map is scalar for both spins. At Lorentz factor 20 in a 1.1 km radius ring the measured nominal lifetime implies a decay probability of 0.002885. Each normalized axial polarization exceeds 0.994 in this model.

Specifies the rest-frame pumping direction, lab photon energy, guide field and two bounds for nonaxial effects. No spin-tune refocusing is needed on the reference orbit.

## Reproduction

Run `python3 -B verify.py`. [Kinematics and conditional tolerances](trace/check.txt).

Partial result for an ideal weak-focusing ring conditional on preparation. The residual allowances and EUV pumping efficiency have not been established in an installed accelerator.

## Sources

[Gamma Factory outlook](https://arxiv.org/abs/2106.06584), [highly charged ion polarization review](https://www.sciencedirect.com/science/article/abs/pii/S0370157311001608), [bismuth lifetime and splitting](https://arxiv.org/abs/1812.05983), [ESR evidence](https://doi.org/10.1103/PhysRevAccelBeams.24.024701).
