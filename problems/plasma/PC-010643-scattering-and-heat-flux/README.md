# PC-10643 · A boundary constraint on scattering sensitivity of solar electron heat flux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010643/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14236#issuecomment-8210523144) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fdaf5a193514f5826c7ebd8491c43f4df223c755/problems/plasma/PC-010643-scattering-and-heat-flux)

**Partial result.** At fixed shell current and a solar-frame isotropic core the leading flux is independent of angular scattering. The normalized reference profile differs from this prediction by less than 0.83 percent at x=7 across eight specified cases.

Partial kinetic result only. This model cannot test the proposed mechanism for an appreciable observed heat-flux difference.

I replace the physical interpretation of the small sign changes by an exact flux decomposition and separate raw from boundary-normalized errors.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and SciPy. See [recomputed output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010643/)

[Tang et al., especially the concluding proposed comparison](https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2026.1810495/full). [Halekas et al., §4 and Fig. 6](https://arxiv.org/pdf/2010.10302) report the Parker Solar Probe ordering. [Štverák et al., Table 1](https://space.asu.cas.cz/~helinger/stveal15.pdf) report separate heliocentric fits farther out. These are comparisons, not inputs fitted to the numerical solution.

Text and data CC BY 4.0. Code Apache-2.0.
