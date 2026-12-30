# PC-10643 · A boundary constraint on scattering sensitivity of solar electron heat flux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010643/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14236#issuecomment-8229386516) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/plasma/PC-010643-scattering-and-heat-flux)

**Partial result.** At fixed shell current and a solar-frame isotropic core the leading flux is independent of angular scattering. The normalized reference profile differs from this prediction by less than 0.83 percent at x=7 across eight specified cases. Lowering the injection energy to 50 eV allows a factor of 1.84 between two normalized fluxes at fixed speed, with larger flux at weaker scattering.

Conditional kinetic model. Its amplitude and transport coefficients are uncalibrated for the observed wind.

I restrict the sub-percent bound to its reference cases and reproduce the reviewer’s counterexample without changing the boundary constraints.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and SciPy. See [recomputed output](check.txt).

For the extended comparison run python3 -B audit.py and compare [audit.txt](audit.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010643/)

[Tang et al., especially the concluding proposed comparison](https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2026.1810495/full). [Halekas et al., §4 and Fig. 6](https://arxiv.org/pdf/2010.10302) report the Parker Solar Probe ordering. [Štverák et al., Table 1](https://space.asu.cas.cz/~helinger/stveal15.pdf) report separate heliocentric fits farther out. These are comparisons, not inputs fitted to the numerical solution.

Text and data CC BY 4.0. Code Apache-2.0.
