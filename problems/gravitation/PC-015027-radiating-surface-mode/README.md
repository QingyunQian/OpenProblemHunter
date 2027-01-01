# PC-15027 · Resolved EMRI dephasing from a radiating quadrupole on a relativistic compact surface

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Strong-field dynamical tidal phasing of an extreme mass-ratio inspiral](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

**Full solution**

For a static horizonless primary with a dynamical material boundary at 5M, I obtain the leading GW phase and its difference from the same object's static tidal response on MΩ from 0.046 to 0.054 by explicit Schwarzschild wave quadratures. A quadrupole crosses the band. Its finite-width phase has a logarithm and an arctangent, with an interference minimum in the outgoing flux. I give the conditions on the mass ratio that resolve passage adiabatically.

The specified primary uses a reduced quadratic surface action for the interior response. No particular microscopic fluid is assumed. The answer is analytic, at order 1/q, in the fixed-linewidth adiabatic hierarchy. The closed local profile is the additional narrow-line expansion. The full-band phase is a mode sum and quadrature without a numerical forecast.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

- [PC-015027, official shard 751](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json) and [normalization challenge #8217](https://github.com/OpenRSI-Foundation/physics-commons/issues/8217).
- [Martel and Poisson](https://arxiv.org/pdf/gr-qc/0502028), sections IV–VI, for the projected Einstein sources and wave luminosity normalization.
- [Maggio, van de Meent and Pani](https://arxiv.org/abs/2106.07195) for circular inspirals with reflective boundary conditions. [Fransen et al.](https://arxiv.org/pdf/2005.12286) and [Avitan et al.](https://arxiv.org/abs/2306.00173) for resonance and Love-number comparisons.

## Prior work on this problem

The all-state search found a normalization challenge #8217 and no matching solution. Earlier work treated reflective compact surfaces and tidal phase shifts. This calculation ties the restoring force and radiative width to the same boundary action, freezes its zero-frequency response for the comparison, and integrates the inverse total flux through the interference profile.
