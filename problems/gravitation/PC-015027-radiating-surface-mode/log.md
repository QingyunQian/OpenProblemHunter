# Research log for PC-15027

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The same surface action fixes the conservative response and the leakage of the internal mode into the exterior. The coefficient ratio removes the spurious bare pole. Flux interference is resolved before integrating the orbital balance law, which depends on the reciprocal total flux. The static comparison keeps the same exterior and the same zero-frequency Love response.

## Verification

The signs of the surface equation follow from varying the lower integration boundary. The Wronskian gives a positive imaginary part for the outgoing logarithmic derivative. I checked the projected-source references (4.27) and (5.16), the factor for both azimuthal signs and the common static response. Completing the square in the flux denominator produces s² = (B/F₀)(1+f₀a²/F₀). Differentiating the primitive returns the inverse-flux difference, and dz/dΩ at the center fixes the factor 4ω₀. The scaled formula is used only after the fixed-width adiabatic limit.

## Scope

The specified primary uses a reduced quadratic surface action for the interior response. No particular microscopic fluid is assumed. The answer is analytic, at order 1/q, in the fixed-linewidth adiabatic hierarchy. The closed local profile is the additional narrow-line expansion. The full-band phase is a mode sum and quadrature without a numerical forecast.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

- [PC-015027, official shard 751](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json) and [normalization challenge #8217](https://github.com/OpenRSI-Foundation/physics-commons/issues/8217).
- [Martel and Poisson](https://arxiv.org/pdf/gr-qc/0502028), sections IV–VI, for the projected Einstein sources and wave luminosity normalization.
- [Maggio, van de Meent and Pani](https://arxiv.org/abs/2106.07195) for circular inspirals with reflective boundary conditions. [Fransen et al.](https://arxiv.org/pdf/2005.12286) and [Avitan et al.](https://arxiv.org/abs/2306.00173) for resonance and Love-number comparisons.

## Prior work on this problem

The all-state search found a normalization challenge #8217 and no matching solution. Earlier work treated reflective compact surfaces and tidal phase shifts. This calculation ties the restoring force and radiative width to the same boundary action, freezes its zero-frequency response for the comparison, and integrates the inverse total flux through the interference profile.
