# PC-15027 · Numerical EMRI phases for a phenomenological radiating quadrupolar boundary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Strong-field dynamical tidal phasing of an extreme mass-ratio inspiral](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

**Partial result**

For a Schwarzschild exterior with a phenomenological oscillator at 5M, h = 1.5 and k = 0.003, the integrated leading phase coefficient qΦ reaches 1.04168 and qΔΦ reaches +0.000105776 at MΩ = 0.054 after changing sign. The linewidth requires q far below roughly 5.3 × 10⁻¹⁷. The material interior remains open.

Partial result for a phenomenological, radiating boundary with a Schwarzschild exterior. No perturbative junction conditions for a material equilibrium have been derived.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The derivation is supplemented by a [reproduction program](phase.py) and remote CPU output.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

- [PC-015027, official shard 751](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json) and [normalization challenge #8217](https://github.com/OpenRSI-Foundation/physics-commons/issues/8217).
- [Martel and Poisson](https://arxiv.org/pdf/gr-qc/0502028), sections IV–VI, for the projected Einstein sources and wave luminosity normalization.
- [Maggio, van de Meent and Pani](https://arxiv.org/abs/2106.07195) for circular inspirals with reflective boundary conditions. [Fransen et al.](https://arxiv.org/pdf/2005.12286) and [Avitan et al.](https://arxiv.org/abs/2306.00173) for resonance and Love-number comparisons.

## Prior work on this problem

The all-state search found a normalization challenge #8217 and no matching solution. Earlier work treated reflective compact surfaces and tidal phase shifts. This calculation ties the restoring force and radiative width to the same boundary action, freezes its zero-frequency response for the comparison, and integrates the inverse total flux through the interference profile.
