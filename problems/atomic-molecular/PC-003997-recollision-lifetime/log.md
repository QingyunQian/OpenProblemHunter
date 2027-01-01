# Research log for PC-3997

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I used a one-port decay model to derive a phase-dependent width, then coupled it to a finite-duration removal law at the reported modulation duty.

## Verification

Checked flux balance, the sign of the return phase, fixed point at the bright boundary, zero-light and black-pulse limits, and separate use of amplitude versus returned power.

## Scope

This is a compatibility and identifiability result. I have not fitted a thermal multiresonance scattering model to the raw molecular counts. The inferred bound is conditional on the single-pole, negligible-delay model and on identifying the measured rate parameter with its loaded lifetime.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003997/)

- [Modulated RbCs data and systematics](https://arxiv.org/abs/2002.04431)
- [Statistical model limitations](https://arxiv.org/abs/2604.12063)
- [Coherent scattering and reflection](https://arxiv.org/abs/2610.41075)

## Revision · 2027-01-01 06:11:53 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17754#issuecomment-8273215581)

Included the external drive through the reflector and its capture strength, restricted the degeneracy to conditional loss, and confronted the negative fixed-time phase test in Fig. 4.

Conditional loss per captured complex in a single-pole model. No microscopic explanation of the RbCs survival data or absolute capture rate.
