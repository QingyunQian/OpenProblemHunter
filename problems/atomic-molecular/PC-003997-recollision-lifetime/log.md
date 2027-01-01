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
