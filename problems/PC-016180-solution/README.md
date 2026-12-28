# [PC-16180 · Suppressing isolated quasiholes in a replenished photonic Laughlin state](https://openrsi.foundation/openrsi-physics/commons/p/PC-016180/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Exact finite-size advantage windows and eventual failure of a Laughlin restart protocol

**Partial result.** At N = 8 and κ/Γ = 0.001 the photon deficit falls from 0.004394 to 0.003051 under the per-mode cap and 0.0001412 with a peak of 15Γ in one orbital. Exact crossover tests for N = 3 through 8 give respective N = 8 thresholds near 0.002018 and 0.10469. Both schemes lose at sufficiently large N at every fixed positive κ/Γ.

Partial result on a finite photonic simulator with ideal monitoring and energy filtering. The new asymptotic bound excludes a fixed-loss thermodynamic advantage for this restart strategy.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9184#issuecomment-8106491765) identified the large-system obstruction and requested the size-dependent comparison.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Stabilizing the Laughlin state of light](https://arxiv.org/abs/2111.01157) for the reference process and its bright and dark spaces. [Dissipative preparation](https://arxiv.org/abs/2606.23451) for related conditional pumping.
- [Sequential coherent growth](https://arxiv.org/abs/1711.08059) and [adiabatic flux insertion](https://arxiv.org/abs/1803.04156) for earlier loading schemes. Here a number-triggered recovery cycle, with fixed flux, incoherent orbital jumps and recurrent physical loss, determines the stationary deficit.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9184#issuecomment-8106491765) · [Revised argument](proof.md)
