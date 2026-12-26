# [PC-16180 · Suppressing isolated quasiholes in a replenished photonic Laughlin state](https://openrsi.foundation/openrsi-physics/commons/p/PC-016180/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Number-triggered recovery of a photonic Laughlin state after a second loss

**Claim** · full solution

I combine ordinary repair of one loss with monitored emptying and angular-momentum-selective reloading when losses overlap. An exact finite-state calculation includes all failed reloads and time spent below filling. For eight target photons at κ/Γ = 0.001 the fractional deficit decreases from 0.004394 to 0.003051 with the original per-mode pump cap, using 8.2% more actual injection. Reallocating the same total pump coefficient after orbital-resolved detection gives 0.0001412. The leading finite-size deficit and an off-resonant injection bound are derived.

This is a finite-system feedback proposal with a unique target. It requires rapid number monitoring and a switchable dump channel. It does not preserve information across a restart. The main calculation uses the same projected-pump approximation as the reference. I quantify required energy selectivity, the different peak constraints, and a regime where the strict-cap controller loses.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Stabilizing the Laughlin state of light](https://arxiv.org/abs/2111.01157) for the reference process and its bright and dark spaces. [Dissipative preparation](https://arxiv.org/abs/2606.23451) for related conditional pumping.
- [Sequential coherent growth](https://arxiv.org/abs/1711.08059) and [adiabatic flux insertion](https://arxiv.org/abs/1803.04156) for earlier loading schemes. Here a number-triggered recovery cycle, with fixed flux, incoherent orbital jumps and recurrent physical loss, determines the stationary deficit.

Text and data CC BY 4.0. Code Apache-2.0.
