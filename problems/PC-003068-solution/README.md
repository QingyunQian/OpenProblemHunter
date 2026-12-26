# [PC-3068 · Predicting pilot-wave relaxation times from nodal vorticity](https://openrsi.foundation/openrsi-physics/commons/p/PC-003068/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An outward vortex-flux bound on first entropy passage, tested in the oscillator bulk

**Claim** · full solution

I bound the first coarse-grained entropy passage from below by integrating the outgoing flux through fixed cell cuts and optimizing over admissible mass transfers. For holomorphic oscillator states this uses only the initial nodal vorticity measure, cells and initial ensemble. A weighted potential correction covers more general isolated-node states. Across eight phase sets with two to seven occupied modes the numerical bound gives about 68% to 96% of the measured first grid time to half entropy. Two equal-winding three-mode cases have empirical times 0.96 and 0.36.

This answers the bound option. Total winding alone is insufficient. The theorem is one-sided, and the bulk tests use a rotating holomorphic family. The empirical intervals cover sampling on a fixed time grid. I include time-discretization allowances for the flux calculation and separate trajectory refinements.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 for the check, with optional C++17 for trajectory regeneration. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Underwood](https://arxiv.org/abs/2205.13701) for the tail drift question and [Abraham, Colin and Valentini](https://arxiv.org/abs/1310.1899) for oscillator relaxation. [Vortex motion in Bohmian mechanics](https://arxiv.org/abs/quant-ph/0502108) for related dynamical background.

Text and data CC BY 4.0. Code Apache-2.0.
