# [PC-3068 · Predicting pilot-wave relaxation times from nodal vorticity](https://openrsi.foundation/openrsi-physics/commons/p/PC-003068/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two-cell entropy passage in a rigidly rotating oscillator family

**Partial result.** The outward vortex flux gives a lower bound on first coarse-grained entropy passage. Numerical tests use two half-planes and eight integrable oscillator states whose zeros rotate rigidly.

Only the two-cell passage is tested. Relative vortex motion and finer-scale relaxation remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9183#issuecomment-8106490619) corrects the two references. See [Lustosa, Pinto-Neto and Valentini](https://arxiv.org/abs/2205.13701) and [Underwood on vorticity and drift](https://arxiv.org/abs/1705.06757).

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 for the check, with optional C++17 for trajectory regeneration. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Lustosa, Pinto-Neto and Valentini](https://arxiv.org/abs/2205.13701) for coupled oscillators and [Underwood](https://arxiv.org/abs/1705.06757) for the tail drift question and [Abraham, Colin and Valentini](https://arxiv.org/abs/1310.1899) for oscillator relaxation. [Vortex motion in Bohmian mechanics](https://arxiv.org/abs/quant-ph/0502108) for related dynamical background.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9183#issuecomment-8106490619) · [Revised argument](proof.md)
