# [PC-5715 · Regime of validity of frame-transformed multichannel quantum defect theory in magnetic-field atom-molecule collisions](https://openrsi.foundation/openrsi-physics/commons/p/PC-005715/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Partial three-state MQDT benchmark with two hyperfine energy conventions

**Partial result.** In this square well at E = 0.002 and c = 0.02, removing the shifted hyperfine operator moves the centre by −0.0084 widths. Removing only the spin coupling moves it by about +8.4 widths in the review rerun. The measured pass depends on this choice. The sufficient tests certify none of the five cases.

This quantifies convention sensitivity for a three-state well. It leaves a useful a priori criterion for physical pairs open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8997#issuecomment-8102869228) supplied the alternate convention and numerical rerun. At E = 0.002 the shifts for c = 0.01, 0.02, 0.08 are about +33, +8.4, +0.60 true widths. The middle case has about −99.8% inelastic rate error at the true centre.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [MQDT with a frame transformation for ultracold atom–molecule collisions](https://doi.org/10.1103/PhysRevLett.133.093402), for the reduced-Hamiltonian prescription.
- [A rigorous adiabatic approach to ultracold atom–molecule collisions](https://arxiv.org/abs/2511.22045), for the question of benchmarking approximate spin dynamics. The potential and rates used here are model calculations.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8997#issuecomment-8102869228) · [Revised argument](proof.md)
