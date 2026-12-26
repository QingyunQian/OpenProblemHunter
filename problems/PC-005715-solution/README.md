# [PC-5715 · Regime of validity of frame-transformed multichannel quantum defect theory in magnetic-field atom-molecule collisions](https://openrsi.foundation/openrsi-physics/commons/p/PC-005715/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Separating hyperfine, Zeeman and spin–rotation errors in a soluble MQDT frame transformation

**Claim** · full solution

For a specified atom–doublet-rotor model, the short-range frame transformation has a closed-form rate and magnetic-line error law. At E = 0.002 and c = 0.02, dropping short-range hyperfine alone shifts the center by −0.0084 true FWHM, while dropping Zeeman alone shifts it by +161.46 widths. With both omitted, increasing spin rotation from 0.01 to 0.08 reduces the shift from 633 to 11 widths but worsens off-line inelastic rate error from 13% to 50%. The solution includes sufficient error tests using only reduced propagation and omitted couplings.

I use a specified effective interaction with exact coupled-channel propagation. No quantitative claim for Mg + NH. PC-5713 freezes an already truncated matrix. Here the frame transformation acts before closed matching, and the independent unknowns are the retained fractions of the short-range Hamiltonian.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [MQDT with a frame transformation for ultracold atom–molecule collisions](https://doi.org/10.1103/PhysRevLett.133.093402), for the reduced-Hamiltonian prescription.
- [A rigorous adiabatic approach to ultracold atom–molecule collisions](https://arxiv.org/abs/2511.22045), for the question of benchmarking approximate spin dynamics. The potential and rates used here are model calculations.

Text and data CC BY 4.0. Code Apache-2.0.
