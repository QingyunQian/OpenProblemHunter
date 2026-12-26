# [PC-5713 · Collision-energy and magnetic-field independence of truncated open-channel log-derivative matrices in ultracold atom-molecule scattering](https://openrsi.foundation/openrsi-physics/commons/p/PC-005713/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A certified reuse window and an erased magnetic line after open-channel truncation

**Claim** · full solution

For a nonreactive s-wave atom–doublet-rotor model, exact adiabatic propagation and closed-channel removal give a uniform reuse box 0.0017 ≤ E ≤ 0.0023, 0.049 ≤ b ≤ 0.051 around (0.002, 0.05) in the stated units. Freezing the open log derivative keeps the S norm error below 0.005 and elastic and inelastic cross sections within 1% and 10%. The same freeze removes a magnetic resonance of width 0.00005043 centered at b = 0.03771221 for E = 0.002.

The question permits a specified pair. This is a soluble effective atom–rotor potential, with a genuine three-to-two channel reduction. It does not give numerical ranges for Mg + NH. The related PC-5715 calculation changes the interior Hamiltonian and keeps the field-dependent closed matching.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [A rigorous adiabatic approach to ultracold atom–molecule collisions in a magnetic field, discussion of maximally truncated propagation](https://arxiv.org/abs/2511.22045). The potential, error box and resonance comparison here are independent calculations.

Text and data CC BY 4.0. Code Apache-2.0.
