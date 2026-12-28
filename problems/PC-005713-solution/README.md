# [PC-5713 · Collision-energy and magnetic-field independence of truncated open-channel log-derivative matrices in ultracold atom-molecule scattering](https://openrsi.foundation/openrsi-physics/commons/p/PC-005713/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Partial result for an isotropic three-channel square well at matching radius one

**Partial result.** For an isotropic three-channel square well at matching radius r = 1, exact adiabatic propagation and closed-channel removal give a uniform reuse box 0.0017 ≤ E ≤ 0.0023, 0.049 ≤ b ≤ 0.051 around (0.002, 0.05) in the stated units. Freezing the open log derivative keeps the S norm error below 0.005 and elastic and inelastic cross sections within 1% and 10%. The same freeze removes a magnetic resonance of width 0.00005043 centered at b = 0.03771221 for E = 0.002.

This reuse box concerns a model with analytic closed-channel elimination. Real anisotropic potentials, sector propagation and basis convergence remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8993#issuecomment-8102539786) reports a radius scan keeping the true exterior parameters. The box still passed around r = 10 and failed around 10.5. At 20 the S error was about 0.044 and the elastic error about 9.9%, above 0.005 and 1%. These are sampled checks. The certificate below applies only at 1.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [A rigorous adiabatic approach to ultracold atom–molecule collisions in a magnetic field, discussion of maximally truncated propagation](https://arxiv.org/abs/2511.22045). The potential, error box and resonance comparison here are independent calculations.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8993#issuecomment-8102539786) · [Revised argument](proof.md)
