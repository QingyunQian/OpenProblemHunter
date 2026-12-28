# [PC-14857 · Orientational relaxation of a polar flock in a strip at a solid–liquid interface](https://openrsi.foundation/openrsi-physics/commons/p/PC-014857/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Strip damping for a torque-free base at flow alignment ν₁ = 1

**Full solution.** For the leading extreme-Stokes interface equations with reflecting particle walls, mean heading relaxes on time W/c times a width-independent factor. I prove exponential decay, isolate the slowest observable poles at γ/c = 0.1 and predict damping 0.16551 c/W for ν₁ = 1 when ordered slip terminates at the strip edges. A uniform field matches a scale but fails the torque-response test. Retaining liquid inertia in an explicit extension gives a branch point at zero frequency.

The base-drag branch η = 1 assumes ν₁ = 1. General flow alignment requires solving for the nonuniform base and linearizing again.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Sarkar, Basu and Toner, Eqs. (III.38)–(III.52), (IV.2)](https://arxiv.org/pdf/2102.02534) for the surface kinetics, stress coupling and extreme-Stokes regime.
- [Boundary symmetry breaking of flocking systems, Eq. (42)](https://arxiv.org/pdf/2405.05148) for the proposed correspondence with an aligning field in the dry case.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9363#issuecomment-8108517422) · [Revised argument](proof.md)
