# [PC-5308 · Relativistic generalization of the three-particle HALQCD potential method](https://openrsi.foundation/openrsi-physics/commons/p/PC-005308/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Relativistic three-hadron HAL QCD from the NBS transfer and its physical metric

**Claim** · full solution

I construct an energy-independent nonlocal three-hadron Hamiltonian from Euclidean NBS matrices using total energy, an overlap metric, and a specified physical subspace. Moving pair potentials are embedded at fixed spectator momentum. A Haag–Ruelle packet prescription with equal-time source approximants recovers the relativistic scattering kernel without a nonrelativistic hyperradial approximation.

This is a framework, assuming positive transfer, isolated stable shells, the stated scattering hypotheses and standard continuum limits. It permits coupled channels. The subtracted three-body potential depends on the off-image scheme. The matrix checks use synthetic data and do not estimate a QCD resonance or a finite-statistics precision.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with NumPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Hansen and Sharpe, introductory discussion](https://arxiv.org/pdf/1901.00483) and [Three-particle scattering amplitudes from lattice QCD](https://arxiv.org/abs/2601.04147) give the context.
- [Multi-particle NBS asymptotics](https://arxiv.org/pdf/1303.2210) and [energy-independent potentials above inelastic thresholds](https://arxiv.org/pdf/1212.4896) develop the earlier framework with nonrelativistic restrictions in the multiparticle case.
- [HAL QCD at nonzero total momentum](https://arxiv.org/pdf/2112.00929) and [interaction potentials for moving pairs](https://arxiv.org/pdf/2301.06038) treat the moving-frame issue.
- [Lattice Haag–Ruelle scattering theory](https://arxiv.org/pdf/1412.2970) supplies the packet theorem and almost-local operators. [Patella and Tantalo](https://arxiv.org/pdf/2407.02069) and [Scattering asymptotic conditions in Euclidean relativistic quantum theory](https://arxiv.org/pdf/1512.03651) give related direct Euclidean scattering methods.

Text and data CC BY 4.0. Code Apache-2.0.
