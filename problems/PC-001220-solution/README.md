# [PC-1220 · Wave energy and kinetic field momentum in dispersive circulating dielectrics](https://openrsi.foundation/openrsi-physics/commons/p/PC-001220/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Wave flux for trajectory memory and a circulating dispersive correction to the Abraham integral

**Claim** · full solution

At the accuracy of the lossless nondispersive momentum argument, the steady integral uses E × H plus an internal dispersive wave current. For transported Lorentz oscillators the additional term is flow velocity times the number density times the sum of the lab time derivatives dotted with the material time derivatives. In a regular harmonic expansion its coefficient is ω E†(∂ω ε)E/4 with peak phasors and absolute permittivity. A two-pattern incident field on a dilute rotating ring gives a nonzero vector integral.

I give the first-moment identity before approximating the microscopic matter current. Small bulk speed alone need not justify that replacement when internal motion is retained. Loss, external power and instabilities require separate bookkeeping. The ring and the extension to a stationary internal Lagrangian make the assumptions explicit.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Silveirinha, Reexamination of the Abraham–Minkowski dilemma](https://doi.org/10.1103/PhysRevA.96.033831), [preprint](https://arxiv.org/abs/1702.05919), particularly Secs. II–IV and Eqs. (16), (30) and (31).
- [Partanen and Tulkki](https://arxiv.org/abs/2105.04053), abstract for related dispersive energy–momentum background.

Text and data CC BY 4.0. Code Apache-2.0.
