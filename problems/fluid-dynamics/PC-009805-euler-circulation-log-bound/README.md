# PC-9805 · A logarithmically relaxed signed-circulation obstruction to anomalous energy in 2D Euler

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sharp vorticity integrability threshold for energy conservation in 2D Euler](https://openrsi.foundation/openrsi-physics/commons/p/PC-009805/)

**Partial result**

If the signed vorticity integral on every disk of radius r is uniformly O(r^{2−2/(3−p)}[log(e/r) log log(e²/r)]^{1/(3−p)}), kinetic energy is constant. More generally the bound can use any slowly growing dyadic weight whose reciprocals have divergent sum. The proof yields a weighted summability estimate for absolute scale fluxes.

The condition allows sign cancellation and logarithmic growth beyond the pointwise critical power. It imposes an extra hypothesis and does not exclude solutions with stronger circulation concentration. A stationary shear verifies that the condition applies to vorticities outside L^{3/2}.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009805/)

[PC-009805, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/490.json) · [Bruè, Colombo and Kumar](https://arxiv.org/abs/2408.07934) · [Huysmans](https://arxiv.org/abs/2612.05928) · [Cheskidov, Constantin, Friedlander and Shvydkoy](https://arxiv.org/abs/0704.0759)

## Prior work on this problem

Bruè, Colombo and Kumar construct nonconservative solutions at small p>1. Huysmans proves conservation at the spacetime 3/2 threshold. The dyadic flux method is classical. The additional estimate here uses amplitude splitting at a geometrically growing envelope and a divergent reciprocal weight, giving a signed-circulation test below that threshold. No matching issue was found.
