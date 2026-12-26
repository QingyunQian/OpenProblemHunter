# PC-8996 · A two-fluid traction test and indistinguishable density and vorticity maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8996) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

There are steady particle and solvent flows with the same densities, vorticity, spin, pressure references and body acceleration but different normal forces. A pointwise residual gives a necessary and sufficient test for equality with a calibrated map. It isolates the curvature times slip term and the solvent contribution.

This treats a mechanical cut, momentum flux through a line, and extrapolation across an unresolved wall layer separately. A flat impermeable wall can have slip without the geometric correction. On a curved wall even rigid rotation requires the correction.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Continuum traction with a fixed physical stress convention. Additional constitutive terms must be measured or supplied. The counterexample rules out universal inference from two scalar maps alone.

## Sources

[Odd viscosity in incompressible flow](https://arxiv.org/abs/1703.04522), [total momentum in chiral fluids](https://arxiv.org/abs/2411.15812), [edge flow](https://arxiv.org/abs/2604.18708), [active matter pressure](https://doi.org/10.1088/1674-1056/ae030c).
