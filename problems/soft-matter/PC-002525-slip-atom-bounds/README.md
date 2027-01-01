# PC-2525 · Conditional bounds on wall slip and near-wall shear at yield

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating interfacial slip from near-wall plasticity during yielding](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

**Partial result**

Three depth weightings give attainable intervals for interfacial motion conditional on an independent exclusion distance or near-wall strain cap. They need not determine the partition. The example permits slip fractions from 1/5 to 2/5. The effect on bulk yielding is conditional on a wall source model.

This is an identifiability and yielding criterion for startup increments in planar shear. It requires calibrated material displacements, recoverable strain and an explicit interface convention. It does not report a new gel experiment.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

- [Goyon et al., Spatial cooperativity in soft glassy flows, Nature 454, 84 (2008)](https://doi.org/10.1038/nature07026)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

- [Review of yielding and wall effects](https://arxiv.org/abs/2312.14278)
- [Near-surface microgel measurements and tracer limitations](https://arxiv.org/pdf/2609.03540)
- [Flow profiles and extrapolated wall slip](https://link.springer.com/article/10.1007/s00397-024-01479-3)

## Prior work on this problem

The cited experiments resolve apparent slip, wall lubrication and flow heterogeneity. The new result identifies the entire interval of slip fractions compatible with three calibrated profiles and propagates the ambiguity into a bulk-yield test. I found no prior solution under this number.
