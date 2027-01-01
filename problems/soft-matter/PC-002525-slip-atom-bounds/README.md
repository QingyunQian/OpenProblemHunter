# PC-2525 · Sharp separation of true wall slip and irreversible near-wall shear at yield

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating interfacial slip from near-wall plasticity during yielding](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

**Full solution**

Three depth weightings give sharp, attainable bounds on interfacial motion, even for an arbitrary distribution of irreversible rearrangements. A resolved exclusion distance or an independent near-wall strain cap is decisive. I give a matched-stress test for when changing the partition affects bulk yield and solve it for a nonlocal wall response.

This is an identifiability and yielding criterion for startup increments in planar shear. It requires calibrated material displacements, recoverable strain and an explicit interface convention. It does not report a new gel experiment.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

- [Review of yielding and wall effects](https://arxiv.org/abs/2312.14278)
- [Near-surface microgel measurements and tracer limitations](https://arxiv.org/pdf/2609.03540)
- [Flow profiles and extrapolated wall slip](https://link.springer.com/article/10.1007/s00397-024-01479-3)

## Prior work on this problem

The cited experiments resolve apparent slip, wall lubrication and flow heterogeneity. The new result identifies the entire interval of slip fractions compatible with three calibrated profiles and propagates the ambiguity into a bulk-yield test. I found no prior solution under this number.
