# PC-7004 · Equal density, bias and three-point tracer laws can give different void ellipticity distributions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What sets the Lagrangian smoothing scale that predicts galaxy-void ellipticities?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

**Partial result**

Artificial occupations with equal low-order statistics around the same test centres give different ellipticity laws. The marks have no dynamical tidal response and neither law admits an exact scalar smoothing fit. This does not establish different fitted α values in a common successful Zel’dovich model.

The CDF obstruction is to a universally exact distribution based on these inputs over the constructed class. It gives no estimate of α for physical tracer populations.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

- [PC-007004 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior variance-matching proposal #15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073).
- [Sutter et al., Sec. 4.2](https://arxiv.org/pdf/1309.5087) for the inertia convention and empirical scale ratio, and the [precision cosmology with voids review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the real-space shape question.
- [Previous variance model](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007004/submission/SOLUTION.md).

## Prior work on this problem

The earlier submission [#15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073) uses a variance-matching model including sampling, watershed and tensor-convention effects. The issue here is identifiability of a universal mapping even with more information than density and conventional bias. I give an exact pair of catalogues and a missing fourth-order parameter. Their conditional lower-order statistics, including radial moments, agree.
