# Research log for PC-91272

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof uses the heat semigroup to sum the continuous part of a Neumann expansion before enumerating its atomic transitions. This avoids discretizing the field into a number of choices per step that would grow with the required accuracy. A sampling estimate isolates the only use of the covering hypothesis.

## Verification

Checked the Fourier identity for all nonzero modes with 2b=a+1. The constant field equation is exactly neutrality, and the constant term of B acts trivially there. Packing is applied on the periodic lift, including images. The weighted path estimate controls omitted absolute weights after the separate norm truncation. Each integer displacement uses unary cost bounded by the corresponding physical step plus a constant. The scalar bit precision is fixed after the word count. At N=2 the final bound is already below 1/16.

## Scope

The additional hypothesis allows arbitrary site disorder and variable hardnesses but excludes growing holes. Neither the universal upper bound nor a lower bound for the remaining geometries is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091272/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10970)

[1] Hesse, Allender and Barrington, [Uniform constant-depth threshold circuits for division and iterated multiplication](https://doi.org/10.1016/S0022-0000(02)00025-9), JCSS 65 (2002), 695–716. This supplies the arithmetic primitives.

[2] Background on the physical models and particle-mesh methods, [Ibrahim](https://arxiv.org/abs/2611.06575) and [Accelerating fourth-generation machine learning potentials by quasi-linear scaling particle mesh charge equilibration](https://arxiv.org/abs/2403.02155). For locality in a different continuum model see [Nazar and Ortner](https://arxiv.org/abs/1509.06753). The operator and circuit bounds above are derived directly for the kernel in this question.
