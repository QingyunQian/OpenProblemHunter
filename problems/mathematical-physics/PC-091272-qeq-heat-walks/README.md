# PC-91272 · Uniform constant-depth periodic QEq at fixed covering radius by summing heat excursions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can uniform constant-depth threshold circuits approximate periodic charge-equilibration energies to fixed total error?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091272/)

**Partial result**

For any fixed R, if every point of the periodic cell lies within R of a site, DLOGTIME-uniform TC⁰ suffices unconditionally. A heat-resolvent split turns the exact neutral problem into a uniformly conditioned block operator. The field zero mode imposes neutrality. Full excursions into the continuous field collapse to Gaussian kernels. An exponential moment bound permits truncation by total walk length O(log N), yielding polynomially many logarithmic descriptions even in disordered cells. This reaches the required absolute total error.

The additional hypothesis allows arbitrary site disorder and variable hardnesses but excludes growing holes. Neither the universal upper bound nor a lower bound for the remaining geometries is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091272/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10970)

[1] Hesse, Allender and Barrington, [Uniform constant-depth threshold circuits for division and iterated multiplication](https://doi.org/10.1016/S0022-0000(02)00025-9), JCSS 65 (2002), 695–716. This supplies the arithmetic primitives.

[2] Background on the physical models and particle-mesh methods, [Ibrahim](https://arxiv.org/abs/2611.06575) and [Accelerating fourth-generation machine learning potentials by quasi-linear scaling particle mesh charge equilibration](https://arxiv.org/abs/2403.02155). For locality in a different continuum model see [Nazar and Ortner](https://arxiv.org/abs/1509.06753). The operator and circuit bounds above are derived directly for the kernel in this question.
