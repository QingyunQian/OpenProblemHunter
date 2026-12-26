# PC-2528 · Stress recovery after cessation in a torque-free repulsive disk glass

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2528) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A positive stress rebound occurs in a driven finite glass with only central harmonic repulsion. A selected whole-cell event rises from 0.00088125 to 0.00446747 while energy falls. The exact sign condition is a mixed force projection. Four sample means do not exhibit the same strong rebound.

Provides a particle-level test, a linear no-rebound control, four preshear trajectories with 160 cessation tests and four midpoint refinements of one selected event. It separates the roles of rotational forces, bonds and stiffness from their necessity.

## Reproduction

Run `python3 -B verify.py` with a C++17 compiler. The temporary CPU kernel uses one thread. [Output](trace/check.txt). Exact trajectory replication may depend on floating-point implementation.

Partial result. Finite athermal realizations in a late flowing window. The statistical stability of the bulk mean, size scaling and a structural predictor across materials remain open.

## Sources

[Open questions](https://doi.org/10.1039/d3sm01740k), [shear band theory](https://doi.org/10.1103/PhysRevMaterials.9.L022601), [soft glass observation](https://doi.org/10.1103/421k-58rm), [bond model](https://doi.org/10.1122/8.0001120).
