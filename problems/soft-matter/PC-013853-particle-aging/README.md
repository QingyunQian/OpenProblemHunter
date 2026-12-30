# PC-13853 · Phase cancellation and particle accounting during early cyclic conditioning

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013853/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14272#issuecomment-8211027546) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/caf6b8001f8da31de43fc2c36e8895ff9fc26494/problems/soft-matter/PC-013853-particle-aging)

**Partial result.** The phase-oriented mean direction gap at cycle 32 is −3.09% of peak, although the pooled signed mean is about 0.15%. The cycle 1 to 32 particle accounting includes the early transient. The two-direction peak and the excess above extended flow both increase on that interval.

I withdraw the post-memory interpretation. Neither a symmetric preparation within each phase nor a joint late change in width and overshoot has been established. Both cycle 4 to 32 intervals include zero.

The 144-box rerun adds a parity-oriented contrast with box-level uncertainty to the earlier stress-variance and startup decompositions. This directly tests the cancellation identified in review.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and g++ supporting C++17. This rebuilds the simulation and computes both sets of diagnostics. Compare [check.txt](check.txt), especially the final seven rows. Columns after cycle are oriented mean, lower and upper bounds, even mean, odd mean, all divided by the fixed sample peak.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013853/)

- Edera et al., [Mechanical Tuning of Residual Stress, Memory, and Aging in Soft Glassy Materials](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.15.011043), Phys. Rev. X 15, 011043 (2025), [journal record](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.15.011043), [preprint](https://arxiv.org/abs/2402.08293).
- Chen et al., [Microstructural and rheological training and memory of nanocolloidal soft glasses under cyclic shear](https://arxiv.org/abs/2312.17696), Phys. Rev. Materials 9, 025601 (2025).
