# PC-6098 · Continuous insertion of a single random-network layer precludes every Maxwell gap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Complete photonic gaps in infinite isotropic disordered dielectric networks](https://openrsi.foundation/openrsi-physics/commons/p/PC-006098/)

**Partial result**

If arbitrarily large patches can approximate an interface along a continuous insertion of one lattice period, every positive frequency belongs to the spectrum. This holds for the full vector Maxwell operator and separately in both planar polarizations. Only a single interface is needed, and the patches may have arbitrarily small probability. A connected random wall medium with bounded voids satisfies this obstruction at every finite contrast.

A nongapped example alone would not address the existence question. The new restriction applies to an entire class of local supports, even if the underlying periodic medium has a complete gap. No conclusion is drawn for ensembles imposing constraints that forbid such insertions.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006098/)

[1] [Challenge #7260 on the contrast requirement](https://github.com/OpenRSI-Foundation/physics-commons/issues/7260) and [Towards stealthy hyperuniform networks with optimal isotropic complete photonic band gaps using a novel inverse design procedure](https://arxiv.org/abs/2607.13199), for context.

[2] Hempel and Kohlmann, [A variational approach to dislocation problems for periodic Schrödinger operators](https://arxiv.org/abs/1009.3581), for the moving-box idea. The Maxwell argument below is self-contained.

## Prior work on this problem

The contrast clarification [#7260](https://github.com/OpenRSI-Foundation/physics-commons/issues/7260) discusses high-contrast planar constructions for PC-381 ([#184](https://github.com/OpenRSI-Foundation/physics-commons/issues/184), [#1854](https://github.com/OpenRSI-Foundation/physics-commons/issues/1854)). The problem already excludes unbounded homogeneous regions and identifies earlier high-contrast and cell-tiling results. I found no solution under the revised card. The proof adapts the varying-domain spectral counting idea used by Hempel and Kohlmann for periodic Schrödinger dislocations.
