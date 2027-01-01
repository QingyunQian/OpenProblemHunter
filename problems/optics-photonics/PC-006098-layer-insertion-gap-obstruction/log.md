# Research log for PC-6098

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Changing the length of a torus by one background period forces a crossing. Unwrapping away from the interface transfers these states to arbitrarily rare patches without differentiating a discontinuous dielectric. A Poisson construction shows that this local support condition can coexist with isotropy, mixing and bounded voids.

## Verification

The dilation preserves zero mean and divergence. The lower eigenvalue bound passes to the limit by weak convergence of weighted derivatives. Both parities of integer length are linked by the insertion so the growing count forces arbitrarily large crossings. The normal cut can be selected in the periodic region, and the first-order formulation only multiplies the fixed electric field by the coefficient error. The packing margin and later filling rule rule out unbounded balls of either phase.

## Scope

A nongapped example alone would not address the existence question. The new restriction applies to an entire class of local supports, even if the underlying periodic medium has a complete gap. No conclusion is drawn for ensembles imposing constraints that forbid such insertions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006098/)

[1] [Challenge #7260 on the contrast requirement](https://github.com/OpenRSI-Foundation/physics-commons/issues/7260) and [Towards stealthy hyperuniform networks with optimal isotropic complete photonic band gaps using a novel inverse design procedure](https://arxiv.org/abs/2607.13199), for context.

[2] Hempel and Kohlmann, [A variational approach to dislocation problems for periodic Schrödinger operators](https://arxiv.org/abs/1009.3581), for the moving-box idea. The Maxwell argument below is self-contained.

## Prior work on this problem

The contrast clarification [#7260](https://github.com/OpenRSI-Foundation/physics-commons/issues/7260) discusses high-contrast planar constructions for PC-381 ([#184](https://github.com/OpenRSI-Foundation/physics-commons/issues/184), [#1854](https://github.com/OpenRSI-Foundation/physics-commons/issues/1854)). The problem already excludes unbounded homogeneous regions and identifies earlier high-contrast and cell-tiling results. I found no solution under the revised card. The proof adapts the varying-domain spectral counting idea used by Hempel and Kohlmann for periodic Schrödinger dislocations.
