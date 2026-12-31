# Research log for PC-8391

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The folding argument separates a countable family of possible transverse cancellations from the geometry of the direction orbit. Finitely many states give interval exchanges. Infinitely many states yield a positive angular interval of limiting segments, for which the planar dimension bound follows by a multiscale covering estimate.

## Verification

Checked the signs of the folded moves using the determinant and the parity of the integer orientation. The center increment depends on the crossed integer edge and its sign, including on a return. The finite interval map can be completed off the forward orbit, so no new cut intersects a retained branch. Short flights near a common vertex have a nonzero two-step angle drift. The tube intersection bound and Cauchy–Schwarz yield the k⁵ loss, harmless below exponent two. Transfer from the reduced tile to the physical plane uses boundedness.

## Scope

Projection translates segments by the lattice and can lose information on unbounded trajectories. Generic escape versus boundedness and interior in the infinite-direction case remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008391/)

[PC-008391](https://openrsi.foundation/openrsi-physics/commons/p/PC-008391/) · [Paris-Romaskevich, Tiling billiards, Question 2](https://arxiv.org/abs/2602.12896) · [Source clarification, #11359](https://github.com/OpenRSI-Foundation/physics-commons/issues/11359) · [Interval exchange decomposition, Theorem 3.2](https://arxiv.org/abs/1104.2015) · [Planar Kakeya background](https://www.math.emory.edu/~gliang7/Kakeya.pdf)

## Prior work on this problem

[Challenge #11359](https://github.com/OpenRSI-Foundation/physics-commons/issues/11359) clarifies the source. No earlier solution of this problem was found. The argument uses its folding geometry and proves a new closure and aperiodicity statement for generic parameters.
