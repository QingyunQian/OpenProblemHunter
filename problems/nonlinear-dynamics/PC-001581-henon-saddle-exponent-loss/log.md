# Research log for PC-1581

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The local stable-curve test uses weighted quadratic remainders. Period averages then bound the bad starts in the forward direction and the bad ends in the reversed direction. A common good phase gives transverse arcs of uniform size, forcing intersections when orbit measures have too little exponent loss.

## Verification

Checked the boundedness of all saddle orbits in one square from the scalar recurrence. In the volume-nonincreasing direction the positive exponent is the weak one, and both directional deficits have the same average. The shift in the backward weights costs only two endpoint factors of a fixed-length derivative block. In the graph estimate the inverse bound at n gives 1/A_n ≤ K₀ B_n. The two transverse intersections occur at the same pair of orbit phases, so one common shift suffices even after reversing time.

## Scope

This does not preclude an upward jump of the averaged exponent at a limiting measure and therefore does not settle the unrestricted conjecture.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001581/)

[PC-001581](https://openrsi.foundation/openrsi-physics/commons/p/PC-001581/) · [Hénon maps, a list of open problems](https://www.math.univ-toulouse.fr/~buff/Preprints/Henon/Henon.pdf) · [Crovisier and Pujals, Strongly dissipative surface diffeomorphisms](https://arxiv.org/abs/1608.05999) · [Buzzi, Chaos on Surfaces and Beyond](https://doi.org/10.1137/25M1807071)
