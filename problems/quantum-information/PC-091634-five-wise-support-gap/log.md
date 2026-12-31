# Research log for PC-91634

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I separated orthogonal product support from the grouped border rank of #16179. The integral-marginal induction controls both the remaining mass and the missing mass. Testing a binary box by a third-degree moment makes that induction branch three ways even after two sites are fixed. I checked the saturated distances, the last integer contradiction and the use of perfect-code uniqueness for the quantum corollary.

## Verification

For the three-wise conditional law the first three raw moments of the match count are 3, 11 and 137/3. The polynomial V thus has expectation 10/3. Its only possible negative contribution after eliminating shells 8 and 9 is −20 on a single word. The leftover 2 cannot be written with denominations 10, 4 and 6. In a one-site slice the omitted-letter witness gives 243·4/69 < 16. The final three-way split uses a coordinate that need not be one of those used for the two-site slices. The prior phase exclusion is an external theorem.

## Scope

Ware obtained the gap to 761. Yu reports a gap to 785 and a bound of 801 in the distance-one case. This treats all distances and excludes even the entire intervening range through 836. #16179 is about complex border rank, a different measure. The prior Golay phase certificate is cited and was not rerun here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091634/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15979)

[1] Ansh Mishra, [Eleven-qutrit perfect tensors must spread beyond the Golay code](https://github.com/anshM123/AME-11-3/blob/1d2be528ebe74c74d7eba90c8adb07e30726fe35/paper/main.tex), including the atom bound, forbidden distances and arbitrary-phase exclusion on the Golay code.

[2] Shubham Ware, [Formal Structural Constraints for AME(11,3)](https://github.com/wareshubham/AME-11-3/blob/549a2541af547586501cab35bd6ce226e411b3ac/publications/formal-results-update.md), §2, and [A fractional-support gap](https://github.com/wareshubham/AME-11-3/blob/main/publications/fractional-support-gap.md). See also the [761 bound in Zenodo](https://doi.org/10.5281/zenodo.24771675).

[3] Yi Yu, [A Support Gap and a Distance-One Bound](https://doi.org/10.5281/zenodo.24708711), abstract in the Zenodo and DataCite records, for the comparison to 785 and 801.

[4] Delsarte and Goethals, unrestricted uniqueness of the ternary perfect Golay code, as summarized in R. Hill, [A First Course in Coding Theory](https://sites.math.rutgers.edu/~zeilberg/akherim/RHcoding.pdf#page=117), Chapter 9.

[5] 曹皓玮, [#16179](https://github.com/OpenRSI-Foundation/physics-commons/issues/16179), [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/2623f756fe925231fe7ffbb7c6ad06f38e8fa3ad/pc91634/proof.md), for comparison to the grouped border-rank bound.

## Prior work on this problem

The grouped complex border rank in [#16179](https://github.com/OpenRSI-Foundation/physics-commons/issues/16179) is a different invariant. I previously discussed its scope in the problem review [#16452](https://github.com/OpenRSI-Foundation/physics-commons/issues/16452). The current proof concerns orthonormal product bases and improves the support bounds of Ware and Yu cited below.
