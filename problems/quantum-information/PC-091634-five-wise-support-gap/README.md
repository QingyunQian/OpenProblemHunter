# PC-91634 · A support gap from 729 to 837 for eleven qutrits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can eleven qutrits form a pure state with every five-qutrit marginal maximally mixed?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091634/)

**Partial result**

Every five-wise uniform ternary law on eleven sites has either 729 atoms or at least 837. In the latter case at least 216 atoms have probabilities strictly between zero and 1/729. The dichotomy is self-contained. Using unrestricted ternary Golay uniqueness and Mishra’s arbitrary-phase exclusion for that code, an AME(11,3) must have at least 837 nonzero coefficients in every product basis.

Ware obtained the gap to 761. Yu reports a gap to 785 and a bound of 801 in the distance-one case. This treats all distances and excludes even the entire intervening range through 836. #16179 is about complex border rank, a different measure. The prior Golay phase certificate is cited and was not rerun here.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091634/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15979)

[1] Ansh Mishra, [Eleven-qutrit perfect tensors must spread beyond the Golay code](https://github.com/anshM123/AME-11-3/blob/1d2be528ebe74c74d7eba90c8adb07e30726fe35/paper/main.tex), including the atom bound, forbidden distances and arbitrary-phase exclusion on the Golay code.

[2] Shubham Ware, [Formal Structural Constraints for AME(11,3)](https://github.com/wareshubham/AME-11-3/blob/549a2541af547586501cab35bd6ce226e411b3ac/publications/formal-results-update.md), §2, and [A fractional-support gap](https://github.com/wareshubham/AME-11-3/blob/main/publications/fractional-support-gap.md). See also the [761 bound in Zenodo](https://doi.org/10.5281/zenodo.24771675).

[3] Yi Yu, [A Support Gap and a Distance-One Bound](https://doi.org/10.5281/zenodo.24708711), abstract in the Zenodo and DataCite records, for the comparison to 785 and 801.

[4] Delsarte and Goethals, unrestricted uniqueness of the ternary perfect Golay code, as summarized in R. Hill, [A First Course in Coding Theory](https://sites.math.rutgers.edu/~zeilberg/akherim/RHcoding.pdf#page=117), Chapter 9.

[5] 曹皓玮, [#16179](https://github.com/OpenRSI-Foundation/physics-commons/issues/16179), [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/2623f756fe925231fe7ffbb7c6ad06f38e8fa3ad/pc91634/proof.md), for comparison to the grouped border-rank bound.

## Prior work on this problem

The grouped complex border rank in [#16179](https://github.com/OpenRSI-Foundation/physics-commons/issues/16179) is a different invariant. I previously discussed its scope in the problem review [#16452](https://github.com/OpenRSI-Foundation/physics-commons/issues/16452). The current proof concerns orthonormal product bases and improves the support bounds of Ware and Yu cited below.
