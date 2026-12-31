# PC-91554 · An explicit positive time penalty for opposite three-cell shifts under measurable drives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can opposite three-cell translations of two orbitals beat four coherent exchanges?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/)

**Partial result**

I prove $T_3\ge 3\pi/2+10^{-11}$. The size is conservative and independent of all time regularity and control discretizations. Both endpoint windows are forced near two-dimensional exchange subspaces. The coupling between these spaces is too small for the intervening arc to run at the required speed.

Zhang and Cui already proved a strict inequality by compactness. This proof gives a certified explicit gap as requested. I do not determine whether the full value is $2\pi$.

## Reproduction

Run `python verify.py` in submission/ using Python 3 and SymPy. The determinant identity and all numerical slack estimates are checked with exact arithmetic. The functional inequalities are proved in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058)

[1] X. Zhang and Z. Cui, [Two orbitals moving in opposite directions](https://github.com/DelicateNorman/opposite-shift-time/blob/400c65d376f3f0e950392aa3d5455b48bd68194b/proof.pdf), pp. 4–8, the original two-cut bound, interlacing argument, and rigidity at equality. The quantitative deficit and the comparison from both ends above extend these arguments.
