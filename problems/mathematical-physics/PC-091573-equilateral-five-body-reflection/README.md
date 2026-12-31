# PC-91573 · Reflection is forced for every equilateral Newtonian five-body central configuration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must five positive Newtonian masses forming an equilateral central configuration have a reflection symmetry?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/)

**Full solution**

Yes, including self-crossing cycles. In the complementary cycle ordering $z_i=q_{2i}$ with indices modulo five, one can choose the initial vertex and orientation so that the reflection acts by $i\mapsto 2-i$. It fixes one body and preserves both pairs of exchanged masses. A finite interval proof covers all shapes and positive mass vectors without any lower bound on separation or on a mass.

This is a computer-assisted proof with a standalone integer verifier. Three small boxes survive global exclusion. The proof shows that reversing the labels sends any solution in one of them to another solution of two equations on an injectivity rectangle, which forces coincidence. No numerical approximation to an exact central configuration is assumed.

## Reproduction

See [the proof](submission/solution.md). Run python3 verify.py from submission/ with Python 3.8 or later and assertions enabled. The script regenerates the entire covering, all exclusions, the derivative enclosures and the reflection tests using integer operations.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739)

Y. Deng and M. Hampton, [Equilateral Chains and Cyclic Central Configurations of the Planar 5-body Problem](https://arxiv.org/pdf/2112.06755), in particular the Laura–Andoyer equations and Conjecture 1. M. Álvarez-Ramírez, A. Gasull and J. Llibre, [On the equilateral pentagonal central configurations](https://arxiv.org/pdf/2204.03808), for the classification under a symmetry assumption. The argument here proves the symmetry and handles crossing cycles directly.
