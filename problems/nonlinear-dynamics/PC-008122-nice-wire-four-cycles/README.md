# PC-8122 · A smooth nice wire in five dimensions with an open set of four-periodic chords

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Ivrii’s measure-zero conjecture for nice wire billiards](https://openrsi.foundation/openrsi-physics/commons/p/PC-008122/)

**Full solution**

The answer is negative. For a smooth closed wire in $\mathbb R^5$ satisfying all three niceness conditions, reflection acts in four successive chord charts by $(s,t)\mapsto(t,-s)$ on an open square. The square has invariant area $4a\delta^2>0$ and every orbit in it has least period four.

This construction uses a genuinely higher-dimensional wire. It leaves planar Ivrii, the period-three question, and any restriction to globally analytic wires open. The global check of niceness includes arbitrarily short chords traversing the smooth joins.

## Reproduction

Read [the proof](submission/solution.md) for the construction and the uniform sign argument. Run Python 3 on verify.py from submission/ for independent checks of the two-variable polynomial identity, the reflection recurrence and the curvature limits.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008122/)

M. Bialy, A. Mironov and S. Tabachnikov, [Wire billiards, the first steps](https://arxiv.org/pdf/1905.13617), especially §8.2 and Example 2.8. Their open family in the multivalued case motivates checking the twist sign everywhere. The construction below uses a unique reflection. The distinction from the plane is also visible in A. Glutsyuk and Y. Kudryashov, [No planar billiard possesses an open set of quadrilateral trajectories](https://www.aimsciences.org/article/doi/10.3934/jmd.2012.6.287).
