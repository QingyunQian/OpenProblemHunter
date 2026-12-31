# PC-91467 · Typical simple CLE carpet geodesics are unique by local conformal variations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is there a unique intrinsic shortest route between two typical points of a simple conformal loop carpet?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091467/)

**Full solution**

Yes for every $8/3<\kappa<4$. Almost surely the metric in the question has exactly one constant-speed geodesic for $\mu_X^{\otimes 2}$-almost every pair. I derive a length change formula on the entire closed carpet, including boundary contacts. Varying the loop by local holomorphic flows makes the length integrals of every harmonic polynomial agree across all minimizers. Replacing a single differing arc then contradicts harmonic approximation on a Jordan curve.

The measure-class argument uses the intensity of marked whole-plane loops before selecting the loop in the question. It does not require a conformal symmetry of the unit-disk selection rule or uniqueness at every deterministic pair.

## Reproduction

Read [solution.md](submission/solution.md). From submission/ run `python3 verify.py` with SymPy for auxiliary checks on both limits of the tube bounds, the conformal differential and the single-arc replacement. There is no sampling inference.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091467/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13673)

[Miller and Tian](https://arxiv.org/pdf/2511.16208), (1.2)–(1.3), Definition 1.2, Theorems 1.3–1.5 and Conjecture 1.12. [Miller and Schoug](https://arxiv.org/abs/2201.01748) for the canonical conformally covariant volume measure.

[Ang, Cai, Sun and Wu](https://arxiv.org/pdf/2409.16547), Theorem 1.1, for the full-plane CLE loop intensity. [Zhan, SLE loop measures](https://users.math.msu.edu/users/zhan/loop.pdf), Theorem 5.1, for restriction and conformal invariance of the unrooted subdomain measure.

[Mergelyan's approximation theorem](https://encyclopediaofmath.org/wiki/Mergelyan_theorem) on a filled Jordan domain.
