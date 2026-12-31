# PC-91242 · Uniqueness for every speed ratio and gap law at moving-type bias at least nine to one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the Junge–Lyu fixed point unique in asymmetric ballistic annihilation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091242/)

**Partial result**

I prove uniqueness of the Junge–Lyu fixed point for all $v>0$ and every atomless positive gap law whenever $\lambda\le1/10$ or $\lambda\ge9/10$. The estimate is uniform even as the minority speed tends to zero. At a putative root a renewal identity bounds the expected number of particles needed to decide a spatial arrival test times its failure probability. This gives uniform control of arrival distribution functions between two roots, without a moment assumption on distances or arrival indices.

This is a partial answer. It leaves intermediate type ratios outside the theorem. The improvement over earlier gap-independent results consists of a fixed bias window valid simultaneously for all speed ratios and a larger window even at comparable speeds.

## Reproduction

The [proof](submission/solution.md) is analytic. Run python3 verify.py in submission/ for a separate exact finite-prefix test of the distance identities through six particles and rational checks of the closing constants. Only the standard library is needed.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091242/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094)

[Junge and Lyu, The phase structure of asymmetric ballistic annihilation](https://arxiv.org/abs/1811.08378), question following Theorem 1. I use [Zhang and Cui, §§3–10](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md) for the first-hit decomposition, root criterion and existence.

[Submission #11994](https://github.com/DavetheSlayer/physics-commons-solutions/blob/6444be8bc84db43e5708ec0b30a0df5c2634df1f/pc-91242/proof.md) derives the two-root secant strategy and proves regimes for specific spacing classes. [Submission #12508](https://github.com/yuema137/physics-commons-tasks/blob/df6ac9daa30f8535850b071cf3f4adbfbfb98390/results/pc-091242-arrival-scale/arrival-scale.md) handles general atomless laws with minority fraction at most $1/200$ for $v\ge1$ and $v^2/20000$ for smaller speeds, and reflections. [Submission #13769](https://github.com/fykuang02/open-problem/blob/7ff66295e563633973161780f33f203cac5ab081/problems/PC-91242/README.md) gives $\min(1,v)^{3/4}/300$, or $1/100$ if $v\ge2/3$, and reflections.
