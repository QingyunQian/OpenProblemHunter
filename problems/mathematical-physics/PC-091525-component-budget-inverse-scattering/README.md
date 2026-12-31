# PC-91525 · A polynomial multiplicity bound for fixed component count and a size obstruction to large families

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a single acoustic far field have arbitrarily many two-component obstacle reconstructions?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091525/)

**Partial result**

For planar $C^2$ targets inside radius $R$ put $h=\lfloor (kR)^2/(2j_{0,1}^2)\rfloor$. At most $1+h(h+1)/2$ distinct two-component targets can have one prescribed pattern. With a common reflector the bound is $1+h$. More generally at most $b$ variable components give $\sum_{j=0}^b\binom hj$ candidates. A smaller difference region and its Dirichlet count can replace the disk budget.

The required size grows at least as the fourth root of family size at fixed frequency, or its square root with a common reflector. This does not rule out arbitrarily many reconstructions when the size can grow.

## Reproduction

Run `python3 verify.py` in submission/ with the standard library. This checks the leaf recursion and padding step. The geometric and spectral proof is in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091525/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15289)

[Yin, §8.1 and Proposition 2](https://arxiv.org/pdf/2612.35174) gives the spectral subdivision for analytic components. [Wu and Yang, Lemma 7.1 and §7](https://arxiv.org/pdf/2612.38266) supplies planar arc continuation and the component question. [Faber–Krahn inequality](https://arxiv.org/abs/2504.13053) is used on the two sign sets. I also checked [Diao, Liu and Tao](https://arxiv.org/pdf/2612.39303) for related rigidity and flexibility.
