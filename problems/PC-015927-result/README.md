# PC-15927 · A static independent-sign chain with asymptotically maximal OTOC in sublinear time for every 1 < α < 2

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Typical-sample linear OTOC light cone for static random 1D power-law chains below alpha = 2, possibly down to alpha = 1](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15927)

**Full solution**. Counterexample for the stated independent, centered, bounded ensemble. One fixed inhomogeneous law and one fixed product state work along a sequence of separations.

For every $`1<\alpha<2`$ the supremum of the product-state squared commutator by time $`r^{\alpha/2}\log^2 r`$ converges in probability to four along dyadic distances. At fixed rescaled time the limiting law is $`4\sin^2(cZ/2)`$ with $`Z`$ standard normal. The local dimension is three. All terms are static and two-site.

This settles the worst-case threshold on the two open sides of two under the stated assumptions. It does not concern identical distributions, translation-invariant disorder, infinite-temperature tracing or generic chaotic models. No endpoint claim at two is made.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
