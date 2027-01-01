# PC-91572 · A convergent word expansion and a formal integral encoding of honeycomb entropy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the exact monomer–dimer entropy per site of the honeycomb lattice at unit activities?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/)

**Partial result**

I obtain $h=\log 2-\sum_{j\ge1}A_j/(j\,2^{2j+1})$ with $A_1,\ldots,A_8=1,-1,1,-1,1,-7,1,-1$ and absolute tail at most $2^{-J}/(J+1)$ after $J$ terms. The integer coefficients are explicit finite sums over four-letter words. The integral is a formal encoding of the same infinite series. Its dyadic intervals still invoke word sums of increasing length.

The tail estimate concerns the series. Encoding the index in a real argument offers no removal of the underlying infinite evaluation.

## Reproduction

See [the solution](submission/solution.md) for the analytic evaluation, error estimate and finite expression rules. Run Python 3 on verify.py from submission/ for two coefficient methods and small exact checks of the expression rules. It deliberately avoids evaluating the enormous composed integers of the integral.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738)

M. Abért, P. Csikvári and T. Hubai, [Matching measure, Benjamini–Schramm convergence and the monomer–dimer free energy](https://arxiv.org/pdf/1405.6740), for the path-tree moment method. The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738) and J. McBee's [numerical bounds](https://zenodo.org/records/25643882/files/mcbee-2026-honeycomb-monomer-dimer-entropy.pdf) distinguish finite enclosures from the evaluation requested here. For arithmetic representations of bounded sums see [Elementary Recursive Function](https://mathworld.wolfram.com/ElementaryRecursiveFunction.html) and the digit-counting method of M. Prunescu and L. Sauras-Altuzarra, [On the representation of number-theoretic functions by arithmetic terms](https://arxiv.org/abs/2407.12928). The solution gives all the required identities explicitly.
