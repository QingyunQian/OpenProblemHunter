# PC-7161 · A reciprocal mean index test for dynamical convexity and the case of n + 1 primes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does finite nondegenerate Reeb dynamics force dynamical convexity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007161/)

**Partial result**

Let all prime mean indices $\Delta_i$ be positive. If $\sum_i1/\Delta_i<3/2$, every iterate has index at least $n+1$. More precisely the maximum filtered rank in characteristic two is bounded by $\sum_c \lfloor2\sum_{\Delta_i/A_i=c}1/\Delta_i\rfloor$, where $A_i$ are periods. With at most $n+1$ primes it suffices that $\Delta_i>2$ only for primes of negative mean Euler characteristic, keeping positivity for the others. In particular four primes on $S^5$ under these hypotheses are impossible.

The general question remains open here. In particular this argument does not eliminate zero mean indices. The sum in the test counts each prime once, including alternating primes at full weight.

## Reproduction

Run `python3 verify.py` from submission/ using the standard library for auxiliary arithmetic tests. See [solution.md](submission/solution.md) for the proof in all dimensions, including control of coincident actions.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007161/)

[Çıneli, Ginzburg and Gürel, Filtered Symplectic Homology and Closed Reeb Orbits](https://arxiv.org/pdf/2606.13372), Theorems 4.1, 4.3, B and D, and the decomposition in the proof of Theorem B.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5, Theorem 2.3 and (2.18)–(2.21), on the filtration, bar lengths and local groups.

[Fan and Zhao, Multiple closed characteristics on compact star-shaped hypersurfaces under mean index conditions](https://arxiv.org/pdf/2611.30783), §§2 and 4, especially the resonance identity, (2.12), (4.11) and Corollary 4.4.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Corollary B and §2.
