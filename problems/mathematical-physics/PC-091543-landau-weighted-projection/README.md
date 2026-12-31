# PC-91543 · Coulomb Landau entropy dissipation with constant 1/750

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[An explicit entropy-dissipation constant for the Coulomb Landau equation: from 10^(-42) at best to 10^(-10)](https://openrsi.foundation/openrsi-physics/commons/p/PC-091543/)

**Full solution**

For every admissible density, $D(f)M_5(f)\ge I(f)/750$. This proves the requested bound and milestones 1–3. The key estimate is a weighted Korn-type inequality for the score modulo translations and scalar dilations. Its coercivity factor is the least weighted second moment about any line. An entropy estimate uniform over displaced lines and a moment bound on the projection back to the physical constraints give the explicit constant.

The proof includes densities with zeros under the stated local Sobolev assumption. The optional factor-ten localization of the optimum remains open.

## Reproduction

Read [solution.md](submission/solution.md). From submission/ run `python3 verify.py` with SymPy. It checks the mixed tensor identity with unconstrained Gram entries, the gamma integral constant and rational margins. The proof itself requires no numerical quadrature.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091543/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5038)

[Problem and previous bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/5038). [Carrapatoso, Desvillettes and He](https://arxiv.org/pdf/1510.08704), Theorem 1 and (18), for the qualitative inequality. [X. Feng and Z. Wang, Proposition 5.8](https://arxiv.org/pdf/2612.05077#page=32) gives the finite-particle coercivity estimate corresponding to the first step. The referee identified this overlap after the original submission.
