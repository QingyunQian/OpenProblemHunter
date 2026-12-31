# PC-8852 · Perfect contact spheres have finitely many simple orbits and at most 2n − 3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A uniform bound for the number of simple orbits of perfect Reeb flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

**Full solution**

Yes. One can take $B(n)=2n-3$ for every $n\ge3$, with exactly three simple orbits when $n=3$. Gürel's ordering supplies bounded discrepancy under perfection. A Smith dilation estimate on filtered ranks gives bounded multiplicity, after which Titov's Fourier obstruction from PC-6266 gives finiteness. The numerical bound then follows from Çıneli, Ginzburg and Gürel.

The argument includes bad iterates when counting multiplicities at a common period. It uses rational perfection only for the good orbit data. Sharpness of the upper bound in higher dimensions is not asserted.

## Reproduction

From submission/ run `python3 verify.py` (standard library). These are auxiliary checks on the two iteration conventions, the sign of the Fourier coefficient and exact action ties. The proof is in [solution.md](submission/solution.md) and does not extrapolate from any finite sample.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) covers the shared finiteness mechanism for the rank-one problem.

[Gürel, Perfect Reeb flows and action-index relations](https://arxiv.org/pdf/1401.2665), Theorem 1.2, Corollary 1.6 and §3.1, for the rational action ordering and the non-alternating bound.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5 and 3.1, especially Theorems 2.3 and 2.5, (2.8)–(2.9), (2.18)–(2.21) and the characteristic-two discussion before Theorem 2.16.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Theorem A, Corollary B and §2.
