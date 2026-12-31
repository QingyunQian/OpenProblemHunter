# PC-8852 · Perfect contact spheres as a corollary of Titov's theorem and an alternative multiplicity proof

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A uniform bound for the number of simple orbits of perfect Reeb flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

**Corollary and alternative proof · partial contribution**

For $n\ge3$ the bound $2n-3$ follows from Denis Titov's theorem in [#1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866). I show explicitly why rational perfection implies its filtered rank-one hypothesis. Section 2 gives an alternative proof of the multiplicity step by averaging over Smith dilates of an arbitrary regular interval. The finiteness argument and numerical consequence are Titov's.

I withdraw the claim of a new full solution. The alternative estimate controls all positive regular mod-two sublevel ranks by the same constant as the resulting bound on action multiplicity.

Denis Titov's [PC-6266, #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866) and [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) already cover every form in PC-8852, including the dimension bound. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15577#issuecomment-8245930622) pointed out the implication from perfection to the hypothesis of that theorem.

## Reproduction

From submission/ run `python3 verify.py` (standard library). These are auxiliary checks on the grading recurrence in §1.1, the two iteration conventions, the sign of the Fourier coefficient and exact action ties. The proof is in [solution.md](submission/solution.md) and does not extrapolate from any finite sample.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) covers the shared finiteness mechanism for the rank-one problem.

[Gürel, Perfect Reeb flows and action-index relations](https://arxiv.org/pdf/1401.2665), Theorem 1.2, Corollary 1.6 and §3.1, for the rational action ordering and the non-alternating bound.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5 and 3.1, especially Theorems 2.3 and 2.5, (2.8)–(2.9), (2.18)–(2.21) and the characteristic-two discussion before Theorem 2.16.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Theorem A, Corollary B and §2.
