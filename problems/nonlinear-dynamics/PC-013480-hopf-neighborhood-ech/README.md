# PC-13480 · First ECH value on an open neighborhood of the dynamically convex Hopf-invariant locus

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The first ECH value for dynamically convex contact forms on RP³](https://openrsi.foundation/openrsi-physics/commons/p/PC-013480/)

**Partial result**

I prove $c_1=A^0_{\min}=\operatorname{sys}(\widetilde\lambda)$ throughout a smooth open neighborhood of every dynamically convex center with lift $F\alpha$, where $\alpha$ is the period-one Hopf form and $F$ is any smooth positive function on the base. At the center this value is $\min F$. Even under symmetry breaking, all shortest lifts are doubles of simple noncontractible orbits downstairs.

This covers the toric test family and allows nonisolated, degenerate minima and nearby forms without circle invariance. The general case away from these neighborhoods remains open.

## Reproduction

Run `python3 verify.py` in submission/ with the standard library. The finite checks audit signs, factors of two and strict inequalities in the proof. The mathematical claim rests on the argument in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013480/)

[Shibata, Theorem 1.13(A)](https://arxiv.org/pdf/2306.04132) supplies the lens-space ECH formula. [Circle-invariant dynamically convex domains](https://arxiv.org/pdf/2606.02452) treats capacities and Hopf orbits upstairs and gives the background for the symmetry reduction. [Nondegenerate approximation](https://arxiv.org/pdf/2202.01506) is used at the end.
