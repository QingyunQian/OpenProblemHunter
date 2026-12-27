# PC-8385 · Maximal independent quadratic homoclinic tangencies in every normalized multidegree

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008385/) · **full solution**

Yes. In each full normalized multidegree family in the moderately dissipative region, every bifurcation parameter is accumulated by parameters with as many quadratic homoclinic contacts as complex coefficients. Their persistence equations have independent differentials and the homoclinic orbits are distinct.

The proof uses the full family, allowing variation of each factor Jacobian. The algebraic exclusion is uniform over all remaining marks after removing already used cycles. The paper proves the requisite quadratic local construction and uses the established one-contact density theorem. A separate exact cyclic-ring check tests the derivative formula. The proof is analytic.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Optional exact cross-check with [verify8385.py](verify8385.py) and [recorded output](check.txt).

## Sources

- [R. Dujardin, Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Corollary A.2, Section 1, Appendix.
- [R. Dujardin and M. Lyubich, Stability and bifurcations for dissipative polynomial automorphisms](https://arxiv.org/abs/1305.2898), Theorem A′ and transverse connections.
- [S. Cantat and R. Dujardin, Multiplier rigidity for complex Hénon maps](https://arxiv.org/abs/2603.09445), Sections 1 and 2.1 for normalization and the Bedford–Lyubich–Smillie saddle counts.
- [Q. Qian, local return construction for PC-8384](https://github.com/QingyunQian/OpenProblemHunter/blob/abd709f041d00ca3de57680039e964cb71c8e8ab/problems/PC-008384-solution/proof.md).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
