# PC-15298 · One quantum oracle separates approximate counting from the entire finite QMA hierarchy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015298/) · **full solution**

Yes. A single family of controlled subspace reflections puts the decision between two exponentially large counts in ratio two outside every fixed finite QMA stack. The counting verifier uses one controlled reflection and has an exactly projective accepting operator.

The proof uses the decision-extension convention in the cited question source, allowing coherent queries. A uniform single-verifier estimate follows from a one-sided subspace coupling, a filtered trace on the entire lower rank interval and interpolation. Fixing common completion tables before sampling the subspace lets this estimate iterate at every fixed depth.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Anshu, Haferkamp, Hwang and Nguyen, On the complexity of unique quantum witnesses and quantum approximate counting](https://arxiv.org/abs/2410.23811), Definitions in Section 2, Lemma 2.18, Section 4.2 and the open problem on stacks.
- [Aaronson, Ingram and Kretschmer, The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Section 2.2 on promise oracles and hierarchy conventions.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
