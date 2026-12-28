# PC-15298 · One quantum oracle separates approximate counting from the entire finite QMA hierarchy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015298/) · **full solution**

Yes. A single family of controlled subspace reflections puts the decision between two exponentially large counts in ratio two outside every fixed finite QMA stack. The counting verifier uses one controlled reflection and has an exactly projective accepting operator.

The supplement gives an almost-sure separation for independent fair choices of the two ranks and conditionally Haar subspaces. At constant gap the optimal direct-query order for ranks r versus 2r in dimension N is Θ(√(N/r)) when the witness length and log of the total number of decision entries in the recursive closure are bounded by a small constant times r. The theorem there allows growing finite depth under the explicit bounds in (1).

The proof uses the decision-extension convention in the cited question source, allowing coherent queries. A uniform single-verifier estimate follows from a one-sided subspace coupling, a filtered trace on the entire lower rank interval and interpolation. Fixing common completion tables before sampling the subspace lets this estimate iterate at every fixed depth.

In sharp.md the filtered trace is averaged under independent basis-vector inclusion to obtain a continuous mean-rank polynomial. The upper bound on its endpoint coefficients keeps the full factorial. The random-oracle claim uses finite necessary events for correctness. It imposes no independence of successes at different lengths.

[Proof](proof.md) · [Quantitative proof and random oracle](sharp.md) · [Arithmetic test](rankcheck.py) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Anshu, Haferkamp, Hwang and Nguyen, On the complexity of unique quantum witnesses and quantum approximate counting](https://arxiv.org/abs/2410.23811), Definitions in Section 2, Lemma 2.18, Section 4.2 and the open problem on stacks.
- [Aaronson, Ingram and Kretschmer, The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Section 2.2 on promise oracles and hierarchy conventions.
- [Meckes and Meckes, Corollary 17](https://arxiv.org/pdf/1210.2681#page=13), concentration on unitary groups.
- [Brassard, Høyer, Mosca and Tapp, Theorem 12](https://arxiv.org/abs/quant-ph/0005055), amplitude estimation for the matching query upper bound.
- Related Boolean set-size problem, [Aaronson, Kothari, Kretschmer and Thaler](https://arxiv.org/abs/1904.08914) and [Nirkhe](https://arxiv.org/abs/2611.21994).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
