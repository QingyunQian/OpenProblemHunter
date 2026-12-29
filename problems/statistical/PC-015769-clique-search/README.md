# PC-15769 · From any large-clique finder to a faster maximum-clique algorithm

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015769/) · **Full solution**

**Yes.** For fixed $0<\eta<1$, polynomial-time search for a clique of size $(1+\eta)\log_2 n$ on a fair random graph, with arbitrary output bias, implies high-probability maximum-clique search in time

$$
 n^{((1-\eta^2)/2+o(1))\log_2 n}.
$$

The reduction keeps the input edges in a random vertex subset and refreshes every other edge. Given a designated clique, the output bias has only $O(\log^2 n)$ bits of relative entropy. A random projection of the remaining coordinates retains vanishing bias. A second moment argument transfers the resulting recovery estimate to at least one actual maximum clique.

[Le, Pavan, Perez-Gimenez and Vinodchandran, Theorem 3.7](https://arxiv.org/pdf/2611.28307#page=13) obtain this exponent from a nearly uniform sampler. Here every individual oracle query has the required random graph marginal and the oracle can select cliques adversarially as a function of the query. This is a conditional reduction. Existence of the initial polynomial-time finder remains open.

[Small exact test](verify.py) checks the likelihood identity with an oracle biased against extendible cliques.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
