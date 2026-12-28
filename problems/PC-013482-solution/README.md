# PC-13482 · A Fatou component meeting the attracting fiber in distinct whole components for every multiplier

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013482/) · **full solution**

No for the equality in the question. For every 0 < |λ| < 1 a monic sextic skew product has a single attracting Fatou component whose slice contains at least two distinct whole one-dimensional Fatou components. The merging occurs over arbitrarily small base disks. The fiber polynomial has two distinct critical values on its Julia set.

In fact the restricted attracting basin is connected and its slice is exactly the union of all bounded fiber Fatou components, infinitely many of them. This holds both in the original sextic and in examples in every degree d ≥ 4 with two distinct Julia critical values. Degree four is minimal with a finite attracting fixed point and those two Julia values. A cubic variant has one Julia critical value.

This addresses exactly the requirement that the intersection itself be one Fatou component. The example belongs to an attracting basin. It does not produce a wandering domain or refute a formulation asking only that a component contain some bulged component. The proof separates those meanings and also gives a realization near a regular polynomial skew product. The added argument realizes a transitive action on the inverse images by lifting loops in the attracting basin. Its separate cubic family has two distinct critical points and is outside the unicritical form in Ji and Shen.

[Proof](proof.md) · [Connectivity and all degrees](basin.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Introduction to Fatou components in holomorphic dynamics](https://arxiv.org/pdf/2302.02669#page=22), Section 8, equality definition and Theorem 8.4.
- [Ji and Shen, The wandering domain problem for attracting polynomial skew products](https://ems.press/content/serial-article-files/52483), Theorem 1.1 and concluding question, for the unicritical and nonwandering context.
- [Ji, Non-wandering Fatou components for strongly attracting polynomial skew products](https://arxiv.org/abs/1802.05972), on the use of containment in bulging arguments.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
