# PC-12203 · A Boolean oracle with NP in BQP and a second-level search language outside BQP

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012203/) · **full solution**

Yes. A single Boolean oracle O satisfies NP^O ⊆ BQP^O but Π₂^P,O ⊈ BQP^O. The hard unary language tests whether every direct row has a 1. Its complement gives the Σ₂ separation as well.

This treats the first level of the conjecture in The Acrobatics of BQP. The proof gives a relative bounded-depth comparison down to an arbitrary exponential floor and a many-row replacement estimate. The latter allows overlapping sets of changed rows and different lower data in each alternative. An induction keeps each oracle address sensitive to only polynomially many deletions before the quantum hybrid.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

* [AIK] S. Aaronson, D. Ingram and W. Kretschmer, [The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Conjecture 5, Lemma 46 and Section 6.2.
* [RT] R. Raz and A. Tal, [Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211), for the Forrelation approach.
* [H] J. Håstad's switching lemma as in Theorem 1 of B. Rossman's [notes](https://www.math.toronto.edu/rossman/logsize.pdf).
* [GLSS] D. Gavinsky, S. Lovett, M. Saks and S. Srinivasan, [A Tail Bound for Read-k Families of Functions](https://arxiv.org/abs/1205.1478). The special estimate needed here is derived in Section 3.
* [PC-6563, Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/b73217a305f9f58e707178cec83b629df41ac936/problems/PC-006563-solution/proof.md), related earlier Gaussian interpolation for a different separation. The present relative estimate and simultaneous replacement argument are proved here.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
