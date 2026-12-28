# PC-12203 · A decidable Boolean oracle with NP in BQP and a second-level language outside BQP/qpoly

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012203/) · **full solution**

Yes. A single Boolean oracle O satisfies NP^O ⊆ BQP^O but Π₂^P,O ⊈ BQP^O. The hard unary language tests whether every direct row has a 1. Its complement gives the Σ₂ separation as well.

The second construction in advice.md strengthens this. For a decidable Boolean oracle with NP in BQP, an explicit Π₂ language has average success at most 1/2 + o(1) for polynomial-size circuits with polynomial quantum advice on an infinite sequence of lengths. On those lengths even a combined description and advice budget of 2^(n−10) and up to 2^⌊n/(128⌈log₂(n+2)⌉)⌋ queries of that maximum length cannot give 2/3 average success.

This treats the first level of the conjecture in The Acrobatics of BQP. The proof gives a relative bounded-depth comparison down to an arbitrary exponential floor and a many-row replacement estimate. The latter allows overlapping sets of changed rows and different lower data in each alternative. An induction keeps each oracle address sensitive to only polynomially many deletions before the quantum hybrid.

The advice separation uses a separate direct matrix at every input string. A simultaneous deletion in many matrices makes the new oracle marginal independent of the original truth table. A query hybrid transfers advice optimized on the original oracle, and a trace moment bound controls average success with that advice. Thinning the selected row sets also controls the loss at growing query bounds.

[Uniform separation](proof.md) · [Quantum advice separation](advice.md) · [Finite checks](check_advice.py) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

* [AIK] S. Aaronson, D. Ingram and W. Kretschmer, [The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Conjecture 5, Lemma 46 and Section 6.2.
* [RT] R. Raz and A. Tal, [Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211), for the Forrelation approach.
* [H] J. Håstad's switching lemma as in Theorem 1 of B. Rossman's [notes](https://www.math.toronto.edu/rossman/logsize.pdf).
* [GLSS] D. Gavinsky, S. Lovett, M. Saks and S. Srinivasan, [A Tail Bound for Read-k Families of Functions](https://arxiv.org/abs/1205.1478). The special estimate needed here is derived in Section 3.
* [PC-6563, Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/b73217a305f9f58e707178cec83b629df41ac936/problems/PC-006563-solution/proof.md), related earlier Gaussian interpolation for a different separation. The present relative estimate and simultaneous replacement argument are proved here.
* S. Aaronson, [Limitations of Quantum Advice and One-Way Communication](https://arxiv.org/abs/quant-ph/0402095), for context on quantum advice relative to an oracle.
* A. Nayak, [Optimal lower bounds for quantum automata and random access codes](https://arxiv.org/abs/quant-ph/9904093), for the random access model.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
