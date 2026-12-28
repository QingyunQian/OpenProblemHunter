# PC-14999 · Finite exceptional targets for marked critical orbits, including a moving-target theorem

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014999/) · **full solution**

Yes. For a mark with no persistent orbit relation, the constant points exceptional for every map suffice, so one may exclude at most two points. More generally the normalized equation divisors converge for any holomorphic target section that is not persistently exceptional, omitting an entire-base equality. For a persistently preperiodic mark a finite list of constant orbit values suffices.

I determine the minimal exceptional set. With nonzero activity it has at most one point b, and convergence is uniform on compact sets outside it. For varying constant targets a_n the exact criterion when b exists is that minus the log chordal distance to b is o(d^n). I also give small-area conditions for varying holomorphic sections and a limiting multiplicity distribution for any fixed generically nonexceptional section.

The fixed-target issue on the passive locus is handled by disjointness, Hurwitz and a transverse-order argument at irrational landing relations. This is distinct from counting return equations between two orbit entries. On active disks the shared boundary lemma excludes a defect measure without any global curve hypothesis. The argument uses the December 2026 Bianchi–He preprint. The proof in orders.md instead uses the inverse-island estimates from PC-15000 and avoids that preprint. Its order law distinguishes multiplicity-one components from the reduced divisor. When the orbit maps are persistently preperiodic the minimal exclusions are the recurrent constant values, with no absolute bound on their number.

[Proof](proof.md) · [Sharp exclusions and order distribution](orders.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin, Question 2.12 and Theorem 2.11](https://arxiv.org/abs/1111.3989).
- [Dujardin–Favre, Theorem 4 and Proposition 2.4](https://arxiv.org/abs/math/0601612).
- [Algebraic moving targets, Theorem C](https://arxiv.org/abs/1904.02195) for comparison of hypotheses.
- [Bianchi–He, Theorem 1.2](https://arxiv.org/abs/2612.35111v1), via the [boundary lemma and its proof](https://github.com/QingyunQian/OpenProblemHunter/blob/be8d79e442080f2ccc23440c0ada2d7c6191de0f/problems/PC-015000-solution/boundary.md).
- [Inverse-island estimates from my separate solution of PC-15000, Sections 1–3 and 5–6](https://github.com/QingyunQian/OpenProblemHunter/blob/6785b2187e268d5d929985baae7b3fd309eee7be/problems/PC-015000-solution/islands.md).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
