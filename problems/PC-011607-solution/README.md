# PC-11607 · Common-component graph distributions separate QMA witness search from coherent decision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011607/) · **full solution**

Yes. I construct constant-degree YES distributions with two genuine components, the smaller shared component having size N^(9/10). At suitable oracle lengths a polynomial search algorithm with coherent QMA decision and one graph sample has exponentially small expected fresh verification success. The decision rule is a single consistent legal completion for a universal QMA promise problem. The proof controls the optimum acceptance of every short verification circuit simultaneously by an exchange estimate and a conditional random access code bound.

This is an existence result in the stated model. The optimizing witness is chosen before the verification draw. The YES graph law wires many random matching blocks into two cycles of blocks. It need not coincide with a particular unwired law in the original paper. A separate argument also treats checking the search output on the search sample. The decision oracle concerns the distribution and permits consistent arbitrary answers in the promise gap.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Natarajan and Nirkhe, A distribution testing oracle separation between QMA and QCMA](https://arxiv.org/abs/2210.15380), search question, Definitions 5 and 8, Section 4, Lemma 10 and Theorem 25 (Ambainis–Childs–Liu).
- [Irani et al., Quantum Search-To-Decision Reductions and the State Synthesis Problem](https://arxiv.org/abs/2111.02999), background on the search question.
- [Nayak, Optimal lower bounds for quantum automata and random access codes](https://www.math.uwaterloo.ca/~anayak/papers/Nayak99b.pdf), entropy method.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
