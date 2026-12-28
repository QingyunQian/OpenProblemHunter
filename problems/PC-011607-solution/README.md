# PC-11607 · Common-component graph distributions separate QMA witness search from coherent decision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011607/) · **full solution**

Yes. I construct constant-degree YES distributions with two genuine components, the smaller shared component having size N^(9/10). At suitable oracle lengths a polynomial search algorithm with coherent QMA decision and one graph sample has exponentially small expected fresh verification success. The decision rule is a single consistent legal completion for a universal QMA promise problem. The proof controls the optimum acceptance of every short verification circuit simultaneously by an exchange estimate and a conditional random access code bound.

A second construction with exactly equal blocks strengthens the fresh-draw conclusion to nonuniform polynomial-size search circuits even with n − ω(log n) qubits of advice about the instance before the draw. The n-qubit witness itself suffices. At further lengths even 4n/5 qubits of advice and up to 2^⌊n/40⌋ description bits and graph queries give exponentially small success.

This is an existence result in the stated model. The optimizing witness is chosen before the verification draw. The YES graph law wires many random matching blocks into two cycles of blocks. It need not coincide with a particular unwired law in the original paper. A separate argument also treats checking the search output on the search sample. The decision oracle concerns the distribution and permits consistent arbitrary answers in the promise gap. The advice bound is for fresh verification. The separate same-draw observation uses the first graph law. The balanced proof includes a finite test of the component construction and the covariance identity.

[Proof](proof.md) · [Equal blocks and advice lower bound](balanced.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Natarajan and Nirkhe, A distribution testing oracle separation between QMA and QCMA](https://arxiv.org/abs/2210.15380), search question, Definitions 5 and 8, Section 4, Lemma 10 and Theorem 25 (Ambainis–Childs–Liu).
- [Irani et al., Quantum Search-To-Decision Reductions and the State Synthesis Problem](https://arxiv.org/abs/2111.02999), background on the search question.
- [Nayak, Optimal lower bounds for quantum automata and random access codes](https://www.math.uwaterloo.ca/~anayak/papers/Nayak99b.pdf), entropy method.
- [PC-13100, submission #2840](https://github.com/OpenRSI-Foundation/physics-commons/issues/2840), for the distinct unrestricted Boolean oracle question. The graph proof uses concentration over hidden components.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
