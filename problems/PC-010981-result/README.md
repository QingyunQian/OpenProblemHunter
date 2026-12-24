# [PC-10981 · A loophole in the algebraic superposition criterion, already for two slots](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10981)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**partial result.** The normalized-summand requirement in Costa’s Definition 1 does not exclude quantum control of order. A three-slot construction meets the linear and signalling tests yet stores the order in the future. Inserting the identity in the first slot gives a two-slot example. I give a family of such examples and show explicitly why the direct-sum theorem is consistent with them.

Revised after review. This is a counterexample to the sufficiency of the literal definition for excluding a control. I withdraw the full-solution claim for the physical question.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Definition and Markovian no-go theorem https://arxiv.org/abs/2008.06205

Process framework https://arxiv.org/abs/2606.19438

Text and data CC BY 4.0. Code Apache-2.0.
