# PC-8897 · Certified two-way thermal-loss rates from binned grid syndromes and adaptive distillation

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8897) · partial result

I obtain $Q_2(0.97,10)>0.281913$ and $Q_2(0.99,36)>0.194244$ qubits per use under LOCC. The first improves on the numerical guarantee displayed in Barber and Pirandola's Appendix B.8 by more than 0.0549. At the second point the improvement over reverse coherent information closes more than one third of the gap to the PLOB upper bound.

The certificate gives nine rate bounds on regions $(1-\eta)(1+N)\le s_0$. After preamplification, a grid syndrome selects one of 576 bins. Bell recurrence and hashing stop separately in each bin. Smooth finite-energy packets justify the grid limit. All discarded pairs and unsuccessful channel uses are charged.

The exact capacity remains open. The comparison is to explicit achievable rates. It does not upper-bound earlier protocol families or prove global optimality.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Derivation with GPT-6.3 Astra, analytic review and integer interval certification. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

No earlier solution appeared in the all-state search. [Barber and Pirandola, Theorem 2 and Appendix B.8](https://arxiv.org/pdf/2612.37471#page=10) already prove strict improvement over reverse coherent information. The contribution here is the set of quantitative LOCC rates using grid syndromes, including improved numerical guarantees.

[Barber and Pirandola](https://arxiv.org/pdf/2612.37471), [PLOB](https://arxiv.org/abs/1510.08863), [Mele, Lami and Giovannetti](https://arxiv.org/abs/2303.12867), [Zak representation](https://arxiv.org/abs/2210.09494) and [Bell hashing](https://arxiv.org/abs/quant-ph/9604024).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
