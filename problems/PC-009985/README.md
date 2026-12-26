# PC-9985 · Flat witnesses simulate QMA(2), giving a classical oracle separation from QMA

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9985) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I prove QMA(2) is contained in QMA^flat at the stated 2/3 versus 1/3 thresholds. In particular the proposed reverse inclusion fails relative to a classical oracle.

Three successively amplified verifiers are routed coherently through four different bipartitions with copied branch labels. A YES proof has exactly four equal Schmidt coefficients. On NO inputs the rank and largest singular value bounds leave at most one large contribution for any flat rank, giving soundness at most 4489/16384. The simulation relativizes, so the classical oracle separation of Grewal, Mutreja and Tomer applies.

## Reproduction

Run `python3 -B verify.py`. It checks the exact error constants at all rank-interval endpoints for three finite schedules and tests the small routing map. The proof covers arbitrary lengths and input messages.

The unrelativized reverse inclusion remains open. It would imply QMA = QMA(2). No rank promise or efficient flatness test is assumed.

## Sources

[Della Schiava & Mataraarachchi](https://arxiv.org/abs/2609.39668), the question. [Harrow & Montanaro](https://arxiv.org/abs/1001.0017), Theorem 9(2) for amplification. [Grewal, Mutreja & Tomer](https://arxiv.org/abs/2610.06760), classical oracle separation.
