# PC-2114 · Robust nonadditivity of the measured switch

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

[PC2114_Robust.pdf](PC2114_Robust.pdf) extends the [original measured-switch counterexample](https://github.com/QingyunQian/OpenProblemHunter/tree/0442970767c152b1b1368c793042eb8f30ddf994/problems/PC-002114-parallel-counterexample). It uses the same one-round model with mixed shared resources. The displayed channel ball is in half diamond distance. Its center is a mixture of the switch with 2% completely depolarizing noise. Exact one-copy cost is strictly above 0.53 ebit and a two-use protocol costs at most 0.9996 ebit everywhere within radius 1/2500. No uniqueness or optimality of the noise radius is claimed.

Run `python3 -BIS verify_robust.py` and compare [checks.txt](checks.txt). This checks the rational margins, the tetrahedral dual formula and the norm threshold. The converse is mathematical and the joint protocol is linked in the [source](PC2114_Robust.tex). The earlier matrix-unit checks cover the exact switch. There is no claim of a Lean certificate for a conjecture stated in the opposite direction.

[Selected activity log](log.md) · [Source queries and replay records](trace.jsonl). OpenAI Codex assisted with derivation, verification and drafting. Text and data CC BY 4.0. Original code Apache-2.0.