# Research record for PC-91562

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the power formulation with the known squared counterexamples and maximum bounds. Used a null product vector to eliminate one pair of computational indices. The resulting discriminant becomes a squared determinant, allowing two convex roofs to be evaluated via a common auxiliary three-qubit pure state. Bounded the discarded terms explicitly when that slice is nonzero.

* 2026-12-31T09:18:58Z to 2026-12-31T09:18:58Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T09:19:19Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15717)

[1] Wootters, [Entanglement of Formation of an Arbitrary State of Two Qubits](https://arxiv.org/pdf/quant-ph/9709029), Eqs. (7)–(10) and the ensemble minimization argument.

[2] Coffman, Kundu and Wootters, [Distributed Entanglement](https://arxiv.org/pdf/quant-ph/9907047), Eqs. (20)–(24).

[3] Regula et al., [Strong monogamy conjecture for multiqubit entanglement](https://arxiv.org/pdf/1405.3989), and Regula, Osterloh and Adesso, [Strong monogamy inequalities for four qubits](https://arxiv.org/pdf/1604.03419), including the failure of the unrestricted squared inequality.

[4] Dong et al., [Maximum residual strong monogamy inequality for multiqubit entanglement](https://arxiv.org/pdf/2602.10668), for the comparison with averaging and maximum bounds.

## Scope

The stronger squared inequality fails for some unrestricted states. The kernel condition is testable from one pair and requires no permutation symmetry. The full-rank criterion uses only pure-state polynomials and Euclidean norms. Neither condition is asserted to be necessary.
