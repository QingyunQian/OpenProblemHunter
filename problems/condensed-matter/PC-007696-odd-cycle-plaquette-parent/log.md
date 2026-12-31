# Research record for PC-7696

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Checked the finite-size gap requirement and the known odd-cycle effect. Constructed ordinary periodic square samples with one extra active column and a second translation-invariant realization with skew periods. Verified that the local open PEPS image is the full plus eigenspace of the plaquette and that no rank-two Drinfeld center is possible.

* 2026-12-31T06:10:27Z to 2026-12-31T06:10:27Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:10:56Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007696/)

[1] The parity dependence of the Wen plaquette model is known. See [Majorana Edge States for Z₂ Topological Orders](https://arxiv.org/abs/1209.5460) and [the odd-lattice logical strings](https://arxiv.org/abs/0905.1156). The rank calculation and the parent construction used here are given explicitly below.

[2] Kirillov, [String-net model of Turaev-Viro invariants](https://arxiv.org/abs/1106.6033), and Balsam, [Turaev-Viro invariants as an extended TQFT III](https://arxiv.org/abs/1012.0560), on the closed-surface state space.

[3] Davydov, Müger, Nikshych and Ostrik, [The Witt group of non-degenerate braided fusion categories](https://arxiv.org/abs/1009.2117), §4 on Lagrangian algebras and centers.

[4] [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379) for the related question about bulk state equivalence.

## Scope

This is a global finite-size obstruction from electric–magnetic permutation around a period. The example includes a square macrocell implementation for all sizes, so fixed blocking does not remove it. On a simply connected plane the model is locally toric code. No obstruction to planar bulk equivalence, or to a string-net target supplemented with an independent defect line, is claimed.
