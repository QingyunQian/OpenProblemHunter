# Research record for PC-91532

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

Reviewed the problem's averaging and centering conventions, the conditional coverage estimate in Cutoff for activated random walk, the section on remixing in the stationary ARW paper, and the pinned signed sampler and box bounds. Compared prior PC-13976. The outline run records the proposed route through arbitrary centering, short suffixes and cut slopes. Checked the one-sided and uniform integrability arguments with general powers and used deterministic boxes at random cuts. Implemented the auxiliary checks before preparing the manuscript. The limiting argument is in the proof.

* 2026-12-31T03:19:07Z to 2026-12-31T03:19:07Z UTC · [outline](trajectory/outline.txt)
* 2026-12-31T03:20:36Z to 2026-12-31T03:20:42Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T03:28:59Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091532/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15308)

[H] [Sublinear number variance for stationary activated random walk on the line](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex), §§1, 3–5. [Repository verification notes](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/VERIFIED.md). The proof here uses the written estimates, with their roles specified, and does not claim a formal check of this argument.

[J] [Johnson, Junge and Meisel](https://arxiv.org/pdf/2609.31843), Conjecture 1.4 and §5. [C] [Hoffman, Johnson, Junge and Meisel](https://arxiv.org/pdf/2501.17938), Theorem 1.2.

[P] [PC-13976 #10454, stationary intervals and tents](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/intervals.md). [PC-91532 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15308).

## Scope

The proof uses finite-scale estimates of the pinned ARW-Critical manuscript cited in the proposal. The new converse removes the loss from conditioning the sampler on all left arrows. No value for the common exponent or equality with an avalanche exponent is assumed or claimed.
