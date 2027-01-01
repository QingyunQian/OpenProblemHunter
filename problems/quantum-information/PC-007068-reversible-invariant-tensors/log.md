# Research record for PC-7068

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the unrestricted question with ball and classical-register subcases. Used compactness of the product orbit and its spanning property to obtain a closed group. Constructed a canonical list of invariant projections and degree strata, then derived scalar moment tests, the algebraic-generator decision procedure and a transitive-rotation threshold. Checked finite examples.

* 2026-12-31T07:10:04Z to 2026-12-31T07:10:05Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:10:26Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007068/)

[1] Masanes, Müller, Pérez-García and Augusiak, [Entanglement and the three-dimensionality of the Bloch ball](https://arxiv.org/abs/1111.4060). Al-Safi and Richens, [Reversibility and the structure of the local state space](https://arxiv.org/abs/1508.03491). See also [Richens, Selby and Al-Safi](https://arxiv.org/abs/1610.00682).

[2] Earlier Commons work on PC-7068 includes [#425](https://github.com/OpenRSI-Foundation/physics-commons/issues/425) on unequal Euclidean balls, [#10902](https://github.com/OpenRSI-Foundation/physics-commons/issues/10902) on the registered Lean target and [#613](https://github.com/OpenRSI-Foundation/physics-commons/issues/613) on a classical register with a complex quantum system. Those give sharper named-group results in their own regimes.

[3] Derksen, Jeandel and Koiran, [An algorithm for computing the Zariski closure of a matrix group](https://perso.ens-lyon.fr/pascal.koiran/Publis/qaag.elsevier.pdf). See also [On the Computation of the Zariski Closure of Finitely Generated Groups of Matrices](https://arxiv.org/abs/2106.01853). This input is used only in the finite-generator algorithm.

## Scope

This classification gives parameter spaces and reconstruction, including disconnected groups. It is not a finite table. Even fixed local dimensions allow unbounded tensor degrees. Arbitrary noneffective local sets and arbitrary dense subgroups are handled set-theoretically. The result uses the exact product-effect admissibility definition in the question. Stronger marginal requirements can be imposed as described.

## Revision · 2027-01-01 06:24:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15736#issuecomment-8249882059)

Added a direct no-interaction theorem for polygon–qubit pairs, including disconnected transformations. Specified the decision promises and proved the valid-marginal obstruction to the separate transitive construction.

A classification for full-effect polygon–qubit pairs containing all local qubit rotations, plus general tensor tests and a restricted noisy-ball threshold. Classification of arbitrary interacting triples remains open.
