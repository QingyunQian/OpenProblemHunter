# Research record for PC-91573

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Examined prior finiteness and symmetric classification results. Ordering the vertices by diagonals leaves only two terms in each neighboring mass relation. Eliminating masses without division gives five shape tests. A preliminary subdivision identified two near-collision limits, leading to scale-independent determinant inequalities there. A final finer subdivision certified injectivity on each surviving rectangle enlarged to include reversed labels.

* 2026-12-31T09:07:34Z to 2026-12-31T09:08:04Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T09:08:23Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739)

Y. Deng and M. Hampton, [Equilateral Chains and Cyclic Central Configurations of the Planar 5-body Problem](https://arxiv.org/pdf/2112.06755), in particular the Laura–Andoyer equations and Conjecture 1. M. Álvarez-Ramírez, A. Gasull and J. Llibre, [On the equilateral pentagonal central configurations](https://arxiv.org/pdf/2204.03808), for the classification under a symmetry assumption. The argument here proves the symmetry and handles crossing cycles directly.

## Scope

This is a computer-assisted proof with a standalone integer verifier. Three small boxes survive global exclusion. The proof shows that reversing the labels sends any solution in one of them to another solution of two equations on an injectivity rectangle, which forces coincidence. No numerical approximation to an exact central configuration is assumed.
