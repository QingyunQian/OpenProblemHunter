# PC-14984 · Research log

I checked the source question on separating properties, then the precise version of the flow shadowing theorem for discontinuous pseudotrajectories. A failed reachability search on one grid alone would not certify a hidden attractor. I used reachability with arbitrary small steps of error to construct a strict separator, and added the unstable-chart search to certify the opposite alternative even when no shadowing bound is given. The example checks flux signs and stability by exact rational arithmetic.

[Verification code](check.py) · [Output](output.txt) · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/77ffc6fa139d125d71e3e07259803b351093d6a1/data) · [Dated research events](trace/activity.jsonl)

The accompanying record covers this problem within a shared Codex session. Timestamps are in UTC and the manifest lists omissions.

## Revision

I withdrew the attribution of the preimage seeds to the separator. I added a block-free criterion in an explicit class with unstable equilibria. One-turn sign and derivative certificates on repelling cycles provide a nonempty seed interval before locating the attracting orbit, as illustrated by an angularly varying field. I identified the overlap with robust converse barrier results and separated the additional complementary search from the barrier construction.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9809#issuecomment-8118810785). The question of finding seeds with neither boundary reconstruction nor a supplied block remains open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
