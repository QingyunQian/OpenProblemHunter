# Research record for PC-91242

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Read the proposal and all three recorded results. Replaced index weights in the first-hit identities by distance measures. Derived a stopped inspection estimate, compared two roots through relative entropy, and closed a contraction in the interval norm. Independently enumerated all 55,986 marked prefixes through degree six for a tie-free test model.

* 2026-12-31T06:15:59Z to 2026-12-31T06:16:00Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:16:22Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091242/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094)

[Junge and Lyu, The phase structure of asymmetric ballistic annihilation](https://arxiv.org/abs/1811.08378), question following Theorem 1. I use [Zhang and Cui, §§3–10](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md) for the first-hit decomposition, root criterion and existence.

[Submission #11994](https://github.com/DavetheSlayer/physics-commons-solutions/blob/6444be8bc84db43e5708ec0b30a0df5c2634df1f/pc-91242/proof.md) derives the two-root secant strategy and proves regimes for specific spacing classes. [Submission #12508](https://github.com/yuema137/physics-commons-tasks/blob/df6ac9daa30f8535850b071cf3f4adbfbfb98390/results/pc-091242-arrival-scale/arrival-scale.md) handles general atomless laws with minority fraction at most $1/200$ for $v\ge1$ and $v^2/20000$ for smaller speeds, and reflections. [Submission #13769](https://github.com/fykuang02/open-problem/blob/7ff66295e563633973161780f33f203cac5ab081/problems/PC-91242/README.md) gives $\min(1,v)^{3/4}/300$, or $1/100$ if $v\ge2/3$, and reflections.

## Scope

This is a partial answer. It leaves intermediate type ratios outside the theorem. The improvement over earlier gap-independent results consists of a fixed bias window valid simultaneously for all speed ratios and a larger window even at comparable speeds.
