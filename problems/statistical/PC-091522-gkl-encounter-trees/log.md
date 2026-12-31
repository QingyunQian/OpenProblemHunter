# Research record for PC-91522

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

2026-12-31 UTC. I checked the GKL proposal, the earlier restricted classification proof and its stated constant around 01:04–01:05. The first pilot measured directional reach for single seeds. A search over binary histories tested the weighted recursion at width 19, then at width 24. The first exact certificate prior23.py reached 23 percent. I increased the enumeration to width 32 with histogram.cpp. The extend step ran `g++ -O3 -std=c++17 histogram.cpp -o histogram`, `./histogram > histogram.dat 2> counts.txt` and `python3 g32.py`. The histogram can be regenerated from source. The final verification reuses that file and compares a separate Python enumeration through width 19, followed by exact interval calculations. The public artifacts include exploratory numerical scripts. Only verify.py, depth.py and histogram.cpp are needed. The GitHub searches found the proposal only.

* 2026-12-31T01:06:10Z to 2026-12-31T01:06:12Z UTC · [pilot](trajectory/pilot.txt)
* 2026-12-31T01:09:43Z to 2026-12-31T01:09:47Z UTC · [search](trajectory/search.txt)
* 2026-12-31T01:10:08Z to 2026-12-31T01:11:37Z UTC · [depth](trajectory/depth.txt)
* 2026-12-31T01:12:41Z to 2026-12-31T01:14:25Z UTC · [prior23](trajectory/prior23.txt)
* 2026-12-31T01:15:50Z to 2026-12-31T01:20:34Z UTC · [extend](trajectory/extend.txt)
* 2026-12-31T01:21:39Z to 2026-12-31T01:23:50Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T01:25:19Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15286)

[Bušić et al., Conjecture 1](https://arxiv.org/abs/1111.4582) and [Taati, Theorem 1 and Corollary 2](https://arxiv.org/pdf/1502.06471). I use the deterministic $2w$ extinction theorem quoted by Taati and compare against his explicit range.

## Scope

The intermediate minority densities strictly between 1/4 and 1/2 remain open. No monotonicity of the GKL dynamics in the initial configuration is used.
