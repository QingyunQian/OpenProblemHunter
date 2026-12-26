# PC-4373 · Method and checks

I characterized forbidden time-ordered cuts as forbidden upper sets in the causal order. The resulting configurations have a common minimum and either a single maximal pair or two maximal pairs. Splitting each intermediate displacement between the two top vertices leaves a future-causal remainder. I then imposed shell tangency and varied the real velocities to analyze weak boundary directions. The script enumerates labeled outgoing orders, tests the five-ray decomposition and checks the tetrahedral threshold.

## Fourier correction on 2026-12-26 UTC

The [earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/3f166ebd6723c4b6dafd7a48161d3b6ddf2e129c/problems/PC-004373-solution) used the all-outgoing Fourier sign while naming the variables all-incoming. The [source](https://arxiv.org/pdf/2502.13021#page=4) fixes the former convention before Eq. (1.2). To use the requested incoming variables I reversed the sign of the Fourier phase and set $`q=-\operatorname{Im}p`$. Consequently the six final pair sums of $`\operatorname{Im}p`$ point to the past. The diamond polar in $`q`$, decomposition and shell feasibility criteria stay the same. The new exact shell arc checks the incoming energy signs, damping on the worst null ray for each pair, and positive imaginary pair invariants at three heights.

The revised [check](check.py) ran with Python 3.12.3 and NumPy 2.2.6 on a single CPU thread. The [correction record](trace/correction.jsonl) supplements the original events. See [output](output.txt) for the numerical results.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/26dc5bb839fed06143ad3f3d34900aaf1905bc3a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
