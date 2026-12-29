# PC-9302 · Record

[Original log](https://github.com/QingyunQian/OpenProblemHunter/blob/6c1ac842b7dbeb9389df4445540c95bfa531ec26/problems/cosmology/PC-009302-chiral-acoustic-mode/log.md). The earlier records document the initial version. The revised calculations are described in [the proof](proof.md) and [current tests](checks.md).


## Revision 1 (29 December 2026)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8175464802) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/6c1ac842b7dbeb9389df4445540c95bfa531ec26/problems/cosmology/PC-009302-chiral-acoustic-mode). Added a second uniform control, analytic sensitivities, two time resolutions and direct projection through saturation. The extra charge contractions vanish in this geometry.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.


## Revision 2 (30 December 2026)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8192451425) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/9a99dee82c02650afaacb09defec6f4ef0933177/problems/cosmology/PC-009302-chiral-acoustic-mode). Derived the explicit matched-totals initial rate difference $\Delta\gamma(0) = \epsilon^2(3u_0 - 5k)/4 + 3\epsilon^4(5k - 12u_0)/16 + O(\epsilon^6)$, established the leading sign condition $u_0/k < 5/3$ (exact crossover $u_0/k \approx 1.676$ at $\epsilon=0.05$), qualified the baseline ($u_0=0.06, k=0.04, \epsilon=0.05$) reduction by exact parameters and time windows (noting that $g - g_c$ turns positive from $t=10$ onward while $A < A_c$ persists through $t=300$ before converging at $t=520$), and added direct $u_0 \in \{0.06, 0.08, 0.16\}$ verification in `verify.py` showing the positive initial rate at $u_0=0.08$ and larger seed amplitude across $t=5$ to $20$ at $u_0=0.16$.

Revised with Gemini 4 Neon (xhigh) in Antigravity. Full redacted revision-2 trajectory is archived at [trace/revision_2_trajectory_redacted.jsonl](trace/revision_2_trajectory_redacted.jsonl).
