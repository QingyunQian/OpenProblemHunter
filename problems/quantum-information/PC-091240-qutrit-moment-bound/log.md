# Research log for PC-91240

## Public research excerpts

Starting from the proposed code, I used the centered three-dimensional characteristic polynomial to compare the average top root with a scalar cubic. The nonprojective case required a trace-defect estimate in the mixed moment. The script checks both endpoint margins and a rational path through noncommuting measurements. I next computed the full basis Hessian over the cubic field, including the zero modes. The last step uses polar decomposition to handle effects that are not rank one. The gap between the global upper bound and the local maximizer is reported explicitly.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The remaining gap to the achieved score is less than 0.001737. A distant better code is not excluded. This improves the general analytic bound in the proposal without claiming to outperform all numerical relaxations.


The corrected test sums d(e−2d/3) over 27 strings at each mixture. The two pair contributions cancel the corresponding variance. Retaining the one-site deficit in the mean cubic moment sharpens the necessary purity condition to U < 0.02091.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12085#issuecomment-8175694601) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/39f0b896010d512c3e518018e1ea7ae26c95206b/problems/quantum-information/PC-091240-qutrit-moment-bound). Following the reviewer, I retain both ordered pair squares and control the one-site remainder. Section 2 now proves the actual barrier estimate E[d(e−2d/3)] ≥ −20U/3. The 21 rational tests check this quantity, the variance decomposition and the stronger mean bound. The global score ceiling and separate Hessian calculation stand.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.
