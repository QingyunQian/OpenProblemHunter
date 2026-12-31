# Research record for PC-91585

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I read the statement and the two hierarchical-model sources. The finite-generation coupling survives at dimension two. The missing input to the large-mean argument is a proof that the mean eventually grows. I used monotonicity to start from the smallest even count and tried a downward-rounded table on 33 states. It certified entry into a range where an exact covariance identity improves the variance estimate. I then checked all transition inequalities with rational arithmetic.

* 2026-12-31T08:59:46Z to 2026-12-31T08:59:50Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T09:00:25Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763)

R. Lefevere and H. Tasaki, [Hierarchical Lorentz Mirror Model](https://arxiv.org/abs/2602.07988), for the recursion, conditional moments and prediction. R. Lefevere and I. Madrid, [Large deviations for the hierarchical Lorentz mirror model](https://arxiv.org/abs/2612.17868v1), especially Theorem 4.5, the marginal-dimension discussion and §7. I use their size-biased coupling and the large-mean contraction from §7. The new step is an explicit entry and invariant region for the marginal case, where geometric growth is unavailable.

## Scope

This is a computer-assisted proof for the stated hierarchical recursion. Its only finite bootstrap from small conductance uses a 33-state rational lower comparison with all discarded mass sent to zero. No simulation or Gaussian closure enters the result. It does not address the nonhierarchical lattice.
