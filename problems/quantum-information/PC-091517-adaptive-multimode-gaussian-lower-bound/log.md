# Research record for PC-91517

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

Checked the model and the energy question against Chen et al. and searched for later bounds. The outline records the use of latent positions to test orthogonal directions, followed by the leave-one-batch derivative. The preliminary calculation considered differentiating an inverse Gram weight. The fractional-moment calculation eliminates that step. The proof derives the full covariance identity and explains why the derivative never acts on an adaptive choice. The independent checks use exact arithmetic on small noncommuting examples. The first manuscript uses a budget of nB/64 for fixed error below one half. A further duplicate search found #15635. I read its mixed-state proof. The revision keeps the pure construction and strengthens the bound by grouping according to each batch's starting copy, and by bounding the Gram matrix of candidates on each terminal fiber. It also gives the wider range of n and E from the asymptotic argument.

* 2026-12-31T00:17:50Z to 2026-12-31T00:20:00Z UTC · [read](trajectory/read.txt)
* 2026-12-31T04:02:56Z to 2026-12-31T04:02:56Z UTC · [outline](trajectory/outline.txt)
* 2026-12-31T04:05:24Z to 2026-12-31T04:05:25Z UTC · [block](trajectory/block.txt)
* 2026-12-31T04:06:05Z to 2026-12-31T04:06:05Z UTC · [moment](trajectory/moment.txt)
* 2026-12-31T04:06:50Z to 2026-12-31T04:06:55Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T04:16:38Z to 2026-12-31T04:16:40Z UTC · [sharpen](trajectory/sharpen.txt)
* 2026-12-31T04:19:51Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091517/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15275)

[S. Chen, W. Gong, Q. Ye and Z. Zhang, The log log jam in Gaussian state tomography, arXiv:2607.12983v1](https://arxiv.org/pdf/2607.12983v1), §3 (many-mode question), §4 (covariance and joint seed conventions), §§5–6 (adaptive information control and the one-mode lower bound). The argument here uses the Gaussian measurement model and proves its own history estimates.

## Scope

This resolves the pure-input question left open in #15635. My proof controls two families of projections of the latent position samples, then pays for their random conditioning by a fractional moment. No Gaussian assumption on the estimate is needed. Optimality of the numerical coefficient is open.
