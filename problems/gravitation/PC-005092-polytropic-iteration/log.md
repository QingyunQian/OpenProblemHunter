# Research record for PC-5092

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Read PC-5092 and the Vlasov–Poisson mass-normalization paper. Checked the distinction from dynamical stability results. Scaling to fixed surface radius led to a weighted Dirichlet problem. Used its constrained second variation, removed the amplitude eigenvector by passing to a quotient, then continued the local iteration with the pressure term retained.

* 2026-12-31T08:30:17Z to 2026-12-31T08:30:17Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:30:39Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005092/)

[Steady states of the spherically symmetric Vlasov-Poisson system as fixed points of a mass-preserving algorithm](https://arxiv.org/abs/2412.01544), Sections 2–3 and Theorem 5.2, gives the Newtonian fixed-point approach. [Stability for the spherically symmetric Einstein-Vlasov system](https://arxiv.org/abs/1205.6198) treats a dynamical coercivity problem. The elliptic facts used below are proved within the radial class. The new application here is to contraction of a power of the relativistic, mass-normalized map.

## Scope

No damping or mixing of successive steps is required. In the norm used here nearby trials may have small density and pressure tails outside the equilibrium surface.
