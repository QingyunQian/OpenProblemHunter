# Research record for PC-6448

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Read PC-6448 and the challenge title on changes beyond a least surface. Consulted the inner-mass bounds and the corner Penrose proof. Set the lapse by the linearized mean-curvature equation on each collar and used a prescribed area form to close the outer collar at a round metric. Checked cancellation for independent spherical modes.

* 2026-12-31T08:33:09Z to 2026-12-31T08:33:09Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:33:29Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006448/)

S. McCormick, [Bartnik mass survey](https://arxiv.org/pdf/2401.05128), Section 7.1, especially Theorem 7.1. S. McCormick and P. Miao, [On a Penrose-like inequality in dimensions less than eight](https://arxiv.org/pdf/1701.04805), Proposition 3.1 and Appendix A, for the corner inequality and the inner collar method. [Fill-ins with scalar curvature lower bounds and applications to positive mass theorems](https://link.springer.com/article/10.1007/s10455-024-09956-x) treats the hyperbolic setting. Here the lapse is chosen by an elliptic inverse and an exterior collar cancels its auxiliary constant-curvature endpoint contribution.

[Earlier statement challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/3501) distinguishes the geometry on the near and far sides of a least separator. The bounds here concern areas on the near side.

## Scope

The proof uses the corner version of the flat Riemannian Penrose inequality. It imposes no staticity assumption beyond a least separator. The exterior constructed for the bound is auxiliary and does not replace the exterior in the question.
