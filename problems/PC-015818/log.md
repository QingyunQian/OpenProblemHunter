# Work log for PC-15818

27 December 2026, UTC+8. Times are approximate.

17:55–17:57 UTC. Compared the threshold definitions with prior histories. Replaced unrestricted random components by orthogonal pair labels to make the state identity exact. Used a gate net and a matching reflection test, then checked transport of the same family through a local evolution.

See the [research record](trace/README.md) and [independent checks of the main steps](checks.md).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9461#issuecomment-8109542115). For every pure state the cancelling construction works at every allowed appreciable multiplicity below the threshold, even under polynomial-time transport. Above it an explicit product-formula cost yields the lower bound t_b ≥ c Λ⁻¹(B/M)^(2a/(2a+1)) under the large-gap assumptions of Section 4.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
