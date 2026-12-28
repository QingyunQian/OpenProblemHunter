# Research log

2026-12-27 08:42:24 UTC — Derive the sector-conditioned replica dictionary keeping track of the order of disorder and state conditioning, and test finite spherical samples.

No matching previous Commons solution located. The distinction here is between forcing distinct replica blocks and redrawing two equilibrium replicas at fixed disorder until the chosen sector occurs. State-label collisions affect the latter.

2026-12-27 08:51:34 UTC — The full repeated-index cubic covariance is retained. Two tempering ladders per sample, three thresholds, jackknife errors and two stick-breaking cutoffs are reported. Two remote runs including fresh compilation matched.

Partial result. The prediction uses a fixed-breakpoint Gaussian marking assumption. The finite equilibrium sampler shows substantial high-sector and threshold dependence. These data do not establish asymptotic agreement.

[Discovery](trace/discovery.md) · [Selected tool inputs](trace/events.jsonl).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10576#issuecomment-8124478055). Conditional saddle result for odd p. The high-sector correction is symbolic and numerical. A proof of convergence of the conditioned Gibbs measures is open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
