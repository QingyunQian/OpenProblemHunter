# Work log for PC-3422

I checked the width issue and split classical delivery from upstream quantum work. An output need not depend on the highest-degree character of its entire wiring set. I used an inclusion-maximal nonzero character instead, then did the conditional test on disjoint inputs and on sunflower petals. A parity decoder provides a separate scale check.

* With one wire and identity readout the statistic is $sY$, whose mean is $p$ even for a deterministic input. A constant Boolean function instead has empty witness and mean one.
* For three-input majority, $(x+y+z-xyz)/2$, the triple character yields $p^3/2$. Adding an ignored fourth coordinate kills the full-set coefficient. The maximal-set witness survives.
* At completely shared input sets the sunflower can have empty petals. Guessing the core is legitimate even when every output depends on it, since the null test only union-bounds over predetermined candidate decoders.
* The attack is averaged only to exhibit a bad fixed pattern of replacement values. Averaging first and discarding the signs could leave uniform output exactly unchanged.
* Equation (2) implies $k\le8a^{-2r}\log((1+2^b)/(1-\epsilon))$. This gives the stated direction of the incidence bound.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10731#issuecomment-8137637825). Terminal readout with fixed wiring and no feedback. The logarithmic depth corollary also charges at most O(W) deliveries per tick.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
