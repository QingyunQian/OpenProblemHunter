# Research record for PC-8122

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I checked the original question and its multivalued example. I prescribed a linear order-four twist in local parameters, integrated to a chord length and expanded its square. Alternating one additional coordinate and using orthogonal norm corrections gave an exact realization. A finite rational pilot checked the signs and the second derivatives. The join uses two different length scales so that the constant offsets disappear in the curvature comparison. I then replaced the sample distance tests by a coefficient check.

* 2026-12-31T08:10:07Z to 2026-12-31T08:10:07Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:10:36Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008122/)

M. Bialy, A. Mironov and S. Tabachnikov, [Wire billiards, the first steps](https://arxiv.org/pdf/1905.13617), especially §8.2 and Example 2.8. Their open family in the multivalued case motivates checking the twist sign everywhere. The construction below uses a unique reflection. The distinction from the plane is also visible in A. Glutsyuk and Y. Kudryashov, [No planar billiard possesses an open set of quadrilateral trajectories](https://www.aimsciences.org/article/doi/10.3934/jmd.2012.6.287).

## Scope

This construction uses a genuinely higher-dimensional wire. It leaves planar Ivrii, the period-three question, and any restriction to globally analytic wires open. The global check of niceness includes arbitrarily short chords traversing the smooth joins.
