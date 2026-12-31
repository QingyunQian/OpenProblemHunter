# Research record for PC-870

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Checked the exact battery convention, prior robust bounds and the separately priced quasi-classical resource model. Eliminated the unitary and output bath via a block rank profile. Constructed a finite bath allocation with tapered use of the target dilation. Derived a weighted rank defect bound for extreme channels and checked a cooling example.

* 2026-12-31T07:18:28Z to 2026-12-31T07:18:32Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:19:04Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000870/)

[1] [Alexander, Gibbs-preserving covariant maps requiring large amounts of free energy](https://arxiv.org/abs/2612.02405), Eqs. (6)–(11) and Supplemental Material §II. The weighted Kraus expression for extreme channels with a zero-frequency mode, in the quasi-classical resource convention, and the large-work examples are previous results.

[2] Earlier PC-870 contributions [#440](https://github.com/OpenRSI-Foundation/physics-commons/issues/440) and [#457](https://github.com/OpenRSI-Foundation/physics-commons/issues/457) on the Werner–Holevo tensor family. See [#2177](https://github.com/OpenRSI-Foundation/physics-commons/issues/2177) on the work and dimension conventions.

[3] [The nonequilibrium cost of accurate information processing](https://doi.org/10.1038/s41467-022-34541-w), for the distinction between Gibbs-preserving and thermally implementable processing.

## Scope

Work is the infimal log rank ratio of a degenerate battery, with an exact decoupled final battery, finite baths of unbounded size and full diamond error on the implemented channel. Nontrivial Hamiltonians use the time-covariant branch of the question. These are variational equalities with no fixed extension dimension bound. Exact finite-bath work can differ from consumption of a separately supplied quasi-classical resource priced by formation work.
