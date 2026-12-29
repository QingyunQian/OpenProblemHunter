# Work log and references

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1806) and [official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155) ask about one arbitrary weight-four stabilizer generating list. The result here proves a CSS case and a cluster estimate. All calculations used Python 3.12.3 on a remote CPU.

## Development on 29 December 2026 (UTC)

* The [previous result](https://github.com/OpenRSI-Foundation/physics-commons/issues/12259) imposed linearity of both support families. The old [repetition analysis](https://github.com/QingyunQian/OpenProblemHunter/blob/a0b77e9fb309fa9f0e68a913b75495da4158f2d5/problems/quantum-information/PC-090155-linear/windows.md) used Z linearity for the intersection of consecutive path rows and for the uniqueness of partners on a third row. These are separate issues. Short dependencies handle the first, and shortening at a connected family of incident rows handles the second. The revised argument also rules out long intervals carrying repeated labels by a fourth-slot equation on the neighboring extras.
* The [three-path projection](https://github.com/QingyunQian/OpenProblemHunter/blob/a0b77e9fb309fa9f0e68a913b75495da4158f2d5/problems/quantum-information/PC-090155-linear/cliques.md) applies with just the derived local intersection rules. Restoring the discarded K labels produces singleton columns. A breadth-first tree argument localizes the remaining marked components around clusters of defects. The last estimate is [Zhang and Cui, Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) from [#2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425).
* Two finite cyclic examples separate linearity on the two sides at small distance. The local test then checks connectivity in all four arrangements of three path labels in the proof. The connected family extends the separation to growing distance by attaching rank-three Z summands to a planar patch. No exhaustive distance search is used for that family. Disjoint representatives give the lower bound.
* A test run with isolated Python mode could not import the sibling file. The family command uses -EB. An initial support comparison retained mutable references to X rows that were enlarged at later steps. Copying each pair when recording its Z summand corrected the comparison. The final runs passed, including an identical rerun of the first diagnostics.

The [selected dated records](trace/README.md) give a partial account. The proof is analytical. The scripts and outputs provide independent checks on selected claims and no external verifier verdict.
