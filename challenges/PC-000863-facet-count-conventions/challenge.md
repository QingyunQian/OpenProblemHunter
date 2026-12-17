# [Challenge] PC-863: Specify whether the (2,2,4,4) list counts all 34 orbits or only 10 non-lifted classes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000863) describes facet classes as “up to relabelling of parties, settings and outcomes and up to liftings from smaller scenarios”. Its checking scope asks for **34 classes under relabelling** for the full $(2,2,4,4)$ scenario. These instructions allow two different deliverables. A contributor listing only genuinely new classes after discarding liftings would supply 10 representatives. The fixed-scenario count of 34 includes 24 classes of liftings.

Please define the full list as one representative per orbit of the relabelling group at the given settings and outcomes, **including liftings**. Allow reporting non-lifted classes separately. If a compressed list of generators is intended, require an explicit reconstruction and coverage proof for the full list. Move $(2,2,4,4)$ from the examples with no known list to the independent replay/formalization target already in “Still open”.

## Evidence and references

* The card's own reference, J. Jesus and E. Zambrini Cruzeiro, [Phys. Rev. A 108, 052220 (2023), arXiv v3 dated 12 July 2023](https://arxiv.org/abs/2212.03212), [p. 5, subsection F, (2,2,4,4)](https://arxiv.org/pdf/2212.03212#page=5), gives 34 classes, 11,665,992 facets and 10 non-lifted classes in the same paragraph. The paper reports a possibly complete list. The distinction in counts already holds for that list, independently of a completeness proof.
* The relabelling group is invertible at fixed scenario size. A lifting starts in a smaller scenario. Permuting labels can move a lifted facet to another lift, but cannot turn a lift into a non-lift. Thus retaining one representative per fixed-size orbit and dropping all lifts are different operations.
* [Community report #520](https://github.com/OpenRSI-Foundation/physics-commons/issues/520) explicitly counts all 34 relabelling orbits. [The 12 Dec 2026 decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/520#issuecomment-7644714058) records AI-checked acceptance. The catalogue itself reserves independent replay. This request concerns the specification of the output and makes no claim of a fresh replay or a checker failure.

[Founding catalogue at the reviewed revision](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/2cfa25802b692baa58e9cfe6f08c22bea50390ae/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
