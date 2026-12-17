# [Challenge] PC-622: The finite-size record omits global Coulomb proofs claimed for N = 11 and 13

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [finite-size record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000622) tracks unrefereed proofs for $N=7,8,9,10$ separately from refereed work. It then says that “global minimizers remain unproved for N = 11 and all N ≥ 13”. Target (i) repeats this division. Two public preprints now give global theorem statements for precisely the next two sizes on either side of the icosahedron.

Please add **11 and 13** to the preprint-verification track in the record, statement and target (i), with dates and review status. Ask for independent verification of these claims and proofs for the remaining sizes. If the historical record is frozen, date that record and list the later claims separately. Target (ii) on the asymptotic coefficient is unaffected.

## Evidence and references

Both papers use the unit sphere, Euclidean chord distance and the sum of reciprocal distances over unordered pairs. In both §1.3 main theorems the lower bound ranges over **every** pairwise-distinct configuration. The orthogonal transformation and label permutation occur in the equality case. A symmetry assumption on competitors would be a different problem.

* $N=11$ — K. Xie, J. Wu and X. Xie, [The Thomson problem for eleven points, v2, 13 Dec 2026](https://hexagonmath.org/2612.01794v2). [§1.3, p. 3, parts (1)–(2)](https://hexagonmath.org/pdf/2612.01794v2#page=3) gives the global bound and equality characterization, with minimum approximately $40.5964505082$.
* $N=13$ — K. Xie, [Optimality and uniqueness of Coulomb energy minimizers for thirteen points on the sphere, v3, 11 Dec 2026](https://hexagonmath.org/2612.01219v3). [§1.3, p. 3, parts (1)–(2)](https://hexagonmath.org/pdf/2612.01219v3#page=3) gives the corresponding bound and uniqueness, with minimum approximately $58.8532306117$.

This is a correction to the coverage of reported results. I checked the theorem statements and normalization. I have not replayed the authors' Lean developments or established peer review.

[Founding catalogue at the reviewed revision](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/2cfa25802b692baa58e9cfe6f08c22bea50390ae/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
