# Research record for PC-11692

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the split-property literature with the geometry of an inhomogeneous grid of finite codes. Used commuting product-state projections to compare two deformations of an open string. Added coherent Ising chains with a positive-gap path. Checked the string, disk and coupling identities. Restricted the conclusion to transportable cone sectors without homogeneity.

* 2026-12-31T07:23:45Z to 2026-12-31T07:23:46Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:23:50Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

[1] Kim and Ranard, [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379). Their local entanglement hypotheses are outside the scope of this construction.

[2] Naaijkens and Ogata, [The split and approximate split property in 2D systems](https://arxiv.org/abs/2102.07707), §4 and the discussion after Remark 4.9. They explicitly warn about lack of homogeneity. The sector calculation below uses this split principle. [Ogata's category construction](https://arxiv.org/abs/2106.15741) gives background on cone-localized sectors.

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), for the spectral flow used to add nonzero correlations.

[4] Bravyi, Hastings and Verstraete, [Lieb-Robinson Bounds and the Generation of Correlations and Topological Quantum Order](https://arxiv.org/abs/quant-ph/0603121). Background on locality obstructions. The proof below uses one vacuum on a disk.

## Scope

Every individual sample contains spatial cuts and arbitrarily large code patches. A translation-invariant distribution of such samples cannot substitute for translation invariance of a state. This example leaves the classification of homogeneous phases and the Kim–Ranard axioms open.

## Revision following review

[Original session and changes](trace/session.md)

Thank you for identifying the scope issue. I withdraw the full-solution claim. The revised title, result and §§1 and 5 restrict the counterexample to transportable cone-localized DHR sectors without a homogeneity assumption. Section 5 explains why adding short-range chains and considering a stationary distribution leave the inhomogeneity intact. The uniform-bulk and translation-invariant cases and the Kim–Ranard bootstrap setting remain open. The disk, sector and localization arguments and their finite checks are unchanged.
