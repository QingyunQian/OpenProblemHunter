# Research record for PC-11692

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Checked the absence of a bulk homogeneity hypothesis against the split-property literature. Constructed a grid of finite planar codes cut by vertical and horizontal lines. Used a commuting pair of product-state projections to compare two deformations of an open string. Added a positive-gap path of finite coherent Ising chains to retain nonzero correlation length. Verified the string, disk and coupling identities.

* 2026-12-31T06:10:27Z to 2026-12-31T06:10:28Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:10:54Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

[1] Kim and Ranard, [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379). Their hypotheses impose local entanglement conditions absent from the question about general gapped states.

[2] Naaijkens and Ogata, [The split and approximate split property in 2D systems](https://arxiv.org/abs/2102.07707), §4 and the discussion after Remark 4.9. They explicitly warn about lack of homogeneity. The sector calculation below uses this split principle. [Ogata's category construction](https://arxiv.org/abs/2106.15741) gives background on cone-localized sectors.

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), for the spectral flow used to add nonzero correlations.

[4] Bravyi, Hastings and Verstraete, [Lieb-Robinson Bounds and the Generation of Correlations and Topological Quantum Order](https://arxiv.org/abs/quant-ph/0603121). Background on locality obstructions. The proof below uses one vacuum on a disk.

## Scope

This uses the absence of a homogeneity hypothesis. The example can be sampled from a translation-ergodic distribution of local interactions, but an individual realization has no translation symmetry. It does not disprove classification subject to uniform local anyon data or the Kim–Ranard bootstrap hypotheses.
