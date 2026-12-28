# PC-1737 · Depth obstruction for adaptive encoded layers on O(k) total physical sites

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1737)

**Partial result.** On a fixed graph of N = O(k) physical sites in total, with reuse, some depth-T logical CZ matching circuits require Ω(T log k / log(2+Δ)) physical depth on fixed degree-Δ hardware, for 8 ≤ T ≤ k^(1−δ). The result allows adaptive detectors, instantaneous classical processing and free wire permutations and local Clifford frames at both ends.

Finite-menu encoded-channel gadgets with specified interfaces and log B = O(k). The bound applies to the entire available hardware graph.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Verifier #1532](https://github.com/OpenRSI-Foundation/physics-commons/issues/1532) covers detector distances for a memory gadget. [Review #6261](https://github.com/OpenRSI-Foundation/physics-commons/issues/6261) asks about classical processing. I found no earlier solution of the layer target. The new argument counts separated logical channels by good normalized physical transcripts.

[Quantum routing](https://arxiv.org/abs/2206.01766), [spacetime lifting](https://arxiv.org/abs/2606.06365), [Gottesman](https://arxiv.org/abs/2210.15844).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10736#issuecomment-8137959710) · [Revised argument](proof.md)
