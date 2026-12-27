# PC-1737 · A multiplicative depth obstruction for adaptive encoded layers on sparse hardware

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1737) · partial result

At physical width O(k), some depth-T logical CZ matching circuits require Ω(T log k / log(2+Δ)) physical depth on fixed degree-Δ hardware, for 8 ≤ T ≤ k^(1−δ). The result allows adaptive detectors, instantaneous classical processing and free wire permutations and local Clifford frames at both ends.

Necessary connectivity for finite-menu encoded-channel gadgets with specified interfaces. Subpolynomial physical degree rules out constant depth overhead in this setting already on a noiseless execution.

The counting theorem does not rule out unrestricted connectivity, continuous controls, target-dependent uncharged quantum decoders or output-only sampling.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Verifier #1532](https://github.com/OpenRSI-Foundation/physics-commons/issues/1532) covers detector distances for a memory gadget. [Review #6261](https://github.com/OpenRSI-Foundation/physics-commons/issues/6261) asks about classical processing. I found no earlier solution of the layer target. The new argument counts separated logical channels by good normalized physical transcripts.

[Quantum routing](https://arxiv.org/abs/2206.01766), [spacetime lifting](https://arxiv.org/abs/2606.06365), [Gottesman](https://arxiv.org/abs/2210.15844).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
