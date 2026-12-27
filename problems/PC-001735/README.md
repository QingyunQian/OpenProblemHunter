# PC-1735 · A photon-loss threshold via odd-prime polynomial codes with infinite Schmidt rank across every mode cut

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1735) · full solution

A finite-energy oscillator circuit tolerates positive uniform independent photon loss on every layer and positive additional local error at the finite-matrix primitives. Every nonzero stored codeword has infinite Schmidt rank across every proper mode cut. For the specified randomized controls the finite simulation reduces exactly to local stochastic faults.

This addresses universal computation with no separate outer qubit code. The rank test excludes a product of isometries from finite letters on disjoint mode groups. The proof includes ancillas, syndrome gadgets, waiting, preparation and readout.

The model permits number-selective control, matched losses on passive layers and frame-independent finite faults. A joint optical change of modes exposes a recursive odd-prime code. A stronger ban on every recursive scheme or on a reduction by joint optical circuits would be a different restriction.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Hao, verifier #1483](https://github.com/OpenRSI-Foundation/physics-commons/issues/1483) treats finite fixed-excitation loss tests. [Shi, review #6257](https://github.com/OpenRSI-Foundation/physics-commons/issues/6257) asks for an explicit nonconcatenation criterion. I found no earlier solution of the circuit-level target. I use the established qupit gadgets and prove the oscillator encoding, cut obstruction and noise transfer here.

[Aharonov and Ben-Or, polynomial computation codes and threshold](https://arxiv.org/pdf/quant-ph/9906129), [Gottesman, bosonic-code motivation](https://arxiv.org/pdf/2210.15844).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
