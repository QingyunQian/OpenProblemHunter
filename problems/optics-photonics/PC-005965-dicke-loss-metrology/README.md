# PC-5965 · Dicke pulses with dephasing retain a certified interferometric gain after loss

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5965) · partial result

For two calibrated sources with bounded detunings, bounded positive independent dephasing and coupling magnitude errors of order 1/m (m=N/2), the lossless relative-phase QFI divided by N² tends to π²/24. With fixed transmission 0 < η < 1, the QFI is linear and the asymptotic lower gain relative to ηN is π²/[24(1−η)]. In particular this certifies a strict advantage for η > 1−π²/24.

The bound concerns the mixed optical state after tracing out the dephasing and loss environments. A uniform comparison of first-order kernels yields the overlap π²/12. An anticommutator observable then gives a lower bound that needs no many-photon purity assumption.

Full collection, matched clocks, and equal mode-independent loss are assumed. The leading lossy coefficient is bounded, not determined exactly. The proof leaves fixed-width magnitude disorder and the sharp gain boundary open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

The all-state search also returned [#9374](https://github.com/OpenRSI-Foundation/physics-commons/issues/9374), a proposal on storing a burst in temporal modes. I found no earlier solution to this metrology question under either problem identifier.

[Paulisch et al.](https://arxiv.org/abs/1805.00712), [Markovian sources](https://arxiv.org/abs/2504.05111), [temporal modes](https://arxiv.org/abs/2009.11687), [decoherence](https://arxiv.org/abs/2607.28034), [loss ceiling](https://arxiv.org/abs/1201.3940).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
