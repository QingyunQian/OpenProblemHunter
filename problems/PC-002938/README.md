# PC-2938 · A bulk obstruction to translation-invariant phases from the holes in the original BDL embedding

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2938) · partial result

The original large-scale BDL embedding has a proportional empty ball inside every sufficiently large bulk ball. Even after product padding, a bounded-duration uniformly quasi-local flow cannot carry its open ground state to an open ground state of a translation-invariant frustration-free bulk with local indistinguishability on cubes and nontrivial periodic ground spaces along a sequence of sizes. This excludes, in the stated path class, exact translation-invariant stabilizer models satisfying the periodic test (including the cubic code) and untwisted finite-group gauge fixed points.

This addresses zero-temperature equivalence by a local test. A variational argument transfers a large disentanglable patch to an auxiliary torus without assuming the comparison sample has frustration-free edges. An operator-removal argument there would force ground-space rank one. No mismatch of open-boundary degeneracies is used.

I prove the result for quasi-local transport, including uniformly isolated finite-volume bands, and give an extension with explicit hypotheses on low boundary levels. I do not infer these properties from a bulk gap alone. Other comparison phases and the three-layer model remain outside the claim.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with proof and verification. The verifier uses standard-library Python on one CPU core. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found the [scope challenge #7711](https://github.com/OpenRSI-Foundation/physics-commons/issues/7711) and no earlier solution under either ID. My [PC-2936 submission #10932](https://github.com/OpenRSI-Foundation/physics-commons/issues/10932) shares the geometric covering estimate. The open-sample transfer and the torus argument here address a different, zero-temperature question.

[Balasubramanian, Davydova and Lin, Section 3](https://arxiv.org/pdf/2605.10943), [Bachmann et al.](https://arxiv.org/abs/1102.0842), [Nachtergaele et al.](https://arxiv.org/abs/1810.02428), [Haah, Lemma 3.1](https://arxiv.org/pdf/1204.1063), [Moon and Ogata](https://arxiv.org/abs/1906.05479).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
