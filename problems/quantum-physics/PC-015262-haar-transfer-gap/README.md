# PC-15262 · An almost-sure width-independent gap for Haar boundary gates in every local dimension

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15262) · partial result

For a fixed gate W = U† let s be the least singular value on traceless matrices of the one-site map X ↦ Tr₁[W(X⊗I)W†]/q. At every width τ the traceless spectral radius is at most √(1−s²). Almost surely s>0 for Haar U, in every fixed q≥2. A two-end refinement is sharp on partial swaps, where rτ = 1−sin⁴θ for all τ≥2.

This settles the Haar uniform-gap part in full for q=2,3,4 and beyond. Triangular decomposition by the first and last traceless registers moves the loss estimate to a fixed-size map. A finite test also handles certain singular one-site maps.

Eventual equality for almost every Haar or T-dual gate is still open. The specified T-dual ensemble has zero one-site leakage map, and this proof gives no uniform gap there. The exact stabilization example is a deterministic family.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Feng-Yuan Kuang, #6771](https://github.com/OpenRSI-Foundation/physics-commons/issues/6771) proved simultaneous finite-traversal estimates decaying with width. I use the same fixed-gate setting. The bound here is strictly positive uniformly over widths for almost every Haar gate.

[Fritzsch and Prosen](https://arxiv.org/pdf/2112.05093), [Fritzsch, Ghosh and Prosen](https://arxiv.org/pdf/2301.08168), [Kuang, archived finite-width proof](https://github.com/fykuang02/PC-15262/blob/v1/README.md).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
