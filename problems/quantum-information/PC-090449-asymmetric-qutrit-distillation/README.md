# PC-90449 · Distilling asymmetric rank-five NPT states beyond invertibly symmetric support

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90449) · partial result

For two-qutrit states invariant under simultaneous diagonal sign flips, suppose the three pair blocks have rank one and their exchange coherences have strictly positive real cyclic product. Every NPT state in this class is distillable. A continuous asymmetric rank-five family is one-copy undistillable, has no invertible local symmetrization, and distills with at most 56 copies.

This rules out a rank-five family by balancing only one pair in a negative direction. The example at t = 6/5 also falls outside the unfiltered sufficient correlation test of Zeiss.

No lower or upper endpoint for the unrestricted minimum rank is changed here. The proof needs the pair conditions and makes no optimal copy-count claim. The 56-copy comparison at the symmetric point is due to Zeiss.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Titov, #4191](https://github.com/OpenRSI-Foundation/physics-commons/issues/4191) treats the symmetric example. I adapt the one-copy kernel minimization. [Zeiss](https://hexagonmath.org/pdf/2612.04883v1) supplies the amplification approach and later symmetric-case results. [#10786](https://github.com/OpenRSI-Foundation/physics-commons/issues/10786) flags a birank issue in a different construction. My proof does not use that assignment. The asymmetric family and single-pair balance are the contributions here.

[Chen and Đoković](https://arxiv.org/abs/1602.04416), [Song et al.](https://arxiv.org/abs/2509.21258), [Lei et al.](https://arxiv.org/abs/2608.03710), [Zeiss, Theorem 1 and Appendix H](https://hexagonmath.org/pdf/2612.04883v1).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
