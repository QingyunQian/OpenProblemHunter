# PC-6938 · Exactly five phase elements for three bins and a triangle test for four

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6938) · partial result

For N=3 the minimum fixed alternating stack length is exactly five. A necessary and sufficient triangle test for DCDC gives an explicit target at Frobenius distance at least 1/4 from that image. One additional diagonal always makes the triangle test feasible, using a root of degree at most 16 when necessary.

This determines the exact minimum and supplies a synthesis algorithm in the three-bin case. A circulant modulus table characterizes DCD in dimension three. A cyclic shift of three triangle side lengths then rules out persistent failure of the four-mask test along a one-parameter path.

The result is exact for N=3. The general minimum, in particular the six-element question at N=4, remains open. The two fixed orientations are Fourier conjugates.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Fourier absorption](https://arxiv.org/abs/2510.19397), [near-optimal Fourier decompositions](https://arxiv.org/abs/2508.20010), [switching in two bases](https://arxiv.org/abs/2610.17826).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
