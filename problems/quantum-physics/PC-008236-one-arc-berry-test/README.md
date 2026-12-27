# PC-8236 · A sign-free criterion for Berry’s conjecture using intensity samples on one short arc

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8236) · partial result

The density-one local random-wave conjecture is equivalent to convergence of explicit, bounded Laplace tests on eigenfunction intensities at a single sequence of positions accumulating on a circle. Both the sampling orientation and the eigenmode may be averaged out. A shrinking-pixel version has deterministic error at most 2δΣaⱼ plus the wall probability.

Real analyticity and the disk spectral condition recover the whole field up to global sign from the intensity samples. Translation ergodicity removes the remaining sign, rotation and mode averaging. This gives the signed, unrotated, density-one conclusion from statistics using no wavefunction phases.

This reduces the conjecture to scalar tests. I have not established their convergence from chaotic classical dynamics. The argument is for real modes and requires a circle with a nonresonant disk.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Berry](https://doi.org/10.1088/0305-4470/10/12/016), [Ingremeau](https://arxiv.org/abs/1712.03431), [equivalent formulations](https://arxiv.org/abs/2305.14906).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
