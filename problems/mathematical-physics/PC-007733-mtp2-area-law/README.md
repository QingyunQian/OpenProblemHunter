# PC-7733 · Strict all-cut area law for attractive amplitudes, including gapped ferromagnetic Ising models

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7733) · partial result

For nonnegative wave functions whose Born law is multivariate totally positive of order two (MTP₂), exponential decay of ordinary two-site covariances implies a strict von Neumann area law on every subset of a rectangular box. This includes uniformly gapped ferromagnetic transverse-field Ising models with arbitrary longitudinal fields and a unique ground state.

In three dimensions the constant has the requested dependence on q, R, J and Δ under the stated amplitude hypothesis. Conditional rotations ordered by distance charge entropy to the average conditional covariance of one pair. This avoids a logarithmic penalty in the cut size, including for disconnected cuts.

MTP₂ refers to the FKG lattice inequality in a product basis. Nonnegative amplitudes alone are insufficient for this argument. Neither general sign structures nor arbitrary gapped Hamiltonians are covered.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Aizenman and Warzel, remarks after (4.17)](https://doi.org/10.1007/s00220-025-05324-3), [Fallat et al.](https://arxiv.org/abs/1510.01290), [Winter, Lemma 2](https://arxiv.org/pdf/1507.07775), [Nachtergaele and Sims](https://arxiv.org/abs/math-ph/0506030).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
