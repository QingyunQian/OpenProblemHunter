# PC-7697 · A uniform gap of at least 3/4 for the kagome interpolation at 0.99 ≤ θ ≤ 1

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7697) · partial result

On the corrected star-tilable tori the gap above the four-dimensional ground space is at least 3/4 for 99/100 ≤ θ ≤ 1, in the unit positive-projector convention. Neither the interval nor the gap bound shrinks with the periods.

The estimate uses a commuting lower comparison on the valid triangle sectors, a parity restriction on the star Gram operator and a two-penalty spectral inequality. It applies to the specified deformation of the dimer terms on the full physical space.

The theorem covers sufficiently large compatible periodic tori with ordinary local stars. Equal-amplitude dimer flips use normalized oriented singlets. The range below 0.99, including the RVB endpoint, remains open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[#4795](https://github.com/OpenRSI-Foundation/physics-commons/issues/4795) identified the star-penalty issue. I use the corrected I−Q term. I found no prior Commons solution with this interval bound.

[Schuch et al., Sec. V and Figs. 7–9](https://arxiv.org/pdf/1203.4816v3), [problem context](https://arxiv.org/abs/1709.07691), [locality optimization](https://arxiv.org/abs/2203.07443).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
