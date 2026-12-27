# PC-1941 · Sharp finite-thickness bounds for stratified dielectrics with a regular zero-loss limit

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1941) · partial result

At normal incidence on a vacuum-clad nonmagnetic slab of dimensionless thickness L, optimize over all measurable real permittivities between 1 and N². At most $1+\lfloor NL/\pi\rfloor$ scalar monotone inversions give the exact optimal lossless transmission attenuation and power reflectance, attained by binary layers. The optimal log attenuation has a low-loss error bound linear to leading order in $N^2\int\mathrm{Im}\,\epsilon$, with no exponential thickness factor.

This constructs sharp local phase constraints and a dual attaining design for slabs with arbitrary electrical thickness and contrast. The computational procedure has no inverse-loss factor.

It does not cover transverse patterning or optimize reflection exactly at positive absorption. The perturbative estimate uses integrated loss, which can grow with thickness at fixed absorption per unit length.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Electromagnetic limits](https://arxiv.org/abs/2109.05667), [bounds in inverse design](https://arxiv.org/abs/2504.10469), [Prokopovich et al. on decrement per period](https://www.jpier.org/ac_api/download.php?id=08031221) and [prior work on mirrors with slight absorption](https://opg.optica.org/josa/abstract.cfm?uri=josa-70-5-523).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
