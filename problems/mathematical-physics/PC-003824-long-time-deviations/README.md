# PC-3824 · Exact long-time deviation costs for reverse and forward Boltzmann histories

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3824) · partial result

For each fixed time horizon, on the torus and with bounded initial log tilt from a Maxwellian, I give a closed-set upper bound using the largest relative entropy attained along a path minus the initial tilt. I prove matching microscopic local upper and lower exponents with the kinetic action on its entire regular equality class. This class is exactly reverse Boltzmann motion followed by forward relaxation with an arbitrary switch time. It includes positive dynamical costs.

This addresses long Boltzmann–Grad intervals, including paths whose most unlikely profile occurs at an interior time. Changing the grand-canonical law at that time makes both branches typical under the reversible hard-sphere flow.

This does not give the full path principle when the action exceeds the entropy bound, or treat nonperiodic space, unbounded initial log tilt or simultaneous hydrodynamic scaling.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Bodineau et al.](https://arxiv.org/abs/2008.10403), [Deng, Hani and Ma on the torus](https://arxiv.org/abs/2503.01800), [Bouchet on reversal](https://perso.ens-lyon.fr/freddy.bouchet/Publications/Large_Deviations_Boltzmann.pdf) and [Qi](https://arxiv.org/abs/2409.02805).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
