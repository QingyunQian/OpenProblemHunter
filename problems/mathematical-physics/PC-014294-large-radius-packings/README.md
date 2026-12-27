# PC-14294 · Exponential decay of unrestricted large-disk packing density in random surface covers

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14294) · partial result

For every fixed closed orientable hyperbolic base the unrestricted optimal disk density in its random labeled covers satisfies limsup E P_r ≤ C r exp(−r/3) as the number of sheets tends to infinity, for all sufficiently large r. A quantitative tail estimate also gives convergence to zero along any r_n tending to infinity up to (3/8) log n.

This answers the conditional large-radius question for random covers even without assuming existence of fixed-radius limits. The packing may use full knowledge of the cover.

Fixed-radius convergence remains open. No conclusion is claimed for the Weil–Petersson ensemble or optimality of the decay exponent.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier PC-14294 solution. Related contributions by Denis Titov [#7415](https://github.com/OpenRSI-Foundation/physics-commons/issues/7415) and [#7416](https://github.com/OpenRSI-Foundation/physics-commons/issues/7416) study planar factors and horoballs. This result treats unrestricted optimal disks in finite random covers using a monodromy comparison.

[Bowen, Michelen and Perkins](https://arxiv.org/abs/2607.23873), Question 65. [Magee and Puder](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/asymptotic-statistics-of-random-covering-surfaces/08583B416D42EB765AFF03ABA26D95B5).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
