# PC-16113 · Exact support compression and a stable spectral test for absolute full separability

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16113) · partial result

Let $m$ be the product of all local dimensions except the largest and let $r$ count entries outside the most frequent eigenvalue. I compress the full separability test on the global unitary orbit to at most $m^2 r$ eigenvalues when $r>0$, preserving the entire signed white-noise margin. This gives a fixed-parameter algorithm for the explicit list and a gap test for spectra with bounded scaled purity excess, even without degeneracy.

The largest party can grow without bound. A single local support of dimension at most mr contains all exceptional eigenvectors on that side. The stability estimate for the margin uses a trace-norm bound for full-separability witnesses independent of the largest dimension.

These are parameterized and promise results. The unrestricted hardness conjecture remains open and the dependence on the parameters may be very large.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0302102), [Johnston](https://arxiv.org/abs/1309.2006), [semialgebraic descriptions](https://arxiv.org/abs/2608.03390), [real quantifier elimination](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
