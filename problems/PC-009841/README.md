# PC-9841 · Polynomial classical sampling of lossless threshold Gaussian boson sampling at full filling

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9841) · negative result

For k=m and every fixed positive squeezing, I obtain a classical polynomial-time sampler of the complete click law at any fixed TV tolerance and fixed exceptional Haar fraction. The proof also covers a positive-width interval of fillings below one when sinh²(r)<1.

This refutes the conjecture at its full-filling endpoint and on the stated additional interval. The algorithm conditions on total photon number. Haar angular weights have a sector-uniform polynomial bound at full filling. A separate trace estimate proves exponential suppression after threshold projection with no physical loss.

The degree and polynomial exponent may be large and depend on the fixed tolerances and squeezing. The proof does not establish a practical runtime, an inverse-polynomial-accuracy bound or an answer at every lower filling. See algorithm.md and filling.md in the materials.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Angrisani and Mhiri, harmonic framework for thermal loss, Appendices B and G](https://arxiv.org/pdf/2611.08444), [threshold and parity BosonSampling, abstract](https://arxiv.org/abs/2608.24008), [threshold GBS](https://arxiv.org/abs/1807.01639).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

## Revision

[Radial norm correction and exact reduced-purity tests](correction.md) · [Python 3 program](gbstest.py). The first version remains available in the commit history. The recorded manuscript inputs in the trace reflect their versions at the time of writing.
