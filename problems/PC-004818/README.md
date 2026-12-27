# PC-4818 · Inverse-depth energy soundness with local dressed tests beyond polynomial graph cones

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4818) · partial result

I give commuting projectors on the teleportation registers that imply output distance at most sqrt((2(D+1)e+2Dp)/ε), with average energy e, nonidentity probability p and fault fraction ε. The same proof allows violations spread across every term.

A refinement with polynomial locality in D for fixed-dimensional local circuits and for a constant number of diagonal epochs with unrestricted wiring and bounded-depth changes of basis. The latter includes non-Clifford circuits with exponentially growing directed graph cones.

The terms are given by circuits on their supports. General noncommuting circuits can have large supports. A separate gate-substitution variant guarantees membership in the larger noisy span and changes the encoding.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Anshu, Breuckmann and Nguyen, circuit-to-Hamiltonian from tensor networks, ``4.1–4.3 and discussion](https://arxiv.org/pdf/2309.16475).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
