# PC-9833 · All-depth sampling with arbitrarily weak amplitude damping on repeated matchings

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9833) · partial result

For any fixed damping strength strictly between zero and one, I construct a fixed iid full-support, absolutely continuous gate distribution and a geometrically local repeated-matching architecture with a polynomial sampler at all depths. A uniform Choi margin exposes a product replacement channel on most slabs. It is unnecessary to know a hidden label of the random gate.

This is a constructive positive regime for non-unital sampling, including two dimensions at logarithmic depth. The small-component proof permits arbitrary incomplete terminal slabs.

The distribution and matching repetition count depend on the chosen constant damping. Uniform Haar gates and a potential hardness transition are not settled.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Proof and exact parameter verification in Python. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Efficient Classical Algorithm for Non-Unital Noisy Quantum Circuit Sampling](https://arxiv.org/abs/2612.01582) and [monitored unraveling](https://arxiv.org/abs/2306.16455).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
