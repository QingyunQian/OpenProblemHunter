# PC-9825 · Exact protection from a local syndrome inverse on the vertex-pair summand

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9825) · partial result

For an active subset of vertex pairs with a bounded-distance inactive site on every row and column through each active site, arbitrary weak exponentially local interactions on the subset preserve the ground multiplicity after quasi-local dressing. This includes sets occupying an arbitrarily large fixed fraction of the vertex-pair summand. A separate Hamiltonian of commuting-with-the-markers hole degrees of freedom can split the hole degeneracy while leaving the dressed global pair exact.

A size-independent threshold for a restricted support class. Pivot checks reduce it to a pinned product model. Comparing ground energies by selectively omitting frustrated clauses gives a uniform positive price per negative spectator sign.

I use bounded generator interaction strength along a spectral-flow path. Generic interactions coupling the hole modes to the active algebra, and arbitrary active supports, are open here.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and finite NumPy check via `python3 verify.py`. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Brell, arXiv:1411.7046](https://arxiv.org/pdf/1411.7046), [Bravyi–Hastings stability](https://arxiv.org/pdf/1001.4363), [Bachmann et al. spectral flow](https://arxiv.org/abs/1102.0842).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
