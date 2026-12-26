# PC-4246 · Logarithmic-depth energy reconstruction for almost all graphs and an exact cyclic criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4246) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A graph-independent polynomial-size list of depth $O(\log n)$ words distinguishes a uniform random connected graph from **every** nonisomorphic graph of the same order with probability $1-O(n^{-2})$, with an inverse-polynomial energy gap somewhere on the list. For general connected graphs I prove equivalence of all-depth energy equality and pointed cyclic unitary equivalence of the two generators.

The main construction uses a global Clifford recurrence over the binary Laplacian to write vertex labels into mixer and edge signs. Exact sampling of the derivative of the scalar energy gives a two-mask Walsh transform of the edge table. A conditional random-matrix argument proves separation of all labels with high probability. Separately, ordering by mixer frequencies recovers all word moments from the single observable at all depths. The worst-case implication to isomorphism is open.

## Reproduction

Run `python3 verify.py` and compare with [the output](trace/check.txt). The state-vector check uses floating-point complex arithmetic for the shared pulses. The analytic derivative is compared at tolerance 1e-8 before integer Walsh inversion.

This is a generic theorem and an exact reduction. Regular graphs have constant binary labels. The recovery uses only the observable of PC-4246. Related Hamming and spectral variants share the label generator, with different readout arguments.

## Sources

- [Szegedy, What do QAOA energies reveal about graphs?](https://arxiv.org/abs/1912.12277).
- [Beasley and Montanaro, Testing graph isomorphism using simple quantum circuits](https://arxiv.org/abs/2610.19962).
- [Mao, Yuan, Allcock and Zhang, QAOA-MaxCut has barren plateaus for almost all graphs](https://arxiv.org/abs/2512.24577), Sections 4–5 on splitting and generic controllability.
