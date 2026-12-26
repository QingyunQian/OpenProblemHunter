# PC-4247 · One extreme Hamming bin determines all QAOA energies and a finite test for all weights

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4247) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For connected graphs of the same order, equality of just the weight-zero probability at all depths is equivalent to equality of all shared-angle energy functions. Equality of the whole histograms is equivalent to the pointed cyclic intertwiner identifying all compressed weight projectors. A separate second-moment readout yields logarithmic-depth separation against every competitor for almost every graph.

This relates the worst-case Hamming problem to PC-4246. A common adiabatic limit gives return probabilities. Mixer-frequency polarization recovers the missing commutator phases. A cyclic-space injectivity argument then gives an exact finite criterion for the entire histogram. The implication from that criterion to isomorphism for all connected graphs is open.

## Reproduction

Run `python3 verify.py` and compare [the output](trace/check.txt). The first tests use floating-point state vectors and analytic pulse derivatives. The last three use rational row reduction on words and commutators.

The common adiabatic limit concerns identities at all depths. Only the separate histogram second-moment test has the logarithmic generic depth guarantee.

## Sources

- [Szegedy, What do QAOA energies reveal about graphs?](https://arxiv.org/abs/1912.12277).
- [Beasley and Montanaro, Testing graph isomorphism using simple quantum circuits](https://arxiv.org/abs/2610.19962).
- [Mao, Yuan, Allcock and Zhang, QAOA-MaxCut has barren plateaus for almost all graphs](https://arxiv.org/abs/2512.24577), Sections 4–5 on splitting and generic controllability.
- [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md), Sections 1–4.
- [Jansen, Ruskai and Seiler, finite-gap adiabatic estimates](https://arxiv.org/abs/quant-ph/0603175).
