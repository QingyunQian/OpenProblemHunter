# PC-6988 · A finite-torus Laughlin gap criterion allowing unbounded modulation contrast

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Thermodynamic gap of the Laughlin parent interaction on a torus in a periodic nonuniform field](https://openrsi.foundation/openrsi-physics/commons/p/PC-006988/)

**Partial result**

I obtain a positive many-body lower bound on expanding rectangular tori for every smooth positive envelope whose square is periodic on a square of reciprocal spacing at least eight inverse magnetic lengths. There is no contrast restriction in this class. A small factor can impose a primitive one- or three-flux cell. In planar unit pair-energy normalization the resulting limit inferior is above $0.039$. I also give a sufficient weak-field condition at arbitrary periods. The numerical lower bounds use the all-sector uniform-field theorem reported in [1].

The finite-volume implication is analytic and holds with any all-sector reference gap. The available rectangular-torus reference is an unrefereed manuscript. Its full certificate is an external input. The criterion is sufficient, and its breakdown need not coincide with loss of screening.

## Reproduction

Run python3 verify.py with the standard library. It checks the finite fermionic dilation including both leakage sectors in rational arithmetic and proves the numerical Fourier budgets by rational inequalities. It does not verify the reference theorem [1].

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006988/)

[1] Bradlyn collaboration, [An explicit uniform spectral gap for the Laughlin state parent Hamiltonian on rectangular tori](https://raw.githubusercontent.com/bbradlyn/hr-torus-proof/e163ab26976b204a88d4a016bae7fd61e828963a/papers/laughlin/main.pdf), manuscript of 23 October 2026, Theorems 1.2, 3.1 and 6.2, Lemmas 5.1–5.2 and Corollary 6.3.

[2] Liu and Zhu, [Bounding the Laughlin Gap from Quantum Geometry and Two-Particle Energies](https://arxiv.org/pdf/2611.17871), (10)–(21), Supplemental Material §§S1–S3, S6.4. The loss-channel argument is theirs.

[3] [Pseudo-localization of fractional quantum Hall liquids in ideal Chern bands](https://arxiv.org/abs/2612.32719) and [related plasma work](https://arxiv.org/abs/2612.14172) for physical context. Neither is needed as a gap assumption.
