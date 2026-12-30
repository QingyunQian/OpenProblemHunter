# PC-14569 · Multiplicity-resolved finite-torus spectroscopy of hard-core Kapit–Mueller bosons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014569/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14423#issuecomment-8212802495) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e2ffa307ece47b6edf9238a4b3ca61e167e71611/problems/condensed-matter/PC-014569-hardcore-kapit-mueller-moore-read)

**Partial result.** At flux 1/6 on the six-boson 6 × 6 torus, all-sector Lanczos estimates give spread/gap ratios 0.2405 and 0.0319 for interactions (−0.8,1,1) and (−0.8,1.2,1.2). The selected 1/5 point gives 8.3979. I withdraw the phase classification.

These are numerical low-level diagnostics for four finite tori. They establish neither topological order nor a thermodynamic gap, a full adiabatic connection or a universal flux threshold.

The old representative-sector calculation missed multiplicities. The new grid driver uses the same C++ solver with every sector and four levels requested per sector. It supersedes the parameter-window claims and includes the 4 × 5 and flux 1/3 checks.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 and OpenMP g++ with C++17. Run python3 -B grid.py. This is the new all-sector driver for verify_all.py. Compare [grid.txt](grid.txt), allowing for permutations within ties and Krylov sensitivity. The old default suites and verification_output.txt remain historical only. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/1005.3282 (E. Kapit and E. Mueller, Phys. Rev. Lett. 105, 215303 (2010))
- https://arxiv.org/abs/1109.4561 (E. Kapit, P. Ginsparg, and E. Mueller, Phys. Rev. Lett. 108, 066802 (2012))
- https://arxiv.org/abs/1309.4106 (Z. Liu, E. J. Bergholtz, and E. Kapit, Phys. Rev. B 88, 205101 (2013))
- https://arxiv.org/abs/2011.02477 (F. A. Palm, M. Buser, J. Leonard, M. Aidelsburger, U. Schollwock, and F. Grusdt, Phys. Rev. B 103, L161101 (2021))
- https://arxiv.org/abs/2609.25585 (G. Ji and J. Zhang, Model Fractional Quantum Hall States on Lattices: Exact Parent Hamiltonians and Routes to Realization (2026))
