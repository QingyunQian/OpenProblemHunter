# Positive-temperature pair order at fixed quarter filling in the three-dimensional attractive Hubbard model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Take even periodic cubic boxes of side $L$, $V=L^3$, with the ordinary on-site Hamiltonian
$$H=-t\sum_{\langle xy\rangle,s}(c^\dagger_{xs}c_{ys}+c^\dagger_{ys}c_{xs})-u\sum_x n_{x\uparrow}n_{x\downarrow},\qquad u,t>0.$$
Work in the canonical sector $N_\uparrow=N_\downarrow=V/4$, hence total density $1/2$ per site in the convention where half filling is 1. Put $P=\sum_x c_{x\downarrow}c_{x\uparrow}$ and $m_L(T)=V^{-2}\langle P^\dagger P\rangle_{L,T}$, with the normalized canonical Gibbs trace and $k_B=1$. Define the finite-volume zero-temperature state by normalized projection onto the ground eigenspace in this sector, before taking the volume limit.

Do there exist constants $u_0,c,\eta>0$ such that for every fixed $u/t\ge u_0$ and every fixed $0<T\le c t^2/u$, $\liminf_{L\to\infty,\ L\ {\rm even}}m_L(T)\ge\eta$? This asks for a uniform strong-coupling window. The zero-temperature endpoint and weak-coupling asymptotics are outside the completion criterion.

## Best known result

Goel (Theorems 1.1–1.2, December 2026) reports a positive-temperature strong-coupling result at half filling. The fixed doped canonical sector above avoids both that overlap and the low-temperature vacuum possible along a fixed chemical-potential path. Koma (Theorem 2.1) and Rens (Theorems 3.1 and 3.3) treat local pair-hopping systems. Goto and Koma's thermal spin order (Theorem 2.1, Eq. 6) also yields a volume-extensive pair eigenvalue after partial particle–hole transformation in both orbital components. These comparisons do not supply the stated canonical theorem for ordinary single-particle hopping and on-site attraction.

## Why it matters

The proposed scale is that of virtual pair motion at large attraction. A positive answer would show that macroscopic onsite pairing survives at nonzero temperature while the imposed density breaks the half-filled symmetry.

## How an answer can be checked

Prove the displayed lower bound with the stated quantifiers, or show that for every candidate triple of positive constants there is an admissible coupling and positive temperature where the volume liminf is below $\eta$. An isolated temperature or a calculation only at half filling is insufficient. The accompanying small-cluster checks are illustrations in their stated ensembles.

## Sources

- C. N. Yang, *Concept of Off-Diagonal Long-Range Order and the Quantum Phases of Liquid He and of Superconductors*, Rev. Mod. Phys. **34**, 694–704 (1962), https://doi.org/10.1103/RevModPhys.34.694.
- H. Shiba, *Thermodynamic Properties of the One-Dimensional Half-Filled-Band Hubbard Model. II*, Prog. Theor. Phys. **48**, 2171–2186 (1972), https://doi.org/10.1143/PTP.48.2171.
- E. H. Lieb, *Two theorems on the Hubbard model*, Phys. Rev. Lett. **62**, 1201–1204 (1989), https://doi.org/10.1103/PhysRevLett.62.1201.
- C. N. Yang, *$\eta$ pairing and off-diagonal long-range order in a Hubbard model*, Phys. Rev. Lett. **63**, 2144–2147 (1989), https://doi.org/10.1103/PhysRevLett.63.2144.
- K. Kubo and T. Kishi, *Rigorous bounds on the susceptibilities of the Hubbard model*, Phys. Rev. B **41**, 4866–4868 (1990), https://doi.org/10.1103/PhysRevB.41.4866.
- S.-Q. Shen and Z.-M. Qiu, *Exact demonstration of off-diagonal long-range order in the ground state of a Hubbard model*, Phys. Rev. Lett. **71**, 4238–4240 (1993), https://doi.org/10.1103/PhysRevLett.71.4238.
- A. Sewer, X. Zotos, and H. Beck, *Quantum Monte Carlo study of the three-dimensional attractive Hubbard model*, Phys. Rev. B **66**, 140504 (2002), https://doi.org/10.1103/PhysRevB.66.140504.
- E. Burovski, N. Prokof'ev, B. Svistunov, and M. Troyer, *Critical Temperature and Thermodynamics of Attractive Fermions at Unitarity*, Phys. Rev. Lett. **96**, 160402 (2006), https://doi.org/10.1103/PhysRevLett.96.160402.
- H. Tasaki, *Physics and Mathematics of Quantum Many-Body Systems*, Graduate Texts in Physics, Springer (2020), https://doi.org/10.1007/978-3-030-41265-4.
- T. Miyao, *Hubbard–Heisenberg Thermodynamic Comparison at Half Filling in a Fixed Staggered Field* (May 2026), https://arxiv.org/abs/2605.30663.
- D.-Z. Zhu et al., *Observation of lattice superfluidity in the 3D attractive fermionic Hubbard model* (December 2026), https://arxiv.org/abs/2612.13419.
- A. Mishra and A. Senthilkumar, *Néel order at strong coupling in the half-filled Hubbard model* (December 2026), https://arxiv.org/abs/2612.23527.
- [Goel](https://doi.org/10.5281/zenodo.25349472).
- [Koma](https://arxiv.org/abs/2201.13135) and [Rens](https://doi.org/10.5281/zenodo.24428098).
- [Goto and Koma](https://doi.org/10.1007/s10955-026-03730-y).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
