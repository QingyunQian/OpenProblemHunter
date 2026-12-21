# Certified PQGT1T2′ relaxation energy of the half-filled periodic 4 by 4 Hubbard model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Set $t=1$. On $(\mathbb Z/4)^2$ take hopping $-\sum_{\langle x,y\rangle,s}(a^\dagger_{xs}a_{ys}+\mathrm{h.c.})$ on the 32 undirected nearest-neighbor bonds plus $4\sum_x n_{x\uparrow}n_{x\downarrow}$ with no shift. Fix $N_\uparrow=N_\downarrow=8$ with no additional singlet constraint. Enclose the following **relaxation optimum** in an interval of width at most $10^{-5}$ in hopping units.

In the CAR algebra let $\Pi$ be the exact sector projector. Use the real vector space of Hermitian normally ordered polynomials of degree at most four modulo the entire kernel of $A\mapsto\Pi A\Pi$. Thus all sector-vanishing identities, including spin-number contractions, are imposed. Take the cone of finite sums of
* $B^\dagger B$ for arbitrary complex polynomials B of degree at most two (including constants and linear terms),
* $D^\dagger D+DD^\dagger$ for linear combinations of triple annihilators,
* $(C+L)^\dagger(C+L)+CC^\dagger$ for arbitrary $C=\sum c_{ijk}a_i^\dagger a_j a_k$ and $L=\sum l_j a_j$.

Normal order before compressing. Degree-six terms cancel. Minimize $\ell(H)$ over real linear functionals on this quotient with $\ell(I)=1$ and $\ell$ nonnegative on the three families. Equivalently require the coefficient matrices obtained by polarization of each quadratic form to be positive semidefinite. A dual certificate at b is a cone decomposition of $H-bI$ modulo the kernel.

## Best known result

The asymmetric linear augmentation is the T2′ condition of Nakata et al., JCP 128, 164113, §II.B. Daugherty et al. §§2.1, 4–5 report PQG −14.9477773 and T2 −14.0780644, both beyond the previous −14.967711 test, and physical energy near −13.621854821. Anderson et al. Table 4 report numerical singlet PQGT1T2′ energy −13.7711. The latter includes different symmetry constraints. None of these numbers is used as a certified interval for the precise relaxation above.

## Why it matters

The interval would measure how much the additional positivity conditions buy at a fixed physical Hamiltonian. Fixing only the spin populations avoids identifying a singlet-constrained relaxation with the unrestricted spin-sector problem.

## How an answer can be checked

Supply both a dual decomposition for the lower endpoint and a feasible moment functional with energy at most the upper endpoint. Certify every identity and PSD test exactly or with rigorous enclosures including null spaces. A trial physical state alone cannot establish the relaxation lower endpoint. No compactness, molecular benchmark or physical-energy claim is required. To infer a physical gap one would separately need a certified lower bound on physical energy above a feasible relaxed energy.

## Sources

- A. J. Coleman, *Structure of Fermion Density Matrices*, Rev. Mod. Phys. **35**, 668–687 (1963), https://doi.org/10.1103/RevModPhys.35.668.
- Z. Zhao, B. J. Braams, M. Fukuda, M. L. Overton, and J. K. Percus, *The reduced density matrix method for electronic structure calculations and the role of three-index representability conditions*, J. Chem. Phys. **120**, 2095–2104 (2004), https://doi.org/10.1063/1.1636721.
- D. A. Mazziotti, *Realization of Quantum Chemistry without Wave Functions through First-Order Semidefinite Programming*, Phys. Rev. Lett. **93**, 213001 (2004), https://doi.org/10.1103/PhysRevLett.93.213001.
- Y.-K. Liu, M. Christandl, and F. Verstraete, *Quantum Computational Complexity of the $N$-Representability Problem: QMA Complete*, Phys. Rev. Lett. **98**, 110503 (2007), https://doi.org/10.1103/PhysRevLett.98.110503, https://arxiv.org/abs/quant-ph/0609125.
- D. A. Mazziotti, *Structure of Fermionic Density Matrices: Complete $N$-Representability Conditions*, Phys. Rev. Lett. **108**, 263002 (2012), https://doi.org/10.1103/PhysRevLett.108.263002, https://arxiv.org/abs/1112.5866.
- D. A. Mazziotti, *Quantum Many-Body Theory from a Solution of the $N$-Representability Problem*, Phys. Rev. Lett. **130**, 153001 (2023), https://doi.org/10.1103/PhysRevLett.130.153001, https://arxiv.org/abs/2304.08570.
- M. B. Hastings and R. O'Donnell, *Optimizing Strongly Interacting Fermionic Hamiltonians* (2022), https://arxiv.org/abs/2110.10701.
- M. Qin, H. Shi, and S. Zhang, *Benchmark study of the two-dimensional Hubbard model with auxiliary-field quantum Monte Carlo method*, Phys. Rev. B **94**, 085103 (2016), https://doi.org/10.1103/PhysRevB.94.085103, https://arxiv.org/abs/1605.09421.
- S. Sharma, K. Sivalingam, F. Neese, and G. K.-L. Chan, *Low-energy spectrum of iron-sulfur clusters directly from many-particle quantum mechanics*, Nat. Chem. **6**, 927–933 (2014), https://doi.org/10.1038/nchem.2041; Z. Li and G. K.-L. Chan, *Spin-Projected Matrix Product States: Versatile Tool for Strongly Correlated Systems*, J. Chem. Theory Comput. **13**, 2681–2695 (2017), https://doi.org/10.1021/acs.jctc.7b00270.
- G. H. Low, R. King, D. W. Berry, Q. Han, A. E. DePrince III, A. White, R. Babbush, R. D. Somma, and N. C. Rubin, *Fast quantum simulation of electronic structure by spectrum amplification*, Phys. Rev. X **15**, 041016 (2025), https://doi.org/10.1103/pb2g-j9cw, https://arxiv.org/abs/2502.15882; molecular integral dataset Zenodo 17066718, https://doi.org/10.5281/zenodo.17066718.
- N. Kocurek and C. Nirkhe, *Spectral Certificates and Non-commutative Sum-of-Squares Lower Bounds for Hamiltonians* (2025), https://arxiv.org/abs/2511.02264.
- N. C. Rubin, G. H. Low, and A. E. DePrince III, *Near-frustration-free electronic structure Hamiltonian representations and lower bound certificates*, J. Chem. Theory Comput. (2026), https://doi.org/10.1021/acs.jctc.6c00318, https://arxiv.org/abs/2602.05069 (Table 1, Eq. 154).
- K. Kumar, T. Shirakawa, B. Kim, R. Wakizaka, I. Hamamura, M. Sato, S. Yunoki, M. Motta, H. Horii, and Y. Kobayashi, *Broken-Symmetry Reference States for Sample-Based Quantum Diagonalization with Near-DMRG Accuracy* (2026), https://arxiv.org/abs/2611.04496.
- Live exact-integer SOS benchmark record: QArena `chemlower` leaderboard (`cl-fe4s4`: $-328.606776\text{ Ha}$; `cl-fe2s2`: $-116.756475\text{ Ha}$; `cl-hubbard4`: $-14.967711\,t$, accessed December 19, 2026), https://qarena.ai/b/chemlower.
- [Daugherty et al., certificate bundle](https://doi.org/10.5281/zenodo.23381094).
- [Anderson et al., Table 4](https://arxiv.org/abs/1207.4847).
- Nakata et al., J. Chem. Phys. 128, 164113 (2008), §II.B.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
