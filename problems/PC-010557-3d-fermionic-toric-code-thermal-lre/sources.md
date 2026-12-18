# Verified Sources Used (PC-010557)

Every source listed below was directly fetched and inspected during this work.

1. **S.-T. Zhou, M. Cheng, T. Rakovszky, C. von Keyserlingk, and T. D. Ellison**, *Finite-temperature quantum topological order in three dimensions*, [arXiv:2503.02928](https://arxiv.org/abs/2503.02928) (v3, Jul 2026).
   - Directly inspected full LaTeX source (`main.tex`) and `Figures/Hamiltonianterms.pdf`.
   - Supplies the 3D fermionic toric code (`fTC`) Hamiltonian $H_0 = -\sum_v A_v - \sum_p B_p$, its anomalous 2-form symmetry, the unperturbed thermal LRE proof via loop-cleaning QLC $\mathcal{C}$ and ancilla depolarization (`SM Sec. C`), and poses the open stability problem under generic symmetry-breaking perturbations $V$.

2. **R. Ma, V. Khemani, and S. Sang**, *Circuit-based characterization of finite-temperature quantum phases and self-correcting quantum memory*, [arXiv:2509.15204](https://arxiv.org/abs/2509.15204) (v3, Oct 2026; PRX Quantum 7, 033052 (2026)).
   - Directly inspected LaTeX source (`main_updated_PRXQ.tex`), specifically the definitions of clustering, stable clustering, local reversibility, and Theorem 1 (circuit connectivity under stable clustering). Clarifies why unconditional stability of the 3D fTC requires proving defect suppression directly rather than assuming stable clustering.

3. **G. Xun, W. Cao, and H. Watanabe**, *Local-Channel Stability of Classical $\mathbb{Z}_2$ Lattice Gauge Models*, [arXiv:2610.27939](https://arxiv.org/abs/2610.27939) (Oct 2026).
   - Directly inspected LaTeX source (`prx_quantum_arxiv_dm_z2.tex`), including Theorems 1–3, the auxiliary closed-defect law (`Sec. III.C` and `SM Sec. II.D`) used to handle the global homology/boundary constraint under single-component Peierls deletion, the connected-set spanning-tree counting constant $D_{3,1} = 10$, and the fixed-$\beta$ Duhamel interaction-picture expansion (`Sec. IV.A` and `SM Sec. III.A`) with Möbius inversion for real polymer activities under non-commuting Hermitian perturbations.

4. **J. Liu, D. Ma, and J. Fang**, *Robust Quantum Memory in Thermal Equilibrium*, [arXiv:2611.36879](https://arxiv.org/abs/2611.36879) (Nov 2026).
   - Directly inspected LaTeX source (`main.tex`), including main text, End Matter Appendices A–C, and SM Sec. S4.5 / S10–S11. Supplies the conceptual distinction between uniform-in-$T$ stability (which fails for point-like $A_v$ excitations in 3D) versus fixed-$T$ stability of the extended $B_p$ loop sector, as well as the finite-deletion induction and linear-interpolation framework for signed hard-core polymer gases.

5. **Z. Li, D. Lee, and B. Yoshida**, *How much entanglement is needed for emergent anyons and fermions?*, [arXiv:2405.07970](https://arxiv.org/abs/2405.07970) (2024).
   - Directly inspected LaTeX source (`main_Toric_Honeycomb.tex`), specifically Sec. 2 (Lemma 2 quantitative endpoint localization), Sec. 4 (Theorem 3, Lemmas 5–6, Corollaries 1–2 on emergent fermion exchange statistics and mixed states with strong anomalous symmetry), and Appendix A. Used as the blueprint for our completely self-contained, dimension-free 3D quantitative overlap bound in Lemma 6.

6. **Y.-A. Chen and A. Kapustin**, *Bosonization in three spatial dimensions and a 2-form gauge theory*, Phys. Rev. B 100, 245127 (2019), [arXiv:1807.07081](https://arxiv.org/abs/1807.07081).
   - Directly inspected LaTeX source (`main.tex`, Sec. 2). Supplies the explicit 3D cubic-lattice framing construction of the fermionic hopping operators and modified Gauss-law plaquette checks underlying the 3D fermionic toric code.
