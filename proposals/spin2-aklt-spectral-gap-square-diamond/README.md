# Does the undecorated spin-2 AKLT Hamiltonian on the periodic diamond lattice have a uniform bulk gap?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Use the simple bipartite graph with vertices $(x,A),(x,B)$ for $x\in(\mathbb Z/L\mathbb Z)^3$, $L\ge3$. Join $(x,A)$ to $(x+s,B)$ for $s\in\{0,e_1,e_2,e_3\}$ with the standard primitive cell shifts. There are no decorating sites. Put spin two at every vertex and take $H_L=\sum_{uv} P^{(4)}_{uv}$, one unit-weight orthogonal projector onto total spin four for each edge. The usual one-singlet-per-edge valence bond state has zero energy. Writing $\Delta_L$ for the least eigenvalue strictly above zero, is $\liminf_{L\to\infty}\Delta_L>0$?

## Best known result

Kennedy, Lieb and Tasaki established periodic square-lattice two-point decay in 1988. Aronow and Lopatto report square gap and frustration-free uniqueness results (Theorems 1.1 and F.1). Zhong reports a free-boundary square gap and LTQO (Corollary 1.2, Theorems 6.1 and 7.1). These square questions are excluded. Cohen reports a computer-assisted gap for line graphs including hyperkagome (Corollary E). No priority claim for three dimensions is intended. For diamond, Chandler's Theorem 1 bounds the mean square of a staggered spin component averaged over a cube by O(1/L) in frustration-free states. Suppression of this order parameter does not imply a uniform spectral gap.

## Why it matters

Coordination number four fixes the local projector and the star test, while the network of loops differs among diamond, square and line graphs. A finite star gap alone cannot distinguish the bulk models.

## How an answer can be checked

Prove $H_L^2\ge c H_L$ for some $c>0$ independent of all sufficiently large L, or find $L_j\to\infty$ and normalized states orthogonal to the entire ground space with energies tending to zero. Infinite-volume uniqueness and perturbative stability are outside this target. Finite calculations check local projector normalization and small clusters.

## Sources

- I. Affleck, T. Kennedy, E. H. Lieb, and H. Tasaki, *Rigorous results on valence-bond ground states in antiferromagnets*, Phys. Rev. Lett. **59**, 799–802 (1987), https://doi.org/10.1103/PhysRevLett.59.799.
- I. Affleck, T. Kennedy, E. H. Lieb, and H. Tasaki, *Valence bond ground states in isotropic quantum antiferromagnets*, Commun. Math. Phys. **115**, 477–528 (1988), https://doi.org/10.1007/BF01218021.
- T. Kennedy, E. H. Lieb, and H. Tasaki, *A two-dimensional isotropic quantum antiferromagnet with unique disordered ground state*, J. Stat. Phys. **53**, 383–415 (1988), https://doi.org/10.1007/BF01011563.
- S. Knabe, *Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets*, J. Stat. Phys. **52**, 627–638 (1988), https://doi.org/10.1007/BF01019721.
- S. A. Parameswaran, S. L. Sondhi, and D. P. Arovas, *Order and disorder in AKLT antiferromagnets in three dimensions*, Phys. Rev. B **79**, 024408 (2009), https://doi.org/10.1103/PhysRevB.79.024408.
- A. Garcia-Saez, V. Murg, and T.-C. Wei, *Spectral gaps of Affleck-Kennedy-Lieb-Tasaki Hamiltonians using tensor network methods*, Phys. Rev. B **88**, 245118 (2013), https://doi.org/10.1103/PhysRevB.88.245118, https://arxiv.org/abs/1308.3631.
- N. Pomata and T.-C. Wei, *AKLT models on decorated square lattices are gapped*, Phys. Rev. B **100**, 094429 (2019), https://doi.org/10.1103/PhysRevB.100.094429, https://arxiv.org/abs/1905.01275.
- H. Abdul-Rahman, M. Lemm, A. Lucia, B. Nachtergaele, and A. Young, *A class of two-dimensional AKLT models with a gap*, Contemp. Math. **741**, 1–21 (2020), https://doi.org/10.1090/conm/741/14917, https://arxiv.org/abs/1901.09297.
- M. Lemm, A. W. Sandvik, and L. Wang, *Existence of a Spectral Gap in the Affleck-Kennedy-Lieb-Tasaki Model on the Hexagonal Lattice*, Phys. Rev. Lett. **124**, 177204 (2020), https://doi.org/10.1103/PhysRevLett.124.177204, https://arxiv.org/abs/1910.11810.
- N. Pomata and T.-C. Wei, *Demonstrating the Affleck-Kennedy-Lieb-Tasaki Spectral Gap on 2D Degree-3 Lattices*, Phys. Rev. Lett. **124**, 177203 (2020), https://doi.org/10.1103/PhysRevLett.124.177203, https://arxiv.org/abs/1911.01410.
- W. Guo, N. Pomata, and T.-C. Wei, *Nonzero spectral gap in several uniformly spin-2 and hybrid spin-1 and spin-2 AKLT models*, Phys. Rev. Research **3**, 013255 (2021), https://doi.org/10.1103/PhysRevResearch.3.013255, https://arxiv.org/abs/2010.03137.
- A. Lucia and A. Young, *A Nonvanishing Spectral Gap for AKLT Models on Generalized Decorated Graphs*, J. Math. Phys. **64**, 041902 (2023), https://doi.org/10.1063/5.0139706, https://arxiv.org/abs/2212.11872.
- T. Jackson, B. Nachtergaele, and A. Young, *Local Topological Quantum Order and Spectral Gap Stability for the AKLT Models on the Hexagonal and Lieb Lattices*, Commun. Math. Phys. **407**, 261 (2026), https://doi.org/10.1007/s00220-026-05752-9, https://arxiv.org/abs/2605.12184.
- M. J. Kastoryano, *Spectral Gap of the Hexagonal AKLT Model via Boundary-State Factorization* (September 2026), https://arxiv.org/abs/2609.27993.
- [Aronow and Lopatto](https://hexagonmath.org/2611.00580v1) and [Zhong](https://hexagonmath.org/2611.00644v2).
- [Cohen, line graphs](https://doi.org/10.5281/zenodo.24744976) and [Chandler, diamond staggered order](https://doi.org/10.5281/zenodo.24700024).
- Kennedy, Lieb and Tasaki, A two-dimensional isotropic quantum antiferromagnet with unique disordered ground state, J. Stat. Phys. 53 (1988).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
