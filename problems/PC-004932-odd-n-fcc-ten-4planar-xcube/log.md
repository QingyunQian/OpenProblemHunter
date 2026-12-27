# Research and Verification Log — PC-4932 (`PC-004932`)

## 1. Primary Source Analysis
- Opened the LaTeX source of `arXiv:2412.14320` (*Planon-modular fracton orders*, Wickenden, Qi, Dua, Hermele, Phys. Rev. B 112, 115129 (2025)).
- Extracted the exact Pauli stabilizer matrices, excitation maps, plane-charge maps, constraint modules, and planon mutual statistics for both the $\mathbb{Z}_n$ 4-planar X-cube model (Sec. V.E) and the $\mathbb{Z}_n$ four-color-cube (FCC) model (Sec. V.F), as well as the odd-$n$ checkerboard decomposition template (Appendix C).

## 2. Subset-of-Orientations Invariants and Geometry Identification
- Computed the exact subset invariants $\mathcal{Q}^Z(B) = \ker(\omega^Z|_{\bigoplus_{a \in B} Q_a}) / \bigoplus_{a \in B} S_a^Z$ across all $2^7 = 128$ subsets $B \subset A = \{x, y, z, 3, x^+, y^+, z^+\}$ for odd $n$.
- Discovered that out of all $\binom{7}{4} = 35$ 4-element subsets, **exactly five** carry intrinsic weight-4 fractons (each of rank 1 in $Z$ and rank 1 in $X$):
  $$G_3 = \{x,y,z,3\},\quad G_{x^+} = \{x,y,z,x^+\},\quad G_{y^+} = \{x,y,z,y^+\},\quad G_{z^+} = \{x,y,z,z^+\},\quad G_{111} = \{3,x^+,y^+,z^+\}.$$
- Verified that all five geometries satisfy the triple-intersection-at-a-point property, and that the multiplicities on all $2^7$ subsets match a stack of two mutually dual copies ($F_G \oplus L_G$) on each of the five geometries (10 copies total).

## 3. Coarsening to $\mathcal{T}'' = \langle x^{4n}, y^{4n}, z^{4n}\rangle$ and Channel Splitting
- Noted that $\mathcal{T}'' = \langle x^{4n}, y^{4n}, z^{4n}\rangle$ trivializes the translation action on $C_{\mathrm{FCC}} \cong \mathbb{Z}_n^{40}$ for every $n \ge 2$.
- Discovered the exact block-upper-triangular $2n \times 2n$ channel-splitting matrices $M_1(T)$ ($\det = 2n - 1 \equiv -1 \pmod n$) and $M_2(T)$ ($\det = (n-1)^2 \equiv +1 \pmod n$) over $\mathbb{Z}_n[T^{\pm 1}]$, splitting off $8(n-1)$ decoupled 2D $\mathbb{Z}_n$ toric code layers along each $\{100\}$ orientation and $2(n-2)$ along each $\{111\}$ orientation (total $32n - 40$ layers per $\mathcal{T}''$ unit cell).
- Verified exact $G_{111}$ realization by coarsening a standard 4-planar X-cube model on $\mathcal{T}_{111} = \langle (xy)^{2n}, (zx)^{2n}, (yz)^{2n}\rangle$ to the index-4 sublattice $\mathcal{T}''$, with surjective quotient maps onto all four $\{111\}$ plane rings.

## 4. Explicit $\mathbb{Z}[1/2]$ Decomposition and 3-Shear CSS Stabilization Theorem
- Constructed the explicit $40 \times 40$ orientation-preserving change-of-basis matrix $P_{\mathrm{mat}}$ over $\mathbb{Z}[1/2]$ (block determinants $2^8$ on $x,y,z$ and $-2^4$ on $3,x^+,y^+,z^+$) and $20 \times 20$ constraint basis $C_{\mathrm{mat}}$ ($\det = 2^{24}$), proving $C_{\mathrm{mat}}^{-1} W P_{\mathrm{mat}} = W_{\mathrm{target}}$ identically over $\mathbb{Z}[1/2]$ (and hence over $\mathbb{Z}_n$ for every odd $n \ge 3$, prime or composite), while simultaneously decoupling the $40 \times 40$ planon braiding matrix $P_{\mathrm{mat}}^T M_1 P_{\mathrm{mat}}$ into $20$ independent $(\pm 4)$ pairs with zero cross-braiding.
- Proved self-contained exactness of both the FCC and 4-planar X-cube $p$-modular sequences for every $n \ge 2$ without relying on external CAS black boxes (using UFD coprimality, Buchsbaum–Eisenbud $3 \times 3$ minor coprimality, $\mathbb{Z}$-flatness, and unimodular reduction $U_2 \epsilon^X$).
- Proved the 3-Shear CSS Stabilization Theorem over arbitrary commutative rings $R''$, lifting $S_{\mathrm{FCC}}^X \cong S_{\mathrm{target}}^X$ to an explicit elementary CSS symplectic transformation $\operatorname{diag}(V_1, (V_1^\dagger)^{-1})$ with $V_1 \in E_N(R'')$ a product of three block shears, directly giving a finite-depth local $\mathbb{Z}_n$ `CSUM` Clifford circuit.

## 5. Independent Verification
- Executed `verify_all.py` covering all six verification parts (FCC exactness & weighted QSS for odd $n \in \{3,5,7,9,15,21\}$ and even controls $n \in \{2,4,6\}$; 4-planar X-cube exactness & $G_{111}$ index-4 surjectivity; $2n \times 2n$ channel splitting; $\mathbb{Z}[1/2]$ and mod-$n$ basis change and braiding decoupling; explicit symbolic 3-shear stabilization; and microscopic finite-torus GSD comparisons for $\mathbb{Z}_3$ on five anisotropic tori including $(18,6,6)$ and $(18,12,6)$ with exact $\operatorname{Tor}_1$ jumps, plus $\mathbb{Z}_5$ on $(10,10,10)$).
- Every check passed with 100% exactness; output saved in `verification_output.txt`.
