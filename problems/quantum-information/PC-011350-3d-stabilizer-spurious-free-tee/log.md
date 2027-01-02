# Research and Verification Log — PC-11350

## 1. Problem Analysis and Literature Review

- Examined the official Physics Commons problem card for `PC-11350` (*Spurious-free entropy partitions for three-dimensional stabilizer order*) and inspected prior community submissions `#10276` (accepted Grade C partial result using global 3-torus loop/slab mutual informations for CSS cubic edge toric codes with supplied disentangling circuits) and `#6644` (not accepted; frame partition for $x$-confined ancillas).
- Read primary source papers in full or abstract form:
  - Han, Liang, Wang, Yang, Gu, and Chen (`arXiv:2604.27053`, 2026): 2D concave Levin–Wen annulus theorem for prime-qudit TI Pauli stabilizer codes, secondary boundary gauge operators, and polynomial-module Gröbner basis proofs.
  - Williamson, Dua, and Cheng (`arXiv:1808.05221`, 2019): 3D BCC cluster state, linear subsystem symmetries, and spurious 3D topological entanglement entropy.
  - Ruba and Yang (`arXiv:2204.06023`, 2024): homological invariants $Q^k(\mathfrak{C}) = \operatorname{Ext}^{k+1}_R(\overline{P/L}, R)$, finite free resolutions of length $\le D$, and $Q^{D-1} = 0$ for Lagrangian codes.
  - Grover, Turner, and Vishwanath (`arXiv:1108.4038`, 2011) and Castelnovo and Chamon (`arXiv:0804.3591`, 2008): 3D topological entanglement entropy, Euler characteristic cancellation, and 3D toric code spherical/toric geometries.
  - Ma et al. (`arXiv:1710.01744`, 2018), Shi and Lu (`arXiv:1705.09300`, 2018), and Shirley, Slagle, and Chen (`arXiv:1803.10426`, 2019): fracton entanglement entropy and cubic wireframe invariants.
  - Haah, Fidkowski, and Hastings (`arXiv:1812.01625`, 2023) and Chen and Kapustin (`arXiv:1807.07081`, 2019): exact generator and syzygy matrices for the nontrivial 3-fermion Walker–Wang 3D Clifford QCA and the non-CSS 3D fermionic toric code.
  - Haah (`arXiv:1305.6973`, 2013), Kim, Levin, Lin, Ranard, and Shi (`arXiv:2302.00689`, 2023), and Liang, Yang, Iosue, and Chen (`arXiv:2410.11942`, 2024).

## 2. Geometry Exploration and Counterexample Discovery

- Implemented exact infinite-volume boundary symplectic Gram matrix computations $S(R) = \frac{1}{2}\operatorname{rank}_{\mathbb{F}_p}(M^R_{\mathrm{bdry}})\ln p$ and cross-checked against direct periodic 3-torus stabilizer-group nullspaces $S(R) = (q|R| - \dim J_R)\ln p$.
- Tested four 3D candidate partitions across canonical topological, SPT/SSPT, QCA, and fracton models:
  1. Standard 3D solid torus (`SolidTor`): failed on 3D BCC cluster state ($4 \ln 2$), 3D plaquette planar SSPT ($2 \ln 2$), stacked 2D cluster states ($6 \ln 2$), and CNOT-deformed 3D toric code ($2 \ln 2$).
  2. Non-concave rectangular spherical shell ($w = 0$, `RectShell`): failed severely on 3D BCC cluster state ($10 \ln 2$ for $\mathbb{Z}_2$, $6 \ln 3$ for $\mathbb{Z}_3$), CNOT/CZ-deformed 3D toric code ($7 \ln 2$ for $\mathbb{Z}_2$, $3 \ln 3$ for $\mathbb{Z}_3$), diagonal/slanted cluster states ($16 \ln 2$, $10 \ln 2$), and coupled composite states ($4 \ln 2$ for `3D_TC+BCC_Coupled`, $8 \ln 2$ for `3D_BosTC+FermTC+BCC`).
  3. 1D-concave solid torus (`ConcTor`, concave in $y$ only, flat in $z$): eliminated 3D BCC cluster state sTEE ($0$), **but failed** on the 3D plaquette planar SSPT, which retained persistent spurious $I = 1 \ln 2$ due to $xz$-planar subsystem symmetries terminating on the flat $z$-cuts.
  4. **Anisotropic 3D concave spherical shell** ($S^2 \times I$ with full codimension-1 concavity in both $y$ and $z$, `ConcShell`): eliminated *every* spurious contribution across all 17 tested 3D models (including $\mathbb{Z}_3$ codes, non-CSS 3D fermionic toric code, HFH 3-fermion Walker–Wang QCA, planar/fractal/1-form SSPTs, diagonal/slanted cluster states, 15 random depth 4–6 FDQC trivial states, and coupled 8-qubit/site bosonic+fermionic toric + BCC composite models). Extended directly to 4D ($S^3 \times I$), eliminating spurious $14 \ln 2$ on the 4D BCC cluster state while yielding $1 \ln 2$ on the 4D 1-form toric code.

## 3. Proof Architecture and Dead Ends Resolved

During rigorous proof construction and line-by-line auditing, four critical obstacles surfaced and were resolved cleanly:

1. **Direct cut-avoidance fails on half-truncated boundary stabilizers**:
   - *Dead end*: Attempting to push the boundary excitation of a half-truncated stabilizer around $D_{\mathrm{cav}}$ directly without infinite-tube slicing fails even on the 2D cluster state.
   - *Resolution*: Adopted infinite hyperrectangular tube slicing $D'_{\mathrm{tube}} = \mathbb{Z} \times [t, t + 3L_\perp)^{D-1}$ with periodic slice operators $s_n$, outward radial pushing $t_n$, and exterior closure $t'_n$.

2. **Homogenization saturation subtlety in effective linear-equation bounds**:
   - *Dead end*: Homogenizing the submodule generators $\mathcal{G}_0$ in $R_0 = \mathbb{F}_p[x_1, \dots, x_D, t]$ risks missing elements in the saturation $M_A^h \supsetneq \langle (\mathcal{G}_0)^h \rangle$.
   - *Resolution*: Proved Lemma 3.1 directly via a deglex TOP Gröbner basis of $M_A \subset R_0^n$ without homogenization, yielding a clean bound $|e_i - \ell| \le D r' + B_A$.

3. **Absence of 2D braiding and presence of local relations ($\tau_1 \neq 0$) and higher charges in 3D+**:
   - *Dead end*: 2D proofs rely on relation-free stabilizer generators ($\tau_1 = 0$) and nondegenerate anyon braiding to construct 1D string operators and compress cocycles. Neither holds in 3D (where $\tau_1 \neq 0$, charges can be emergent fermions, and nontrivial 3D Clifford QCAs exist).
   - *Resolution*: Proved the **Universal $D$-Dimensional Frobenius Chain-Homotopy Theorem (Proposition 3.2)** from the Ruba–Yang finite free resolution of length $\le D$ using the characteristic-$p$ Frobenius identity $(x_i^{\pm L_i^{\mathrm{per}}} - 1)^{q_D} = x_i^{\pm L_i^*} - 1$. Combined with:
     - exact finite-dimensional $\mathbb{F}_p$-duality $K_{\mathrm{in}}^\perp = \pi_{D'_{\mathrm{in}}}(\operatorname{im}(\tau_1))$ to eliminate inner-cavity generators safely modulo relations (Proposition 4.1(3));
     - inductive hemisphere-cut exterior annihilation across all degrees $k = D-2, \dots, 0$ (Lemma 5.1);
     - direct infinite-volume algebraic orthogonality using Lemma 2.1(2) ($J_{ABC}^{\omega_{ABC}} = L|_{ABC}$), avoiding informal infinite-volume Uhlmann purifications in both Proposition 4.1(1) and Theorem 3.

4. **Non-contractible tube core blocks Gröbner re-decomposition of slice stabilizers**:
   - *Dead end*: Attempting to re-decompose each finite slice stabilizer $b'_{Bn}$ into local generators avoiding the central core $K$ fails on the 3D toric code because $H_1(\mathbb{Z}^3 \setminus K) \neq 0$ (a magnetic flux loop encircling $K$ cannot be written as a sum of plaquettes outside $K$).
   - *Resolution*: Eliminated Gröbner re-decomposition in Step 6 altogether by summing the finite slice stabilizers $b'_{Bn}$ directly (`S_B = \sum_{n=n_{\min}}^{n_{\max}} b'_{Bn} \in L`), where internal $t_n$ terms cancel telescopically and every $t'_n$ is supported strictly outside $D'_{\mathrm{tube}}$. To avoid any circular dependence between cavity length $L_x$ and transverse concavity $L_\perp$, proved the **1D PID Plücker-Duality Tube Bound (Lemma 3.4)**: $R_{\mathrm{tube}}(W) \le 2 r q W^{D-1}$ via Jacobi's complementary minor identity on column-reduced Popov bases over $\mathbb{F}_p[x_1]$, giving an acyclic threshold schedule $(L_\perp^{\min}, t^{\min}, L_x^{\min}(L_\perp))$.

## 4. Symbolic and Standalone Pure-Python Verification

- Symbolically verified the exact Laurent-polynomial chain-homotopy identities over $\mathbb{F}_p[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ for the 3D $\mathbb{Z}_2$ and $\mathbb{Z}_3$ toric codes, the non-CSS Chen–Kapustin 3D fermionic toric code, the $\mathbb{Z}_2$ and $\mathbb{Z}_3$ WDC 3D BCC cluster states, and the exact right-inverse $K^* h_1 = I_2$ for the HFH 3-fermion Walker–Wang QCA.
- Packaged all 5 verification suites into a single standalone, zero-dependency Python 3 script (`verify_all.py`). Replaced dense $O(n^3)$ $\mathbb{F}_p$ ($p > 2$) Gaussian elimination with exact minimum-degree Markowitz sparse elimination (cross-checked against dense elimination on random $\mathbb{F}_3$ and $\mathbb{F}_5$ skew-symmetric matrices in Suite 1) so the full verification suite reproduces all exact results rapidly in pure Python 3.
- Verified that `verify_all.py` completes with exit code 0 and prints `ALL CHECKS PASSED`, with exact stdout captured in `verification_output.txt`.
