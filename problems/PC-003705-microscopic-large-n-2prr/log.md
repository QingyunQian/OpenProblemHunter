# Research and Verification Log — PC-3705 (`PC-003705`)

## Objective
Determine whether there exists a microscopic large-$N$ theory whose leading large-$N$ four-point scattering amplitude in a scattering channel reproduces the four-dimensional crossing-symmetric 2PRR (parquet) scalar amplitude with its $\frac{\lambda}{4!}\phi^4$ weights, and characterize the fate of multiparticle unitarity cuts.

## Chronological Summary of Investigation

1. **Primary Source Audit:**
   - Downloaded and inspected full LaTeX sources and figures of `arXiv:2601.22145` (Gümüş, Leflot, Tourkine, Zhiboedov, 2026), `arXiv:2303.08839` (Tourkine & Zhiboedov, 2023), `arXiv:hep-th/9605005` (Aref'eva & Zubarev, 1996 — confirming coauthor A. P. Zubarev), and `arXiv:2209.12200` (Green & Ainsworth, 2022, Kraichnan stochastic-copy Hamiltonian for fermionic parquet), plus verified abstracts of `arXiv:1611.08915` (Klebanov & Tarnopolsky, 2017) and `arXiv:1812.06997` (Korchemsky, 2019).
   - Extracted the exact graphical 2PRR recursion definition, the 0–3 loop diagrams (`diagrams2.pdf`), the four-particle Bose-symmetry cut (`bose-4-pt.pdf`), and the exact graph census (`Table 1` of `arXiv:2303.08839`).

2. **Exact Combinatorial Enumeration ($V = 1, \dots, 5$, 0–4 Loops):**
   - Built canonical multigraph enumerator and recursive 2PRR/planarity classifier.
   - Initial enumeration gave 27 graphs (24 planar, 19 2PRR) at $V=5$; inspecting all non-2PRR adjacency matrices identified the single extra graph (`#6`: 1-loop triangle with a 2-loop zero-momentum snail/tadpole attached at one vertex). Excluding snail subdiagrams reproduced Table 1 of `arXiv:2303.08839` identically: All `1, 1, 2, 8, 26`, Planar `1, 1, 2, 7, 23`, 2PRR `1, 1, 2, 6, 19`.
   - Computed exact rational symmetry factors $1/S_G$ and crossing counts for all topologies through 3 loops and verified the 4-loop planar cross $W_4$ (`#cross = 3`, $1/S = 1$).

3. **Discovery of Algebraic Unitarity Obstructions (Theorems 3A, 3B, 3C):**
   - Analyzed general unitary local quartic scalar theories $\lambda \in \mathrm{Sym}^4(\mathbb{R}^D)$ in arbitrary normalized channels $|C\rangle \in \mathcal{H}_1 \otimes \mathcal{H}_1$ (symmetric or non-symmetric) and probability ensembles $\mu(\lambda)$.
   - Derived the exact 1-loop crossing–sunset bound $|\mathbb{E}[w_{1,t}]| \le \sqrt{\mathbb{E}[w_{\mathrm{sunset}}^{(1)}]\mathbb{E}[w_{\mathrm{sunset}}^{(2)}]}$ (Theorem 3A) and 2-loop wineglass–frog–sunset bound $|\mathbb{E}[w_{\mathrm{wg}}]|^2 \le \mathbb{E}[w_{\mathrm{frog},s}]\mathbb{E}[w_{\mathrm{sunset}}^{(2)}]$ (Theorem 3B), showing that matching 0–2 loops alone forces $w_{\mathrm{sunset}} \ge 1$ and $w_{\mathrm{frog}} > 0$ (ruling out bare-propagator realizations of both Feynman-2PRR and dispersive AM-2PRR).
   - Derived the exact $10 \times 10$ four-particle unitarity Gram matrix $G = \mathbb{E}[(\langle v_\alpha | v_\beta \rangle)] \succeq 0$ over the 4 Type-$A$ and 6 Type-$B$ tree-level $2\to 4$ amplitudes, and explicitly block-diagonalized it into $S_4$ irreps ($1_A\oplus 1_B$, $3_A\oplus 3_B$, $2_B$). Proved that pure 2PRR has 4 negative eigenvalues ($\frac{5-\sqrt{97}}{2}, -1, -1, -1$), dressed crossing-symmetric parquet uniquely pins $w_{K_4} = 1$, and suppressing $K_4$ to $0$ forces $w_{\mathrm{frog}} \ge 9$.

4. **Discovery of Direct 3-Loop 4-Particle Unitarity Violation & AM-2PRR vs. Feynman-2PRR Discrepancy (Theorems 1 and 2):**
   - Verified by exact Cutkosky counting that the 100 pairings of the 10 $2\to 4$ trees map bijectively onto `FROG(4)`, `EYE(12)`, `KITE(48)`, `AKS(12)`, and `K4(24)`.
   - Proved that on $\Phi_4$, Type-$A$ propagators are strictly positive ($f_{A_i} = +\frac{1}{8m^2}$ at threshold) while Type-$B$ propagators are strictly negative ($f_{B_{ij}} = -\frac{1}{4m^2} = -2 f_{A_i}$ at threshold), yielding exact threshold ratios $(+4):(+12):(-96):(+48):(+96)$.
   - Discovered that Feynman-graph 2PRR (`EYE+KITE+AKS` $= -36 < 0$) and dressed-2PRR (`FROG+EYE+KITE+AKS` $= -32 < 0$) directly violate $|S_0(s)| \le 1$ and $\operatorname{Im}_{4\text{-body}} T(s,0) \ge 0$ at $O(\lambda^4)$, providing a completely model-independent no-go theorem for all unitary QFTs.
   - Identified the exact source of the 3-loop divergence between Feynman-graph 2PRR and dispersive Atkinson–Mandelstam 2PRR (`arXiv:2601.22145`, Eq. (2.23)): `EYE` and `KITE` have $\rho(s,t) \equiv 0$ yet nonzero negative $s$-channel 4-particle cuts omitted from Appendix C of `arXiv:2303.08839`.
   - Verified 4D four-body phase-space integrals across $s/m^2 \in [16.05, 3000]$ (matching `arXiv:2303.08839` Eq. (C.27) to $0.033\%$ at $s=30m^2$), confirming $\eta_{0,\mathrm{Feyn\text{-}2PRR}}^{(3)}(s) < 0$ and $\eta_{0,\mathrm{Dress\text{-}2PRR}}^{(3)}(s) < 0$ at every energy tested and full rank 5 via SVD.

5. **Standard Large-$N$ Models and Sharpness Checks (Theorem 4 and Proposition 5):**
   - Verified $O(N)$ vector singlet, exact planar large-$N$ Hermitian matrix Gram matrices ($C_{\mathrm{ord}}$ ratios $3:1:\frac{1}{2}:\frac{1}{2}:1:0:0$ and $C_{\mathrm{sym}}$ ratios $6:2:1:1:1:1:0$, both saturating $\det B_1 = 0$), general $O(N)^r$ crossing-symmetric $(k,k,k)$ tensor color-loop theorem ($3k$ melon loops vs. $k$ bubble loops, pillow generation), and Hermitian bosonic Kraichnan random-phase ensembles on $\mathbb{Z}_6$ and $\mathbb{Z}_8$.
   - Constructed machine-precision ($< 10^{-14}$) non-unitary witnesses at $D=3$ (both complex non-Hermitian and real-coupling single-ghost $\eta = \mathrm{diag}(+1,+1,-1)$), proving unitarity is the exact sharp obstruction at 3 loops.

6. **Final Verification:**
   - Consolidated all 7 checks into `verify_all.py` and executed cleanly; all 7 checks passed (`ALL 7 INDEPENDENT VERIFICATION CHECKS PASSED`).
