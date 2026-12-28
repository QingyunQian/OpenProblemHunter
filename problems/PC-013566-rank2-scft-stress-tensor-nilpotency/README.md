# PC-013566: Which Rank-Two 4d $\mathcal{N}=2$ SCFTs Have Stress-Tensor Nilpotency Index Three

- **Problem ID:** `PC-013566` (`PC-13566`)
- **Primary Reference:** A. Deb, C. Meneghelli, and L. Rastelli, *The Nilpotency Index for 4d $\mathcal{N}=2$ SCFTs*, JHEP 12 (2026) 092 (`https://arxiv.org/abs/2503.05975`, Sec. 1)
- **Author:** Qingyun Qian (`The Hong Kong University of Science and Technology (Guangzhou)`)

## Summary of Results

1. **All four highlighted unproved theories of `2503.05975` unconditionally have $\mathfrak{n} = 3$:**
   We prove $T^2 \notin C_2(V)$ and construct exact rational ($\mathbb{Q}$) weight-six null vectors $T^3 + \phi = 0$ ($\phi \in C_2(V)$), exhaustively certified over exact $\mathbb{Q}$, for:
   - `#60` $\mathcal{N}=4$ $SU(3)$ SYM ($\mathcal{W}_{I_2(3)}$, $c = -24$, 26-term null identically zero in $\beta\gamma bc$ Fock space),
   - `#12` Conformal $\mathcal{N}=2$ $SU(3)$ SQCD ($N_f = 6$, $c = -34$, 22-term $C$-symmetric null),
   - `#11` Deligne rank-two $\mathfrak{d}_4$ ($USp(4)+4\mathbf{F}+1\mathbf{AS}$, $c = -41$, 23-term universal null),
   - `#13` Five-punctured genus-zero $A_1$ class-$\mathcal{S}$ theory ($c = -26$, 11-term null).
2. **Additional exact $\mathfrak{n} = 3$ proofs across pure-affine and Deligne rank-two families:**
   - Exact analytical weight-4 determinant theorem $\det M_4(d, h^\vee, k) = 4dk^3[(6k+h^\vee)c + 12k - 10h^\vee]$ proving $T^2 \notin C_2$ for all four pure-affine rank-two theories (`#19 (A_1,D_5)`, `#15 D_2(SU(5))`, `#10 USp(4)+6F`, `#3 D_1^{20}(E_8)`), paired with exact 7-term weight-six nulls (direct residue-certified for `sl(2)_{-8/5}`, `sl(5)_{-5/2}`, `so(12)_{-4}`, and via the exact universal symbolic $10 \times 8$ matrix $M_{\mathrm{sym}}(d, h^\vee, k)$ cross-validated on held-out `so(9)_{-3}` for $D_1^{20}(E_8) = L_{-10}(\mathfrak{e}_8)$).
   - Explicit exact-$\mathbb{Q}$ nulls for `#18` Rank-2 $H_0$ (8-term), `#16` Deligne $\mathfrak{a}_1$ (23-term), `#14` Deligne $\mathfrak{a}_2$ (critical $k_1=-2, k_2=-3$, 23-term), and Deligne $\mathfrak{g}_2$ ($h^\vee=4$, 23-term), together with the exact universal closed-form rational functions of $h^\vee$ extending smoothly to `#7 E_6`, `#4 E_7`, and `#1 E_8`.
3. **Unconditional exact-$\mathbb{Q}$ $\mathfrak{n} \ge 4$ obstruction proofs and Macdonald PLog false-positive discovery:**
   - Unconditional proofs of $T^3 \notin C_2(V)$ ($\mathfrak{n} \ge 4$) for `#38` $SU(3)+1\mathbf{F}+1\mathbf{S}$ (exact 34-field BRST complex, $205 \times 205$ exact $\mathbb{Q}$ Gram matrix, uncovering the unique mixing relation $T^3 - \frac{8925}{3988} T\Lambda^-_+\Lambda^+_- - \frac{3039}{3988} T\Lambda^-_-\Lambda^+_+ \in C_2$), `#56` $\mathcal{N}=4$ $USp(4)$, `#68` $\mathcal{N}=4$ $G_2$ (and all $\mathcal{W}_{I_2(p \ge 6)}$), `#69` Higgsless $USp(4)+\frac{1}{2}\mathbf{16}$, and `#55` $\widehat{\mathcal{T}}_{A_2,4}$ (Arakawa–Moreau Theorem 9.11).
   - Demonstrates that a flavor-singlet $-1 \cdot q^6 \mathsf{T}^3$ Macdonald PLog entry can be a **false positive** whenever spin-2 fermionic $\mathcal{D}/\bar{\mathcal{D}}$ generators ($\Lambda^\pm$ / $L^\pm$) supply non-$C_2$ composites $T \Lambda^- \Lambda^+$ / $T L^+ L^-$ mixing with $T^3$.
4. **Complete 71-theory classification & characterization theorem:**
   Across all 71 interacting indecomposable rank-two 4d $\mathcal{N}=2$ SCFTs in Martone (`2102.02443`, 68 theories excluding decomposable `#32`) plus Argyres–Martone II (`2209.09911`, 3 new theories $\mathcal{T}_{\{4,10\}_{1,2,3}}$), the $\mathfrak{n} = 3$ locus is **precisely** the 22-theory set $\text{Series 1 } (\#1\text{–}\#21) \cup \{\#60\ \mathcal{N}=4\ SU(3)\}$, characterized 1-to-1 by untwisted minimal-charge $\mathfrak{n} \le 2$ codimension-1 Coulomb-branch strata and (for pure $\mathcal{N}=4$) a single irreducible simply-laced singular locus.

## Files

- `proof.md` — Complete mathematical proof, explicit exact-$\mathbb{Q}$ null vectors, obstruction proofs, Macdonald PLogs, and 71-theory master classification table.
- `verify_all.py` — Standalone exact rational ($\mathbb{Q}$) replay script (Python 3 stdlib + `sympy`; zero external files, zero floating-point approximations) verifying all 12 suites from first principles.
- `verification_output.txt` — Complete stdout captured from running `python3 verify_all.py`.
- `log.md` — Concise research log of dead ends, pivots, and key algebraic breakthroughs.
- `trace/session_trajectory_redacted.jsonl` — Full chronological redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — SHA-256 integrity manifest of all committed files.
