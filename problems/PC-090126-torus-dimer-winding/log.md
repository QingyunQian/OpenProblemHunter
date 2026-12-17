# Work Log — PC-90126 (Toric Dimer Winding $e$-Positivity)

## Phase 1 — Primary Literature Audit & Proposer Checker Replay
- Opened and read Pylyavskyy's LaTeX sources for `arXiv:2612.21013v1` (*Toric dimers and Schur positivity*, 13 Dec 2026) and `arXiv:2611.29860` (*Cylindrical dimers and monomial immanants*, v2, 15 Dec 2026).
- Downloaded and audited the proposer's reference checker `verify.py`, `crosscheck.py`, `cube.json`, and `README.md` (`DelicateNorman/pc-open-questions-20261216`, commit `b80a6e504d9850fd6f840338752a724aaa96d829`), confirming the exact benchmark polynomials $e_1 e_2 + 9 e_3$ (cube) and $6 e_2^2 + 72 e_1 e_3$ ($3 \times 4$ honeycomb).

## Phase 2 — Large-Scale Multi-Formulation Counterexample Search
- Built exact Python and C++ (`__int128`) enumeration and transfer-matrix harnesses across all equivalent formulations of Conjecture 1.3:
  - All twisted honeycombs $H(a, c, d)$ of index $N \le 12$ ($157{,}068$ checks), large transfer-matrix slices up to $H(3,0,70)$ and $H(6, c, 12)$, heavy-edge honeycombs ($r = 4, 5, 6$), and twisted 4-regular square grids $\mathrm{Sq}(a, c, d)$ ($38{,}652+$ checks).
  - $150$ random cellular bipartite torus maps ($35{,}291$ checks).
  - Extended affine $\widetilde{S}_n$ parabolic trace words (Python + C++ blitz and adversarial beam search up to $r = 6$ and $(r=5, k=2)$ with $\dim \mathcal{V}_x = 113{,}400$, $>127{,}000$ checks).
  - Factorized totally nonnegative loop matrices ($25{,}213$ checks) and smooth affine permutations ($593$ checks).
- Result across $>400{,}000$ exact checks: **0 counterexamples**.

## Phase 3 — Structural Obstructions & Proved Partial Theorems
- Identified the Stembridge 1992 Interval-Product barrier (`arXiv:2611.29860` Theorem 1.5): embedding annular bipartite graphs into $\mathbb{T}^2$ shows Conjecture 1.3 for all $r$ unconditionally implies Stembridge's 34-year-open conjecture for $r \ge 5$.
- Disproved term-by-term affine Kazhdan–Lusztig $e$-positivity already at $r = 3, k = 1$ using `arXiv:2612.21013v1` Lemma 3.6 ($\nu = (2,0,0) \implies e_1^2 - e_2$, $\nu = (2,1,0) \implies e_1 e_2 - e_3$).
- Proved **Theorem 1**: complete reduction of the $r = 3$ Toric Line Conjecture to all-$1$ slices of twisted honeycombs $H(\Lambda) = \mathbb{H}/\Lambda$ via Kuperberg local 3-color rules preserving the full 6-variable torus polynomial $Z_H(x, y)$ inside contractible disks.
- Proved **Theorem 2**: exact all-$d$ proof for every 3-column twisted honeycomb $H(3, c, d)$ ($c \in \{0,1,2\}$, $d \ge 1$) via exact commutation $W_1 T = T W_1$, $W_1^3 = e_3^{-1} I_6$, $2 \times 2$ Cardano block diagonalization with $\operatorname{tr}(T_u) = 2u$ and $-\det(T_u) = e_2 + e_1 u + 2u^2$, and positive Cayley–Hamilton recurrence.
- Analyzed $H(6, 0, d)$ ($k = 2$, $90 \times 90$ transfer matrix) and found genuinely interacting complex conjugate eigenvalues in the six $15$–$16$-dimensional cyclic blocks, pinpointing the exact barrier beyond $k = 1$.

## Phase 4 — Standalone Packaging & Final Verification
- Consolidated all verification checks into the standalone script `verify_all.py` (embedding the exact torus validator, elementary basis converter, twisted honeycomb builder, and negative controls with zero local imports).
- Verified `python3 verify_all.py` passes all assertions cleanly (exit code 0) and archived stdout in `verification_output.txt`.

## Revision on 17 December 2026

OpenAI Codex assisted with the response to [the referee](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007#issuecomment-7798119217). The referee identified the self-closing moves and provided the horizontal square and suggested loop weights. The revised proof retains oriented strands, handles the vertical constraint jointly and justifies the short-face step using the vertex rotations. The supplementary program enumerates the unsmoothed cubic examples and checks the full Laurent identities without relying on symbolic simplification.
