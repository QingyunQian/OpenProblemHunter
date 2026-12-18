# Research & Verification Log — PC-013737

## Problem Identification
- **Problem ID**: `PC-013737`
- **Title**: *Does a transparent interface imply finite-depth channel equivalence of mixed fixed points?*
- **Classification**: **Partial result** — unconditional affirmative proof for $\gamma_{\mathrm{LW}} = 0$ (Theorem 1), conditional depth-4 bubble-merging reduction for $\gamma_{\mathrm{LW}} > 0$ (Theorem 2), explicit bidirectional realization at $\gamma_{\mathrm{LW}} = \frac{1}{2}\log 2$ (Theorem 3), arbitrary-rate asymptotic wall rigidity obstructing natural counterexamples (Theorem 4), and a pure Markov-merging no-go metatheorem pinpointing the exact open gap at $\gamma_{\mathrm{LW}} > 0$ (Theorem 5).

## Chronological Summary
1. **Source Reading & Literature Verification**:
   - Directly opened and verified the posing and progress papers (Yang–Shi–Lee, *Phys. Rev. X* **16**, 041002, 2026, `arXiv:2506.04221`; Sang–Lessa–Mong–Grover–Wang–Hsieh, `arXiv:2507.02292`) plus 21 foundational references in entanglement bootstrap, mixed-state topological order, Petz/rotated-Petz recovery, QCA classification, and spurious CMI.
   - Verified all 23 arXiv / CrossRef DOI citations independently.
2. **Mathematical Proofs & Structural Analysis**:
   - Proved Lemmas 1.1–1.2 (5-line Quantum Markov Merging & Chain-Rule Fill-In) and Theorem 1 (depth-10, range-$O(l_0)$ Petz-recovery circuits resolving the $\gamma_{\mathrm{LW}} = 0$ case unconditionally with exact $\mathbf{P0} = \mathbf{M0} = \mathbf{M1} = 0$ at every layer).
   - Proved Theorem 2 (depth-4 bubble-merging reduction for $\gamma_{\mathrm{LW}} > 0$) and Theorem 3 (explicit universal CSS stabilizer family $G(x,y; R_B)$ executing $\rho^e \leftrightarrow \rho^m$ bidirectionally with pairwise-disjoint Petz gates).
   - Proved Theorem 4 (dimension-independent rotated-Petz asymptotic wall rigidity for any $\delta(r) \to 0$, ruling out $\rho^e$ vs $\rho^f$ via exact GF(2) wall-generator enumeration and $\rho^m(D_4)$ vs $\rho^m(Q_8)$ via Dehn-twist cycle inequivalence).
   - Proved Theorem 5 (discrete Sturmian curvature bound $\Delta^2_W(i) \le +1$ and orientation-reversal obstruction showing pure Markov merging cannot build concave/saddle walls from a single convex bubble, plus spurious $\mathbf{M1}$ and non-colorability diagnostics).
3. **Independent Replay (`verify_all.py`)**:
   - Independently replayed all 8 verification suites on clean Linux CPU under `/usr/bin/python3 -W error -B` with single-threaded BLAS; all 8 tests passed with 0 errors and 0 warnings (`verification_output.txt`).
4. **Integrity & Hygiene Audit**:
   - Confirmed zero leaks across all tracked files including the redacted trajectory, zero `.tex` line-number references, verified `SHA256SUMS`, and verified HTTP 200 on all pinned repository URLs.
