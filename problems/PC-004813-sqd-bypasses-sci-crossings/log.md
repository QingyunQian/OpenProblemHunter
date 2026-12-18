# Investigation & Verification Log — PC-004813

## Summary of Research Progression

1. **Literature Verification:** Downloaded and opened the LaTeX sources of Kirby et al. (`arXiv:2603.03496`, posing paper), Yu et al. (`arXiv:2501.09702`, SKQD), Yamamoto et al. (`arXiv:2611.12672`), Kemmoku et al. (`arXiv:2604.09756`), and verified Robledo-Moreno et al. (`arXiv:2405.05068`).
2. **Physical Model Discovery & Loophole Elimination:**
   - Surveyed candidate condensed-matter and electronic-structure crossings (extended Hubbard, ionic Hubbard, frustrated ladders) and discovered the **Asymmetric Fano-BIC Double-Quantum-Dot–Superconducting-Island–Normal-Wire Hubbard Model** and its **4-electron interacting two-leg ladder extension**.
   - Verified zero symmetry loopholes: broken spatial permutation symmetry ($P_{01}$), identical $(N_\uparrow, N_\downarrow)$ and spin-singlet $S = 0$ on both branches, positive single-particle lock-in gap ($0.143570 > 0$) proving the crossing is strictly driven by two-body Cooper pairing, and full broken-symmetry robustness under $U_{\mathrm{dot}} > 0$ and $\delta t > 0$ (eliminating any exact dark-state conservation law).
3. **Analytical Theorems & Controlled Benchmarks:**
   - Proved Theorems 1–4 (Fano antiresonance, $r=2 \to r=3$ hop-shell crossing trapping all five SCI variants CIPSI / EN-PT2 CIPSI / HCI / ASCI / TrimCI, bright-gateway quantum Krylov bypass, and Lieb–Robinson $O(1)$-subspace scaling as $L_{\mathrm{drain}} \to \infty$).
   - Verified across 20–120 qubit chains (including explicit 2nd-order Suzuki–Trotter brickwork circuits and matched-budget Top-$D$ SKQD) and 24q/28q 4-electron interacting ladders (including strictly matched $D = 1{,}300$ broken-symmetry comparison).

## Independent Audit & Replay

- Verified all 5 arXiv citations directly against the opened sources and confirmed zero leaked paths/hosts/identifiers.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py` single-threaded from scratch: `ALL VERIFICATION CHECKS PASSED SUCCESSFULLY!` with exact reproduction of every physical energy, sparsity metric, SCI trapping error, and 100/100 SKQD win rate.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
