# PC-013737 — Does a Transparent Interface Imply Finite-Depth Channel Equivalence of Mixed Fixed Points?

This directory contains a rigorous **partial resolution, exact structural reduction, explicit nontrivial $\gamma_{\mathrm{LW}} > 0$ realization, and no-go metatheorem** for Physics Commons problem **PC-013737** (Conjecture 2 of Yang–Shi–Lee, *Phys. Rev. X* **16**, 041002, 2026).

## Summary of Results (Theorems 1–5)

1. **Theorem 1 (Unconditional Affirmative Resolution for $\gamma_{\mathrm{LW}} = 0$):** For any two exact 2D mixed-state bootstrap fixed points $\sigma^\alpha, \sigma^\beta$ at scale $l_0$ admitting an asymptotically transparent bubble ($\delta(r) \to 0$) with $\gamma_{\mathrm{LW}}(\sigma^\alpha) = 0$, we prove $\gamma_{\mathrm{LW}}(\sigma^\beta) = 0$ and construct explicit **depth-10, range-$O(l_0)$** local Petz-recovery circuits $\Phi_{\alpha\to\beta}$ and $\Phi_{\beta\to\alpha}$ (independent of bubble radius $R$) maintaining exact $\mathbf{P0} = \mathbf{M0} = \mathbf{M1} = 0$ at scale $\ge 4L$ after every layer, including across $\partial D_R$ under bulk truncation.
2. **Theorem 2 (Conditional Depth-4 Bubble-Merging Reduction for $\gamma_{\mathrm{LW}} > 0$):** Given scale-$L$ local exact transparent bubbles $\Omega_{\alpha\to\beta}, \Omega_{\beta\to\alpha}$ with matching straight walls plus the local saddle recombination state $\Omega_{\mathrm{saddle}}$, an explicit **depth-4, range-$O(L)$** local Petz-recovery circuit (`disjoint squares -> vertical strips -> horizontal bridges -> pocket erasure`) implements both directions with exact $\mathbf{P0} = \mathbf{M0} = \mathbf{M1} = 0$ after every layer including at $\partial D_R$.
3. **Theorem 3 (Explicit $\gamma_{\mathrm{LW}} = \frac{1}{2}\log 2 > 0$ Realization $\rho^e \leftrightarrow \rho^m$):** Using a universal commuting CSS stabilizer family $G(x,y; R_B)$, we execute Theorem 2 bidirectionally on a $24\times 24$ torus (1152 qubits) with pairwise-disjoint local Petz gates, exact complement marginal matching, and exact $\mathbf{P0} = \mathbf{M0} = \mathbf{M1} = 0$ and $\gamma_{\mathrm{LW}} = \frac{1}{2}\log 2$ across all 4 layers (contrasted with dry/wet boundaries matching Yang–Shi–Lee Table I).
4. **Theorem 4 (Arbitrary-Rate Asymptotic Wall Rigidity & Counterexample Obstructions):** Via universal rotated-Petz recovery (Junge–Renner–Sutter–Wilde–Winter 2018), any vanishing rate $\delta(r) \to 0$ enforces exact $\gamma_{\mathrm{LW}}(\sigma^\alpha) = \gamma_{\mathrm{LW}}(\sigma^\beta)$ and exact affine isomorphism $\Sigma(W|\sigma^\alpha) \cong \Sigma(W|\sigma^\beta)$ intertwining Dehn twists, rigorously obstructing $\rho^e$ vs $\rho^f$ (0/256 commuting GF(2) wall generators; Majorana framing anomaly) and $\rho^m(D_4)$ vs $\rho^m(Q_8)$ (identical static 22-point torus ICS, non-conjugate Dehn-twist cycle structures `[1^8, 2^5, 4^1]` vs `[1^8, 2^1, 4^3]`).
5. **Theorem 5 (Pure Markov-Merging No-Go Metatheorem & Layer Diagnostics):** Proves via a universal discrete Sturmian second-difference inequality $\Delta^2_W(i) \le +1$ and inside-out annulus orientation reversal that neither concave reverse bubbles nor saddle recombinations can be built purely by Markov merging from a single convex bubble $\Omega$—isolating the exact missing non-merging ingredient for unconditional $\gamma_{\mathrm{LW}} > 0$ resolution—and documents layer-by-layer spurious $\mathbf{M1}$ and non-colorability pitfalls.

## Contents

- `proof.md`: Complete proofs of Lemmas 1.1–1.2 and Theorems 1–5, verification table, and 23 verified references.
- `verify_all.py`: Deterministic, self-contained, warning-free Python verification suite covering all 8 algebraic and numerical tests.
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -B verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
