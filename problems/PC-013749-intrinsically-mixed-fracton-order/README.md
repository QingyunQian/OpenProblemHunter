# PC-013749 — Intrinsically Mixed Fracton Order Produced by Local Decoherence

This directory contains a complete algebraic formulation, explicit 3D bosonic lattice constructions, exact two-way finite-depth local quantum channel (FDLC) obstruction proofs, and exact GF(2)/Pauli lattice verification for Physics Commons problem **PC-013749** (*Intrinsically mixed fracton order produced by local decoherence*).

## Summary of Results

We answer **PC-013749** affirmatively via a general **dual-framing fermionic gauge decoherence** construction (Theorem 2.2) realized in two explicit 3D bosonic Pauli stabilizer lattice models:

1. **General Dual-Framing Mechanism (Theorem 2.2):** For any 3D bosonic spin model obtained by gauging a $\mathbb{Z}_2$ subsystem fermion parity symmetry with boundary map $\partial = (f_1,\dots,f_m)$ over $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ and framing splitting $M + M^\dagger = \partial^\dagger\partial$, the forward hopping operators $L_\sigma$ (from $M$) and opposite-framing noise operators $\tilde{L}_\sigma$ (from $M^\dagger$) strictly commute ($[L_\sigma, \tilde{L}_\tau] = 0$, $[\tilde{B}_\lambda^{(s)}, \tilde{L}_\tau] = 0$). The commuting finite-depth local Pauli channel $\mathcal{E}_p = \bigcirc_\sigma [(1-p)(\cdot) + p \tilde{L}_\sigma(\cdot)\tilde{L}_\sigma^\dagger]$ preserves all closed strong $L$-symmetries and six-step windmill self-statistics identically for all $p \in [0, 1]$, exponentially suppresses all pure-$X$ detectors as $(1-2p)^{|\operatorname{supp}(W_A)|}$, and at $p = 1/2$ yields the exact stabilizer mixed fixed point $\rho = d_{\mathcal{C}}^{-1}\Pi_{\mathcal{S}_{\mathrm{str}}}$ with subextensive classical memory $k_{\mathrm{cl}} = k_{\mathrm{pure}}$, zero quantum memory $k_q = 0$, and completely vanishing remote detection ($\Theta_{\mathrm{str}} \equiv 0$).
2. **Primary Flagship Model — Decohered Twisted Haah's Code $\rho_{\mathrm{Haah}}^F$ (Type-II Fractal IMFO):** $m = 2$ qubits/site, channel depth $\le 54$, canonical all-plus $\tilde{B}_\lambda$ of weight 46 ($38X, 6Y, 2Z$, guaranteeing $-I \notin \mathcal{S}_0$ on all even and odd tori). A self-contained 4-line proof of Haah's No-Strings Theorem (via an explicit $\mathbb{F}_4(t)$ homomorphism) establishes that $S_{\mathrm{str}}(\rho_{\mathrm{Haah}}^F) \cong R/I$ contains **zero** mobile particles, planons, or lineons, while the transparent fracton $a^* = [1]$ exhibits fermionic fractal windmill self-statistics $U_\theta = -1$ in all three coordinate planes ($yz, zx, xy$) with exact full-Pauli origin-cleaning strong symmetries.
3. **Complementary Model — Decohered Fermionic X-Cube $\rho_{\mathrm{fXC}}$ (Type-I Foliated IMFO):** $m = 3$ edge qubits/cell, channel depth $\le 81$, reachable by an FDLC even from the ordinary bosonic X-cube ground state. Retains transparent fermionic foliated fractons ($\theta_f = -1$ in all four tetrahedral orientations) while every surviving dipole planon is strictly bosonic ($\theta(d_\mu) = +1$).
4. **Complete Two-Way FDLC Non-Equivalence (Theorems A, B, C):** Using the Local Twirling Lemma (Theorem 4.3), pure-marginal factorization and Uhlmann's theorem, $\mathcal{N} \circ \mathcal{E}_{1/2}$ pullback combined with Haah's No-Strings Theorem and 2D-slab exactness (Theorem 4.5), and the 6-step finite-light-cone Windmill Breakability Lemma with origin-cleaning (Theorem 4.6), we prove rigorously that $\rho_{\mathrm{Haah}}^F$ cannot be mapped to and from any pure 3D gapped ground state, nor any tensor product $|\Phi\rangle\langle\Phi|_P \otimes \rho_{\mathrm{mob}} \otimes \bigotimes_\alpha \rho_{\mathrm{2D}}^{(\alpha)}$ of a pure 3D gapped state with conventional 3D mobile mixed-state topological orders or decoupled 2D layers, by finite-depth local quantum channels.

## Contents

- `proof.md`: Complete self-contained algebraic framework, explicit lattice models, proofs of Theorems 2.2, 4.3, 4.5, 4.6, and 18 verified references.
- `verify_all.py`: Deterministic, self-contained, warning-free Python GF(2)/Pauli lattice verification suite (6 suites, runs in ~1.1 s under `python3 -W error -B`).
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
