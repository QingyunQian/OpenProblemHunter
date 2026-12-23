# PC-013749 — Intrinsically Mixed Fracton Order Produced by Local Decoherence

This is a partial result for PC-013749. Theorem C now excludes convex mixtures of uniformly bounded-depth preparations, including classically correlated memories. Theorem D now excludes exact two-way conversion to **any pure state**, even with a separate mixed factor in that convex class. Section 4.6 extends the exclusion to two vanishing global trace-distance errors for bounded local dimensions and uniform circuit radii. The comparison with unrestricted additional mixed factors remains open.

## Summary of Results

We study a general **dual-framing fermionic gauge decoherence** construction (Theorem 2.2) realized in two explicit 3D bosonic Pauli stabilizer lattice models:

1. **General Dual-Framing Mechanism (Theorem 2.2):** For any 3D bosonic spin model obtained by gauging a $`\mathbb{Z}_2`$ subsystem fermion parity symmetry with boundary map $`\partial = (f_1,\dots,f_m)`$ over $`R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]`$ and framing splitting $M + M^\dagger = \partial^\dagger\partial$, the forward hopping operators $`L_\sigma`$ (from $`M`$) and opposite-framing noise operators $`\tilde{L}_\sigma`$ (from $`M^\dagger`$) strictly commute ($`[L_\sigma, \tilde{L}_\tau] = 0`$, $`[\tilde{B}_\lambda^{(s)}, \tilde{L}_\tau] = 0`$). The commuting finite-depth local Pauli channel $`\mathcal{E}_p = \bigcirc_\sigma [(1-p)(\cdot) + p \tilde{L}_\sigma(\cdot)\tilde{L}_\sigma^\dagger]`$ preserves all closed strong $`L`$-symmetries and six-step windmill self-statistics identically for all $`p \in [0, 1]`$, exponentially suppresses all pure-$`X`$ detectors as $`(1-2p)^{|\operatorname{supp}(W_A)|}`$, and at $p = 1/2$ yields the exact stabilizer mixed fixed point $`\rho = d_{\mathcal{C}}^{-1}\Pi_{\mathcal{S}_{\mathrm{str}}}`$ with subextensive classical memory $`k_{\mathrm{cl}} = k_{\mathrm{pure}}`$, zero quantum memory $`k_q = 0`$, and completely vanishing remote detection ($`\Theta_{\mathrm{str}} \equiv 0`$).
2. **Primary Flagship Model — Decohered Twisted Haah's Code $`\rho_{\mathrm{Haah}}^F`$ (Type-II Fractal IMFO):** $m = 2$ qubits/site, channel depth $\le 54$, canonical all-plus $`\tilde{B}_\lambda`$ of weight 46 ($`38X, 6Y, 2Z`$) in the infinite-lattice convention. For existence on arbitrary tori take consistent simultaneous eigenvalue signs as in §4.5. A self-contained 4-line proof of Haah's No-Strings Theorem (via an explicit $`\mathbb{F}_4(t)`$ homomorphism) establishes that $`S_{\mathrm{str}}(\rho_{\mathrm{Haah}}^F) \cong R/I`$ contains **zero** mobile particles, planons, or lineons, while the transparent fracton $`a^* = [1]`$ exhibits fermionic fractal windmill self-statistics $`U_\theta = -1`$ in all three coordinate planes ($`yz, zx, xy`$) with exact full-Pauli origin-cleaning strong symmetries.
3. **Complementary Model — Decohered Fermionic X-Cube $`\rho_{\mathrm{fXC}}`$ (Type-I Foliated IMFO):** $m = 3$ edge qubits/cell, channel depth $\le 81$, reachable by an FDLC even from the ordinary bosonic X-cube ground state. Retains transparent fermionic foliated fractons ($`\theta_f = -1`$ in all four tetrahedral orientations) while every surviving dipole planon is strictly bosonic ($`\theta(d_\mu) = +1`$).
4. **Revised channel obstruction.** The proof in §4.4 bounds trace distance below by 1/15552 against a convex hull. The finite Pauli checks test ingredients of this proof, not a classification of conventional orders.

## Contents

- `proof.md`: Algebraic framework, explicit lattice models, construction and channel obstructions. Read §4.5 for the exact pure-factor argument. The older reference-classification arguments are withdrawn.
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

Run `python3 -W error -B endpoints.py` for exact small-instance checks of the Pauli commutant and the purification split. [Output](endpoints.txt). These checks cannot establish the asymptotic theorem. The original log and trajectory describe an earlier scope. See the dated amendment at the end of the log.

Verify checksums with

```bash
shasum -a 256 -c SHA256SUMS
```
