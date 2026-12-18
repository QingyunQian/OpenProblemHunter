# Investigation & Verification Log — PC-004280

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 24 cited references (including Strachan `arXiv:2611.03089`, Cornean–Moldoveanu–Pillet *CMP* **331**, 261–295, 2014 / `arXiv:1305.4410`, Trushechkin–Merkli–Cresser–Anders, Cresser–Anders, Dereziński–Jakšić–Pillet, Benoist–Bruneau–Jakšić–Panati–Pillet, Könenberg–Merkli–Song, Jakšić–Pillet, Araki, Araki–Wyss, Araki–Moriya, Strasberg–Schaller–Schmidt–Esposito, and Jin–Zheng–Yan), verifying metadata against arXiv and CrossRef.
2. **Core Operator-Algebraic & Spectral Proofs (Propositions 1.1–1.2, Lemma 2.1, Theorems 1–4):**
   - Established the infinite-volume Klein $C^*$-isomorphism and Araki KMS thermodynamic limit of $\rho_{\mathrm{MFGS}}$.
   - Proved exact parity-reduced commutant equivalence and dark-mode / Weinstein–Aronszajn bound-state obstructions (Theorem 1).
   - Proved two explicit non-perturbative trace-norm equilibration regimes controlling arbitrary $U$ and non-perturbative tunneling without requiring either to be small: Regime I ($K$-mode Reaction-Coordinate continuum with arbitrary $\lambda \neq 0$, arbitrary $U$, arbitrary $\beta > 0$, no non-degeneracy assumption on $H_S$; Theorem 2) and Regime II (broad analytic non-secular continuum with arbitrary $U$ and arbitrary $\Gamma_\sigma > 0$, including $\Gamma_\sigma \gg U, \|H_S\|$; Theorem 3).
   - Worked out explicit spinful PH-symmetric SIAM, interacting DQD, and quadratic scattering benchmarks (Theorem 4).

## Independent Audit & Replay

- Audited all 24 references against opened arXiv/CrossRef records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` across all 7 symbolic, spectral, and $M=\infty$ fermionic HEOM verification modules with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.

## Revision (2026-12-19 — Physics Commons #3093 Needs-Changes)
- Re-scoped overall claim to `partial result` (Theorem 2 perturbative in residual RC width `kappa < kappa_0`; Theorem 3 high-temperature / wide-band asymptotic in `1/Lambda`).
- Restated Theorem 3 (Regime II) explicitly as a high-temperature / wide-band limit (`beta = tau0/Lambda -> 0`, forcing `beta ||H_S - mu N_S|| < pi/4`, `beta U << 1`, and leading GKSL stationary state `I/d_S`) and qualified 'arbitrary U, arbitrary Gamma' across abstract, Executive Summary, README, and Section 5.
- Fixed `verify_all.py` Module 4 Rouche boundary sampling with eigenvalue-centered fine grids + adaptive segment Lipschitz certification (`M_II_samp = 59.2061 >= 1/gamma_* = 58.29`, `M_II_cert = 61.0123`) and computed explicit threshold constants (`Lam_3 = 5319.9`, `C_contour = 2.194e+05`, `C_rem = 3.872e+05`, `Lam_0 = 3.701e+07`).
- Added Section 3.4 detailing literature attribution for Proposition 3.2, Proposition 4.1, and Lemma 4.2 vs. `[JP96, JP02, DJ03, DJP03, BBJPP26, DJP26, SSSE18]`.
