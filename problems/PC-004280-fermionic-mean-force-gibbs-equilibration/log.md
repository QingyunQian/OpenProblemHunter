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
