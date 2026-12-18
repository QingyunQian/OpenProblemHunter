# Investigation & Verification Log — PC-001820

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all three posing papers (`arXiv:2507.06954` / *Phys. Rev. A* **114**, 012203, 2026; `arXiv:2608.26474`; `arXiv:2610.10980`) plus 7 primary relativistic/non-Markovian collapse sources on arXiv (`2602.06845`, `1408.1273`, `0806.3101`, `0710.5489`, `0708.3624`, `quant-ph/9803062`, `quant-ph/0302164`) and verified 6 foundational bibliographic records via CrossRef/textbook citations.
2. **Core Mathematical Resolution (Theorems 1–5):**
   - Constructed the exact single-surface Born-rule ensemble family $\hat V_{\Sigma_0}^\Sigma[\phi; S]$ satisfying Tomonaga–Schwinger integrability, foliation independence, exact Born averaging, and exponential localization (Theorem 1).
   - Proved the exact Collapse–Martingale Dichotomy ruling out all consistent linear Gaussian collapse trajectories (Theorem 2).
   - Proved Tomonaga–Schwinger non-integrability of fixed-measure Girsanov-shifted nonlinear collapse equations via the exact $O(\gamma^{3/2})$ commutator (Theorem 3).
   - Proved the obstruction for adapted martingale-consistent linear Kraus unravelings via the operator-martingale bound, thin-bubble / quasi-static $|\rho_{12}|\to 1$ spacelike Bell bound, and the Lorentz-Invariant Light-Cone Recoherence Lemma (Theorem 4).
   - Proved mixed-state obstruction for causal auxiliary-space dilations and Paley–Wiener non-factorizability of the GDC and Pearle kernels (Theorem 5).

## Revision-1 Scope Refinement

- Withdrew `full solution` / `completely resolve` / `YES` and `model-independent` claims across `proof.md`, `README.md`, and `log.md`, framing Theorem 1 explicitly as a single-surface construction (not a trajectory unraveling) and Theorems 2–5 as a **partial no-go** across the four explicit classes and asymptotic hypotheses (noting that general state-dependent/nonlinear non-Girsanov unravelings and regimes outside the thin-bubble / $|\rho_{12}|\to 1$ and single-wavenumber limits remain open).
- Re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` (all 9 suites pass) and updated `SHA256SUMS`.

## Independent Audit & Replay

- Audited all references against arXiv and CrossRef records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` across all 9 symbolic and numerical suites with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
