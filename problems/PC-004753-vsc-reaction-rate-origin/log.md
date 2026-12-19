# Investigation & Verification Log — PC-004753

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 3 posing sources (`arXiv:2509.10111`, `arXiv:2606.31932` + SI, and Huo group ARPC ChemRxiv `DOI:10.26434/chemrxiv-2025-x1smr`) plus 10 primary arXiv/OA papers and 14 CrossRef/OpenAlex-verified experimental and theoretical references (27 total).
2. **Core Analytical & Numerical Resolution (Theorems 1–4):**
   - Proved exact classical TST invariance (with $H_{\mathrm{DSE}}$ retained) and non-resonant $O(1/N)$ quantum Matsubara TST scaling (Theorem 1).
   - Proved the exact collective Schur-complement effective bath and cooperative overlap factorization $\alpha_{\mathrm{overlap}}$ ($\mathbb{E}[\alpha_{\mathrm{overlap}}] = 1/N$ for all finite $N$), cross-checked directly against 12,000-trajectory $(N+1)$-body BAOAB reactive-flux MD and full-Hilbert-space Colbert–Miller DVR Lindblad dynamics (Theorem 2).
   - Derived the full 3D multimode planar Fabry–Pérot contour-deformed Sommerfeld dyadic Green's function bound ($F_{P,\parallel}^{\max}=3$, $|\Delta k_{\mathrm{FP}}/k_{\mathrm{bulk}}| \lesssim 10^{-12}\text{--}10^{-10}$ in macroscopic IR cavities vs. $O(1)$ in $10\text{--}30\text{ nm}^3$ nanocavities) (Theorem 3).
   - Solved the exact non-secular $(N+1)$-mode open quantum dynamics of collective London-dispersion catalysis (`arXiv:2606.31932`) up to $N=65{,}536$, proving exact Diagonal-vs-Coherence Variance Conservation ($1 + 0.02421/N$) and (over `n_real = 40` disorder realizations) convergence of $N\,\Delta\gamma_A/\gamma_v$ to $367.1 \pm 1.7$ vs. analytical Eq. (31) $N_\star = 363.9$ (`k_res/k_free = 1.000428 ± 0.000002` at $N=65{,}536$) (Theorem 4).

## Independent Audit & Replay

- Audited all 27 references against opened arXiv/ChemRxiv/CrossRef records, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py` across all 7 verification parts with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
- Revision 1: narrowed claim to a partial model-level contribution; attributed Theorems 1–3 explicitly to Li–Nitzan–Subotnik (`2002.09977`), Campos-Gonzalez-Angulo–Yuen-Zhou (`2003.06247`), and Du–Poh–Yuen-Zhou (`2211.05820`); clarified the generic Purcell heuristic bound and reduced 3-state switching model; upgraded Part 6E to `n_real = 40` disorder averaging across all 8 `N` values converging to Eq. (31) $N_\star = 363.9$.
- Revision 2: added Part 6F directly validating the reduced 3-state switching model against full $(N+1)$-mode non-secular reactive Lindblad dynamics (`0+1` sector for $N = 2\dots 12$, `0+1+2` Fock convergence for $N = 2\dots 6$ matching `3st` within `0.08%–2.48%`, linear-in-$\bar{n}$ Lyapunov cross-check to `1.30e-4–4.25e-4`, and unblocked 1-excitation Lyapunov scaling for $N = 2\dots 128$ matching `3st` within `0.09%–0.60%` for $N = 8\dots 128$ on `loc` while confirming monotonic collapse of `fullC6`: `2.4024 -> 1.3284`). Updated Theorem 4B wording to separate exact Schur-complement $\Delta\gamma_A/\gamma_v$ scaling, direct small-$N$ reactive validation, and validated large-$N$ reduced-switching extrapolation; re-ran full `verify_all.py` with `-W error -B` (`85.74 s`, all 7 parts PASS).
