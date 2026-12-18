# Investigation & Verification Log — PC-003612

## Summary of Research Progression

1. **Literature Verification:** Downloaded and directly opened all 7 cited references (`arXiv:2605.24738`, `2209.03552`, `2205.09366`, `2303.00726`, `2311.13592`, `2205.05150`, `2411.10435`), verifying exact overlapping-nonlocality and lateral-spreading formulations.
2. **Exact Cut Factorization, Confinement, Passivity, & Reciprocity Conditions (Theorems 1A–1B & Proposition 1A):**
   - Proved Redheffer star-product factorization across separating planes, exterior bypass at $h = 0$, open-cladding logarithmic creeping-wave $\epsilon$-rank, and the three sharp efficiency/reflection/reciprocity regimes **(E1)–(E3)** with explicit Y-splitter and circulator counterexamples.
3. **Ermakov–Pinney Collar Bound, Resonant-Tunneling Necessity, & Exact 2D $\frac{4\alpha}{\pi}$ Correction (Theorems 2A–2D & Proposition 2B):**
   - Derived the exact Ermakov–Pinney energy–flux singular-value bound, demonstrated 3-mode lossless resonant tunneling across an $N_{\mathrm{prop}} = 0$ barrier ($|T_m| = 1.000000000$), proved 1D inhomogeneous TM/TE Courant–Fischer bounds, and derived the exact 2D cut-area bound with the $\frac{4\alpha}{\pi}$ polarization/disk correction.
4. **Lateral-Spreading Poynting–Dwell-Time & Sturm–Krein Bounds (Theorems 3A–3B & Proposition 3A):**
   - Proved the exact Poynting-moment / dwell-time lateral-spreading bound, verified a full-wave 2D Maxwell TIR guided-mode-resonance counterexample ($\Delta W = 3.76\,h$, $\Gamma_{\mathrm{dwell}} = 63.1$), and proved the resonance-immune $\mathrm{SL}(2,\mathbb{R})$ Sturm–Krein bound for arbitrary 1D layered slabs.

## Independent Audit & Replay

- Verified all 7 references against opened arXiv sources and confirmed zero unverified locators or leaks.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py` from scratch: all 6 verification suites passed cleanly with **0 violations**.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
