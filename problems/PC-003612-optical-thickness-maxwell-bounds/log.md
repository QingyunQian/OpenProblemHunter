# Investigation & Verification Log — PC-003612

## Summary of Research Progression

1. **Literature Verification:** Downloaded and directly opened all 7 cited references (`arXiv:2605.24738`, `2209.03552`, `2205.09366`, `2303.00726`, `2311.13592`, `2205.05150`, `2411.10435`), verifying exact overlapping-nonlocality and lateral-spreading formulations.
2. **Exact Cut Factorization, Confinement, Passivity, & Reciprocity Conditions (Theorems 1A–1B & Proposition 1A):**
   - Proved Redheffer star-product factorization across separating planes, exterior bypass at $h = 0$, open-cladding logarithmic creeping-wave $\epsilon$-rank, and the three sharp efficiency/reflection/reciprocity regimes **(E1)–(E3)** with explicit Y-splitter and circulator counterexamples.
3. **Ermakov–Pinney Collar Bound, Resonant-Tunneling Necessity, 1D/2D Cut Bounds, & Slab-Waveguide Tightness (Theorems 2A–2D, Corollary 2C, Propositions 2B–2C):**
   - Proved Theorem 2A cleanly without $\varepsilon$-weighted cross terms by using strictly $L^2$-additive longitudinal-gradient ($M_1 \succeq \Psi(\kappa_m\Delta x)M_{J,0}$) and unweighted electric energies for decoupled $x$-invariant collars (2D TM with uniform $\varepsilon'' \ge 0$, lossless 2D TE $\varepsilon(z)$ / homogeneous lossy TE), plus a dedicated non-modal Poincaré/Ermakov–Pinney proof (Part 2) for arbitrary $(x,z)$-varying lossy sub-cutoff 2D TM collars ($N_{\mathrm{prop}}^{\mathrm{TM}}(n_{\max})=0$, $r=0$), leaving coupled multi-mode ($N_{\mathrm{prop}} \ge 1$) collars with spatially varying $\operatorname{Im}\varepsilon(z)$ or $(x,z)$-varying $\varepsilon$ explicitly open. Demonstrated 3-mode lossless resonant tunneling across an $N_{\mathrm{prop}} = 0$ barrier ($|T_m| = 1.000000000$), proved non-asymptotic 1D inhomogeneous TM/TE Courant–Fischer bounds with polarization count $g_p \in \{1, 2\}$ (separate from the posed $k$-space fraction $\alpha \in (0, 1]$), proved the non-asymptotic rectangular 2D cut-area bound plus conditional ($d\omega_m/d\beta > 0$) 3D vector cut-area bound with circular $k$-disk factor $4/\pi$, and added Proposition 2C (linear $C \propto h$ slab-waveguide achievability while general free-space multilayer tightness remains open).
4. **Lateral-Spreading Poynting–Dwell-Time & Sturm–Krein Bounds (Theorems 3A–3B & Proposition 3A):**
   - Proved the exact Poynting-moment / dwell-time lateral-spreading bound, verified a full-wave 2D Maxwell TIR guided-mode-resonance counterexample ($\Delta W = 3.76\,h$, $\Gamma_{\mathrm{dwell}} = 63.1$), and proved the resonance-immune $\mathrm{SL}(2,\mathbb{R})$ Sturm–Krein bound for arbitrary 1D layered slabs.

## Independent Audit & Replay

- Verified all 7 references against opened arXiv sources and confirmed zero unverified locators or leaks.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py` from scratch: all 6 verification suites passed cleanly with **0 violations**.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
