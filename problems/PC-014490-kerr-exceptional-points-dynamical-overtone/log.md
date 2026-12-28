# Research & Verification Log — PC-14490

## Research Progression

1. **Primary-Source Audit (`arXiv:2511.16640`, `arXiv:2407.20850`, `arXiv:1410.1882`):**
   - Extracted exact $(\ell, m) = (1, 1)$ EP tables ($n = 0 \dots 13$), Puiseux expansion parameters, $(2, 2)$ EP estimate $(0.9999, 1.1717)$, and benchmark box $ABCDA$ frequencies at $A = (0.999, 0.45)$ and $D = (0.9999, 0.45)$.
   - Reviewed the Riccati / stability-loss-delay Stokes formalism of Milburn et al. (`arXiv:1410.1882`) and Doppler et al. (`arXiv:1603.02325`).

2. **Part I — Dual Independent Spectral Solvers:**
   - Implemented an exact 3-term Leaver continued-fraction solver with spherical-harmonic tridiagonal angular eigenvalues and 2-term Nollert tail. Reproduced points $A$ and $D$ of `arXiv:2407.20850` to all 6 published digits ($1.5\times 10^{-7}$–$3.1\times 10^{-7}$) and $(1,1)$ EPs $n = 0, 1, 2$ to all 8 published digits of Table I of `arXiv:2511.16640`.
   - **Audit discovery:** Direct finite-difference evaluation of $-8 F_\chi/F_{\omega\omega}$ and $-8 F_{\bar\mu}/F_{\omega\omega}$ reproduced all 6 digits of Table II of `arXiv:2511.16640`, uncovering that the published table headers $A_n$ and $B_n$ are swapped relative to Eq. (5) of that paper.
   - **Convergence check for $(2, 2)\;n = 0$:** Because $\operatorname{Re}\omega_0^c \approx 1.0024 < \mu_0^c \approx 1.1716$ places $q = \sqrt{\omega^2 - \mu^2} \approx 0.016 - 0.607i$ close to $\operatorname{Re} q = 0$, we ran a convergence sweep $N_{\mathrm{cf}} \in \{2500, 5000, 10000, 12000, 18000\}$, pinning down $(\chi_0^c, \bar\mu_0^c, M\omega_0^c) = (0.99990776, 1.17157, 1.0024119 - 0.0099098i)$.
   - Built an independent 2+1D horizon-penetrating complex-scaled Kerr–Schild spectral solver (coupled $\ell = 1, 3, 5$). Verified Schwarzschild $(1,1)$ to $5.1\times 10^{-9}$, Point $D$ to $3.0\times 10^{-9}$, Point $A$ to $1.0\times 10^{-6}$, the $(1,1)\;n = 0$ EP mean frequency to $4.6\times 10^{-7}$, and exact Jordan-block eigenvector coalescence $|\langle u_0 | u_1 \rangle| = 0.9999993772$.
   - Traced the exact anti-Stokes coexistence curve $\mathcal{C}_{\mathrm{AS}}$ ($\operatorname{Im}\omega_0 = \operatorname{Im}\omega_1$) to residual $10^{-13}$ and verified exact 2-EP 3-cycle monodromy via predictor–corrector Leaver continuation ($1.3\times 10^{-12}$ CCW, $3.0\times 10^{-11}$ CW).

3. **Part II — Analytic Complex-Saddle Stokes Barrier & Exact Kerr Biorthogonal Loop Dynamics:**
   - Replaced initial cubic-spline interpolation (which introduces a $C^2$ knot floor) with exact periodic spectral FFT interpolation on the 2-period lifted loop, verifying exponential Fourier spectral decay to $10^{-10}$.
   - Continued $\Delta\omega(s)$ analytically into the complex $s$-plane to locate $z_{\mathrm{EP}} = 0.304223 + 0.059852i$ and exact Stokes barrier $I_{\mathrm{Stokes}} = 0.000206$.
   - Verified 3-digit agreement between the RK4 decay exponent at $s_0 = s_* - 0.12$ CW ($0.000152$) and $I_{\mathrm{post}} - I_{\mathrm{Stokes}} = 0.000152$, confirmed chiral delay growth inside $I_{\mathrm{post}} < I_{\mathrm{Stokes}}$ ($s_0 = s_* - 0.04$ CW), and confirmed bilateral failure on the opposite side ($s_0 = s_* + 0.50$).

4. **Part III — Full 2+1D Time-Dependent Kerr–Schild PDE Simulations:**
   - Built a purely real-space causal 2+1D symmetric-hyperbolic SBP Kerr–Schild PDE solver (coupled $\ell = 1, 3$, stretched radial grid $\alpha = 8.0, N_x = 1000$, Crank–Nicolson). Verified static QNM frequencies against Leaver to $2.6\times 10^{-5}$ (Point $A$), $3.1\times 10^{-4}$ (Point $D$), and $3.8\times 10^{-5}$ (Ellipse $s = 0$), and demonstrated compact-wavepacket massive-tail/quasibound takeover on $T \in [240, 340] M$.
   - Built a full-operator 2+1D positive-frequency Kerr–Schild spectral PDE propagator comparing the discrete 13-QNM subspace against the full 59–69-mode physical operator (including the massive continuum branch cut $\omega \ge \mu$ and quasibound states), verified by both biorthogonal projection and stationary horizon ringdown 2-mode fits plus step convergence ($M = 48$ vs $96$).
   - **Key physical discovery:** For $T \le 500 M$, the 13-QNM subspace and full 69-mode PDE match to $< 1\%$ and agree with the 2-mode Stokes theory; for $T \gtrsim 1000 M$, metric-induced scattering into the massive continuum/quasibound sector ($\omega_{\mathrm{dom}} \approx 0.367 \approx \mu$) completely swamps all exponentially damped QNMs (`fit_res -> 0.96–0.99`).
   - Verified bilateral erasure of $n = 0 \to n = 2$ on the 2-EP cascade loop and quantified transient DM overtone dominance vs slow-accretion erasure on a strictly NEC-admissible ($\min dA = +5.51\times 10^{-5} > 0$) open prograde accretion path $A \to D'$.

5. **Part IV — Physical Admissibility & Unified Verification (`verify_all.py`):**
   - Proved the Area-Theorem topological no-go for closed loops, computed exact NEC tangent-cone slopes ($+5.49$ to $+42.55$), confirmed all EPs exceed the Thorne limit $0.998$, and derived universal subextremal damping-to-splitting attenuation ceilings ($|\operatorname{Im}\omega_n^c|/|\Delta\omega|_{\max} \ge 1.57$).
   - Consolidated all five independent test suites into `verify_all.py` and verified a clean pass (`ALL VERIFICATION CHECKS PASSED`, 16.61 s).
