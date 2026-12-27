# Work Log: PC-011669

- **Problem:** PC-011669 (`PC-11669`) — *Infrared-finite dispersive bound on light matter species from reflected four-graviton scattering in 4D gravity*
- **Builds on:** PC-002369 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/11098`)
- **Date:** 2026-12-27 UTC
- **Contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Chronological Summary

1. **Duplicate Check & Source Acquisition (22:02–22:08 UTC):**
   - Confirmed zero existing submissions on `OpenRSI-Foundation/physics-commons` for both `PC-11669` and `PC-011669`.
   - Downloaded and inspected the LaTeX sources of Dong (`arXiv:2610.19149`) and Caron-Huot & Li (`arXiv:2408.06440`, including ancillary files `loopamplitudes.txt` and `tensorbasisGGGG.txt`), together with our pinned prerequisite submission for `PC-002369` (`145c0540ac93a983fb5a52fa9fb3595177d44841`).

2. **Pillar 1 — First-Principles $\mathrm{AdS}_4$-Exterior ($R \to 0$) Wall Boundary Conditions (22:08–22:22 UTC):**
   - Solved the radial $\mathrm{AdS}_4$ wave equations in Poincaré coordinates for every spin $j \in \{0, \frac{1}{2}, 1, \frac{3}{2}, 2\}$ and derived the $R \to 0$ wall impedance ratios symbolically.
   - Caught and corrected two subtle technical points during symbolic verification:
     1. In massive Proca theory, the exact radial indicial roots for $A_y$ are $\frac{5}{2} \pm \nu_1$ (giving $\chi_L \sim z^{+m^2 R^2}$ and exact Neumann $\partial_y A_y|_{0,Y_0} = 0$ with $1$ physical $n=0$ mode matching Stückelberg DOF mode-by-mode).
     2. In direct 4D $\mathrm{AdS}_4$ massive Rarita–Schwinger ODE verification, corrected a spin-connection sign bug by verifying covariant constancy $D_n(\gamma_r \Psi^r) = \gamma_r D_n \Psi^r$, immediately yielding exact $c_s^2 \equiv 1$, Bessel order $\nu = Rm + \frac{1}{2}$, and MIT-bag boundary conditions matching minimal 5D Scherk–Schwarz / super-Higgs reduction.
   - Derived the exact Lichnerowicz massive spin-2 boundary conditions ($h_{ab}^{\mathrm{TT}}$ Dirichlet, $h_{ay}^\perp$ Neumann with $2$ 3D massive vector modes at $n=0$, $h_{yy}$ Dirichlet), establishing the universal integer-spin reflection operator $\mathcal{R}_j = -r^{\otimes j}$ ($j = 0, 1, 2$).

3. **Pillar 2 — $g_4$-Eliminating Positive Slab Functional $\mathcal{F}_{\mathrm{sp}} = \mathcal{F}_2^{(\omega)} + \alpha \mathcal{F}_4^{(\omega)}$ (22:22–22:56 UTC):**
   - Introduced the fourth-order functional $\mathcal{F}_4^{(\omega)}$ (`1/D_omega^2`), verified $\mathcal{F}_4^{(\omega)}[\mathcal{M}_{\mathrm{EH}}^{\mathrm{slab}}] \equiv 0$ identically to $\le 1.36 \times 10^{-14}$ at finite KK mass, and solved $\alpha = -I_{g_4}^{(2)}/I_{g_4}^{(4)} = 0.385046 > 0$ (at $Y_0 M = 45, \omega = 0.60 M^2$) to eliminate $g_4$ identically while retaining $I_{R^3}(\mathcal{F}_{\mathrm{sp}}) = -1.013 \times 10^{-3} < 0$.
   - Certified strict positive definiteness of **both** $\mathcal{F}_2^{(\omega)}$ and $\mathcal{F}_4^{(\omega)}$ across all $\ell \in \mathbb{Z}$ and all $s_\parallel, u_\parallel \ge M^2$ in zero-libm-trust `FIV` for single-mode $n=1$ (Theorem 2) and the full $4 \times 4$ two-mode $\{1,3\}$ dipole matrix (Theorem 3: 123 & 155 $z$-slices, 11,310 & 15,483 point evals, $\min \Delta_3 = +5.63 \times 10^{-9}$ and $+1.15 \times 10^{-10}$), plus exact rational $SO(3)\to SO(2)$ Wigner convexity (Theorem 4).

4. **Pillars 3 & 4 — 4D & Discrete Slab KK-Mode One-Loop Weights, Normalization Audit & Scaling (22:25–23:08 UTC):**
   - Extracted exact UV-finite massive 4D one-loop amplitudes from `loopamplitudes.txt` via $d = 4 - 2\epsilon$ series expansion (catching and restoring all finite rational terms missing from naive $d = 4$ substitution, and verifying exact $1/\epsilon = 0$).
   - Fixed complex-contour `I_box` quadrature near the branch point via geometric panel refinement and verified Caron-Huot & Li Eqs. (3.22), (4.13), and (4.14), plus an independent first-principles 4D optical-theorem check ($\operatorname{Im} f_{\mathcal{N}=0} = \pi/60$ to $< 10^{-6}$).
   - Verified the exact Dong contour measure $1/\sqrt{s(s - q^2)}$ against `PC-002369` (`0.999996` agreement), quantified the backward helicity-flip channel $t^4 f(s,u)$ in 30-digit arithmetic ($< 3 \times 10^{-5}$), and quantified the $O((k_{\mathrm{ext}}/M)^2)$ external-mode shift ($\approx -2\%$ for $j \le 3/2$ at $Y_0 M = 45$).
   - Derived the exact 1-line 3D scalar box integral $I_{\mathrm{box}}^{(3)}$ ($\int \frac{dk_y}{2\pi} I_{\mathrm{box}}^{(3)} = I_{\mathrm{box}}^{(4)}$ verified to $2.55 \times 10^{-16}$) and exact analytic Abel inversion, computing all 8 discrete slab KK-mode species weights at $Y_0 M = 45$ and $65$, verifying complete IR regularization of massive spin $2$ into a finite slab ceiling, and verifying exact recovery of Caron-Huot & Li's $\log(M^2/m_{\mathrm{IR}}^2)$ with asymptotic slope $4\sqrt{\pi}$ for fixed-width localized packets.

5. **End-to-End Verification, Hygiene Audit & Publication (23:00–23:15 UTC):**
   - Assembled pure Python 3 stdlib `verify_all.py` (6 complete stages), ran end-to-end capturing `verification_output.txt`, exported redacted `trace/session_trajectory_redacted.jsonl`, generated `SHA256SUMS`, ran `scripts/check_repo.py`, strict zero-leak privacy scan, and live duplicate check prior to committing, pushing, and submitting.
