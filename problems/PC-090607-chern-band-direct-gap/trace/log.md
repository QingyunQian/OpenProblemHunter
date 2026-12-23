# Research, Derivation, and Verification Log (`PC-90607`)

**Author:** Qingyun Qian

This log documents the chronological workflow, exploratory numerical diagnostics, proof iterations, and final verification for `PC-90607` (Guo's Conjecture 1 on the direct gap of the infinite Chern band model).

---

## Phase 1: Literature Inspection & High-Resolution Counterexample Search

1. **Opened primary references verbatim:**
   - Problem proposal `#4485` (`PC-90607`) and earlier partial solution `#5234`.
   - Tyler Guo, *Semiclassical Band Splitting in the Infinite Chern Band Model*, `arXiv:2610.21462v2` (28 Oct 2026): verified exact operator Eq. (1.4), Conjecture 1 (p. 33), Appendix A.2–A.3, and semiclassical tunneling action $S \simeq 1.250624857493$.
   - Tyler Guo and Maciej Zworski, *A mathematical study of periodic band inversion*, `arXiv:2605.08481v2` (14 Jul 2026): verified Theorems 1–5 and the open "cone going up" Dirac-cone question at $B = \pi$ (p. 6).

2. **Systematic counterexample & topological hunt across $(h, B, k)$:**
   - Scanned dense $(h, B)$ grids ($h \in [0.015, 0.50]$, rational fluxes $B = 2\pi p/q$ with $q \le 9$, irrational fluxes $B/\pi \in \{(\sqrt5-1)/2, \sqrt2-1, 1/\sqrt2, \pi-3\}$, and $B \to \pi^-$), tracking both $\min_k(E_2 - E_1)$ and the integrated Berry curvature $\frac{1}{2\pi}\int_{[0,1]^2}\mathcal{F}_1\,d^2k$.
   - Confirmed the integrated Berry curvature equals $B/(2\pi)$ smoothly everywhere with zero Chern-number jumps and no opposite-chirality Dirac crossings in $0 \le B < \pi$.
   - Exact $C_4$-sector diagonalization at $k = (1/2, 1/2)$ down to $h = 0.02$ confirmed $q = 0$ ($\lambda(C_4) = +1$) is always the unique ground state and $q = 1$ ($\lambda(C_4) = +i$) is the unique second state for $0 \le B < \pi$, with positive Hellmann–Feynman mass slope $b(h) = \frac{1}{2}\partial_B(E^{(0)} - E^{(1)})|_{B=\pi} > 0$ decaying as $\sim e^{-2S/h}$ at small $h$.
   - Observed exact Fock–Darwin scaling $E_2 - E_1 \approx \Omega_- = \sqrt{2 h^2 + B^2/4} - B/2$ in the small-$h$, small/moderate-$B$ regime (matching to $0.9994$ at $h = 0.025, B = 0.8$), while verifying that replacing the harmonic trap $r^2$ by an annular trap $(r^2 - R_0^2)^2$ produces genuine $C_4$-sector crossings (showing Conjecture 1 relies essentially on the harmonic confinement).

---

## Phase 2: Discovery of the Three-Pillar Proof Architecture

### Pillar 1: Pure Analytic Large-$h$ Proof (`Theorem 1`, $h \ge 4$)
- Derived the exact biquadratic characteristic polynomial $\det(\lambda I_4 - H_Q) = \lambda^4 - (2A^2 + 2C^2 + 1)\lambda^2 + (A^2 - C^2)^2 + \frac{1-\cos B}{8}$ for the 4-site core $Q = \{\pm\frac12\}^2$, yielding exact eigenvalues $\pm\lambda_\pm$.
- Combined with the exact 4-point DFT diagonalization of the exterior Schur complement $S_Q(z; 0, B)$ at $\kappa = 0$, the Mean Value Theorem in $B$ on $[B, \pi]$ (using exact $\mathcal{T}$-degeneracy at $B = \pi$), and a 2-step Schur reduction onto $\operatorname{span}\{u_0, u_1\}$ for $H|\kappa| \le 1/10, B \in [3\pi/4, \pi]$.
- Caught and resolved a key subtlety at $B \to 0^+$: at $B = 0$, $\mu_3(0) = \mu_1(0) = 0$ closes the gap to $\{u_2, u_3\}$, so splitting off $B \in [0, 3\pi/4]$ by 1-line Weyl on the biquadratic gap leaves $B \in [3\pi/4, \pi]$ where the gap to $\{u_2, u_3\}$ exceeds $0.95$.
- Verified every rational inequality in `fractions.Fraction`, proving $E_2 - E_1 \ge \frac{9}{100}\cos(B/2)$ for all $h \ge 4$ and completely resolving the $B = \pi$ Dirac cone for all $h \ge 4$.

### Pillar 2: Directed-Rounding C++20 CAP (`Theorem 2`, $1/5 \le h \le 4$)
- **Iteration 1 (Basic 4D interval box CAP):** Experienced severe interval-wrapping bloat in $(h, k_1, k_2, B)$ and dense $O(N^3)$ bottleneck.
- **Iteration 2 (4D Affine Convexity + Banded $LDL^*$):** Re-parametrized in $(p_0, p_1, p_2, \delta) = (h^2, h^2\kappa_1, h^2\kappa_2, \pi - B)$, linearized $T(\pi - \delta)$ with exact quadratic remainder $\pm\frac{d_\delta^2}{8} R^2$, and certified the 16 affine corners via single-site-deleted banded interval $LDL^*$. Caught a subtle rounding-mode drift bug inside untrusted float64 Lanczos witnesses when `FE_UPWARD` was left active; fixed by explicitly toggling `FE_TONEAREST` inside untrusted solvers and restoring `FE_UPWARD` immediately afterward. This cut `[0.50, 2.50]` from timeout down to `0.65s`.
- **Iteration 3 (Symmetry-Protected Cubic-Remainder Weyl Cone):** Discovered the exact anti-unitary involution $\mathcal{T} = e^{i\pi(xy+y)}\mathcal{K}$ ($\mathcal{T}^2 = +I$, $\mathcal{T} H_0 \mathcal{T}^{-1} = H_0$, $\mathcal{T} Q \mathcal{T}^{-1} = -Q$, $\mathcal{T} C_4 \mathcal{T}^{-1} = -i C_4$), proving that all seven quadratic Schur-complement terms in $(\kappa, \delta)$ have identically zero traceless part. Decoupled $r_k$ from the $\delta$-error coefficient via the exact identity $(P+U)^2(B_1|\kappa| + B_2\delta) = P^2 B_2\delta + [(P+U)^2 B_1 + (2P+U) K_c B_2\delta]|\kappa|$, expanding `min rB` at $h = 0.20$ by more than $13\times$ (to `1.83e-3`).
- **Iteration 4 (Zero-Bloat Congruence Fallback & Outward Endpoint Rounding):** Diagnosed residual interval-wrapping failures on ~740 tiny boxes at $h \approx 0.20, \delta \approx 1.83\times 10^{-3}$ (where $E_2 - E_1 \approx 8.5\times 10^{-7}$); fixed by avoiding oversized initial $M$ and adding a zero-bloat rank-1 congruence fallback $\|I - Z(S_{\mathrm{aff}}(c) + \tau v_1 v_1^*)Z^*\|_\infty < 1$ at depth $\ge 24$, plus outward endpoint parsing (`FE_DOWNWARD` for $h_{\min}$, `FE_UPWARD` for $h_{\max}$) and a built-in 12-digit enclosure of the `#4485` benchmark point.
- Final run on $h \in [1/5, 4]$ passed with **0 failed boxes** in **26.17s** (1,352 cone slices + 22,800 complement boxes + 574 cone-skipped boxes).

### Pillar 3: Pure Analytic Small-$h$ Magnetic-Covariant Bilinear FEM (`Theorem 3`, $0 < h \le 1/5$)
- Constructed the parallel-transported bilinear FEM embedding $\mathcal{I}_B : \ell^2(\mathbb{Z}^2) \hookrightarrow H^1(\mathbb{R}^2)$, proving exact magnetic covariance eliminates the cell center $(x_c, y_c)$ identically and yields four $4 \times 4$ Hermitian circulants simultaneously diagonalized by the 4-point DFT.
- Computed exact rational Maclaurin series up to degree 14 in `fractions.Fraction` (verified against 16-point Gauss–Legendre quadrature to $3.33 \times 10^{-16}$) and proved both $4 \times 4$ matrix inequalities on all $B \in [0, 3/5]$ using explicit degree-7 rational tail majorants.
- Proved the exact 3-line Jensen harmonic-trap inequality and the exact discrete Gaussian Poisson-summation upper bound $E_1 + 2 < \omega$ (using only $e^x > x^5/120$ against the negative curvature gain $-\frac{1}{18}\omega^2$), yielding the super-linear $O(h^{2/3})$ positivity region $B_{\max}(h) \sim 2 h^{2/3}$ and explicit monomial lower bounds verified in `fractions.Fraction`.

---

## Phase 3: End-to-End Verification

Executed `verify_all.py` without `-O` (all assertions active), verifying:
- Part 1: All exact rational inequalities of Theorem 1 ($h \ge 4$).
- Part 2: Fresh compilation and execution of `certify_cap_affine.cpp` on $[0.20, 4.00]$ (0 failed boxes; benchmark enclosed in `[0.097652551222, 0.097652551223]`).
- Part 3: All exact rational Maclaurin, Poisson, and monomial-wedge proofs of Theorem 3 ($0 < h \le 1/5$).
- Part 4: Independent numerical cross-checks of $\mathcal{T}$-symmetry, quadratic traceless cancellation, Gauss–Legendre FEM integrals, and direct Landau-gauge eigenvalues across rational and irrational fluxes.

All four parts passed with exit code `0`. Output recorded in `verification_output.txt`.
