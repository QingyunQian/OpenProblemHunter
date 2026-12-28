# Research & Verification Log — PC-004676

## 1. Literature Verification and Problem Analysis

- Downloaded and read the full LaTeX sources of both primary references:
  - H. Lévy & J.-P. Uzan, Phys. Rev. D **111**, 064012 (2025), `https://arxiv.org/abs/2410.17292` (identifying Eq. (21)–(23) for $\alpha_{\mathrm{c}}$, Sec. III.C Remark 2 posing the discrete-particle averaging problem, and Eq. (27) for the screening criterion).
  - J.-P. Uzan & H. Lévy (2025), `https://arxiv.org/abs/2505.03909` (verifying Eqs. (4)–(8), Sec. IV, Appendix D Eqs. (19)–(20), and inspecting Figs. 5–6 directly).
- Verified arXiv metadata and abstracts for classic supporting references: Khoury & Weltman (`astro-ph/0309411`), Mota & Shaw (`hep-ph/0608078`), Burrage & Sakstein (`1709.09071`), and Briddon, Clifton & Fleury (`2406.01397`).

## 2. Analytical Derivations and Obstacles Resolved

1. **Exact Variational & Comparison Framework (Theorem 1 & Prop. 1.1):** Established well-posedness, $W^{2,p}_{\mathrm{per}} \cap C^{1,\alpha}$ regularity, strict positivity $u > f_V^{\frac{1}{n+1}}$, weak-form comparison principle, strict universal lower bound $\delta_\phi > 1$, exact Taylor–Jensen variance inequalities, and complementary primal–dual variational principle.
2. **Surface-Tension Insight for $n > 2$ & Boundary-Layer Matching:** Discovered via 1D planar wall matching that across a strongly screened sphere surface, $\tilde{\phi}(R) \to 1 + 1/n$ and the chameleon domain wall matches the outer spherical harmonic solution at thickness $z_*/R \sim f_V^{1/n}$ (independent of $\tilde{\lambda}$). While the domain-wall surface tension $\propto R^2\tilde{\lambda}$ dominates the total variational energy $\tilde{\mathcal{J}}$ for $n > 2$, direct PDE sub-/supersolutions bypass this offset completely and work uniformly for all $n > 0$.
3. **Asymptotically Sharp Subsolution & Unified Concentric-Source Supersolution (Theorems 2, 2b, 3):**
   - Constructed the capacitance-weighted periodic Green-function subsolution $\tilde{\phi}_- = \max(1, 1 + \alpha_*(m_\partial - \Psi_{\mathbf{q}}))$, achieving exact asymptotic prefactor $1.000$ in the dilute screened limit.
   - Constructed the void-ball subsolution (Theorem 2b) rigorously proving void-driven enhancement for voids of radius $r_v \gg \lambda_{\mathrm{vac}}$.
   - Constructed the $C^1$ concentric-source supersolution $\tilde{\phi}_+ = c_{\mathrm{in}} + \beta(M_{\mathrm{in}} - \Psi_{\mathbf{q},\gamma})$ and optimized $\gamma_* = \frac{3}{2(n+2)}$, collapsing the universal upper/lower ratio in the screened limit to $\frac{n+2}{(n+1)^{(n+1)/(n+2)}} \in (1, 1.89]$ ($n \ge 1$) while simultaneously recovering $\delta_\phi \le 1 + \varepsilon_{\mathrm{bg}}^{-1}\max\Psi_{\mathbf{1},1}$ at $\gamma = 1$.
4. **Exact Unscreened $S(\mathbf{k})$ Perturbation Theory (Theorem 4):** Derived the exact Fourier formula in terms of $W(kR)$ and $S(\mathbf{k})$, evaluated $I_{\mathrm{self}}(\kappa, R) = \frac{\kappa^3}{8\pi} - \frac{9}{70\pi}\kappa^4 R + \mathcal{O}(\kappa^5 R^2)$ and $\mathcal{Z}_4 = 16.532315959762$, and proved the parametric $\kappa^3$ (disordered fluid) vs. $\kappa^4$ (periodic crystal) separation.
5. **All-Regime Yukawa-Capacitance Effective Medium Theory & Statistical Closure (Framework 5 & Theorem 5b):**
   - Derived the exact thick/thin-shell single-sphere matching law with exact $x_i^3$ cancellation at $mR\to 0$, and identified the emergent $\tilde{\lambda}$-independent vacuum screening mass $m_{\mathrm{vac}} d = \sqrt{\frac{4\pi(n+1)\tilde{R}}{1-f_V}}$.
   - Resolved two numerical/modeling pitfalls uncovered during initial testing:
     1. Replaced naive `exp(+m*r) * erfc(eta*r + a)` in the Ewald sum (which overflowed for $m L \gg 1$ during root bracketing at $\tilde{\lambda}^2 = 10^{-10}$) with the exact overflow-free $\operatorname{erfcx}$ formulation and properly separated the finite-sphere exclusion shift $\frac{e^{mR}/(1+mR)-1}{m^2 V} \to +\frac{R^2}{2V}$ from the $\mathbf{k}=\mathbf{0}$ background mode.
     2. Fixed a slight $< 1$ dip at dense transition ($\tilde{R} = 0.3, \tilde{\lambda}^2 = 10^{-2}$) by enforcing that the interior unscreened source uses the actual interior average field $\tilde{\phi}_{\mathrm{in}} \le \tilde{\phi}_{\mathrm{bg}}$ rather than the hypothetical subtracted ambient field $\tilde{\phi}_{\mathrm{loc}} > \tilde{\phi}_{\mathrm{bg}}$.
     3. Upgraded bound evaluation from coarse FFT grid interior sampling (which slightly overestimated $m_\partial$ on $2.5$-cell spheres) to exact continuum Ewald evaluation on sphere surfaces via Newton's shell theorem, achieving 100% rigorous pass rate (`LB <= PDE <= UB`) across all 56 3D PDE solves.

## 3. Numerical Verification Summary

- Implemented `verify_all.py` with a Full-Multigrid Nested-Iteration Damped Newton + Galerkin-consistent SPD `MG-PCG` 3D periodic PDE solver (up to $96^3$) and an independent conservative 1D spherical Wigner–Seitz finite-volume solver.
- Executed all 6 verification suites (56 independent 3D PDE solves + 18 1D Wigner–Seitz solves); every assertion passed with maximum $L^2$ PDE residual $4.23 \times 10^{-11}$, maximum global conservation error $|\langle\tilde{\phi}^{-(n+1)}\rangle - f_V|/f_V = 7.67 \times 10^{-12}$, 100% bound compliance (`LB <= PDE <= UB`), grid convergence $0.041\%$–$0.072\%$ ($M=64\to 96$), $0.00\%$–$2.90\%$ effective-medium error across all geometries and both $n = 1, 2$, closed-form $g_2(r)/S(k)$ statistical closure agreement $+0.39\%$, and Pearson correlation $r = 0.99111$ across 8 random $N=27$ RSA realizations.
