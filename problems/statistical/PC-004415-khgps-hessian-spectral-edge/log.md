# Research and Verification Log — PC-004415

## 1. Primary Source Verification
- Downloaded and read verbatim the LaTeX sources of all four primary references: `arXiv:2611.27564`, `arXiv:2106.16221`, `arXiv:2012.11558`, and `arXiv:2607.23603`.
- Verified exact KHGPS conventions: $E = \sum_i (x_i^4/24 + \kappa_i x_i^2/2 - h x_i) + \sum_{i<j} J_{ij} x_i x_j$, $\overline{J_{ij}^2} = J^2/N$, $P(\kappa) = (\alpha+1)w^{-(\alpha+1)}(\kappa-\kappa_{\min})^\alpha$.
- Cross-checked the continuum $T \to 0$ Parisi and Fokker–Planck PDEs directly from the variational $K$-RSB free energy, identifying and correcting two typographical slips in `arXiv:2106.16221` (missing factor of $2$ in the drift of Eq. (8) and sign typo in Eq. (11)).
- Reproduced all five published RS numerical benchmarks from `arXiv:2012.11558` (Fig. 2) and `arXiv:2611.27564` (Figs. 2b, 3) to full published precision.

## 2. Analytical Derivations
- **Theorem 1 ($\Lambda = 0 \iff J^2\chi = \kappa_{\min}$):** Proved strictly that inside the marginally stable full-RSB glass phase, $J^2\chi < \kappa_{\min} \implies \Lambda < \lambda_R = 0$ (GOE-like, finite $\gamma_{\max}$), $J^2\chi = \kappa_{\min}$ ($\alpha > -1/2$) $\implies \Lambda = \lambda_R = 0$, and $\kappa_{\min} < J^2\chi < \kappa_{\max} \implies a_{\min} = J^2\chi$ and $\Lambda = J^2\Delta_{\mathrm{DW}} > 0$ (DIAG-like, $\mathcal{D}(\omega) \sim \omega^4$). Derived the complete 5-regime $\alpha$-classification and exact large-$\gamma$ overlap tails $q_{\mathrm{EA}} - q(\gamma) \sim \gamma^{-\nu(\alpha)}$.
- **Theorem 2 (Universal Master-Surface Reduction):** Proved exact scale invariance under $\kappa_{\min}$ and exact reduction on $J^2\chi = \kappa_{\min}$ under width rescaling $w = \kappa_{\max} - \kappa_{\min}$ to $\mathcal{S}_\alpha(\hat{J}, \hat{h}) = 1/(r - 1)$, plus exact wide-interval ($r \to \infty$) and narrow-interval ($r \to 1^+$) asymptotics predicting non-monotonic $J_{\mathrm{end}}/\kappa_{\min}$ vs $r$.
- **Theorem 3 (Termination & Global Geometry):** Proved finite zero-field termination $(J_{\mathrm{end}}, 0)$ with $J_c(0) < J_{\mathrm{end}} < J_{\mathrm{sp}}$, contradicting the qualitative rightward sketch in Fig. 1 of `arXiv:2611.27564`, and identified approximate Parisi–Toulouse invariance as the origin of the near-vertical approach to $h = 0$.

## 3. Numerical Method Development and Diagnostics Resolved
- **Exact 1-RSB & $K$-RSB cross-checks:** Built exact Gauss–Legendre 1-RSB and completed-square Gauss–Hermite $K$-RSB prototypes to independently cross-check the PDE solver.
- **Discretization issues diagnosed and resolved:**
  1. Pointwise evaluation of $M_K'(y)$ at $y = 0$ caused spurious divergence at small $m$; eliminated via cell-centered even-$N_y$ grids ($y = 0$ on a cell face) and exact closed-form cell averages for $x^2$, $M_K'$, $(M_K')^2$, $(M_K')^3$, $(M_K'')^2$, and $(\delta\kappa + x^2/2)^{-2}$.
  2. Centered differences in the Burgers PDE lost diagonal dominance at high Péclet number; replaced with Scharfetter–Gummel Bernoulli-weighted M-matrix updates and Chang–Cooper Fokker–Planck updates.
  3. Crank–Nicolson ringing on $P_0 = \delta(0)$ at $h = 0$ eliminated via the exact analytical density $P_1(y) \propto \exp(-y^2/(2J^2q_1) + \gamma_0\Phi_1(y))$.
  4. Slow convergence of $q_0$ near $h_{\mathrm{sp}}$ due to marginal tangency $B(q_0) - q_0 = \bar{\lambda}_R(q_{\mathrm{EA}} - q_0)$ resolved via the exact-sign $\lambda_R$-preconditioned $q_0$ update, achieving `max|B-q| ~ 1e-8` to `1e-5` and `|\lambda_R| < 3e-3`.
  5. Verified 4–5 digit grid convergence across $(K, N_y, N_m) = (24, 256, 36) \to (32, 512, 48) \to (48, 768, 64)$.
- **Independent non-replica verification:** Built a multi-start L-BFGS ground-state minimizer and Cholesky Hessian trace analyzer ($N = 250$–$400$), directly observing $J^2\chi$ crossing $\kappa_{\min}$, double-well onset, and $a_{(1)}$ lift-off right at $J_{\mathrm{end}} \approx 0.164$ ($\alpha = 0, r = 10, h = 0$), as well as the homogeneous KH limit $J_{\mathrm{end}}^{\mathrm{hom}}/\kappa_0 \approx 2.49$ ($r = 1$).
