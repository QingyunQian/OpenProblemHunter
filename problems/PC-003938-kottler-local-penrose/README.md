# PC-3938 (`PC-003938`): Riemannian Penrose Inequality for Small Perturbations of Kottler Metrics with Toroidal or Hyperbolic Infinity

## Answer

**Yes.** For every closed smooth surface $(\hat{\Sigma}, \hat{g})$ of constant Gaussian curvature $k \in \{0, -1\}$ and area $w = |\hat{\Sigma}|_{\hat{g}}$, every mass parameter $m_0 > 0$, every decay exponent $\alpha \in (\frac{3}{2}, 3)$, and every Hölder exponent $\beta \in (0, 1)$, there exists $\varepsilon_0 = \varepsilon_0(\hat{\Sigma}, \hat{g}, k, m_0, \alpha, \beta) > 0$ such that every admissible smooth metric $g$ in the $\varepsilon_0$-ball around the positive-mass Kottler exterior $g_0$ in the weighted $C^{2,\beta}_\alpha$ topology satisfies the sharp Riemannian Penrose inequality
$$m(g) \;\ge\; \frac{1}{2}\left[k\left(\frac{A}{w}\right)^{1/2} + \left(\frac{A}{w}\right)^{3/2}\right],$$
where $A = |\partial M|_g$ is the area of the minimal boundary and $m(g)$ is the Chruściel–Herzlich mass normalized by $m(g_0) = m_0$. Moreover, equality holds if and only if $(M, g)$ is isometric to the Kottler exterior of mass $m(g)$ over $(\hat{\Sigma}, \hat{g})$.

## Proof Architecture

The proof proceeds in two coupled stages that overcome two fundamental obstructions distinguishing $k \in \{0, -1\}$ with slow decay $\frac{3}{2} < \alpha < 3$ and $C^{2,\beta}_\alpha$ regularity from the $k = +1$, $C^3_4$ setting of Ambrozio (2015):

1. **Stage 1 — Exact Conformal Reduction to $R_{\tilde{g}} \equiv -6$ on the End (Section 2):**
   When $\alpha + \beta < 2$, even radially symmetric perturbations $g$ arbitrarily close to $g_0$ in $C^{2,\beta}_\alpha$ with $R_g \ge -6$ and arbitrarily small weighted scalar-curvature integral $\int \sqrt{\rho^2+k}|R_g+6|\,d\mathrm{vol}_g$ can develop arbitrarily large positive terms $\frac{1}{2}\rho^2(R_g + 6)$ inside the Jacobi operator on large slices, destroying weak stability directly. Using an explicit radial barrier $(\rho^2 + K)^{-\gamma/2}$ on $(M, g)$ for $(\Delta_g - 3)$ (whose indicial roots for $\rho^{-\gamma}$ are $-1$ and $3$, strictly bracketing both $\alpha \in (\frac{3}{2}, 3)$ and $\alpha - 1 \in (\frac{1}{2}, 2)$), we solve for the exact perturbed static-Laplacian function $V_g$ ($\Delta_g V_g = 3 V_g$, $V_g|_{\partial M} = 0$, $V_g - V_0 \in C^{2,\beta}_{\alpha-1}$) and the unique conformal factor $u = 1 - v \in (0, 1]$ with $\partial_{\nu_g} u|_{\partial M} = 0$ solving $8\Delta_g u - 6(u^5 - u) = \chi(\rho)(R_g + 6)u$, where $\chi$ vanishes on $[\rho_0, \rho_1]$ and equals $1$ on $[2\rho_1, \infty)$. Via Green's second identity against $V_g$, an adjoint barrier $\psi$ bounding $\int_{\partial M} v\,d\sigma_g$ in terms of $\int_M V_g \chi(R_g + 6)(1 - v)\,d\mathrm{vol}_g$, convexity of the Penrose bound $m_P(A)$, and the exact conformal mass-change formula (valid for all $\alpha > \frac{3}{2}$ since $3 - 2\alpha < 0$), we prove that $\tilde{g} = u^4 g$ satisfies:
   - $\|\tilde{g} - g_0\|_{C^{2,\beta}_\alpha} \le C' \|g - g_0\|_{C^{2,\beta}_\alpha}$,
   - $R_{\tilde{g}} \ge -6$ everywhere and $R_{\tilde{g}} \equiv -6$ identically on $\{\rho \ge 2\rho_1\}$,
   - $\partial M$ remains minimal in $\tilde{g}$, and
   - $\mathcal{P}(g) \ge \mathcal{P}(\tilde{g})$, with equality iff $R_g \equiv -6$ on $\{\rho \ge \rho_1\}$.

2. **Stage 2 — Global Weakly Stable CMC Foliation and Hawking-Mass Limit (Sections 3–6):**
   For $\tilde{g}$ with $R_{\tilde{g}} \equiv -6$ on $\{s \ge s_1\}$, the nonlinear Riccati–Gauss identity $2\nu(H) + 6(H - 2) = 2K_{S_s} - \frac{2}{N}\Delta_{S_s} N - |\mathring{A}|^2 - \frac{3}{2}(H - 2)^2$ integrates from $s_1$ to $s$ to express $\rho(s)^2(H_{\tilde{g}}(S_s) - H_0(s)) = \operatorname{div}_{\hat{g}} V_s + E_s$ with $|V_s|_{\hat{g}} + |\partial_s V_s|_{\hat{g}} \le C \varepsilon \rho(s)^{-\eta}$ ($\eta := \min(\frac{9}{10}, \alpha - 1) > \frac{1}{2}$) and $|E_s| \le C \varepsilon \rho(s)^{-1}$. Because the limiting Jacobi operator $\Delta_{\hat{g}} + 2k$ on $(\hat{\Sigma}, \hat{g})$ has a strictly positive spectral gap $\lambda_1(\hat{\Sigma}, \hat{g}) - 2k > 0$ for $k \in \{0, -1\}$, combining this divergence structure with a scale-uniform two-dimensional Brezis–Gallouet estimate, Landau–Kolmogorov interpolation, and a scale-uniform Calderón–Zygmund unit-ball Schauder bound yields a closed a priori bootstrap in the two-scale norm
   $$\|u\|_{\mathcal{B}_s} := \rho(s)^{\eta - \delta}\|u\|_{H^1(\hat{\Sigma})} + \rho(s)^{\alpha - \delta}\|\nabla^2_{\gamma_0} u\|_{C^{0,\beta}(\text{unit } g_0\text{-balls})}.$$
   A compact-region Banach contraction on $[0, s_2]$ followed by continuity in $s \in [s_2, \infty)$ constructs a global smooth foliation $\{\Sigma_s\}_{s \in [0, \infty)}$ of $(M, \tilde{g})$ by strictly weakly stable CMC surfaces starting at $\Sigma_0 = \partial M$ with positive lapse $\varphi_s > \frac{1}{2}$ and positive mean curvature for $s > 0$. By Bray's monotonicity of the genus-adapted Hawking mass $m_H(\Sigma_s)$ along weakly stable CMC foliations, $m_H(\partial M) \le \lim_{s \to \infty} m_H(\Sigma_s)$. Finally, we prove both $\lim_{s \to \infty}(m_H(\Sigma_s) - m_H(S_s)) = 0$ (using $1 - 2\eta < 0$ and $2 - \alpha - \eta < 0$) and $\lim_{s \to \infty} m_H(S_s) = m(\tilde{g})$ (using the exact 3D linearized identity between Hawking mass and the Chruściel–Herzlich integrand up to a closed-surface divergence, plus $3 - 2\alpha < 0$), completing the proof and equality rigidity.

## Contents

- `proof.md`: Complete, self-contained mathematical proof.
- `verify_all.py`: Standalone Python/SymPy/NumPy/SciPy verification script checking all symbolic identities, exponent margins across $\alpha \in (3/2, 3)$, Stage 1 numerical conformal reduction ($k = 0$ and $k = -1$), Stage 2 non-radial $R = -6$, $\alpha = 1.6$ CMC foliation & Hawking-mass monotonicity, and negative controls.
- `verification_output.txt`: Full recorded output of `verify_all.py`.
- `log.md`: Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted session trace.
- `SHA256SUMS`: SHA-256 checksums of all committed files.
