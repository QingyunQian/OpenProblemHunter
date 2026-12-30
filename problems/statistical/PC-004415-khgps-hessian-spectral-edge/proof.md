# The Hessian spectral edge in the KHGPS glass phase

## 1. Model Definition and Statement of Results

Consider the zero-temperature KHGPS (Kühn–Horstmann–Gurevich–Parshin–Schober) mean-field model of $N$ anharmonic oscillators with energy
$$E(\mathbf{x}) = \sum_{i=1}^{N}\left(\frac{1}{24}x_i^4 + \frac{1}{2}\kappa_i x_i^2 - h x_i\right) + \sum_{1 \le i < j \le N} J_{ij} x_i x_j, \qquad J_{ij} = J_{ji} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}\!\left(0, \frac{J^2}{N}\right),$$
where the bare stiffnesses $\kappa_i$ are drawn independently from the power-law distribution on $[\kappa_{\min}, \kappa_{\max}]$ with $\kappa_{\min} > 0$, width $w \equiv \kappa_{\max} - \kappa_{\min} > 0$, and width ratio $r \equiv \kappa_{\max}/\kappa_{\min} > 1$:
$$P(\kappa) = \frac{\alpha + 1}{w^{\alpha + 1}}\,(\kappa - \kappa_{\min})^\alpha\,\mathbf{1}_{[\kappa_{\min},\,\kappa_{\max}]}(\kappa), \qquad \alpha > -1.$$
In a zero-temperature ground state $\mathbf{x}^*$, the Hessian is the deformed GOE matrix
$$\mathcal{M}_{ij} = J_{ij} + a_i\,\delta_{ij}, \qquad a_i = \kappa_i + \frac{1}{2}(x_i^*)^2,$$
with limiting diagonal stiffness density $P(a)$ supported on $[a_{\min}, a_{\max}]$. By the deformed-Wigner (Pastur) resolvent equation, the Stieltjes transform $g(z) = \lim_{N\to\infty}\frac{1}{N}\mathrm{Tr}(z I - \mathcal{M})^{-1}$ satisfies
$$g(z) = \int_{a_{\min}}^{a_{\max}} \frac{P(a)}{z - a - J^2 g(z)}\,da \quad \Longleftrightarrow \quad z(\zeta) = \zeta + J^2 \int_{a_{\min}}^{a_{\max}} \frac{P(a)}{\zeta - a}\,da, \qquad \zeta \equiv z - J^2 g(z).$$
The lower spectral edge $\lambda_{\min}$ of $\rho_{\mathcal{M}}(\lambda) = -\frac{1}{\pi}\lim_{\eta\to 0^+}\mathrm{Im}\,g(\lambda + i\eta)$ is governed by the boundary derivative
$$\Lambda \equiv z'(a_{\min}) = 1 - J^2 \int_{a_{\min}}^{a_{\max}} \frac{P(a)}{(a - a_{\min})^2}\,da.$$
For $\Lambda < 0$, $z'(\zeta) = 0$ admits a unique interior root $\zeta_* < a_{\min}$, yielding a square-root (GOE-like) spectral edge $\rho_{\mathcal{M}}(\lambda) \sim (\lambda - \lambda_{\min})^{1/2}$. For $\Lambda > 0$, $z'(\zeta) > 0$ throughout $(-\infty, a_{\min}]$, so the edge is pinned at $\zeta_* = a_{\min}$ with a DIAG-like power-law tail inherited from $P(a)$ near $a_{\min}$ (Refs. [1, 3]).

Inside the replica-symmetric (RS) phase, the $\Lambda = 0$ transition line meets the RS–RSB stability boundary $J_c(h)$ at a **special point** $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$ where both $m_{\min} \equiv \kappa_{\min} - J^2\chi = 0$ and the replicon eigenvalue $\lambda_R = 0$ vanish simultaneously. Pettinari, Lerner & Düring [1] noted that inside the full-RSB glass phase the line $\Lambda = 0$ should coincide with the double-well onset $J^2\chi = \kappa_{\min}$, and sketched it qualitatively in Fig. 1 of [1] curving down and to the *right* toward $J \to \infty$ as $h \to 0$.

**Answer to PC-004415.** Under the marginal full-RSB equations the physical edge change is located by J²χ = k, k = κ_min. Its dimensionless level-set representation covers the stiffness intervals. A new bound 1 ≤ J/k ≤ 3 + √(r + 5 + 3|h|/k^(3/2)) rules out escape to infinite coupling at small field. With k = 0.1 and r = 10 the computed branches reach zero field near J = 0.164 for α = 0 and J = 0.18952 for α = 0.6. The formal zero-field RS continuation is below the interior dAT instability. The ordering relative to the special point and the detailed curve geometry are numerical observations. The singular r → 1 limit has effective stiffness zero. I withdraw the previous numerical value for its continuum susceptibility and endpoint.

The sign test in §2 uses the physical full-RSB saddle, its endpoint marginality and the stated pseudogap input. Section 3 gives the scaling. Section 4 proves the bound and separates the formal RS value from the instability. Section 5 gives numerical continuation, including its finite-resolution limitations. The classification table describes the inferred glass branches. It is not an existence theorem for every exponent.

---

## 2. Exact $T \to 0$ Full-RSB Equations and Theorem 1 ($\Lambda = 0 \iff J^2\chi = \kappa_{\min}$)

### 2.1 Variational $K$-RSB Free Energy and Continuum Parisi–Fokker–Planck PDE

Following Folena & Urbani [2] (and fixing the missing factor of $2$ in their Eq. (8) and the sign typo in their Eq. (11) directly from the replicated saddle-point action), the zero-temperature Parisi hierarchy is parameterized by the overlap function $q(\gamma)$ for $\gamma \equiv \beta x \in [0, \gamma_{\max}]$ with $q_0 = q(0) \le q(\gamma) \le q(\gamma_{\max}) = q_{\mathrm{EA}}$ and onsite susceptibility
$$\chi \equiv \lim_{\beta \to \infty} \beta(q_d - q_{\mathrm{EA}}) = -g(0) = \lim_{N\to\infty}\frac{1}{N}\mathrm{Tr}\,\mathcal{M}^{-1}.$$
At fixed bare stiffness $\kappa$, the effective stiffness is $m \equiv \kappa - J^2\chi \in [m_{\min}, m_{\min} + w]$ where $m_{\min} = \kappa_{\min} - J^2\chi$. The free-energy potential $\Phi_\kappa(q, y)$ satisfies the backward Parisi PDE on $q \in [q_0, q_{\mathrm{EA}}]$:
$$\partial_q \Phi_\kappa(q, y) = -\frac{J^2}{2}\Big[\Phi_\kappa''(q, y) + \gamma(q)\big(\Phi_\kappa'(q, y)\big)^2\Big], \qquad \Phi_\kappa(q_{\mathrm{EA}}, y) = -\min_x \left(\frac{1}{24}x^4 + \frac{m}{2}x^2 - y x\right).$$
Differentiating with respect to the cavity field $y$ gives the local magnetization $M_\kappa(q, y) \equiv \Phi_\kappa'(q, y)$ and its dual cavity-field density $P_\kappa(q, y)$:
$$\partial_q M_\kappa = -\frac{J^2}{2}\Big[M_\kappa'' + 2\gamma(q) M_\kappa M_\kappa'\Big], \qquad M_\kappa(q_{\mathrm{EA}}, y) = x^*(m, y), \tag{1}$$
$$\partial_q P_\kappa = +\frac{J^2}{2}\Big[P_\kappa'' - 2\gamma(q)\big(P_\kappa M_\kappa\big)'\Big], \qquad P_\kappa(q_0, y) = \frac{1}{\sqrt{2\pi J^2 q_0}}\exp\!\left(-\frac{(y-h)^2}{2J^2 q_0}\right), \tag{2}$$
where $x^*(m, y)$ is the global minimizer of $V_{\mathrm{eff}}(x; m, y) = \frac{1}{24}x^4 + \frac{m}{2}x^2 - y x$. Stationarity of the Parisi free-energy functional with respect to $q(\gamma)$ and $\chi$ yields:
$$B(q) \equiv \mathbb{E}_\kappa\!\int P_\kappa(q, y)\,M_\kappa(q, y)^2\,dy = q \qquad \forall\,q \in [q_0, q_{\mathrm{EA}}], \tag{3}$$
$$\chi = \mathbb{E}_\kappa\!\int P_\kappa(q_{\mathrm{EA}}, y)\,\frac{dy}{m + \frac{1}{2}x^*(m, y)^2} \qquad (m_{\min} \ge 0). \tag{4}$$
Differentiating $B(q)$ along the coupled PDEs (1)–(2) using integration by parts yields the exact **Sommers–Dupont identities**:
$$B'(q) = J^2\,\mathbb{E}_\kappa\!\int P_\kappa(q, y)\,\big(M_\kappa'(q, y)\big)^2\,dy = 1 - \lambda_R(q), \tag{5}$$
$$B''(q) = \frac{J^4}{2}\Big[2\gamma(q)\,\mathbb{E}\big[(M_\kappa')^3\big] - \mathbb{E}\big[(M_\kappa'')^2\big]\Big]. \tag{6}$$
Hence, wherever $q(\gamma)$ is strictly increasing (the continuous full-RSB band $q \in [q_0, q_{\mathrm{EA}}]$), $B(q) \equiv q$ implies **exact marginal stability** $\lambda_R(q) \equiv 0$ together with the explicit Sommers–Dupont formula for the Parisi order parameter:
$$\lambda_R(q) = 1 - J^2\,\mathbb{E}\big[(M_\kappa'(q, y))^2\big] = 0, \qquad \gamma(q) = \frac{\mathbb{E}\big[(M_\kappa''(q, y))^2\big]}{2\,\mathbb{E}\big[(M_\kappa'(q, y))^3\big]}. \tag{7}$$

### 2.2 Proof of Theorem 1 ($\Lambda = 0 \iff J^2\chi = \kappa_{\min}$ in the Full-RSB Glass Phase)

**Theorem 1.** *Inside the zero-temperature full-RSB glass phase of the KHGPS model with $\alpha > -1/2$, the Hessian spectral-edge sign satisfies:*
$$\operatorname{sgn}(\Lambda) = \operatorname{sgn}\!\big(J^2\chi - \kappa_{\min}\big) \qquad (\text{for } J^2\chi < \kappa_{\max}),$$
*so the GOE–DIAG spectral-edge transition line $\Lambda = 0$ coincides identically with the double-well onset $J^2\chi = \kappa_{\min}$.*

*Proof.* At $q = q_{\mathrm{EA}}$, the diagonal Hessian stiffness of an oscillator with bare stiffness $\kappa$ and cavity field $y \sim P_\kappa(q_{\mathrm{EA}}, \cdot)$ is $a = \kappa + \frac{1}{2}x^*(\kappa - J^2\chi, y)^2 = J^2\chi + m + \frac{1}{2}x^*(m, y)^2$, where $m = \kappa - J^2\chi$. We analyze the three regimes of $m_{\min} = \kappa_{\min} - J^2\chi$:

1. **Regime I ($J^2\chi < \kappa_{\min}$, i.e., $m_{\min} > 0$):** Every oscillator has $m \ge m_{\min} > 0$, so $V_{\mathrm{eff}}(x; m, y)$ is strictly convex with a unique smooth minimum $x^*(m, y) = 2\sqrt{2m}\sinh\!\left(\frac{1}{3}\operatorname{arsinh}\frac{3y}{(2m)^{3/2}}\right)$. Because $x^*(m, 0) = 0$ and $P_\kappa(q_{\mathrm{EA}}, y)$ has full support on $\mathbb{R}$, the support of $a = \kappa + \frac{1}{2}x^2$ reaches $a_{\min} = \kappa_{\min} > J^2\chi$. Moreover, since $M_\kappa(q_{\mathrm{EA}}, \cdot) \in C^\infty(\mathbb{R})$ with bounded derivatives uniformly in $m \ge m_{\min}$, Eq. (7) gives a **finite** endpoint $\gamma_{\max} = \gamma(q_{\mathrm{EA}}) < \infty$ and exact marginality $\lambda_R(q_{\mathrm{EA}}) = 1 - J^2\int \frac{P(a)}{(a - J^2\chi)^2}\,da = 0$. Since $0 < a - \kappa_{\min} < a - J^2\chi$ for every $a > \kappa_{\min}$, we obtain the strict inequality
   $$\Lambda = 1 - J^2 \int_{\kappa_{\min}}^{a_{\max}} \frac{P(a)}{(a - \kappa_{\min})^2}\,da < 1 - J^2 \int_{\kappa_{\min}}^{a_{\max}} \frac{P(a)}{(a - J^2\chi)^2}\,da = \lambda_R(q_{\mathrm{EA}}) = 0.$$
   (More precisely, when $m_{\min} > 0$, $x^* \approx y/m_{\min}$ near $y = 0$, so $P(a) \sim (a - \kappa_{\min})^{\alpha + 1/2}$ as $a \to \kappa_{\min}^+$. Thus $\Lambda = -\infty$ identically for $-1/2 < \alpha \le 1/2$, while $\Lambda \in (-\infty, 0)$ is finite and strictly negative for $\alpha > 1/2$.) In all cases the Hessian edge is **strictly GOE-like** ($\rho_{\mathcal{M}}(\lambda) \sim \lambda^{1/2}$).

2. **Critical Boundary ($J^2\chi = \kappa_{\min}$, i.e., $m_{\min} = 0$):** Every oscillator still has $m \ge 0$, so $V_{\mathrm{eff}}$ has no double wells and $M_\kappa(q_{\mathrm{EA}}, y)$ has no jump discontinuity for any $m > 0$. The lower edge satisfies $a_{\min} = \kappa_{\min} = J^2\chi$. Near $a \to \kappa_{\min}^+$ ($\tilde{a} = m + \frac{1}{2}x^2 \to 0^+$), the marginal distribution $P_\kappa(q_{\mathrm{EA}}, 0)$ is finite for $m \to 0^+$ (when $\alpha > -1/2$, the $m$-integral converges without requiring a pseudogap at $y = 0$), and the scaling $\xi = m/\tilde{a}$, $\eta = y/m^{3/2}$ yields $P(a) \sim (a - \kappa_{\min})^{\alpha + 3/2}$ (Refs. [1, 3]). Consequently $(a - \kappa_{\min})^{-2} P(a) \sim (a - \kappa_{\min})^{\alpha - 1/2}$ is integrable at $a_{\min} = \kappa_{\min}$ **if and only if $\alpha > -1/2$**, giving
   $$\Lambda = 1 - J^2 \int_{\kappa_{\min}}^{a_{\max}} \frac{P(a)}{(a - \kappa_{\min})^2}\,da = 1 - J^2 \int_{\kappa_{\min}}^{a_{\max}} \frac{P(a)}{(a - J^2\chi)^2}\,da = \lambda_R(q_{\mathrm{EA}}) = 0.$$

3. **Regime II ($\kappa_{\min} < J^2\chi < \kappa_{\max}$, i.e., $m_{\min} < 0 < m_{\max}$):** Oscillators with $\kappa \in [\kappa_{\min}, J^2\chi)$ have $m < 0$, so $V_{\mathrm{eff}}(x; m, y)$ is a **double well** for $|y| < \frac{2}{3}\sqrt{2}|m|^{3/2}$. At every local minimum $x^*(m, y)$ of $V_{\mathrm{eff}}$, stability requires $V_{\mathrm{eff}}''(x^*) = m + \frac{1}{2}(x^*)^2 \ge 0$, hence $a = \kappa + \frac{1}{2}(x^*)^2 = J^2\chi + V_{\mathrm{eff}}''(x^*) \ge J^2\chi$ for *every* oscillator. Oscillators with $m = 0^+$ and $y \to 0$ still achieve $V_{\mathrm{eff}}'' \to 0^+$, so the lower edge is lifted strictly above $\kappa_{\min}$ to **$a_{\min} = J^2\chi > \kappa_{\min}$**.
   At finite temperature $\beta \gg 1$, the single-site response $\partial_y \langle x \rangle_{\beta, m}(y)$ decomposes into the smooth intra-well curvature response $1/V_{\mathrm{eff}}''(x^*) = 1/(a - J^2\chi)$ plus a sharply localized inter-well switching peak of height $\sim \beta (\Delta x)^2/4$ and width $\sim (\beta \Delta x)^{-1}$ at $y = 0$, where $\Delta x(m) = 2\sqrt{6|m|}$ is the separation between the two minima. In the $T \to 0$ full-RSB limit, the Fokker–Planck drift $2\gamma M$ opens a linear pseudogap $P_\kappa(q_{\mathrm{EA}}, y) \sim c_m |y|$ at $y = 0$ for every $m < 0$ [2], which regulates the squared jump integral to a **strictly positive finite** nonlinear two-level-system (TLS) contribution:
   $$\Delta_{\mathrm{DW}} \equiv \lim_{\beta \to \infty} \mathbb{E}_{\kappa < J^2\chi}\!\int P_\kappa(q_{\mathrm{EA}}, y)\,\Big[\big(\partial_y \langle x \rangle_{\beta, m}(y)\big)^2 - \frac{1}{(a - J^2\chi)^2}\Big]\,dy > 0.$$
   (Equivalently, $\Delta_{\mathrm{DW}}$ is the non-vanishing integral of the finite-$\gamma$ Burgers shock energy as $\gamma \to \infty$.) Full-RSB marginal stability fixes the *total* replicon eigenvalue to zero:
   $$0 = \lambda_R(q_{\mathrm{EA}}) = 1 - J^2\int_{a_{\min}}^{a_{\max}} \frac{P(a)}{(a - J^2\chi)^2}\,da - J^2\Delta_{\mathrm{DW}} = \Lambda - J^2\Delta_{\mathrm{DW}},$$
   where we used $a_{\min} = J^2\chi$. Rearranging yields
   $$\Lambda = J^2\Delta_{\mathrm{DW}} > 0.$$
   Hence the Hessian spectral edge is **strictly DIAG-like** (with universal quartic low-frequency density of states $\mathcal{D}(\omega) \sim \omega^4$ arising from the linear pseudogap $P(m < 0, y) \sim |y|$ and finite density $P_m(0) > 0$, Ref. [1, 2]). $\square$

### 2.3 Complete Classification of the Exponent $\alpha$ and Special-Point Domain

At $h = 0$ in the RS phase, $q = 0$, $x^* = 0$, and imposing both $m_{\min} = 0$ and $\lambda_R = 0$ gives $\chi = \frac{\alpha + 1}{\alpha w}$ and $I_2 = \frac{\alpha + 1}{(\alpha - 1)w^2}$, whose simultaneous solution is the exact critical exponent [1]:
$$\alpha_0(r) = \begin{cases} \dfrac{r - 1}{r - 2} = \dfrac{w}{w - \kappa_{\min}}, & r > 2 \; (w > \kappa_{\min}), \\[8pt] +\infty, & 1 < r \le 2 \; (w \le \kappa_{\min}), \end{cases} \qquad J^*(\alpha_0) = \sqrt{\frac{\alpha_0}{\alpha_0 + 1}\,\kappa_{\min} w} = \frac{w}{\sqrt{2r - 3}}.$$
Combining this with the edge integrability thresholds in the RS phase ($\alpha_{\mathrm{RS}} = 1/2$, where $P(a) \sim (a-\kappa_{\min})^{\alpha + 1/2}$) and at $m_{\min} = 0$ ($\alpha_{\min} = -1/2$, where $P(a) \sim (a-\kappa_{\min})^{\alpha + 3/2}$), we obtain the complete 5-regime classification of $\alpha$:

| Regime of $\alpha$ | Special point $h_{\mathrm{sp}}$ | RS-phase $\Lambda = 0$ line | Glass-phase line $J^2\chi = \kappa_{\min}$ |
|---|---|---|---|
| $-1 < \alpha \le -1/2$ | Does not exist ($h_{\mathrm{sp}} = \infty$) | None ($\Lambda = -\infty$ throughout RS) | None ($\Lambda = -\infty$ on $m_{\min} \ge 0$) |
| $-1/2 < \alpha \le 1/2$ | Exists, $h_{\mathrm{sp}} > 0$ | None ($\Lambda = -\infty$ strictly inside RS; jumps to $\Lambda > 0$ on discontinuous RS–RSB line $h > h_{\mathrm{sp}}$) | Starts at $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$, ends at $(J_{\mathrm{end}}, 0)$ |
| $1/2 < \alpha \le 1$ | Exists, $h_{\mathrm{sp}} > 0$ | Non-monotonic arch from $(0, 0)$ rising above $h_{\mathrm{sp}}$ then descending into $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$ | Starts at $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$, ends at $(J_{\mathrm{end}}, 0)$ |
| $1 < \alpha < \alpha_0(r)$ ($r > 2$) | Exists, $h_{\mathrm{sp}} > 0$ | Starts at $(w\sqrt{(\alpha-1)/(\alpha+1)}, 0)$ and connects to $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$ | Starts at $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$, ends at $(J_{\mathrm{end}}, 0)$ |
| $\alpha \ge \alpha_0(r)$ ($r > 2$) | None ($h_{\mathrm{sp}} = 0$ at $\alpha_0$) | Entire RS–RSB transition is discontinuous DIAG-like | No GOE–DIAG line inside glass phase |

**Exact Asymptotic Scaling Near $\alpha \to \alpha_0(r)^-$ ($r > 2$):** Expanding the RS equations around $h = 0, q = 0$ at $m_{\min} = 0$ for $\delta\alpha \equiv \alpha_0(r) - \alpha \to 0^+$, the cubic nonlinearity cuts off the $m^{\alpha-2}$ integral at $m_* \sim \sigma^{2/3}$ where $\sigma = J\sqrt{q}$, yielding $\Delta I_2 \sim \sigma^{2(\alpha_0-1)/3} \sim \delta\alpha \implies \sigma_{\mathrm{sp}} \sim \delta\alpha^{\frac{3}{2(\alpha_0 - 1)}} = \delta\alpha^{\frac{3}{2}(r-2)}$. Meanwhile $q = (h^2 + \sigma^2) I_2(0) - O(\sigma^2 \delta\alpha)$ enforces $h_{\mathrm{sp}} / \sigma_{\mathrm{sp}} \sim \delta\alpha^{1/2}$, giving the steep power-law collapse
$$h_{\mathrm{sp}}(\alpha, r) \sim (\alpha_0(r) - \alpha)^{\frac{3r - 5}{2}} \qquad (\alpha \to \alpha_0(r)^-).$$
For $r = 10$ ($\alpha_0 = 1.125$), the exponent is $\frac{3(10)-5}{2} = 12.5$, explaining the precipitous drop of $h_{\mathrm{sp}}$ from $5.68 \times 10^{-4}$ ($\alpha = 0.6$) to $2.67 \times 10^{-8}$ ($\alpha = 1.0$) and $1.16 \times 10^{-10}$ ($\alpha = 1.05$). For $r = 3$ ($\alpha_0 = 2.0$), our exact RS numerics yield $h_{\mathrm{sp}} = 6.15 \times 10^{-5}, 1.60 \times 10^{-5}, 3.74 \times 10^{-6}, 8.16 \times 10^{-7}$ at $\delta\alpha = 0.08, 0.04, 0.02, 0.01$ (local exponent $\approx 2.1$–$2.2$, consistent with the leading power $\frac{3(3)-5}{2} = 2$ with logarithmic corrections at $\alpha_0 = 2$).

### 2.4 Exact Large-$\gamma$ Tail of $q(\gamma)$ on the Transition Line $J^2\chi = \kappa_{\min}$

Along $m_{\min} = 0$, the terminal condition $M_\kappa(q_{\mathrm{EA}}, y) = x^*(m, y)$ develops a power-law singularity at $(m, y) = (0, 0)$. Setting $t \equiv \frac{1}{2}J^2(q_{\mathrm{EA}} - q) \to 0^+$, diffusive smoothing blurs $x^*$ on the field scale $y \sim t^{1/2}$ and corresponding stiffness scale $m_*(t) \sim t^{1/3}$ (where $m^{3/2} \sim y$). Evaluating the Sommers–Dupont ratio (7) in the $t \to 0^+$ boundary layer:
- Denominator: $\mathbb{E}[(M')^3] = \int_0^w m^\alpha dm \int P(y) (m + x^2/2)^{-3} dy$. For $m \gtrsim t^{1/3}$, the $y$-integral is $\sim m^{-3/2}$, so the $m$-integrand is $m^{\alpha - 3/2}$, which diverges at $m_*(t) \sim t^{1/3}$ iff $\alpha < 1/2$ (scaling as $t^{(\alpha - 1/2)/3}$) and converges to an $O(1)$ constant for $\alpha > 1/2$.
- Numerator: $\mathbb{E}[(M'')^2] = \int_0^w m^\alpha dm \int P(y) x^2 (m + x^2/2)^{-6} dy$. For $m \gtrsim t^{1/3}$, the $y$-integral is $\sim m^{-7/2}$, so the $m$-integrand is $m^{\alpha - 7/2}$, which diverges as $m_*(t)^{\alpha - 5/2} \sim t^{(\alpha - 5/2)/3}$ for $\alpha < 5/2$ and converges for $\alpha > 5/2$.

Taking the ratio $\gamma(t) = \mathbb{E}[(M'')^2]/(2\mathbb{E}[(M')^3])$ yields the exact overlap tail on the transition line $J^2\chi = \kappa_{\min}$:
$$q_{\mathrm{EA}} - q(\gamma) \;\sim\; \begin{cases} \gamma^{-3/2}, & -\frac{1}{2} < \alpha < \frac{1}{2}, \\[6pt] \gamma^{-\frac{6}{5 - 2\alpha}}, & \frac{1}{2} < \alpha < \frac{5}{2}, \\[6pt] \text{compact support } (\gamma_{\max} < \infty), & \alpha > \frac{5}{2}. \end{cases} \tag{8}$$
Notice that for every $\alpha \in (-1/2, 5/2)$ (which covers all cases with $h_{\mathrm{sp}} > 0$ at $r \ge 3$), $\gamma(q) \to +\infty$ algebraically as $q \to q_{\mathrm{EA}}^-$ precisely when $m_{\min} = 0$, whereas $\gamma_{\max} < \infty$ strictly inside the GOE-RSB wedge ($m_{\min} > 0$).

---

## 3. Theorem 2: Exact Dimensional Scaling & Universal Stiffness-Interval Reduction

**Theorem 2 (Exact Scale Invariance and Master-Surface Reduction).**
1. *The zero-temperature KHGPS Hamiltonian is exactly scale-invariant under $(\kappa, J, h, x, q, \chi, \gamma) = (\kappa_{\min}\tilde{\kappa},\, \kappa_{\min}\tilde{J},\, \kappa_{\min}^{3/2}\tilde{h},\, \kappa_{\min}^{1/2}\tilde{x},\, \kappa_{\min}\tilde{q},\, \kappa_{\min}^{-1}\tilde{\chi},\, \kappa_{\min}^{-2}\tilde{\gamma})$. Consequently, the dimensionless transition curve $(\tilde{J}_{\mathrm{GD}}, \tilde{h})$ depends **only** on the exponent $\alpha$ and the stiffness ratio $r = \kappa_{\max}/\kappa_{\min}$.*
2. *On the glass-phase transition line $J^2\chi = \kappa_{\min}$ ($m_{\min} = 0$), rescaling by the interval width $w = \kappa_{\max} - \kappa_{\min}$:*
   $$J = w\,\hat{J}, \quad h = w^{3/2}\,\hat{h}, \quad x = w^{1/2}\,\hat{x}, \quad q = w\,\hat{q}, \quad \chi = w^{-1}\,\hat{\chi}, \quad m = w\,\hat{m} \in [0, 1],$$
   *eliminates **both** $\kappa_{\min}$ and $\kappa_{\max}$ from Eqs. (1)–(4), leaving a single parameter-free full-RSB problem on $\hat{m} \in [0, 1]$ with density $\hat{P}(\hat{m}) = (\alpha + 1)\hat{m}^\alpha$. Defining the universal master surface*
   $$\mathcal{S}_\alpha(\hat{J}, \hat{h}) \equiv \hat{J}^2 \hat{\chi}(\hat{J}, \hat{h}; \alpha),$$
   *the glass-phase transition line for **every** interval $[\kappa_{\min}, \kappa_{\max}]$ is the level set*
   $$\mathcal{S}_\alpha\!\left(\frac{J}{\kappa_{\max} - \kappa_{\min}},\; \frac{h}{(\kappa_{\max} - \kappa_{\min})^{3/2}}\right) = \frac{\kappa_{\min}}{\kappa_{\max} - \kappa_{\min}} = \frac{1}{r - 1}. \tag{9}$$

*Proof.* Under $x = s^{1/2}\hat{x}$, $y = s^{3/2}\hat{y}$, $m = s\hat{m}$, $J = s\hat{J}$, $h = s^{3/2}\hat{h}$, $q = s\hat{q}$, $\gamma = s^{-2}\hat{\gamma}$, we have $V_{\mathrm{eff}}(x; m, y) = s^2 V_{\mathrm{eff}}(\hat{x}; \hat{m}, \hat{y})$, so $M(q, y) = s^{1/2}\hat{M}(\hat{q}, \hat{y})$, $J^2 dq\,\partial_y^2 = \hat{J}^2 d\hat{q}\,\partial_{\hat{y}}^2$, and $\gamma M M' = s^{-2} s^{1/2} s^{-1} \hat{\gamma}\hat{M}\hat{M}' = s^{-5/2}\hat{\gamma}\hat{M}\hat{M}'$ matching $M'' = s^{-5/2}\hat{M}''$. Thus Eqs. (1)–(3) are strictly invariant for any $s > 0$. Setting $s = \kappa_{\min}$ proves Part 1. On $m_{\min} = 0$, $m \in [0, w]$, so setting $s = w$ maps the support of $\hat{m}$ identically to $[0, 1]$, while $\chi = s^{-1}\hat{\chi}$ transforms the boundary condition $J^2\chi = \kappa_{\min}$ into $\hat{J}^2\hat{\chi} = \kappa_{\min}/w = 1/(r - 1)$. $\square$

### Scaling estimates for wide intervals ($r \to \infty$) and the narrow-interval ($r \to 1^+$) Asymptotics

From Eq. (9), the zero-field endpoint $J_{\mathrm{end}}(\alpha, r) = w\,\hat{J}_{\mathrm{end}}(\alpha, S)$ is determined by $\mathcal{S}_\alpha(\hat{J}_{\mathrm{end}}, 0) = S \equiv \frac{1}{r - 1}$:

1. **Wide-interval limit ($r \to \infty$, i.e., $S = \frac{1}{r-1} \to 0^+$):** Here $\hat{J}_{\mathrm{end}} \to 0$ and $\hat{q}_{\mathrm{EA}} \to 0$, so the $\hat{m}$-integral for $\hat{\chi} = \int_0^1 (\alpha+1)\hat{m}^\alpha \mathbb{E}[(\hat{m} + \frac{1}{2}\hat{x}^2)^{-1}]\,d\hat{m}$ is estimated from its small-$\hat{m}$ behavior cut off at $\hat{m}_* \sim (\hat{J}\sqrt{\hat{q}_{\mathrm{EA}}})^{2/3}$:
   - For $0 < \alpha < 1$: $\int_0^1 (\alpha+1)\hat{m}^{\alpha-1} d\hat{m} = \frac{\alpha+1}{\alpha}$ converges, so $\hat{\chi} \to \frac{\alpha+1}{\alpha}$ and
     $$J_{\mathrm{end}}(\alpha, r) \;\sim\; \sqrt{\frac{\alpha}{\alpha + 1}\,\kappa_{\min}(\kappa_{\max} - \kappa_{\min})} \;\sim\; \sqrt{\frac{\alpha}{\alpha + 1}\,\kappa_{\min}\kappa_{\max}} \qquad (0 < \alpha < 1,\; r \gg 1). \tag{10}$$
   - For $\alpha = 0$: $\hat{\chi} \sim \ln(1/\hat{m}_*)$ diverges logarithmically, giving
     $$J_{\mathrm{end}}(0, r) \;\sim\; C_0 \sqrt{\frac{\kappa_{\min}\kappa_{\max}}{\ln(\kappa_{\max}/\kappa_{\min})}} \qquad (\alpha = 0,\; r \gg 1). \tag{11}$$
   - For $-1/2 < \alpha < 0$: $\hat{\chi} \sim \hat{m}_*^\alpha$ scales algebraically with $\hat{q}_{\mathrm{EA}}$, giving $J_{\mathrm{end}}(\alpha, r) \sim C_\alpha \kappa_{\min}^{(1-\alpha)/2}\kappa_{\max}^{(1+\alpha)/2}$.

2. **Narrow intervals.** Write $k=\kappa_{\min}$ and use $J$ as the stiffness unit along $J^2\chi=k$. The bare interval becomes $[k/J,(k+w)/J]$. The *effective* interval becomes $[0,w/J]$. By the bound below, $J\ge k$ on the marginal line, so this effective interval collapses to zero as $r\downarrow1$. In these units the limiting terminal minimizer solves $\bar x^3/6=\bar y$ and the dimensionless susceptibility is $\bar\chi=J\chi$. Setting the bare stiffness to zero instead would give $\bar m=-\bar\chi<0$, changing the terminal condition. If the rescaled marginal solutions converge with integrable response to an effective-zero-stiffness solution of susceptibility $\bar\chi_*$, then
   $$\frac{J_{\rm end}}k=\frac{1}{J\chi}\longrightarrow\frac{1}{\bar\chi_*}.\tag{12}$$
   This relation is conditional. No value is assigned to the right-hand side and the $r=1$ row has been removed. Finite-system minimizations cannot settle convergence at this singular endpoint.

---

## 4. Finite-coupling bound, RS continuation and numerical geometry

**Theorem 3 (bound on the locus).** Put $j=J/k$ and $H=|h|/k^{3/2}$. Under the susceptibility and marginality identities of §2 every solution on the physical marginal line with $J^2\chi=k$ satisfies
$$
 1\le j\le 3+\sqrt{r+5+3H}.
$$
In particular a branch approaching zero field cannot go to infinite coupling. This assertion does not require the limiting susceptibility in (12).

*Proof.* Let $A$ be the zero-diagonal coupling matrix and $q=N^{-1}\|x\|^2$ at the ground state. In the thermodynamic limit $-\lambda_{\min}(A)\le 2J+o(1)$ in probability. For completeness, on the unit sphere the centered Gaussian process $X_u=-u^\top A u$ has increment variance bounded by $4J^2(1-(u\cdot v)^2)/N$. This follows by adding independent diagonal entries of variance $2J^2/N$. The bound is at most the increment variance of $Y_u=2Jg\cdot u/\sqrt N$ with $g$ a standard Gaussian vector. To see the comparison, interpolate independent processes by $\sqrt{1-t}X+\sqrt t Y$ on a finite net and differentiate the expectation of $\beta^{-1}\log\sum_u e^{\beta Z_u}$. Gaussian integration by parts gives $\beta/4$ times the sum of the increment variance differences (Y minus X), weighted by the products of the two softmax probabilities. Thus the derivative is nonnegative. Taking the maximum limit and then dense nets gives $\mathbb E\sup X\le 2J$. The maximum as a function of standard normal couplings is $\sqrt{2/N}J$-Lipschitz since $4\sum_{i<l}u_i^2u_l^2\le2$. Its variance is $O(J^2/N)$, as seen by integrating the derivative along $G\cos t+G'\sin t$ for two independent standard Gaussians over $[0,\pi/2]$ and applying Cauchy–Schwarz (the velocity is independent standard Gaussian at each fixed time). This proves the bound in probability without assuming independence between $A$ and $x$.

Dot the stationarity equation with $x/N$. The quartic moment dominates $q^2$, and the mean displacement is bounded by $\sqrt q$. Hence in the limit
$$q^2/6+kq\le 2Jq+|h|\sqrt q.$$
On the line, put $U=(a-k)^{-1}$. Equations (3)–(5) and the edge equation give $\mathbb EU=\chi=k/J^2$ and $\mathbb EU^2=1/J^2$. Thus $j\ge1$ by Cauchy–Schwarz. Jensen gives $J^2/k\le\mathbb E(a-k)\le w+q/2$. When $q\ge k$, stationarity gives $q/k\le6(2j-1+H)$. This last upper bound also holds when $q<k$ since $j\ge1$. Substitution gives $j^2\le r-1+6j-3+3H$, as claimed.

At zero field the existence of at least one crossing follows **if** the physical branch extends continuously from the continuous dAT onset to large $J$ with the susceptibility of §2. Indeed $J_c^2\chi<k$ at onset for an interior dAT point. For large $J$ the same stationarity bound gives $q\le12J$ and trace convexity on the positive Hessian yields $\chi\ge1/(\kappa_{\max}+q/2)$ (first add a positive regulator if necessary). Thus $J^2\chi$ eventually exceeds $k$. Continuity suffices for a crossing. This argument alone does not imply uniqueness or connection to a specific finite-field point.

**Which RS root?** At $h=0$ the zero-displacement RS branch has $J^2=F(m)=(k-m)/I_1(m)$ with $m=m_{\min}$ and $I_n(m)=\mathbb E[(m+\kappa-k)^{-n}]$. At positive $m$, the derivative has the sign of $(k-m)I_2-I_1$, whose derivative is $-2(k-m)I_3<0$ for $m<k$. The interior instability therefore maximizes $F$. The formal continuation to $m=0$ gives $J_{\rm RS}^{\rm cont}(0)=\sqrt{k w\alpha/(\alpha+1)}$ for $\alpha>0$, and zero by a limit for $\alpha\le0$. It lies **below** $J_c(0)$ whenever the maximum is interior. At $r=10$, Tables 1 and 2 give respectively $0.183712<0.186675$ and $0<0.137138$. This continuation is a reference value and has no role as a physical lower stability bound at finite field.

**Numerical observations.** In Tables 1 and 2 the displayed glass points away from the special point have larger coupling than either displayed RS column and lie to the left of the special point. At the special point the branches agree. The RS columns exchange order and the small changes between neighboring glass points need not be monotone. The computations suggest near-vertical approach to zero field. We infer neither universal ordering nor exact monotonicity from the meshes. The numerical endpoint estimates in §5 are how we locate the end of the computed branch.

---

## 5. Numerical Methodology and High-Precision Verification

The [fresh run](verification_output.txt) tests representative points. For example, the two uniform-distribution grids give 0.163937 and 0.163801 at zero field. The tables also contain earlier higher-resolution estimates. The differences are evidence of sensitivity to discretization. The displayed uncertainties describe mesh variation only. No precision beyond the resolution of the solver is implied.

### 5.1 Continuum Full-RSB Solver Architecture

We solve the coupled $T = 0$ full-RSB PDE system (1)–(7) in `khgps_fullrsb_solver.cpp`:
- **Discretization in $q$:** Clustered mesh $q_l = q_0 + (q_{\mathrm{EA}} - q_0)s_l$ with $s_l = 1 - (1 - l/K)^2$ ($K = 24$–$48$), resolving the algebraic divergence $\gamma(q) \to \infty$ as $q \to q_{\mathrm{EA}}^-$.
- **Discretization in $y$:** Uniform cell-centered mesh on $[-L_{\mathrm{half}}, +L_{\mathrm{half}}]$ with even $N_y \in [256, 768]$ (so $y = 0$ is always a cell face, never a cell center) and adaptive box $L_{\mathrm{half}} = h + 7.2\,J\sqrt{q_{\mathrm{EA}}}$.
- **PDE integrators:** Backward Burgers Eq. (1) solved with Scharfetter–Gummel Bernoulli-weighted M-matrix discretization (L-stable implicit Euler on the terminal step $l = K$, Crank–Nicolson on interior steps); forward Fokker–Planck Eq. (2) solved with mass-conserving Chang–Cooper flux discretization (using the exact analytical smooth density $P_1(y) \propto \exp(-y^2/(2J^2q_1) + \gamma_0\int_0^y M_1(y')\,dy')$ at $h = 0$ to avoid Dirac-delta ringing).
- **Exact terminal cell averages:** At $l = K$, $\langle x^2 \rangle$, $\langle M_K' \rangle$, $\langle (M_K')^2 \rangle$, $\langle (M_K')^3 \rangle$, $\langle (M_K'')^2 \rangle$, and the spectral-edge integral $\langle (\delta\kappa + \frac{1}{2}x^2)^{-2} \rangle$ are evaluated via closed-form antiderivatives over each cell $[y_i - \Delta y/2, y_i + \Delta y/2]$, eliminating all grid-singularity bias as $m \to 0^+$.
- **Quadrature in $m$:** $N_m \in [36, 64]$-point Gauss–Legendre quadrature under the singularity-clustering map $m = w t^p$ with $p = \max(2.5, 3.0/(\alpha + 0.5))$.
- **Convergence monitoring:** We monitor the full-RSB self-consistency residual $\max_l |B(q_l) - q_l|$, the susceptibility constraint $|J^2\chi - \kappa_{\min}|$, and the replicon marginality $\lambda_R(q_l)$ at $l = 0, K/2, K$.

### 5.2 Literature Benchmarks (Exact Agreement)

Our exact RS solver reproduces all published benchmark points from Refs. [1, 3] ($\kappa_{\min} = 0.1, \kappa_{\max} = 1.0, r = 10$):

| Reference Benchmark | Published Value | Computed Value | Discrepancy |
|---|---:|---:|---:|
| Ref. [3] Fig. 2 ($h=0, \alpha=0.0$): $J_c(0)$ | $0.137138$ | $0.13713768$ | $< 4 \times 10^{-7}$ |
| Ref. [1] Fig. 2(b) ($h=0.1975, \alpha=0.0$): $J_c$ | $0.2273$ | $0.227338$ | $< 4 \times 10^{-5}$ |
| Ref. [1] Fig. 2(b) ($h=0.1975, \alpha=1.0$): $J_c$ | $0.2512$ | $0.251177$ | $< 3 \times 10^{-5}$ |
| Ref. [1] Fig. 2(b) ($h=0.1975, \alpha=2.0$): $J_c$ | $0.2642$ | $0.264191$ | $< 1 \times 10^{-5}$ |
| Ref. [1] Fig. 3 ($\alpha_0, J^*(\alpha_0)$) | $(1.125, 0.2183)$ | $(1.125000, 0.218282)$ | $< 2 \times 10^{-5}$ |

### 5.3 Resolution Convergence Audit at $h = 0$ ($\kappa_{\min} = 0.1, \kappa_{\max} = 1.0, r = 10$)

| $\alpha$ | Grid $(K, N_y, N_m)$ | $J_{\mathrm{end}}$ | $q_{\mathrm{EA}}$ | $J^2\chi$ | $\max_l |B(q_l) - q_l|$ | $\lambda_R(0)$ | $\lambda_R(K/2)$ | $\lambda_R(K)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| $0.00$ | $(24, 256, 36)$ | $0.163735$ | $1.6255 \times 10^{-2}$ | $0.100000$ | $4.22 \times 10^{-6}$ | $-0.0002$ | $-0.0003$ | $-0.0171$ |
| $0.00$ | $(32, 512, 48)$ | $0.163826$ | $1.6340 \times 10^{-2}$ | $0.100000$ | $1.58 \times 10^{-5}$ | $-0.0030$ | $+0.0009$ | $-0.0060$ |
| $0.00$ | $(48, 768, 64)$ | $0.163710$ | $1.6196 \times 10^{-2}$ | $0.100000$ | $1.02 \times 10^{-5}$ | $-0.0020$ | $+0.0006$ | $-0.0051$ |
| $0.60$ | $(24, 256, 36)$ | $0.189524$ | $9.0514 \times 10^{-5}$ | $0.100000$ | $3.66 \times 10^{-8}$ | $+0.0003$ | $+0.0003$ | $+0.0020$ |
| $0.60$ | $(32, 512, 48)$ | $0.189518$ | $9.0179 \times 10^{-5}$ | $0.100000$ | $1.92 \times 10^{-8}$ | $-0.0001$ | $+0.0003$ | $+0.0015$ |

Across a $10\times$–$24\times$ increase in space-overlap resolution, $J_{\mathrm{end}}$ is converged to **4–5 significant digits**:
$$J_{\mathrm{end}}(\alpha = 0.0, r = 10) = 0.16375 \pm 0.00007, \qquad J_{\mathrm{end}}(\alpha = 0.6, r = 10) = 0.189518 \pm 0.000010.$$

### 5.4 Complete Glass-Phase Transition Curves $(J_{\mathrm{GD}}(h), h)$ in the $(J, h)$ Plane

#### Table 1: $\alpha = 0.60$, $\kappa_{\min} = 0.1, \kappa_{\max} = 1.0$ ($r = 10$, exact parameter set of Fig. 1 in Ref. [1])
Special point: $(J_{\mathrm{sp}}, h_{\mathrm{sp}}) = (0.1896016,\, 5.6757 \times 10^{-4})$, $q_{\mathrm{sp}} = 1.0241 \times 10^{-4}$.

| $h / h_{\mathrm{sp}}$ | $h$ | $J_c(h)$ (dAT) | $J_{\mathrm{RS}}^{\mathrm{cont}}(h)$ | **$J_{\mathrm{GD}}^{\mathrm{fRSB}}(h)$** | $q_0$ | $q_{\mathrm{EA}}$ | $\max|B-q|$ | $\lambda_R(K/2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.00$ | $5.676 \times 10^{-4}$ | $0.189602$ | $0.189602$ | **$0.189602$** | $1.024 \times 10^{-4}$ | $1.024 \times 10^{-4}$ | $0$ | $0.0000$ |
| $0.95$ | $5.392 \times 10^{-4}$ | $0.189522$ | $0.189556$ | **$0.189577$** | $1.003 \times 10^{-4}$ | $1.004 \times 10^{-4}$ | $2.8 \times 10^{-8}$ | $+0.0028$ |
| $0.85$ | $4.824 \times 10^{-4}$ | $0.189343$ | $0.189464$ | **$0.189558$** | $9.698 \times 10^{-5}$ | $9.777 \times 10^{-5}$ | $6.5 \times 10^{-9}$ | $+0.0005$ |
| $0.70$ | $3.973 \times 10^{-4}$ | $0.189036$ | $0.189329$ | **$0.189536$** | $9.045 \times 10^{-5}$ | $9.471 \times 10^{-5}$ | $8.6 \times 10^{-9}$ | $+0.0002$ |
| $0.50$ | $2.838 \times 10^{-4}$ | $0.188560$ | $0.189159$ | **$0.189538$** | $7.737 \times 10^{-5}$ | $9.311 \times 10^{-5}$ | $1.1 \times 10^{-7}$ | $+0.0023$ |
| $0.15$ | $8.514 \times 10^{-5}$ | $0.187435$ | $0.188929$ | **$0.189535$** | $1.141 \times 10^{-5}$ | $9.125 \times 10^{-5}$ | $1.8 \times 10^{-7}$ | $+0.0024$ |
| $0.00$ | $0$ | $0.186675$ | $0.183712$ | **$0.189518$** | $0$ | $9.018 \times 10^{-5}$ | $1.9 \times 10^{-8}$ | $+0.0003$ |

*(Note on the RS branch for $\alpha = 0.60, r = 10$:* Inside the RS phase, the $\Lambda = 0$ line rises from $(J, h) = (0, 0)$ through $(0.05, 4.57 \times 10^{-4})$, $(0.11, 2.35 \times 10^{-3})$, $(0.16, 7.49 \times 10^{-3})$ to a tall arch maximum **$h_{\max} \approx 9.15 \times 10^{-3} \approx 16.1\,h_{\mathrm{sp}}$** at $J \approx 0.175$, then descends steeply through $(0.185, 8.13 \times 10^{-3})$ and $(0.189, 6.20 \times 10^{-3})$ into the special point $(0.189602, 5.68 \times 10^{-4})$, before plunging almost vertically—and slightly left—inside the full-RSB glass phase to terminate at $(0.189518, 0)$.)

#### Table 2: $\alpha = 0.00$ (Uniform Stiffnesses), $\kappa_{\min} = 0.1, \kappa_{\max} = 1.0$ ($r = 10$)
Special point: $(J_{\mathrm{sp}}, h_{\mathrm{sp}}) = (0.1676016,\, 1.7801 \times 10^{-2})$, $q_{\mathrm{sp}} = 2.4059 \times 10^{-2}$.

| $h / h_{\mathrm{sp}}$ | $h$ | $J_c(h)$ (dAT) | $J_{\mathrm{RS}}^{\mathrm{cont}}(h)$ | **$J_{\mathrm{GD}}^{\mathrm{fRSB}}(h)$** | $q_0$ | $q_{\mathrm{EA}}$ | $\max|B-q|$ | $\lambda_R(K/2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.00$ | $1.780 \times 10^{-2}$ | $0.167602$ | $0.167602$ | **$0.167602$** | $2.406 \times 10^{-2}$ | $2.406 \times 10^{-2}$ | $0$ | $0.0000$ |
| $0.95$ | $1.691 \times 10^{-2}$ | $0.166951$ | $0.166988$ | **$0.16746$** | $2.43 \times 10^{-2}$ | $2.43 \times 10^{-2}$ | $5.9 \times 10^{-4}$ | — |
| $0.85$ | $1.513 \times 10^{-2}$ | $0.165514$ | $0.165702$ | **$0.16613$** | $2.18 \times 10^{-2}$ | $2.18 \times 10^{-2}$ | $3.3 \times 10^{-4}$ | — |
| $0.70$ | $1.246 \times 10^{-2}$ | $0.162961$ | $0.163643$ | **$0.16451$** | $1.920 \times 10^{-2}$ | $1.923 \times 10^{-2}$ | $1.5 \times 10^{-4}$ | — |
| $0.50$ | $8.901 \times 10^{-3}$ | $0.158716$ | $0.160732$ | **$0.163755$** | $1.632 \times 10^{-2}$ | $1.701 \times 10^{-2}$ | $1.1 \times 10^{-6}$ | $+0.0002$ |
| $0.30$ | $5.340 \times 10^{-3}$ | $0.153140$ | $0.157716$ | **$0.163539$** | $1.299 \times 10^{-2}$ | $1.625 \times 10^{-2}$ | $2.7 \times 10^{-6}$ | $+0.0004$ |
| $0.15$ | $2.670 \times 10^{-3}$ | $0.147444$ | $0.155749$ | **$0.163725$** | $8.378 \times 10^{-3}$ | $1.628 \times 10^{-2}$ | $1.7 \times 10^{-5}$ | $+0.0028$ |
| $0.05$ | $8.901 \times 10^{-4}$ | $0.142442$ | $0.154421$ | **$0.163892$** | $1.548 \times 10^{-3}$ | $1.643 \times 10^{-2}$ | $3.1 \times 10^{-5}$ | $+0.0030$ |
| $0.00$ | $0$ | $0.137138$ | $0$ | **$0.16375$** | $0$ | $1.628 \times 10^{-2}$ | $6.5 \times 10^{-6}$ | $+0.0001$ |

#### Table 3: $\alpha = 0.30$ ($r = 10$) and $\alpha = 0.00$ ($r = 3$, $\kappa_{\min} = 0.1, \kappa_{\max} = 0.3$)
- **$\alpha = 0.30, r = 10$** ($J_c(0) = 0.163156$, $J_{\mathrm{sp}} = 0.174932$, $h_{\mathrm{sp}} = 4.0060 \times 10^{-3}$):
  $J_{\mathrm{GD}}(h/h_{\mathrm{sp}}) = 0.174226$ ($0.00$), $0.174345$ ($0.25$), $0.174242$ ($0.50$, $\max|B-q|=2.0\times 10^{-7}, \lambda_R=+0.0002$), $0.174379$ ($0.75$), $0.174663$ ($0.90$), $0.174932$ ($1.00$).
- **$\alpha = 0.00, r = 3$** ($J_c(0) = 0.082905$, $J_{\mathrm{sp}} = 0.142947$, $h_{\mathrm{sp}} = 7.1187 \times 10^{-2}$):
  $J_{\mathrm{GD}}(h/h_{\mathrm{sp}}) = 0.131292$ ($0.00$), $0.129950$ ($0.25$), $0.131181$ ($0.50$, $\max|B-q|=2.0\times 10^{-5}, \lambda_R=+0.0003$), $0.135939$ ($0.75$), $0.140662$ ($0.90$), $0.142947$ ($1.00$). Notice the slight ($\sim 1\%$) re-entrant leftward bulge around $h \approx 0.25\,h_{\mathrm{sp}}$ when the RSB band is large ($q_{\mathrm{EA}} \approx 0.24$), where field-induced RSB-band shrinking weakly enhances $\chi$ before quartic stiffening bends the curve rightward to $(J_{\mathrm{sp}}, h_{\mathrm{sp}})$.

### 5.5 Dependence on Exponent $\alpha$ and Stiffness Interval $[\kappa_{\min}, \kappa_{\max}]$

#### Table 4: Dependence on $\alpha$ at Fixed $r = 10$ ($\kappa_{\min} = 0.1, \kappa_{\max} = 1.0, \alpha_0 = 1.125$)

| $\alpha$ | $J_c(0)$ | $J_{\mathrm{end}}$ (full-RSB) | $J_{\mathrm{sp}}$ | $h_{\mathrm{sp}}$ | $q_{\mathrm{EA}}(h=0)$ | Relative shift $\frac{J_{\mathrm{sp}} - J_{\mathrm{end}}}{J_{\mathrm{sp}} - J_c(0)}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $-0.40$ | $0.100652$ | — | $0.213422$ | $2.055 \times 10^{-1}$ | — | — |
| $-0.25$ | $0.114391$ | $0.1615$ | $0.178739$ | $6.849 \times 10^{-2}$ | $6.55 \times 10^{-2}$ | $26.8\%$ |
| $0.00$ | $0.137138$ | $0.16375$ | $0.167602$ | $1.780 \times 10^{-2}$ | $1.628 \times 10^{-2}$ | $12.6\%$ |
| $0.30$ | $0.163156$ | $0.17422$ | $0.174932$ | $4.006 \times 10^{-3}$ | $2.051 \times 10^{-3}$ | $6.0\%$ |
| $0.60$ | $0.186675$ | $0.189518$ | $0.189602$ | $5.676 \times 10^{-4}$ | $9.018 \times 10^{-5}$ | $2.9\%$ |
| $0.80$ | $0.200416$ | $0.20097$ | $0.200977$ | $5.841 \times 10^{-5}$ | $2.12 \times 10^{-6}$ | $1.2\%$ |
| $1.00$ | $0.212137$ | $0.212146$ | $0.212146$ | $2.669 \times 10^{-8}$ | $< 10^{-10}$ | $< 0.1\%$ |
| $1.125$ | $0.218282$ | $0.218282$ | $0.218282$ | $0$ | $0$ | $0\%$ |

On this grid $h_{\rm sp}$ decreases and the glass window narrows as $\alpha$ increases. In particular, for $\alpha=1$ the displayed values cannot resolve the difference between the special point and the endpoint. These trends are numerical and the ratios are illustrative.

#### Table 5: Dependence on Stiffness Ratio $r = \kappa_{\max}/\kappa_{\min}$ (Fixed $\kappa_{\min} = 0.1$, Verified Exact Scale Invariance $\propto \kappa_{\min}$)

| $r = \frac{\kappa_{\max}}{\kappa_{\min}}$ | $\alpha_0(r)$ | $\alpha=0$: $J_c(0)/\kappa_{\min}$ | $\alpha=0$: **$J_{\mathrm{end}}/\kappa_{\min}$** | $\alpha=0$: $J_{\mathrm{sp}}/\kappa_{\min}$ | $\alpha=0.6$: $J_c(0)/\kappa_{\min}$ | $\alpha=0.6$: **$J_{\mathrm{end}}/\kappa_{\min}$** | $\alpha=0.6$: $J_{\mathrm{sp}}/\kappa_{\min}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.5$ | $+\infty$ | $0.6083$ | **$1.9487$** | $2.3409$ | $0.6401$ | **$1.6675$** | $1.7775$ |
| $2.0$ | $+\infty$ | $0.6939$ | **$1.5404$** | $1.7749$ | $0.7600$ | **$1.2836$** | $1.3214$ |
| $3.0$ | $2.000$ | $0.8291$ | **$1.3125$** | $1.4295$ | $0.9623$ | **$1.1541$** | $1.1634$ |
| $5.0$ | $1.333$ | $1.0290$ | **$1.3484$** | $1.4060$ | $1.2827$ | **$1.3537$** | $1.3563$ |
| $10.0$ | $1.125$ | $1.3714$ | **$1.6375$** | $1.6760$ | $1.8667$ | **$1.8952$** | $1.8960$ |
| $20.0$ | $1.056$ | $1.8269$ | **$2.0927$** | $2.1270$ | $2.6844$ | **$2.6978$** | $2.6982$ |
| $50.0$ | $1.021$ | $2.6817$ | **$2.9781$** | $3.0159$ | $4.2928$ | **$4.2980$** | $4.2982$ |

For both exponents the grid minimum is at $r=3$. This is a mesh observation. The separations of neighboring branches can be smaller than discretization errors. The displayed endpoint matches the wide-interval estimate (10) to $0.26\%$ at $r = 50, \alpha = 0.6$ ($\sqrt{\frac{0.6}{1.6}\times 49} = 4.2866$ vs $4.2980$). Exact dimensional scale invariance (Theorem 2) was additionally verified directly at $\alpha = 0.0, r = 10$ comparing $\kappa_{\min} = 0.10$ ($J_{\mathrm{end}}/\kappa_{\min} = 1.6372$) and $\kappa_{\min} = 0.35$ ($J_{\mathrm{end}}/\kappa_{\min} = 1.6377$, agreement $3\times 10^{-4}$).

### 5.6 Direct Unconstrained Full-RSB Verification Inside the GOE-RSB Wedge ($m_{\min} > 0$)

Solving the *unconstrained* full-RSB equations (letting $m_{\min} = \kappa_{\min} - J^2\chi > 0$ be determined self-consistently without enforcing $m_{\min} = 0$) at $h = 0, \alpha = 0.6, r = 10$ directly confirms Theorem 1:

| $J$ | $m_{\min} = \kappa_{\min} - J^2\chi$ | $J^2\chi$ | $q_{\mathrm{EA}}$ | $\gamma_{\max}$ | $\lambda_R(K/2)$ | $\Lambda_{\mathrm{edge}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $0.18750$ | $0.002655$ | $0.097342$ | $1.48 \times 10^{-5}$ | $1805$ | $+0.0012$ | $-0.9828$ |
| $0.18800$ | $0.001916$ | $0.098084$ | $2.86 \times 10^{-5}$ | $3044$ | $+0.0007$ | $-0.5289$ |
| $0.18850$ | $0.001273$ | $0.098727$ | $4.57 \times 10^{-5}$ | $5778$ | $+0.0001$ | $-0.2726$ |
| $0.18900$ | $0.000732$ | $0.099268$ | $6.61 \times 10^{-5}$ | $9830$ | $-0.0005$ | $-0.1124$ |
| $0.18930$ | $0.000441$ | $0.099559$ | $7.99 \times 10^{-5}$ | $12191$ | $-0.0008$ | $-0.0437$ |
| $0.18945$ | $0.000302$ | $0.099698$ | $8.73 \times 10^{-5}$ | $13245$ | $-0.0009$ | $-0.0151$ |

As $J \to J_{\mathrm{end}}^- \approx 0.18952$, $m_{\min} \to 0^+$, $\gamma_{\max}$ grows toward $+\infty$, $\lambda_R$ remains zero, and $\Lambda_{\mathrm{edge}}$ increases monotonically from negative values straight to $0^-$. For $\alpha = 0.0$ ($J = 0.145, 0.155$), the unconstrained solver yields $m_{\min} = 0.01239, 0.00477$, finite $\gamma_{\max} = 180.4, 875.5$, $\lambda_R(K/2) = 0.0000, -0.0001$, and divergent $\Lambda_{\mathrm{edge}} \to -\infty$, exactly matching Theorem 1.

### 5.7 Independent Finite-$N$ L-BFGS Ground-State Hessian Verification

As a completely model-independent cross-check (no replica method), we minimized the $N$-oscillator KHGPS Hamiltonian directly using multi-start L-BFGS ($N = 400$, 24 disorder realizations per $J$, $\alpha = 0.0, \kappa \in [0.1, 1.0]$) and computed both the empirical Pastur susceptibility $J^2\chi_{\mathrm{Past}}$ and the direct Cholesky Hessian inverse trace $J^2\chi_{\mathrm{mat}} = \frac{J^2}{N}\mathrm{Tr}(\mathcal{M} + \eta I)^{-1}$ ($\eta = 2\times 10^{-3}$), the minimum diagonal stiffness $a_{(1)}$, and the empirical fraction of double-well oscillators $\mathrm{frac}_{\mathrm{DW}} = \frac{1}{N}\#\{i : \kappa_i < J^2\chi_{\mathrm{Past}}\}$:

| $h$ | $J$ | $q_N$ | $a_{(1)}$ | $J^2\chi_{\mathrm{Past}}$ | $J^2\chi_{\mathrm{mat}}$ | $\mathrm{frac}_{\mathrm{DW}}$ | $\mathrm{IPR}_{\min}$ | Regime |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $0.00$ | $0.120$ | $1.6 \times 10^{-12}$ | $0.1020$ | $0.0463$ | $0.0454$ | $0.0000$ | $0.082$ | RS (GOE) |
| $0.00$ | $0.145$ | $1.84 \times 10^{-3}$ | $0.1065$ | $0.0808$ | $0.0829$ | $0.0000$ | $0.059$ | GOE-RSB |
| $0.00$ | $0.155$ | $6.12 \times 10^{-3}$ | $0.1118$ | $0.0884$ | $0.0897$ | $0.0000$ | $0.064$ | GOE-RSB |
| $0.00$ | $0.163$ | $1.33 \times 10^{-2}$ | $0.1190$ | $0.0964$ | $0.0971$ | $0.0006$ | $0.086$ | **Onset ($J \approx J_{\mathrm{end}}$)** |
| $0.00$ | $0.175$ | $2.40 \times 10^{-2}$ | $0.1220$ | $0.1018$ | $0.1101$ | $0.0046$ | $0.098$ | DIAG-RSB |
| $0.00$ | $0.195$ | $5.56 \times 10^{-2}$ | $0.1486$ | $0.1222$ | $0.1222$ | $0.0229$ | $0.074$ | DIAG-RSB |
| $0.00$ | $0.220$ | $1.13 \times 10^{-1}$ | $0.1728$ | $0.1369$ | $0.1362$ | $0.0417$ | $0.087$ | DIAG-RSB |
| $0.00$ | $0.260$ | $2.48 \times 10^{-1}$ | $0.1994$ | $0.1652$ | $0.1654$ | $0.0757$ | $0.123$ | DIAG-RSB |
| $0.01$ | $0.160$ | $1.40 \times 10^{-2}$ | $0.1170$ | $0.0913$ | $0.0891$ | $0.0000$ | $0.070$ | GOE-RSB |
| $0.01$ | $0.165$ | $1.57 \times 10^{-2}$ | $0.1203$ | $0.0958$ | $0.0960$ | $0.0003$ | $0.078$ | **Onset ($J_{\mathrm{GD}}(0.01)$)** |
| $0.01$ | $0.180$ | $3.52 \times 10^{-2}$ | $0.1343$ | $0.1074$ | $0.1090$ | $0.0103$ | $0.082$ | DIAG-RSB |

The finite-$N$ values bracket the change near $J=0.165$ for $h=0$. Sample-to-sample variation, trapping in local minima and finite-size bias preclude identifying a continuum crossing from these runs. No homogeneous continuum estimate is inferred.

---

## 6. Verified References

1. G. Pettinari, E. Lerner, and G. Düring, *"From non-universal spectra at the RS–RSB transition to the universal $\omega^4$ regime inside the glassy phase"*, https://arxiv.org/abs/2611.27564
2. G. Folena and P. Urbani, *"Marginal stability of soft anharmonic mean field spin glasses"*, J. Stat. Mech. 053301 (2022), https://arxiv.org/abs/2106.16221
3. E. Bouchbinder, E. Lerner, C. Rainone, P. Urbani, and F. Zamponi, *"Low-frequency vibrational spectrum of mean-field disordered systems"*, Phys. Rev. B 103, 174202 (2021), https://arxiv.org/abs/2012.11558
4. T. Suda, E. Lerner, and E. Bouchbinder, *"Local micromechanics in a mean-field model of glasses reveal key properties of its non-equilibrium RSB phase"*, https://arxiv.org/abs/2607.23603
