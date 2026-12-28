# Mean Chameleon Field for Dilute Disordered Particle Distributions (PC-004676)

## Abstract

We solve Physics Commons open problem **PC-004676** (*Mean chameleon field for dilute disordered particle distributions*) by establishing an exact analytical framework—combining variational PDE theory, configuration-dependent sub- and supersolution bounds, static structure-factor perturbation theory, and a self-consistent $N$-body Yukawa-capacitance effective medium theory—and validating every prediction against 56 independent 3D nonlinear periodic PDE solves and 18 1D spherical Wigner–Seitz benchmarks.

For $N$ disjoint spherical particles of radius $R$ and constant internal density $\rho_p$ occupying a periodic volume $D = \mathbb{T}_L^3$ (volume fraction $f_V = N\frac{4}{3}\pi R^3/L^3 \ll 1$, mean spacing $d = (L^3/N)^{1/3}$, dimensionless radius $\tilde{R} = R/d$) in the static inverse-power chameleon model ($n > 0$), we prove:

1. **Universal strict convexity bound (Theorem 1):** $\delta_\phi \equiv \langle\phi\rangle / \phi_{\min}(\langle\rho\rangle) > 1$ strictly for every nonconstant $\rho \ge 0$, every $N \ge 1$, every spatial configuration, and every $n > 0$, with exact two-sided Taylor–Jensen variance bounds and a complementary primal–dual variational principle.
2. **Configuration-dependent non-perturbative two-sided bounds (Theorems 2, 2b, 3):** Explicit subsolution lower bounds $\delta_\phi^{\mathrm{LB}}(\{\mathbf{x}_i\})$ and unified concentric-source supersolution upper bounds $\delta_\phi^{\mathrm{UB}}(\{\mathbf{x}_i\})$ constructed from the capacitance-weighted periodic Poisson potential $\Psi_q$ (plus a void-ball subsolution for large voids). Across the entire strongly screened regime ($\tilde{\lambda}\to 0$), the bounds bracket $\delta_\phi$ within the pure $\mathcal{O}(1)$ factor $\frac{n+2}{(n+1)^{(n+1)/(n+2)}} \in (1, 1.89]$ ($n \ge 1$) with exact asymptotic lower-bound prefactor $1.000$.
3. **Exact unscreened $S(\mathbf{k})$ theory and parametric disorder amplification (Theorem 4):** In the unscreened regime, $\delta_\phi - 1 = \frac{n+2}{2(n+1)^2 N}\sum_{\mathbf{k}\neq\mathbf{0}} \left(\frac{\kappa^2}{k^2+\kappa^2}\right)^2 W(kR)^2 S(\mathbf{k}) + \mathcal{O}(\eta_{\mathrm{macro}}^{-3})$ where $\kappa = m_{\mathrm{bg}} d$. In the long-wavelength limit $\kappa \ll 1$, a disordered non-hyperuniform fluid with compressibility $S(0) > 0$ obeys $\mathbb{E}[\delta_\phi]-1 \simeq \frac{n+2}{16\pi(n+1)^2}S(0)\,\kappa^3$, whereas a periodic cubic lattice obeys $\delta_\phi^{\mathrm{SC}}-1 \simeq \frac{n+2}{2(n+1)^2}\frac{\mathcal{Z}_4}{(2\pi)^4}\kappa^4$ ($\mathcal{Z}_4 = 16.532315959762$)—a parametric enhancement of order $S(0)/\kappa \gg 1$ driven by Compton-scale number fluctuations.
4. **All-regime self-consistent Yukawa-capacitance effective medium theory & statistical closure (Framework 5 & Theorem 5b):** Couples all $N$ spheres through the exact periodic Yukawa interaction matrix $K_{ij}(m_{\mathrm{vac}}, R)$ with emergent $\tilde{\lambda}$-independent vacuum screening mass $m_{\mathrm{vac}} d = \sqrt{\frac{4\pi(n+1)\tilde{R}}{1-f_V}}$ and exact thick/thin-shell screening charge $Q_1(\tilde{\phi}_{\mathrm{loc}}, \tilde{\phi}_{\mathrm{bg}}, m)$. It reproduces the Uzan–Lévy periodic cubic-lattice benchmarks (`arXiv:2505.03909`) to $< 1\%$ (and explains their $+10\%$ to $+45\%$ isolated-sphere overshoot at $\tilde{R} = 0.1, 0.3$ via the exact simple-cubic Madelung constant $\xi_{\mathrm{SC}} = 2.837297479485$), yields a closed-form statistical closure in terms of $g_2(r)$ and $S(k)$, proves why disordered fluids strictly exceed periodic lattices ($\mathbb{E}[\delta_\phi^{\mathrm{fluid}}]/\delta_\phi^{\mathrm{SC}} \simeq 1 + \frac{\xi_{\mathrm{SC}}(m_{\mathrm{vac}})}{n+2}\tilde{R} > 1$) and why close pairs/clusters amplify $\delta_\phi$ via mutual screening, and achieves $< 3\%$ error across all regimes and geometries with Pearson correlation $r = 0.991$ across random $N=27$ realizations.
5. **Sharp criterion for $\delta_\phi \approx 1$ (Theorem 6):** $\delta_\phi - 1 \ll 1$ holds if and only if both single particles are unscreened ($\eta_{\mathrm{macro}} \gg 1$) and collective cluster/disorder screening is absent ($\varepsilon_{\mathrm{bg}}^{-1}\max\Psi_{\mathrm{ext}} \ll 1$ and $\operatorname{Var}(\delta u_1) \ll 1$).

---

## 1. Formulation, Nondimensionalization, and Parameter Dictionary

### 1.1 Physical Problem

Let $D = [0, L]^3 \cong \mathbb{T}_L^3$ be a three-dimensional periodic box of volume $|D| = L^3$ containing $N$ disjoint open balls $B_i = B(\mathbf{x}_i, R)$ ($i = 1, \dots, N$) with centers $\mathbf{x}_i \in \mathbb{T}_L^3$ satisfying minimum-image separation $|\mathbf{x}_i - \mathbf{x}_j|_{\mathbb{T}} > 2R$ for $i \neq j$. The prescribed matter density is
$$\rho(\mathbf{x}) = \rho_p\,\mathbf{1}_{\Omega_p}(\mathbf{x}), \qquad \Omega_p \equiv \bigcup_{i=1}^N B_i, \qquad D_{\mathrm{vac}} \equiv D \setminus \overline{\Omega_p},$$
with constant internal density $\rho_p > 0$. Define the number density $n_p = N/L^3$, the mean interparticle spacing $d \equiv L_0 \equiv n_p^{-1/3} = L/N^{1/3}$, the dimensionless sphere radius $\tilde{R} \equiv R/d$, and the particle volume fraction
$$f_V \equiv \frac{|\Omega_p|}{|D|} = N\frac{\frac{4}{3}\pi R^3}{L^3} = \frac{4\pi}{3}\tilde{R}^3 \in (0, 1).$$
The volume-averaged density is $\langle \rho \rangle = \frac{1}{|D|}\int_D \rho(\mathbf{x})\,\mathrm{d}^3 x = f_V \rho_p$. (Every theorem in Sections 2–3 and the multi-particle framework of Section 5 generalize immediately to polydisperse spheres $\{R_i, \rho_i\}$.)

In the static Einstein-frame inverse-power chameleon model [Khoury & Weltman 2004; Burrage & Sakstein 2018; Lévy & Uzan 2025], $\phi > 0$ satisfies the periodic nonlinear elliptic PDE
$$\nabla^2 \phi = -n\Lambda^{4+n}\phi^{-(n+1)} + \frac{\beta\rho(\mathbf{x})}{M_{\mathrm{Pl}}} \qquad \text{on } \mathbb{T}_L^3, \tag{1.1}$$
where $n, \Lambda, \beta, M_{\mathrm{Pl}} > 0$. For a uniform density $\rho_* > 0$, the homogeneous equilibrium field and effective chameleon mass squared are
$$\phi_{\min}(\rho_*) = \left(\frac{n M_{\mathrm{Pl}} \Lambda^{4+n}}{\beta\rho_*}\right)^{\!\frac{1}{n+1}}, \qquad m_\phi^2(\rho_*) = (n+1)\frac{\beta\rho_*}{M_{\mathrm{Pl}}\phi_{\min}(\rho_*)}. \tag{1.2}$$
Denote $\phi_p \equiv \phi_{\min}(\rho_p)$ and $\phi_{\mathrm{macro}} \equiv \phi_{\min}(\langle\rho\rangle) = f_V^{-\frac{1}{n+1}}\phi_p$, with macroscopic Compton mass $m_{\mathrm{bg}} \equiv m_\phi(\langle\rho\rangle)$ and interior mass $m_p \equiv m_\phi(\rho_p)$. The target observable (matching $\delta_\phi$ in Uzan & Lévy, `arXiv:2505.03909`, Eq. (8)) is
$$\delta_\phi \equiv \frac{\langle \phi \rangle}{\phi_{\min}(\langle\rho\rangle)} = f_V^{\frac{1}{n+1}}\frac{\langle\phi\rangle}{\phi_p}, \qquad \langle X \rangle \equiv \frac{1}{|D|}\int_D X(\mathbf{x})\,\mathrm{d}^3 x. \tag{1.3}$$

### 1.2 Two Equivalent Dimensionless Formulations and Literature Dictionary

Scaling spatial coordinates by the mean interparticle spacing $\tilde{\mathbf{x}} = \mathbf{x}/d$, the periodic torus becomes $\tilde{D} = \mathbb{T}_{\tilde{L}}^3$ with $\tilde{L} = N^{1/3}$ and volume $|\tilde{D}| = N$ (so the $N=1$ cubic lattice cell has $\tilde{L} = 1$, matching `arXiv:2505.03909` identically).

**Formulation A (Particle-density scaling — Uzan & Lévy `arXiv:2505.03909` / Lévy & Uzan `arXiv:2410.17292`).** Set $\tilde{\phi}(\tilde{\mathbf{x}}) = \phi(\mathbf{x})/\phi_p$ and $\tilde{\rho}(\tilde{\mathbf{x}}) = \rho(\mathbf{x})/\rho_p = \mathbf{1}_{\tilde{\Omega}_p}(\tilde{\mathbf{x}})$. Then (1.1) becomes
$$\tilde{\lambda}^2 \tilde{\Delta}\tilde{\phi} = \tilde{\rho}(\tilde{\mathbf{x}}) - \tilde{\phi}^{-(n+1)} \qquad \text{on } \mathbb{T}_{N^{1/3}}^3, \tag{1.4}$$
where the single dynamical coupling parameter is identically $\alpha_{\mathrm{c}}$ of Lévy & Uzan (`arXiv:2410.17292`, Eq. (23)) and $\tilde{\lambda}_{\mathrm{C}}^2$ of Uzan & Lévy (`arXiv:2505.03909`, Eq. (6)):
$$\tilde{\lambda}^2 \equiv \alpha_{\mathrm{c}} = \frac{\phi_p M_{\mathrm{Pl}}}{\beta\rho_p d^2} = \frac{n+1}{m_p^2 d^2}, \qquad \delta_\phi = f_V^{\frac{1}{n+1}}\langle\tilde{\phi}\rangle. \tag{1.5}$$

**Formulation B (Macroscopic-equilibrium scaling).** Set $u(\tilde{\mathbf{x}}) \equiv \phi(\mathbf{x})/\phi_{\min}(\langle\rho\rangle) = f_V^{\frac{1}{n+1}}\tilde{\phi}(\tilde{\mathbf{x}})$ and $\hat{\rho}(\tilde{\mathbf{x}}) \equiv \rho(\mathbf{x})/\langle\rho\rangle = f_V^{-1}\mathbf{1}_{\tilde{\Omega}_p}(\tilde{\mathbf{x}})$ (so $\langle\hat{\rho}\rangle = 1$). Then (1.4) transforms exactly to
$$\varepsilon_{\mathrm{bg}}\tilde{\Delta} u = \hat{\rho}(\tilde{\mathbf{x}}) - u^{-(n+1)}, \qquad \delta_\phi = \langle u \rangle, \tag{1.6}$$
where the macroscopic stiffness parameter $\varepsilon_{\mathrm{bg}}$ and dimensionless background Compton wavenumber $\kappa \equiv m_{\mathrm{bg}} d$ satisfy
$$\varepsilon_{\mathrm{bg}} \equiv \frac{\tilde{\lambda}^2}{f_V^{\frac{n+2}{n+1}}} = \frac{n+1}{\kappa^2}, \qquad \kappa \equiv m_{\mathrm{bg}} d = \sqrt{\frac{n+1}{\varepsilon_{\mathrm{bg}}}} = \sqrt{n+1}\,\frac{f_V^{\frac{n+2}{2(n+1)}}}{\tilde{\lambda}}. \tag{1.7}$$

**Single-particle screening parameter.** For an isolated sphere of radius $R$ and density $\rho_p$ immersed in an ambient field $\phi_{\mathrm{bg}}$ (with Newtonian surface potential $\Phi_N(R) = \frac{GM_p}{R} = \frac{\rho_p R^2}{6 M_{\mathrm{Pl}}^2}$), the Khoury–Weltman thin-shell parameter is $\epsilon = \frac{\Delta R}{R} = \frac{M_{\mathrm{Pl}}(\phi_{\mathrm{bg}}-\phi_p)}{\beta\rho_p R^2} = \frac{\tilde{\lambda}^2}{\tilde{R}^2}(\tilde{\phi}_{\mathrm{bg}}-1)$. Defining the **exact unscreenedness parameter** at the macroscopic field $\phi_{\mathrm{macro}}$,
$$\eta_{\mathrm{macro}} \equiv \frac{2 M_{\mathrm{Pl}}\phi_{\mathrm{macro}}}{\beta\rho_p R^2} = \frac{2\tilde{\lambda}^2}{\tilde{R}^2} f_V^{-\frac{1}{n+1}} = \frac{2(n+1)f_V}{(m_{\mathrm{bg}} R)^2} = \frac{8\pi(n+1)\tilde{R}}{3\kappa^2}, \tag{1.8}$$
yields two immediate exact identities connecting screening and separation:
$$m_{\mathrm{bg}} R = \sqrt{\frac{2(n+1)f_V}{\eta_{\mathrm{macro}}}}, \qquad \kappa_{\mathrm{scr}} \equiv \kappa\big|_{\eta_{\mathrm{macro}}=1} = \sqrt{\frac{8\pi}{3}(n+1)\tilde{R}}. \tag{1.9}$$
Thus, for any dilute system ($f_V \ll 1$), unscreened particles ($\eta_{\mathrm{macro}} \gg 1$) automatically satisfy both $m_{\mathrm{bg}} R \ll f_V^{1/2} \ll 1$ and $\kappa = m_{\mathrm{bg}} d \ll \tilde{R}^{1/2} \ll 1$. Throughout Sections 2–6 we drop tildes on spatial coordinates and write $R \equiv \tilde{R}$, $L = N^{1/3}$, $V = L^3 = N$ unless noted otherwise.

---

## 2. Existence, Uniqueness, Comparison Principle, and Universal Variational Bounds

### Theorem 1 (Well-Posedness, Comparison Principle, and Universal Strict Jensen Bound)

Let $\hat{\rho} \in L^\infty(\mathbb{T}_L^3)$ be non-negative, nonconstant, with $\langle\hat{\rho}\rangle = 1$ and $\sup \hat{\rho} = f_V^{-1} < \infty$. For every $\varepsilon > 0$ and $n > 0$:

1. **Existence, uniqueness, and regularity.** There exists a unique weak solution $u \in H^1_{\mathrm{per}}(\mathbb{T}_L^3)$ with $u > 0$ of (1.6). It is the unique global minimizer of the strictly convex energy functional
   $$\mathcal{J}[u] = \frac{1}{V}\int_{\mathbb{T}_L^3}\left[\frac{\varepsilon}{2}|\nabla u|^2 + \frac{1}{n}u^{-n} + \hat{\rho}(\mathbf{x})\,u\right]\mathrm{d}^3 x. \tag{2.1}$$
   Moreover, $u \in W^{2,p}_{\mathrm{per}}(\mathbb{T}_L^3)$ for every $p < \infty$ (hence $u \in C^{1,\alpha}(\mathbb{T}_L^3)$ for all $\alpha \in (0, 1)$, and $u \in C^\infty$ away from $\partial\Omega_p$), and $u$ satisfies the strict pointwise lower bound
   $$u(\mathbf{x}) > u_{\min} \equiv f_V^{\frac{1}{n+1}} \qquad \forall \mathbf{x} \in \mathbb{T}_L^3 \qquad \Longleftrightarrow \qquad \phi(\mathbf{x}) > \phi_{\min}(\rho_p). \tag{2.2}$$
2. **Elliptic comparison principle.** Define the nonlinear elliptic operator $\mathcal{L}[v] \equiv -\varepsilon\Delta v + \hat{\rho} - v^{-(n+1)}$ in $H^{-1}(\mathbb{T}_L^3)$. If $v_1, v_2 \in H^1_{\mathrm{per}}(\mathbb{T}_L^3)$ satisfy $\operatorname{ess\,inf} v_1 > 0$, $\operatorname{ess\,inf} v_2 > 0$, and $\mathcal{L}[v_1] \le \mathcal{L}[v_2]$ weakly on $\mathbb{T}_L^3$, then $v_1 \le v_2$ everywhere on $\mathbb{T}_L^3$. In particular, any global weak subsolution $u_-$ ($\mathcal{L}[u_-] \le 0$) and supersolution $u_+$ ($\mathcal{L}[u_+] \ge 0$) satisfy $u_- \le u \le u_+$ pointwise and
   $$\langle u_- \rangle \le \delta_\phi \le \langle u_+ \rangle. \tag{2.3}$$
3. **Universal strict Jensen bound and exact variance identity.** The solution satisfies the exact conservation law $\langle u^{-(n+1)} \rangle = 1$ (equivalently $\langle\phi^{-(n+1)}\rangle = \phi_{\min}(\langle\rho\rangle)^{-(n+1)}$), the strict universal lower bound
   $$\delta_\phi = \langle u \rangle > 1, \tag{2.4}$$
   and the exact non-perturbative two-sided Taylor–Jensen variance inequalities
   $$\frac{(n+1)(n+2)}{2\,u_{\max}^{n+3}}\operatorname{Var}(u) \;\le\; 1 - \delta_\phi^{-(n+1)} \;\le\; \frac{(n+1)(n+2)}{2\,(\inf u)^{n+3}}\operatorname{Var}(u), \tag{2.5}$$
   where $u_{\max} = \max_{\mathbb{T}_L^3} u$ and $\operatorname{Var}(u) = \langle (u - \delta_\phi)^2 \rangle > 0$.

#### Proof

**Part 2 (Comparison principle).** Subtracting $\mathcal{L}[v_1] \le \mathcal{L}[v_2]$ gives $-\varepsilon\Delta(v_1 - v_2) + \bigl(v_2^{-(n+1)} - v_1^{-(n+1)}\bigr) \le 0$ weakly. Testing against the non-negative function $w \equiv (v_1 - v_2)_+ \in H^1_{\mathrm{per}}(\mathbb{T}_L^3)$ yields
$$\varepsilon \int_{\mathbb{T}_L^3} |\nabla w|^2\,\mathrm{d}^3 x + \int_{\{v_1 > v_2\}} \bigl(v_2^{-(n+1)} - v_1^{-(n+1)}\bigr)(v_1 - v_2)\,\mathrm{d}^3 x \le 0.$$
Since $t \mapsto t^{-(n+1)}$ is strictly decreasing on $(0, \infty)$, the second integrand is strictly positive on $\{v_1 > v_2\}$, while the first term is non-negative. Hence $w \equiv 0$ a.e., proving $v_1 \le v_2$.

**Part 1 (Existence, uniqueness, regularity).** Consider $\mathcal{J}$ on the convex admissible set $\mathcal{A} = \{v \in H^1_{\mathrm{per}}(\mathbb{T}_L^3) : v \ge u_{\min} \text{ a.e.}\}$. For any $v \in H^1_{\mathrm{per}}$ with $v > 0$, truncating to $\tilde{v} = \max(v, u_{\min})$ strictly decreases $\mathcal{J}$ whenever $\{v < u_{\min}\}$ has positive measure, because $|\nabla\tilde{v}| \le |\nabla v|$ and the map $t \mapsto \frac{1}{n}t^{-n} + \hat{\rho}(\mathbf{x})t$ is strictly decreasing on $(0, \hat{\rho}(\mathbf{x})^{-\frac{1}{n+1}}) \supseteq (0, u_{\min})$. Thus any minimizer lies in $\mathcal{A}$ and satisfies the unconstrained Euler–Lagrange equation $\mathcal{L}[u] = 0$.

Coercivity in $H^1_{\mathrm{per}}(\mathbb{T}_L^3)$ follows from $\mathcal{J}[v] \ge \frac{\varepsilon}{2}\langle|\nabla v|^2\rangle + \langle\hat{\rho} v\rangle$ and the Poincaré inequality (for any $v \in \mathcal{A}$, writing $v = \bar{v} + v_0$ with $\langle v_0 \rangle = 0$, $\langle\hat{\rho} v\rangle = \bar{v} + \langle(\hat{\rho}-1)v_0\rangle \ge \bar{v} - \|\hat{\rho}-1\|_{L^2}\|v_0\|_{L^2}$, so $\frac{\varepsilon}{2}\|\nabla v_0\|_{L^2}^2 + \bar{v} - C\|\nabla v_0\|_{L^2}$ is coercive in both $\bar{v}$ and $\|\nabla v_0\|_{L^2}$). Strict convexity of $\mathcal{J}$ (since $F''(t) = (n+1)t^{-(n+2)} > 0$) and weak lower semicontinuity guarantee a unique minimizer $u \in \mathcal{A}$. Since $u \ge u_{\min} > 0$, $u^{-(n+1)} \in L^\infty(\mathbb{T}_L^3)$, so $-\varepsilon\Delta u = u^{-(n+1)} - \hat{\rho} \in L^\infty(\mathbb{T}_L^3)$. Calderón–Zygmund $L^p$ elliptic regularity gives $u \in W^{2,p}_{\mathrm{per}}(\mathbb{T}_L^3)$ for every $p \in (1, \infty)$, and Morrey's embedding gives $u \in C^{1,\alpha}(\mathbb{T}_L^3)$. Since $\hat{\rho}$ is nonconstant, $u$ cannot be constant; because $\mathcal{L}[u_{\min}] = \hat{\rho} - f_V^{-1} \le 0$ and $\not\equiv 0$, the strong maximum principle yields $u(\mathbf{x}) > u_{\min}$ everywhere.

**Part 3 (Jensen bound and variance identity).** Integrating (1.6) over $\mathbb{T}_L^3$ eliminates $\Delta u$ by periodicity, giving $\langle u^{-(n+1)} \rangle = \langle\hat{\rho}\rangle = 1$. Since $g(t) = t^{-(n+1)}$ is strictly convex on $(0,\infty)$ and $u$ is nonconstant, strict Jensen's inequality gives $\delta_\phi^{-(n+1)} = \langle u \rangle^{-(n+1)} < \langle u^{-(n+1)} \rangle = 1$, hence $\delta_\phi > 1$. Applying Taylor's theorem with integral remainder around $\delta_\phi = \langle u \rangle$,
$$u^{-(n+1)} = \delta_\phi^{-(n+1)} - (n+1)\delta_\phi^{-(n+2)}(u - \delta_\phi) + (n+1)(n+2)\int_{\delta_\phi}^{u}(u - t)\,t^{-(n+3)}\,\mathrm{d}t,$$
and taking volume averages cancels the linear term and leaves
$$1 - \delta_\phi^{-(n+1)} = (n+1)(n+2)\left\langle\int_{\delta_\phi}^{u}(u - t)\,t^{-(n+3)}\,\mathrm{d}t\right\rangle.$$
For every $t$ between $\delta_\phi$ and $u$, $\inf u \le t \le u_{\max}$, while $\int_{\delta_\phi}^u (u - t)\,\mathrm{d}t = \frac{1}{2}(u - \delta_\phi)^2 \ge 0$ regardless of the sign of $u - \delta_\phi$, directly proving (2.5). $\blacksquare$

### Proposition 1.1 (Complementary Dual Variational Principle and Exact Capacity Energy Sandwich)

Working in Formulation A ($\tilde{\phi} = 1 + w$ with $w > 0$), define the shifted interior penalty $\Phi_n(w) \equiv w - \frac{1 - (1+w)^{-n}}{n} \ge 0$ (strictly convex, $\Phi_n(0)=\Phi_n'(0)=0$) and the exact **nonlinear configuration capacity functional** at fixed mean vacuum excess $W \equiv \langle w \rangle_{D_{\mathrm{vac}}}$:
$$\mathcal{K}(\Omega_p; W, \tilde{\lambda}) \equiv \inf_{\substack{w \in H^1_{\mathrm{per}},\, w \ge 0 \\ \langle w \rangle_{D_{\mathrm{vac}}} = W}} \left\{\frac{1}{V}\int_{\mathbb{T}_L^3}\frac{\tilde{\lambda}^2}{2}|\nabla w|^2\,\mathrm{d}^3 x + \frac{1}{V}\int_{\Omega_p}\Phi_n(w)\,\mathrm{d}^3 x\right\}. \tag{2.6}$$
Let $g(W) \equiv \mathcal{K}(\Omega_p; W, \tilde{\lambda}) + \frac{1 - f_V}{n}(1 + W)^{-n}$. Then $g(W)$ is strictly convex on $(0, \infty)$ with a unique global minimizer $W_* > 0$ (achieved by $w_{\mathrm{opt}}^*$), and the exact PDE solution $W = \langle\tilde{\phi} - 1\rangle_{D_{\mathrm{vac}}}$ satisfies the exact non-perturbative energy sandwich
$$0 \;\le\; g(W) - g(W_*) \;\le\; \frac{1 - f_V}{n}\Bigl[\bigl\langle (1 + w_{\mathrm{opt}}^*)^{-n} \bigr\rangle_{D_{\mathrm{vac}}} - (1 + W_*)^{-n}\Bigr]. \tag{2.7}$$
Moreover, Legendre–Fenchel duality yields the exact complementary dual principle for $\tilde{E}_{\min} = \min_{\tilde{\phi}>0}\tilde{\mathcal{J}}[\tilde{\phi}]$:
$$\tilde{E}_{\min} = \max_{\substack{\mathbf{p} \in H(\mathrm{div};\,\mathbb{T}_L^3) \\ \tilde{\rho} - \nabla\cdot\mathbf{p} > 0}} \frac{1}{V}\int_{\mathbb{T}_L^3}\left[\frac{n+1}{n}\bigl(\tilde{\rho} - \nabla\cdot\mathbf{p}\bigr)^{\frac{n}{n+1}} - \frac{1}{2\tilde{\lambda}^2}|\mathbf{p}|^2\right]\mathrm{d}^3 x. \tag{2.8}$$

*Proof.* Decomposing $\tilde{\mathcal{J}}[1 + w] - \frac{n+1}{n}f_V = \frac{1}{V}\int_{\mathbb{T}^3}\frac{\tilde{\lambda}^2}{2}|\nabla w|^2 + \frac{1}{V}\int_{\Omega_p}\Phi_n(w) + \frac{1}{V}\int_{D_{\mathrm{vac}}}\frac{1}{n}(1+w)^{-n}$, the first two terms are $\ge \mathcal{K}(\Omega_p; W, \tilde{\lambda})$ by definition and the third is $\ge \frac{1-f_V}{n}(1+W)^{-n}$ by Jensen's inequality, giving $g(W) \le \tilde{\mathcal{J}}[1+w] - \frac{n+1}{n}f_V \le \tilde{\mathcal{J}}[1+w_{\mathrm{opt}}^*] - \frac{n+1}{n}f_V$. Subtracting $g(W_*)$ yields (2.7). Equation (2.8) follows from $\frac{\tilde{\lambda}^2}{2}|\nabla\tilde{\phi}|^2 = \sup_{\mathbf{p}}(\mathbf{p}\cdot\nabla\tilde{\phi} - \frac{1}{2\tilde{\lambda}^2}|\mathbf{p}|^2)$, integration by parts, and $\inf_{t>0}(\frac{1}{n}t^{-n} + \sigma t) = \frac{n+1}{n}\sigma^{\frac{n}{n+1}}$ for $\sigma > 0$, with strong duality attained at $\mathbf{p}^* = \tilde{\lambda}^2\nabla\tilde{\phi}$. $\blacksquare$

Remarkably, Proposition 1.1 shows that the screening transition occurs precisely where the bulk particle cost $f_V\Phi_n(W) \sim \frac{4\pi}{3}R^3 W$ crosses the exterior Dirichlet capacity cost $\frac{\tilde{\lambda}^2}{2}(4\pi R) W^2$, i.e. $\frac{3\tilde{\lambda}^2 W}{2R^2} \sim 1$. To obtain sharp two-sided pointwise and mean-field bounds valid uniformly for **all** $n > 0$ (free of the surface-wall tension offset $\mathcal{O}(R^2\tilde{\lambda})$ in $\tilde{E}_{\min}$ for $n > 2$), we now construct explicit global sub- and supersolutions via Theorem 1.

---

## 3. Configuration-Dependent Rigorous Two-Sided Analytic Bounds

Let $G_0(\mathbf{x})$ be the zero-mean periodic Green's function of the negative Laplacian on $\mathbb{T}_L^3$ (volume $V = L^3 = N$):
$$-\Delta G_0(\mathbf{x}) = \delta_{\mathbb{T}_L^3}(\mathbf{x}) - \frac{1}{V}, \qquad \int_{\mathbb{T}_L^3} G_0(\mathbf{x})\,\mathrm{d}^3 x = 0, \tag{3.1}$$
whose near-origin expansion is $G_0(\mathbf{x}) = \frac{1}{4\pi|\mathbf{x}|} - \frac{\xi_{\mathrm{SC}}}{4\pi L} + \mathcal{O}(|\mathbf{x}|^2)$ with simple-cubic Madelung constant $\xi_{\mathrm{SC}} = 2.83729747948549\ldots$.

For any configuration $\{\mathbf{x}_1, \dots, \mathbf{x}_N\}$ of disjoint balls $B_j = B(\mathbf{x}_j, R)$, any radius compression parameter $\gamma \in (0, 1]$, and any positive weight vector $\mathbf{q} = (q_1, \dots, q_N) \in \mathbb{R}_{>0}^N$ normalized to $\bar{q} \equiv \frac{1}{N}\sum_{j=1}^N q_j = 1$, define the unique zero-mean periodic Poisson potential $\Psi_{\mathbf{q},\gamma} \in C^{1,1}(\mathbb{T}_L^3)$ solving
$$-\Delta \Psi_{\mathbf{q},\gamma}(\mathbf{x}) = \sum_{j=1}^N \frac{q_j}{\gamma^3 f_V}\,\mathbf{1}_{B(\mathbf{x}_j,\,\gamma R)}(\mathbf{x}) - 1, \qquad \langle \Psi_{\mathbf{q},\gamma} \rangle = 0. \tag{3.2}$$
By Newton's shell theorem, outside $\bigcup_{j=1}^N B(\mathbf{x}_j, \gamma R)$—and in particular on all of $\overline{D_{\mathrm{vac}}}$—we have the exact closed-form representation
$$\Psi_{\mathbf{q},\gamma}(\mathbf{x}) = \sum_{j=1}^N q_j\, G_0(\mathbf{x} - \mathbf{x}_j) \qquad \forall \mathbf{x} \in \mathbb{T}_L^3 \setminus \bigcup_{j=1}^N B(\mathbf{x}_j, \gamma R), \tag{3.3}$$
while inside each sub-ball $B(\mathbf{x}_i, \gamma R)$,
$$\Psi_{\mathbf{q},\gamma}(\mathbf{x}) = q_i\left(\frac{3(\gamma R)^2 - |\mathbf{x}-\mathbf{x}_i|^2}{8\pi(\gamma R)^3} + G_0^{\mathrm{reg}}(\mathbf{x}-\mathbf{x}_i)\right) + \sum_{j\neq i} q_j\, G_0(\mathbf{x} - \mathbf{x}_j). \tag{3.4}$$
A particularly effective choice of weights is the **periodic electrostatic capacitance vector** $\mathbf{q}^{\mathrm{cap}}$, obtained by normalizing the solution of the $N\times N$ symmetric positive-definite linear system
$$\sum_{j=1}^N M_{ij}\, \tilde{q}_j = 1, \qquad M_{ii} = \frac{1}{4\pi R} - \frac{\xi_{\mathrm{SC}}}{4\pi L}, \qquad M_{ij} = G_0(\mathbf{x}_i - \mathbf{x}_j)\;\; (i \neq j), \qquad q_i^{\mathrm{cap}} = \frac{N \tilde{q}_i}{\sum_k \tilde{q}_k}, \tag{3.5}$$
which equalizes $\Psi_{\mathbf{q},\gamma}|_{\partial B_i} \approx \mathcal{C}_{\mathrm{cap}}^{-1}$ across all spheres, where $\mathcal{C}_{\mathrm{cap}} \equiv \frac{1}{N}\sum_{i,j}(M^{-1})_{ij}$ is the periodic monopole capacitance per particle.

### Theorem 2 (Capacitance-Weighted Periodic Green-Function Subsolution Lower Bound)

Let $\mathbf{q} \in \mathbb{R}_{>0}^N$ ($\bar{q} = 1$), $\Psi_{\mathbf{q}} \equiv \Psi_{\mathbf{q},1}$, and define
$$m_\partial(\mathbf{q}) \equiv \min_{\mathbf{x} \in \partial\Omega_p} \Psi_{\mathbf{q}}(\mathbf{x}), \qquad \mu_{\min}(\mathbf{q}) \equiv \min_{\mathbf{x} \in \mathbb{T}_L^3} \Psi_{\mathbf{q}}(\mathbf{x}), \qquad \Delta\Psi_{\mathbf{q}} \equiv m_\partial(\mathbf{q}) - \mu_{\min}(\mathbf{q}) > 0.$$
Let $\alpha_* = \alpha_*(\mathbf{q}, \tilde{\lambda}) > 0$ be the unique positive root of the scalar algebraic equation
$$\tilde{\lambda}^2\,\alpha_*\bigl(1 + \alpha_*\Delta\Psi_{\mathbf{q}}\bigr)^{n+1} = 1. \tag{3.6}$$
Then $\tilde{\phi}_-(\mathbf{x}) \equiv \max\!\bigl(1,\; 1 + \alpha_*(m_\partial(\mathbf{q}) - \Psi_{\mathbf{q}}(\mathbf{x}))\bigr)$ is a global weak subsolution of (1.4), so $\tilde{\phi}(\mathbf{x}) \ge \tilde{\phi}_-(\mathbf{x})$ everywhere on $\mathbb{T}_L^3$ and
$$\delta_\phi \;\ge\; \delta_\phi^{\mathrm{LB}}(\mathbf{q}) \;\equiv\; \max\!\left(1,\;\; f_V^{\frac{1}{n+1}}\Bigl[1 + \alpha_*\,\bigl\langle \bigl(m_\partial(\mathbf{q}) - \Psi_{\mathbf{q}}\bigr)_+ \bigr\rangle\Bigr]\right). \tag{3.7}$$
Moreover, in the dilute strongly screened limit ($\tilde{\lambda} \to 0$, $\tilde{R} \ll 1$) with $\mathbf{q} = \mathbf{q}^{\mathrm{cap}}$, if $m_\partial \gg |\mu_{\min}|$ then $\delta_\phi^{\mathrm{LB}}$ attains the exact asymptotic scaling and prefactor:
$$\delta_\phi^{\mathrm{LB}}(\mathbf{q}^{\mathrm{cap}}) \;\sim\; f_V^{\frac{1}{n+1}}\,\frac{\langle (m_\partial - \Psi_{\mathbf{q}^{\mathrm{cap}}})_+ \rangle}{\Delta\Psi_{\mathbf{q}^{\mathrm{cap}}}}\left(\frac{\Delta\Psi_{\mathbf{q}^{\mathrm{cap}}}}{\tilde{\lambda}^2}\right)^{\!\frac{1}{n+2}} \;\xrightarrow{\tilde{R}\to 0}\; f_V^{\frac{1}{n+1}}\left(\frac{1}{\mathcal{C}_{\mathrm{cap}}\,\tilde{\lambda}^2}\right)^{\!\frac{1}{n+2}}. \tag{3.8}$$

#### Proof

Inside every ball $B_j$, $-\Delta \Psi_{\mathbf{q}} = \frac{q_j}{f_V} - 1$. Assume $q_j \ge f_V$ for all $j$ (automatically satisfied in the dilute regime $f_V \ll 1$; if not, redefine $m_\partial \equiv \min_{\overline{\Omega_p}} \Psi_{\mathbf{q}}$). Then $\Psi_{\mathbf{q}}$ is superharmonic on $B_j$, so by the minimum principle $\Psi_{\mathbf{q}}(\mathbf{x}) \ge \min_{\partial B_j}\Psi_{\mathbf{q}} \ge m_\partial(\mathbf{q})$ on all of $\overline{\Omega_p}$. Consequently, the open set $U \equiv \{\mathbf{x} \in \mathbb{T}_L^3 : \Psi_{\mathbf{q}}(\mathbf{x}) < m_\partial(\mathbf{q})\}$ is strictly contained in $D_{\mathrm{vac}}$ (where $\tilde{\rho} \equiv 0$).

On $U$, let $v(\mathbf{x}) \equiv 1 + \alpha_*(m_\partial(\mathbf{q}) - \Psi_{\mathbf{q}}(\mathbf{x}))$. Since $-\Delta \Psi_{\mathbf{q}} = -1$ on $D_{\mathrm{vac}}$, we have $-\tilde{\lambda}^2 \Delta v = \tilde{\lambda}^2\alpha_*$ identically on $U$. Furthermore, $1 < v(\mathbf{x}) \le 1 + \alpha_*(m_\partial(\mathbf{q}) - \mu_{\min}(\mathbf{q})) = 1 + \alpha_*\Delta\Psi_{\mathbf{q}}$ on $U$, so by (3.6),
$$-\tilde{\lambda}^2\Delta v + \tilde{\rho} - v^{-(n+1)} = \tilde{\lambda}^2\alpha_* - v^{-(n+1)} \le \tilde{\lambda}^2\alpha_* - (1 + \alpha_*\Delta\Psi_{\mathbf{q}})^{-(n+1)} = 0 \qquad \text{on } U.$$
On the entire torus $\mathbb{T}_L^3$, the constant function $v_0 \equiv 1$ satisfies $-\tilde{\lambda}^2\Delta v_0 + \tilde{\rho} - v_0^{-(n+1)} = \tilde{\rho} - 1 \le 0$. Since $\tilde{\phi}_- = \max(v_0, v)$ with $v \le v_0$ on $\mathbb{T}_L^3 \setminus U$, Kato's inequality (the pointwise maximum of two $H^1$ weak subsolutions of a monotone elliptic operator is a weak subsolution) implies $\mathcal{L}[\tilde{\phi}_-] \le 0$ weakly on $\mathbb{T}_L^3$. Applying Theorem 1 (2.3) and (2.4) immediately yields (3.7).

For the asymptotics (3.8): as $\tilde{\lambda}\to 0$, (3.6) gives $\alpha_* = \tilde{\lambda}^{-\frac{2}{n+2}}(\Delta\Psi_{\mathbf{q}})^{-\frac{n+1}{n+2}}(1 + \mathcal{O}(\tilde{\lambda}^{\frac{2}{n+2}}))$. Since $\langle\Psi_{\mathbf{q}}\rangle = 0$ and $\Psi_{\mathbf{q}} < m_\partial$ on almost all of $D_{\mathrm{vac}}$, $\langle(m_\partial - \Psi_{\mathbf{q}})_+\rangle = m_\partial(1 - \mathcal{O}(f_V))$. With $\mathbf{q} = \mathbf{q}^{\mathrm{cap}}$, $m_\partial \simeq \mathcal{C}_{\mathrm{cap}}^{-1} \sim (4\pi R)^{-1} \gg |\mu_{\min}| = \mathcal{O}(1)$, so $\langle(m_\partial - \Psi)_+\rangle / \Delta\Psi \to 1$ and (3.8) follows. $\blacksquare$

### Theorem 2b (Void-Ball Subsolution Bound for Large-Void Disorder)

Let $B(\mathbf{y}, r_v) \subset D_{\mathrm{vac}}$ be any empty ball of radius $r_v > 0$ contained in the vacuum region, and let $A_* > 0$ be the unique positive root of $A_*(1 + A_*)^{n+1} = \frac{r_v^2}{6\tilde{\lambda}^2}$. Then the parabolic profile
$$\tilde{\phi}_{\mathrm{void}}(\mathbf{x}) \equiv \begin{cases} 1 + A_*\left(1 - \dfrac{|\mathbf{x}-\mathbf{y}|^2}{r_v^2}\right), & |\mathbf{x} - \mathbf{y}| < r_v, \\[8pt] 1, & \text{otherwise}, \end{cases} \tag{3.9}$$
is a global weak subsolution of (1.4). Consequently, the exact PDE solution obeys the pointwise void bound and mean lower bound
$$\tilde{\phi}(\mathbf{y}) \ge 1 + A_* \;\sim\; \left(\frac{r_v^2}{6\tilde{\lambda}^2}\right)^{\!\frac{1}{n+2}}, \qquad \delta_\phi \ge f_V^{\frac{1}{n+1}}\left[1 + \frac{2}{5}\frac{\frac{4}{3}\pi r_v^3}{L^3}\,A_*\right]. \tag{3.10}$$

*Proof.* Inside $B(\mathbf{y}, r_v) \subset D_{\mathrm{vac}}$, $\tilde{\rho} = 0$, $-\tilde{\lambda}^2\Delta\tilde{\phi}_{\mathrm{void}} = \frac{6\tilde{\lambda}^2 A_*}{r_v^2} = (1 + A_*)^{-(n+1)} \le \tilde{\phi}_{\mathrm{void}}^{-(n+1)}$. Since $\tilde{\phi}_{\mathrm{void}} = \max\bigl(1,\; 1 + A_*(1 - |\mathbf{x}-\mathbf{y}|^2/r_v^2)\bigr)$, it is a global weak subsolution. Integrating $1 - r^2/r_v^2$ over $B(\mathbf{y}, r_v)$ gives volume average $1 - \frac{3}{5} = \frac{2}{5}$, yielding (3.10). $\blacksquare$

**Physical significance.** Comparing (3.10) with the uniform-lattice value $\tilde{\phi}_{\mathrm{vac}}^{\mathrm{SC}} \sim (4\pi\tilde{R}\tilde{\lambda}^2)^{-\frac{1}{n+2}}$ proves rigorously that whenever a disordered configuration contains a void of radius $r_v \gg \sqrt{\frac{3}{2\pi \tilde{R}}}\,d \sim \lambda_{\mathrm{vac}}$, the local chameleon field inside the void grows strictly above the uniform cubic-lattice value solely due to the void geometry.

### Theorem 3 (Unified Concentric-Source Supersolution Upper Bound)

For any $\gamma \in (0, 1]$ and positive normalized weights $\mathbf{q} \in \mathbb{R}_{>0}^N$ ($\bar{q} = 1$), let $\Psi_{\mathbf{q},\gamma}$ solve (3.2), and define
$$M_{\mathrm{in}}(\mathbf{q}, \gamma) \equiv \max_{\mathbf{x} \in \mathbb{T}_L^3} \Psi_{\mathbf{q},\gamma}(\mathbf{x}), \qquad M_\partial(\mathbf{q}, \gamma) \equiv \max_{\mathbf{x} \in \overline{D_{\mathrm{vac}}}} \Psi_{\mathbf{q},\gamma}(\mathbf{x}) = \max_{\mathbf{x} \in \partial\Omega_p} \Psi_{\mathbf{q},\gamma}(\mathbf{x}),$$
with $q_{\max} \equiv \max_j q_j$ and gap $G(\mathbf{q}, \gamma) \equiv M_{\mathrm{in}}(\mathbf{q}, \gamma) - M_\partial(\mathbf{q}, \gamma) > 0$. For any scalars $c_{\mathrm{in}} > 0$ and $\beta > 0$ satisfying the two algebraic inequalities
$$\text{(i)}\;\;\tilde{\lambda}^2 \beta \;\ge\; \bigl(c_{\mathrm{in}} + \beta\, G(\mathbf{q}, \gamma)\bigr)^{-(n+1)}, \qquad \text{(ii)}\;\;\tilde{\lambda}^2\beta\left(\frac{q_{\max}}{\gamma^3 f_V} - 1\right) + c_{\mathrm{in}}^{-(n+1)} \;\le\; 1, \tag{3.11}$$
the $C^1(\mathbb{T}_L^3)$ function $\tilde{\phi}_+(\mathbf{x}) \equiv c_{\mathrm{in}} + \beta\bigl(M_{\mathrm{in}}(\mathbf{q}, \gamma) - \Psi_{\mathbf{q},\gamma}(\mathbf{x})\bigr)$ is a global supersolution of (1.4), yielding the rigorous pointwise and mean upper bounds
$$\tilde{\phi}(\mathbf{x}) \le c_{\mathrm{in}} + \beta\bigl(M_{\mathrm{in}}(\mathbf{q}, \gamma) - \Psi_{\mathbf{q},\gamma}(\mathbf{x})\bigr), \qquad \delta_\phi \;\le\; f_V^{\frac{1}{n+1}}\bigl(c_{\mathrm{in}} + \beta\, M_{\mathrm{in}}(\mathbf{q}, \gamma)\bigr). \tag{3.12}$$

#### Proof

Because $\Psi_{\mathbf{q},\gamma} \in C^{1,1}(\mathbb{T}_L^3)$ has no normal-derivative jumps across any interface, $\tilde{\phi}_+ \in C^{1,1}(\mathbb{T}_L^3)$ satisfies $\tilde{\phi}_+(\mathbf{x}) \ge c_{\mathrm{in}} > 0$ everywhere and $\langle \tilde{\phi}_+ \rangle = c_{\mathrm{in}} + \beta M_{\mathrm{in}}(\mathbf{q}, \gamma)$ since $\langle\Psi_{\mathbf{q},\gamma}\rangle = 0$. Checking $\mathcal{L}[\tilde{\phi}_+] = -\tilde{\lambda}^2\Delta\tilde{\phi}_+ + \tilde{\rho} - \tilde{\phi}_+^{-(n+1)}$ in each region:

1. **In $D_{\mathrm{vac}}$** ($\tilde{\rho} = 0$, $-\Delta\Psi_{\mathbf{q},\gamma} = -1$): $\tilde{\phi}_+(\mathbf{x}) \ge c_{\mathrm{in}} + \beta(M_{\mathrm{in}} - M_\partial) = c_{\mathrm{in}} + \beta G$, so
   $$\mathcal{L}[\tilde{\phi}_+] = \tilde{\lambda}^2\beta - \tilde{\phi}_+^{-(n+1)} \ge \tilde{\lambda}^2\beta - (c_{\mathrm{in}} + \beta G)^{-(n+1)} \ge 0$$
   by condition (i).
2. **In the outer particle shells** $\Omega_p \setminus \bigcup_j B(\mathbf{x}_j, \gamma R)$ ($\tilde{\rho} = 1$, $-\Delta\Psi_{\mathbf{q},\gamma} = -1$): here $\tilde{\phi}_+ \ge c_{\mathrm{in}}$, and by (ii) $\tilde{\lambda}^2\beta(\frac{q_{\max}}{\gamma^3 f_V} - 1) \ge 0$ implies $c_{\mathrm{in}}^{-(n+1)} \le 1$, hence
   $$\mathcal{L}[\tilde{\phi}_+] = \tilde{\lambda}^2\beta + 1 - \tilde{\phi}_+^{-(n+1)} \ge \tilde{\lambda}^2\beta + (1 - c_{\mathrm{in}}^{-(n+1)}) \ge 0.$$
3. **Inside every inner sub-ball** $B(\mathbf{x}_j, \gamma R)$ ($\tilde{\rho} = 1$, $-\Delta\Psi_{\mathbf{q},\gamma} = \frac{q_j}{\gamma^3 f_V} - 1$): since $q_j \le q_{\max}$ and $\tilde{\phi}_+ \ge c_{\mathrm{in}}$,
   $$\mathcal{L}[\tilde{\phi}_+] = \tilde{\lambda}^2\beta\left(1 - \frac{q_j}{\gamma^3 f_V}\right) + 1 - \tilde{\phi}_+^{-(n+1)} \ge 1 - c_{\mathrm{in}}^{-(n+1)} - \tilde{\lambda}^2\beta\left(\frac{q_{\max}}{\gamma^3 f_V} - 1\right) \ge 0$$
   by condition (ii).

Thus $\mathcal{L}[\tilde{\phi}_+] \ge 0$ a.e. on $\mathbb{T}_L^3$. By Theorem 1 (2.3), $\tilde{\phi} \le \tilde{\phi}_+$ everywhere and (3.12) holds. $\blacksquare$

### Corollary 3.1 (Sharp Unscreened Limit and $\mathcal{O}(1)$ Screened Sandwich)

1. **Unscreened global bound ($\gamma = 1$, $\mathbf{q} = \mathbf{1}$, $\beta = f_V/\tilde{\lambda}^2$, $c_{\mathrm{in}} = f_V^{-\frac{1}{n+1}}$):** Both (3.11)(i)–(ii) hold identically (since $\tilde{\lambda}^2\beta = f_V = c_{\mathrm{in}}^{-(n+1)}$ and $\tilde{\lambda}^2\beta(f_V^{-1}-1) + f_V = 1$), yielding the universal explicit bound
   $$1 \;<\; \delta_\phi \;\le\; 1 + \frac{1}{\varepsilon_{\mathrm{bg}}}\max_{\mathbf{x}\in\mathbb{T}_L^3}\Psi_{\mathbf{1},1}(\mathbf{x}). \tag{3.13}$$
   For an isolated dilute sphere or periodic lattice, $\max\Psi_{\mathbf{1},1} = \frac{3}{8\pi R} - \frac{\xi_{\mathrm{SC}}}{4\pi} + \mathcal{O}(R^2)$, so $\frac{1}{\varepsilon_{\mathrm{bg}}}\max\Psi_{\mathbf{1},1} \simeq \eta_{\mathrm{macro}}^{-1}$. For a dense cluster of $M$ particles within radius $R_{\mathrm{cl}}$, $\max\Psi_{\mathbf{1},1}$ increases by $\sim \frac{M}{4\pi R_{\mathrm{cl}}}$, directly quantifying collective cluster screening.
2. **Optimal strongly screened bound ($\tilde{\lambda} \to 0$, dilute $\tilde{R} \ll 1$):** Taking $c_{\mathrm{in}} = \mathcal{O}(1) > 1$ (e.g., $c_{\mathrm{in}} = 2$), condition (i) binds at $\beta_* \sim (\tilde{\lambda}^2 G^{n+1})^{-\frac{1}{n+2}}$, which automatically satisfies condition (ii) since $\tilde{\lambda}^2\beta_* / (\gamma^3 f_V) \propto \tilde{\lambda}^{\frac{2n}{n+2}} \to 0$. In the dilute limit with $\mathbf{q} = \mathbf{q}^{\mathrm{cap}}$, $M_{\mathrm{in}} \simeq \frac{3}{8\pi\gamma R}$ and $M_\partial \simeq \frac{1}{4\pi R}$, so setting $t \equiv \frac{3}{2\gamma} \ge \frac{3}{2}$ gives
   $$\beta_* M_{\mathrm{in}} \sim \left(\frac{1}{4\pi R\tilde{\lambda}^2}\right)^{\!\frac{1}{n+2}} \frac{t}{(t - 1)^{\frac{n+1}{n+2}}}.$$
   Minimizing over $t \ge \frac{3}{2}$ yields the unique optimal compression ratio
   $$t_* = n + 2 \quad \Longleftrightarrow \quad \gamma_* = \frac{3}{2(n+2)} \in \left(0, \frac{3}{4}\right), \tag{3.14}$$
   giving the tight **uniform-in-$\tilde{\lambda}$ two-sided ratio** between Theorems 2 and 3:
   $$\lim_{\tilde{R}\to 0}\lim_{\tilde{\lambda}\to 0} \frac{\delta_\phi^{\mathrm{UB}}(\gamma_*)}{\delta_\phi^{\mathrm{LB}}} \;=\; \frac{n+2}{(n+1)^{\frac{n+1}{n+2}}} \;\in\; \bigl(1,\; 1.8899\bigr] \quad (\text{for all } n \ge 1). \tag{3.15}$$
   Specifically, this universal sandwich factor is $3/2^{2/3} \approx 1.8899$ for $n = 1$, $4/3^{3/4} \approx 1.7548$ for $n = 2$, and approaches $1$ as $n \to \infty$.

---

## 4. Unscreened Regime: Exact Static Structure Factor $S(\mathbf{k})$ Theory

In the unscreened / weakly perturbed regime where $\sup_{\mathbb{T}_L^3}|u - 1| \ll 1$ (rigorously guaranteed by Corollary 3.1 whenever $\varepsilon_{\mathrm{bg}}^{-1}\max\Psi_{\mathbf{1},1} \ll 1$), we obtain an **exact** closed-form formula expressing $\delta_\phi - 1$ directly in terms of particle separation, radius, and spatial correlations.

### Theorem 4 (Exact Structure-Factor Expansion and Parametric Disorder Amplification)

Write $u(\mathbf{x}) = 1 + \delta u(\mathbf{x})$ in Formulation B (1.6) with $\kappa = m_{\mathrm{bg}} d = \sqrt{(n+1)/\varepsilon_{\mathrm{bg}}}$. Let
$$W(x) \equiv \frac{3(\sin x - x\cos x)}{x^3}, \qquad S(\mathbf{k}) \equiv \frac{1}{N}\left|\sum_{j=1}^N e^{-i\mathbf{k}\cdot\mathbf{x}_j}\right|^2 \quad \left(\mathbf{k} \in \frac{2\pi}{L}\mathbb{Z}^3 \setminus \{\mathbf{0}\}\right) \tag{4.1}$$
be the spherical form factor and discrete static structure factor. Then, as $\max_{\mathbf{x}}|\delta u_1(\mathbf{x})| \to 0$,
$$\delta_\phi - 1 \;=\; \frac{n+2}{2(n+1)^2}\,\frac{1}{N}\sum_{\mathbf{k}\neq\mathbf{0}}\left(\frac{\kappa^2}{k^2 + \kappa^2}\right)^{\!2} W(kR)^2\,S(\mathbf{k}) \;+\; \mathcal{O}\!\left(\langle|\delta u_1|^3\rangle\right). \tag{4.2}$$

#### Proof

Expanding $u^{-(n+1)} = 1 - (n+1)\delta u + \frac{(n+1)(n+2)}{2}(\delta u)^2 + \mathcal{O}(|\delta u|^3)$ in $\varepsilon_{\mathrm{bg}}\Delta u = \hat{\rho} - u^{-(n+1)}$ and writing $\delta u = \delta u_1 + \delta u_2 + \dots$ yields at first order
$$(-\Delta + \kappa^2)\,\delta u_1 = -\frac{\kappa^2}{n+1}\bigl(\hat{\rho}(\mathbf{x}) - 1\bigr). \tag{4.3}$$
Integrating over $\mathbb{T}_L^3$ gives $\langle\delta u_1\rangle = 0$ (exact commutativity at linear order, mirroring the linear Yukawa theory of `arXiv:2505.03909`). For $N$ spheres of radius $R$ in volume $V = N$, the Fourier coefficients of $\hat{\rho} - 1$ at $\mathbf{k} \neq \mathbf{0}$ are
$$\hat{\rho}_{\mathbf{k}} = \frac{1}{V}\int_{\mathbb{T}_L^3}\frac{1}{f_V}\mathbf{1}_{\Omega_p}(\mathbf{x})e^{-i\mathbf{k}\cdot\mathbf{x}}\,\mathrm{d}^3 x = \frac{1}{N}\left(\sum_{j=1}^N e^{-i\mathbf{k}\cdot\mathbf{x}_j}\right)W(kR), \qquad |\hat{\rho}_{\mathbf{k}}|^2 = \frac{1}{N}W(kR)^2 S(\mathbf{k}).$$
Thus $(\delta u_1)_{\mathbf{k}} = -\frac{\kappa^2}{(n+1)(k^2+\kappa^2)}\hat{\rho}_{\mathbf{k}}$. At second order, $\varepsilon_{\mathrm{bg}}\Delta(\delta u_2) - (n+1)\delta u_2 = -\frac{(n+1)(n+2)}{2}(\delta u_1)^2$. Averaging over $\mathbb{T}_L^3$ kills $\Delta(\delta u_2)$ and yields $\langle\delta u_2\rangle = \frac{n+2}{2}\langle(\delta u_1)^2\rangle$. Applying Parseval's identity $\langle(\delta u_1)^2\rangle = \sum_{\mathbf{k}\neq\mathbf{0}}|(\delta u_1)_{\mathbf{k}}|^2$ gives (4.2). $\blacksquare$

### Corollary 4.1 (Thermodynamic Limit, Real-Space Pair-Correlation Law, and $\kappa^3$ vs. $\kappa^4$ Scaling)

For a statistically homogeneous and isotropic ensemble in the thermodynamic limit ($N \to \infty$, $L \to \infty$ at fixed $n_p = d^{-3} = 1$) with ensemble-averaged structure factor $S(k) = 1 + n_p\int_{\mathbb{R}^3} e^{-i\mathbf{k}\cdot\mathbf{r}}(g_2(r) - 1)\,\mathrm{d}^3 r$:

1. **Exact spectral & real-space formulas.** Equation (4.2) converges to
   $$\mathbb{E}[\delta_\phi] - 1 \;\simeq\; \frac{n+2}{4\pi^2(n+1)^2}\int_0^\infty k^2\left(\frac{\kappa^2}{k^2+\kappa^2}\right)^{\!2} W(kR)^2\,S(k)\,\mathrm{d}k. \tag{4.4}$$
   Splitting $S(k) = 1 + (S(k) - 1)$, the single-particle self-integral $I_{\mathrm{self}}(\kappa, R) \equiv \frac{1}{2\pi^2}\int_0^\infty k^2\left(\frac{\kappa^2}{k^2+\kappa^2}\right)^2 W(kR)^2\,\mathrm{d}k$ has the exact small-$\kappa R$ expansion (obtained from the real-space $L^2$ difference between a uniform ball and a point charge)
   $$I_{\mathrm{self}}(\kappa, R) = \frac{\kappa^3}{8\pi} - \frac{9}{70\pi}\kappa^4 R + \mathcal{O}(\kappa^5 R^2), \tag{4.5}$$
   while the pair-correlation integral uses the exact inverse Fourier kernel $\int\frac{\mathrm{d}^3 k}{(2\pi)^3}\frac{\kappa^4}{(k^2+\kappa^2)^2}e^{i\mathbf{k}\cdot\mathbf{r}} = \frac{\kappa^3}{8\pi}e^{-\kappa r}$, yielding for $\kappa R \ll 1$:
   $$\mathbb{E}[\delta_\phi] - 1 \;\simeq\; \frac{n+2}{16\pi(n+1)^2}\,\kappa^3\left[1 + 4\pi n_p\int_0^\infty r^2 e^{-\kappa r}\bigl(g_2(r) - 1\bigr)\,\mathrm{d}r\right] - \frac{9(n+2)}{140\pi(n+1)^2}\kappa^4 R. \tag{4.6}$$

2. **Parametric separation between disordered fluids and periodic lattices ($\kappa \ll 1$).**
   - **Disordered non-hyperuniform fluid** ($S(0) = \lim_{k\to 0} S(k) > 0$):
     $$\bigl(\mathbb{E}[\delta_\phi] - 1\bigr)_{\mathrm{fluid}} \;\simeq\; \frac{n+2}{16\pi(n+1)^2}\,S(0)\,\kappa^3 \;=\; \frac{n+2}{16\pi(n+1)^2}\,S(0)\,(m_{\mathrm{bg}} d)^3. \tag{4.7}$$
     In particular: an ideal Poisson gas has $S(0) = 1$; a dilute hard-sphere gas ($g_2(r) = 0$ for $r < 2R$) has $S(0) = 1 - 8 f_V + \mathcal{O}(f_V^2)$ (hard-sphere exclusion suppresses $\delta_\phi - 1$ by $8 f_V$); and a gas of bound dimers of separation $r_0 \ll \kappa^{-1}$ has $S(0) \approx 2$ (doubling $\delta_\phi - 1$).
   - **Periodic simple-cubic lattice** ($S(\mathbf{k}) = 0$ for all $0 < |\mathbf{k}| < 2\pi$, $S(2\pi\mathbf{m}) = N$):
     $$\bigl(\delta_\phi - 1\bigr)_{\mathrm{SC}} \;\simeq\; \frac{n+2}{2(n+1)^2}\,\frac{\mathcal{Z}_4}{(2\pi)^4}\,\kappa^4 \;=\; \frac{n+2}{2(n+1)^2}\,(0.010607554\ldots)\,(m_{\mathrm{bg}} d)^4, \tag{4.8}$$
     where $\mathcal{Z}_4 \equiv \sum_{\mathbf{m}\in\mathbb{Z}^3\setminus\{\mathbf{0}\}} |\mathbf{m}|^{-4} = 16.532315959762\ldots$ is the 3D Epstein zeta constant.

   Consequently, at long background Compton wavelength ($\kappa = m_{\mathrm{bg}} d \ll 1$), a disordered fluid exhibits a deviation $\delta_\phi - 1$ that is **parametrically larger than a periodic lattice by a factor $\mathcal{O}\bigl(S(0)/\kappa\bigr) = \mathcal{O}\bigl(S(0)\,\lambda_{\mathrm{bg}}/d\bigr) \gg 1$**. Physically, random number fluctuations in a Compton volume $V_{\mathrm{bg}} \sim \lambda_{\mathrm{bg}}^3$ produce relative density variance $\sim S(0)\kappa^3$, which induces a macroscopic Jensen shift proportional to $S(0)\kappa^3$; a hyperuniform crystal suppresses all modes with $k < 2\pi/d$, leaving only short-range $\mathcal{O}(\kappa^4)$ fluctuations.

3. **Finite-box infrared crossover.** In a finite periodic box of side $L = N^{1/3} d$, the lowest nonzero wavenumber is $k_{\min} = 2\pi/L$. For $\kappa L \ll 2\pi$, $\frac{\kappa^2}{k^2+\kappa^2} \approx \frac{\kappa^2}{k^2}$ and (4.2) reduces to $\delta_\phi - 1 \simeq \frac{n+2}{2\varepsilon_{\mathrm{bg}}^2}\operatorname{Var}(\Psi_{\mathbf{1},1}) \propto \kappa^4 L$ (for a Poisson fluid), crossing over to the thermodynamic $S(0)\kappa^3$ law once $\kappa L \gtrsim 2\pi$.

---

## 5. All-Regime Self-Consistent Yukawa-Capacitance Effective Medium Theory

To bridge the unscreened, transition, and deeply screened regimes uniformly across arbitrary disjoint configurations $\{\mathbf{x}_1, \dots, \mathbf{x}_N\}$, we derive the self-consistent $N$-body screened-charge effective medium theory.

### 5.1 Boundary-Layer Matching and Exterior Yukawa Capacity in the Screened Limit

First, consider why the exterior Dirichlet harmonic/Yukawa capacity $4\pi R(1 + mR)$ remains asymptotically exact even as $\tilde{\lambda} \to 0$ (where $\tilde{\phi}^{-(n+1)} = 1$ at the sphere surface is vastly larger than $\tilde{\phi}_{\mathrm{vac}}^{-(n+1)}$ in the vacuum bulk).

Across the surface $r = R$ of a strongly screened sphere, introduce the planar boundary-layer coordinate $z = r - R$ ($|z| \ll R$). Multiplying $\tilde{\lambda}^2 \tilde{\phi}'' = \mathbf{1}_{z<0} - \tilde{\phi}^{-(n+1)}$ by $\tilde{\phi}'$ and integrating from $z = -\infty$ ($\tilde{\phi} = 1, \tilde{\phi}' = 0$) across $z = 0$ into the exterior ($z > 0$, $\tilde{\phi}(z) \gg 1$) gives exact cancellation of the $\frac{1}{n}\tilde{\phi}(0)^{-n}$ terms:
$$\frac{\tilde{\lambda}^2}{2}\bigl(\tilde{\phi}'(z)\bigr)^2 = \tilde{\phi}(0) - 1 - \frac{1}{n} + \frac{1}{n}\tilde{\phi}(z)^{-n}. \tag{5.1}$$
Thus as $\tilde{\lambda}\tilde{\phi}'_{\mathrm{outer}} \to 0$, the exact surface field satisfies $\tilde{\phi}(R) \to 1 + \frac{1}{n}$, and for $0 < z \ll R$ the field grows according to the 1D chameleon domain-wall profile $\tilde{\phi}_{\mathrm{wall}}(z) \approx \bigl(\frac{n+2}{\sqrt{2n}}\frac{z}{\tilde{\lambda}}\bigr)^{\frac{2}{n+2}}$. The domain-wall slope $\tilde{\phi}_{\mathrm{wall}}'(z)$ matches the outer spherical harmonic slope $\tilde{\phi}_{\mathrm{vac}}/R$ (where $\tilde{\phi}_{\mathrm{vac}} \sim (4\pi R \tilde{\lambda}^2)^{-\frac{1}{n+2}}$) at a matching layer thickness $z_*$ given by
$$\tilde{\lambda}^{-\frac{2}{n+2}} z_*^{-\frac{n}{n+2}} \sim \frac{\tilde{\phi}_{\mathrm{vac}}}{R} \sim R^{-\frac{n+3}{n+2}}\tilde{\lambda}^{-\frac{2}{n+2}} \quad \Longrightarrow \quad \frac{z_*}{R} \sim R^{\frac{3}{n}} \sim f_V^{\frac{1}{n}} \ll 1, \tag{5.2}$$
with **exact cancellation of $\tilde{\lambda}$**! The large surface flux $\sim 4\pi R^2 \tilde{\lambda}$ exiting at $r = R$ is absorbed entirely within the $\mathcal{O}(\tilde{\lambda})$ exterior domain wall, leaving the outer region $r > R + z_* = R(1 + \mathcal{O}(f_V^{1/n}))$ governed by the exterior Yukawa/Laplace equation with effective Dirichlet boundary condition $\tilde{\phi}|_{r=R_{\mathrm{eff}}} \approx 1 \ll \tilde{\phi}_{\mathrm{vac}}$ and exact monopole flux $4\pi R(1 + mR)\tilde{\lambda}^2(\tilde{\phi}_{\mathrm{loc}} - 1)$.

### 5.2 Emergent $\tilde{\lambda}$-Independent Vacuum Screening Mass

Linearizing the vacuum PDE $\tilde{\lambda}^2\Delta\tilde{\phi} = -\tilde{\phi}^{-(n+1)}$ around the self-consistent mean vacuum field $\tilde{\phi}_{\mathrm{bg}} > 1$ yields the exterior Yukawa operator $-\Delta + m_{\mathrm{vac}}^2$ with self-consistent screening mass
$$m_{\mathrm{vac}}^2(\tilde{\phi}_{\mathrm{bg}}) \equiv \frac{n+1}{\tilde{\lambda}^2}\,\tilde{\phi}_{\mathrm{bg}}^{-(n+2)}. \tag{5.3}$$
In the strongly screened dilute regime, global flux balance $\tilde{\lambda}^2 \mathcal{C}_{\mathrm{eff}}(\tilde{\phi}_{\mathrm{bg}} - 1) \simeq (1 - f_V)\tilde{\phi}_{\mathrm{bg}}^{-(n+1)}$ yields $\tilde{\lambda}^2\tilde{\phi}_{\mathrm{bg}}^{n+2} \simeq \frac{1 - f_V}{\mathcal{C}_{\mathrm{eff}}}$, and therefore
$$m_{\mathrm{vac}}^2 d^2 \;\simeq\; \frac{(n+1)\,\mathcal{C}_{\mathrm{eff}}}{1 - f_V} \;\simeq\; \frac{4\pi(n+1)\,\tilde{R}}{1 - f_V} \qquad (\text{independent of }\tilde{\lambda}!). \tag{5.4}$$
This reproduces the Mota–Shaw collective screening scale $m_{\mathrm{crit}} \sim \sqrt{4\pi n_p R}$ (`arXiv:hep-ph/0608078`) and reveals the dilute screened length-scale hierarchy
$$R \;\ll\; d \;\ll\; \lambda_{\mathrm{vac}} = m_{\mathrm{vac}}^{-1} \sim \frac{d}{\sqrt{4\pi(n+1)\tilde{R}}}. \tag{5.5}$$
For moderate laboratory/numerical values $\tilde{R} \in [0.01, 0.1]$ ($n = 1$), $\lambda_{\mathrm{vac}}/d \in [0.63, 2.0]$, so retaining the exact periodic Yukawa screening mass $m_{\mathrm{vac}}$ (rather than the $m=0$ Laplace limit) is essential for quantitative accuracy.

### 5.3 Exact Single-Sphere Screening Charge $Q_1(\tilde{\phi}_{\mathrm{loc}}, \tilde{\phi}_{\mathrm{bg}}, m)$

Define the normalized scalar charge $Q_i \in (0, 1]$ of sphere $i$ by $\int_{B_i}(1 - \tilde{\phi}^{-(n+1)})\,\mathrm{d}^3 x \equiv (\frac{4}{3}\pi R^3) Q_i$. For a sphere of radius $R$ immersed in local ambient field $\tilde{\phi}_{\mathrm{loc},i}$ within a Yukawa background of mass $m$, solving $\tilde{\lambda}^2 r^{-2}(r^2 \tilde{\phi}')' = q_{\mathrm{bg}}$ on the unscreened shell $x_i R < r < R$ (with core $\tilde{\phi} = 1$, $\tilde{\phi}' = 0$ for $r \le x_i R$, and $q_{\mathrm{bg}} = 1 - \min(\tilde{\phi}_{\mathrm{loc},i}, \tilde{\phi}_{\mathrm{bg}})^{-(n+1)}$) and matching continuously in value and flux to the exterior Yukawa profile $\tilde{\phi}(r) = \tilde{\phi}_{\mathrm{loc},i} - \frac{R^3 q_{\mathrm{bg}}(1-x_i^3)}{3\tilde{\lambda}^2(1+mR)}\frac{e^{-m(r-R)}}{r}$ yields the exact algebraic matching identity:
$$\tilde{\phi}_{\mathrm{loc},i} - 1 = \frac{R^2 q_{\mathrm{bg}}}{6\tilde{\lambda}^2}\left[1 - 3x_i^2 + 2x_i^3 + \frac{2(1 - x_i^3)}{1 + mR}\right]. \tag{5.6}$$
Notice that as $mR \to 0$, the bracket simplifies identically to $3(1 - x_i^2)$ (exact cancellation of the $x_i^3$ terms!), giving $x_i = \sqrt{1 - \eta_i}$ and $Q_i = q_{\mathrm{bg}}[1 - (1 - \eta_i)^{3/2}]$. For general $mR \ge 0$, define the local unscreenedness parameter
$$\eta_i \equiv \frac{2\tilde{\lambda}^2(\tilde{\phi}_{\mathrm{loc},i} - 1)}{R^2 q_{\mathrm{bg}}}\,\frac{3(1 + mR)}{3 + mR}. \tag{5.7}$$
- **Unscreened branch ($\eta_i \ge 1$):** $x_i = 0$, the interior mean $\tilde{\phi}_{\mathrm{in},i}$ solves $\tilde{\phi}_{\mathrm{in},i} + \frac{R^2}{\tilde{\lambda}^2}\bigl(\frac{1}{15} + \frac{1}{3(1+mR)}\bigr)(1 - \tilde{\phi}_{\mathrm{in},i}^{-(n+1)}) = \tilde{\phi}_{\mathrm{loc},i}$, and $Q_i = \min\bigl(q_{\mathrm{bg}},\, 1 - \tilde{\phi}_{\mathrm{in},i}^{-(n+1)}\bigr)$.
- **Screened branch ($0 < \eta_i < 1$):** $x_i \in (0, 1)$ is the unique root of (5.6), $Q_i = q_{\mathrm{bg}}(1 - x_i^3)$, and the exact interior volume average is $\tilde{\phi}_{\mathrm{in},i} = 1 + \frac{R^2 q_{\mathrm{bg}}}{10\tilde{\lambda}^2}(1 - 5x_i^2 + 5x_i^3 - x_i^5)$. In the thin-shell limit $\eta_i \ll 1$ ($x_i = 1 - \epsilon_i$), (5.6) immediately yields
  $$\frac{4\pi}{3}R^3 Q_i \;\longrightarrow\; 4\pi R(1 + mR)\,\tilde{\lambda}^2(\tilde{\phi}_{\mathrm{loc},i} - 1), \tag{5.8}$$
  recovering the exact Yukawa Dirichlet capacitance $C_{\mathrm{Yuk}}(R, m) = 4\pi R(1 + mR)$!

### 5.4 Coupled $N$-Body Yukawa-Capacitance System (Framework 5)

Let $\widetilde{G}_m(\mathbf{x}) \equiv \frac{1}{V}\sum_{\mathbf{k}\neq\mathbf{0}} \frac{e^{i\mathbf{k}\cdot\mathbf{x}}}{k^2 + m^2}$ be the zero-mean periodic Yukawa Green's function on $\mathbb{T}_L^3$ (evaluated without overflow for all $m \ge 0$ via Ewald splitting with the scaled complementary error function $\operatorname{erfcx}$). Because the free-space Yukawa exterior field of sphere $j$ with flux $s_j = \frac{4\pi}{3}R^3 Q_j/\tilde{\lambda}^2$ is $s_j\frac{e^{mR}}{1+mR}\frac{e^{-mr}}{4\pi r}$, whose integral over $r > R$ equals $s_j / m^2$ (while its integral over $r < R$ equals $\frac{s_j}{m^2}(\frac{e^{mR}}{1+mR} - 1)$), subtracting sphere $i$'s own singular field gives the exact exterior interaction matrix
$$K_{ij}(m, R) = \frac{e^{mR}}{1+mR}\,\widetilde{G}_m^{\mathrm{off/reg}}(\mathbf{x}_i - \mathbf{x}_j) + \frac{\frac{e^{mR}}{1+mR} - 1}{m^2 V}, \tag{5.9}$$
where $\widetilde{G}_m^{\mathrm{off/reg}}(\mathbf{0}) = \lim_{\mathbf{r}\to\mathbf{0}}(\widetilde{G}_m(\mathbf{r}) - \frac{e^{-mr}}{4\pi r})$ and the second term approaches $+\frac{R^2}{2V}$ as $m\to 0$ (the exact finite-sphere vacuum exclusion shift).

The self-consistent effective medium system determining $(\tilde{\phi}_{\mathrm{bg}}, m, Q_1, \dots, Q_N)$ is:
$$\tilde{\phi}_{\mathrm{loc},i} = \tilde{\phi}_{\mathrm{bg}} - \frac{\frac{4}{3}\pi R^3}{\tilde{\lambda}^2}\sum_{j=1}^N K_{ij}(m, R)\,Q_j, \qquad Q_i = Q_1(\tilde{\phi}_{\mathrm{loc},i}, \tilde{\phi}_{\mathrm{bg}}, m) \quad (i = 1, \dots, N), \tag{5.10}$$
$$m = \sqrt{\frac{n+1}{\tilde{\lambda}^2}\,\tilde{\phi}_{\mathrm{bg}}^{-(n+2)}}, \qquad f_V\bar{Q} = (1 - f_V)\tilde{\phi}_{\mathrm{bg}}^{-(n+1)}\,\mathcal{F}_{\mathrm{J}}(\mathbf{Q}, m), \tag{5.11}$$
where $\bar{Q} = \frac{1}{N}\sum_{i=1}^N Q_i$ and $\mathcal{F}_{\mathrm{J}}$ smoothly incorporates the Fourier-space Jensen variance factor $1 + \frac{(n+1)(n+2)}{2}\operatorname{Var}(\delta\tilde{\phi}/\tilde{\phi}_{\mathrm{bg}})$ in the unscreened limit (reducing identically to Theorem 4 when $x_i = 0$). Finally, $\delta_\phi^{\mathrm{EM}} = f_V^{\frac{1}{n+1}}\bigl[f_V \langle\tilde{\phi}_{\mathrm{in}}\rangle + (1 - f_V)\tilde{\phi}_{\mathrm{bg}}\bigr]$ (matching Theorem 4 continuously at $x_i = 0$).

### Theorem 5b (Exact Periodic-Lattice Ewald Correction and $g_2(r)/S(k)$ Statistical Ensemble Closure)

In the strongly screened thin-shell limit ($\eta_i \ll 1$, $\tilde{\phi}_{\mathrm{bg}} \gg 1$), the coupled system (5.10)–(5.11) reduces to a linear capacitance problem with **exact effective capacitance per particle** $\mathcal{C}_{\mathrm{eff}}(\{\mathbf{x}_i\}, R, m) \equiv \frac{1}{N}\sum_{i,j} (M_m^{-1})_{ij}$, where
$$(M_m)_{ii} = \frac{1}{4\pi R(1 + mR)} + K_{ii}(m, R), \qquad (M_m)_{ij} = K_{ij}(m, R)\;\; (i \neq j), \tag{5.12}$$
giving the master screened mean-field law
$$\tilde{\phi}_{\mathrm{bg}}^{n+1}(\tilde{\phi}_{\mathrm{bg}} - 1) = \frac{1 - f_V}{\mathcal{C}_{\mathrm{eff}}\,\tilde{\lambda}^2}, \qquad \delta_\phi \;\simeq\; f_V^{\frac{1}{n+1}}\left[f_V + (1 - f_V)\left(\frac{1 - f_V}{\mathcal{C}_{\mathrm{eff}}\,\tilde{\lambda}^2}\right)^{\!\frac{1}{n+2}}\right]. \tag{5.13}$$
Two immediate analytical consequences follow:

1. **Exact finite-$\tilde{R}$ correction to the Uzan–Lévy periodic cubic-lattice benchmark (`arXiv:2505.03909`).** For $N = 1$ ($L = 1$), expanding $K_{11}(m, R)$ at small $m$ gives $\frac{1}{4\pi R(1+mR)} + \widetilde{G}_m^{\mathrm{reg}}(\mathbf{0}) = \frac{1}{4\pi R} - \frac{m}{4\pi} - \frac{\xi_{\mathrm{SC}}}{4\pi} + \frac{m}{4\pi} + \mathcal{O}(m^2 R)$ (exact cancellation of $\pm\frac{m}{4\pi}$!), so
   $$\mathcal{C}_{\mathrm{SC}}(\tilde{R}) = \frac{4\pi\tilde{R}}{1 - \xi_{\mathrm{SC}}\tilde{R} + \mathcal{O}(\tilde{R}^{3/2})}, \qquad \frac{\delta_\phi^{\mathrm{SC}}}{\delta_\phi^{\mathrm{UL}}} \;\simeq\; \bigl(1 - \xi_{\mathrm{SC}}\tilde{R}\bigr)^{\frac{1}{n+2}} \;<\; 1. \tag{5.14}$$
   Because $\xi_{\mathrm{SC}} = 2.8373$, this predicts that Uzan & Lévy's isolated-sphere approximation (`arXiv:2505.03909`, Eqs. (19)–(20)) systematically *overshoots* the true periodic cubic lattice by $\sim 10\%$ at $\tilde{R} = 0.1$ and $\sim 45\%$ at $\tilde{R} = 0.3$ (for $n=1$), in exact agreement with Figure 6 of `arXiv:2505.03909` and our numerical benchmarks below.

2. **Closed-form statistical ensemble closure in terms of $g_2(r)$ and $S(k)$.** Taking the thermodynamic-limit ensemble average of (5.10) over a statistically homogeneous isotropic distribution with pair correlation function $g_2(r)$ and structure factor $S(k)$ replaces the off-diagonal sum $\sum_{j\neq i} K_{ij}(m, R)$ by its exact conditional expectation $e^{mR}\mathcal{I}_{\mathrm{corr}}(m)/(1 + mR)$, where
   $$\mathcal{I}_{\mathrm{corr}}(m) \;\equiv\; n_p\int_{\mathbb{R}^3}\frac{e^{-mr}}{4\pi r}\bigl(g_2(r) - 1\bigr)\,\mathrm{d}^3 r \;=\; \frac{1}{2\pi^2}\int_0^\infty \frac{k^2\bigl(S(k) - 1\bigr)}{k^2 + m^2}\,\mathrm{d}k. \tag{5.15}$$
   This yields the closed-form ensemble effective capacitance
   $$\mathcal{C}_{\mathrm{ens}}(m) = \frac{4\pi R(1 + mR)}{1 + 4\pi R\, e^{mR}\,\mathcal{I}_{\mathrm{corr}}(m)}, \tag{5.16}$$
   which immediately explains the complete geometric hierarchy of $\delta_\phi$ at fixed $(N, R, f_V, \langle\rho\rangle)$:
   - **Periodic crystal:** Has a large Wigner–Seitz exclusion cavity of radius $\sim d$, making $\mathcal{I}_{\mathrm{corr}}^{\mathrm{SC}}(m) \approx -\frac{\xi_{\mathrm{SC}}(m)}{4\pi d} < 0$ ($\mathcal{O}(d^{-1})$), which *maximizes* $\mathcal{C}_{\mathrm{eff}}$ and **minimizes** $\delta_\phi$.
   - **Disordered dilute hard-sphere fluid ($g_2(r) = 0$ for $r < 2R$, $g_2 \approx 1$ for $r > 2R$):** Lacks a lattice exclusion cavity; $\mathcal{I}_{\mathrm{corr}}^{\mathrm{HS}}(m) = -\frac{1 - (1+2mR)e^{-2mR}}{m^2} \approx -2R^2$ is only $\mathcal{O}(R^2)$, so $\mathcal{C}_{\mathrm{ens}}^{\mathrm{HS}} < \mathcal{C}_{\mathrm{SC}}$ and
     $$\frac{\mathbb{E}[\delta_\phi^{\mathrm{fluid}}]}{\delta_\phi^{\mathrm{SC}}} \;\simeq\; \left(\frac{\mathcal{C}_{\mathrm{SC}}}{\mathcal{C}_{\mathrm{ens}}^{\mathrm{HS}}}\right)^{\!\frac{1}{n+2}} \;\simeq\; 1 + \frac{\xi_{\mathrm{SC}}(m_{\mathrm{vac}})}{n+2}\,\tilde{R} \;>\; 1. \tag{5.17}$$
   - **Pair-correlated / clustered distributions ($g_2(r) > 1$ at short range):** Close neighbors yield $\mathcal{I}_{\mathrm{corr}}(m) > 0$, suppressing $\mathcal{C}_{\mathrm{eff}}$ via **collective mutual screening** (for touching dimers, $C_{\mathrm{dimer}} \approx \frac{4\pi R}{1 + R/r_{12}} < 4\pi R$) and strictly **amplifying** $\delta_\phi$ well above both the cubic lattice and the uncorrelated fluid:
     $$\delta_\phi^{\mathrm{Cubic}} \;<\; \delta_\phi^{\mathrm{RSA\text{-}fluid}} \;<\; \delta_\phi^{\mathrm{Dimers}} \;<\; \delta_\phi^{\mathrm{Cluster}}. \tag{5.18}$$

---

## 6. Sharp Criterion for When $\langle\phi\rangle/\phi_{\min}(\langle\rho\rangle) \approx 1$

### Theorem 6 (Necessary and Sufficient Criterion for $\delta_\phi \approx 1$)

For a dilute ($f_V \ll 1$) configuration $\{\mathbf{x}_i\}_{i=1}^N$ of spherical particles in $\mathbb{T}_L^3$:

1. **Rigorous sufficient condition (configuration-exact).** For any tolerance $\delta > 0$,
   $$\frac{1}{\varepsilon_{\mathrm{bg}}}\max_{\mathbf{x}\in\mathbb{T}_L^3}\Psi_{\mathbf{1},1}(\mathbf{x}) \;\le\; \delta \quad \Longrightarrow \quad 1 \;<\; \delta_\phi \;\le\; 1 + \delta. \tag{6.1}$$
   Splitting $\Psi_{\mathbf{1},1}(\mathbf{x}_i) = \frac{3}{8\pi R} + \Psi_{\mathrm{ext}}(\mathbf{x}_i)$ into self-potential and external neighbor potential shows that (6.1) requires simultaneously:
   - *(a) Single-particle unscreenedness:* $\eta_{\mathrm{macro}}^{-1} = \frac{\tilde{R}^2 f_V^{\frac{1}{n+1}}}{2\tilde{\lambda}^2} = \frac{(m_{\mathrm{bg}} R)^2}{2(n+1)f_V} \ll 1$, equivalently
     $$\tilde{\lambda}^2 \;\gg\; \tilde{\lambda}_{\mathrm{scr}}^2 \equiv \frac{1 - f_V}{3}\,\tilde{R}^2 f_V^{\frac{1}{n+1}}; \tag{6.2}$$
   - *(b) Absence of collective cluster screening:* $\frac{1}{\varepsilon_{\mathrm{bg}}}\max_i \Psi_{\mathrm{ext}}(\mathbf{x}_i) \ll 1$ (ruling out dense clusters of $M$ particles within radius $R_{\mathrm{cl}}$ having $\frac{M}{4\pi R_{\mathrm{cl}}\varepsilon_{\mathrm{bg}}} \gtrsim 1$, which screen collectively even when every individual particle has $\eta_{\mathrm{macro}} \gg 1$).
2. **Sharp quantitative deviation in the near-unity regime.** Whenever conditions (a) and (b) hold, $\delta_\phi - 1$ is quadratically smaller than the linear bound (6.1) and is governed exactly by Theorem 4:
   $$\delta_\phi - 1 = \frac{n+2}{2}\operatorname{Var}(\delta u_1) + \mathcal{O}\bigl(\langle|\delta u_1|^3\rangle\bigr) \;\ll\; 1 \quad \Longleftrightarrow \quad \begin{cases} S(0)\,\kappa^3 \ll \dfrac{16\pi(n+1)^2}{n+2} & \text{(disordered fluid, } \kappa L \gtrsim 2\pi\text{)}, \\[8pt] \kappa^4 \ll \dfrac{2(n+1)^2 (2\pi)^4}{(n+2)\mathcal{Z}_4} & \text{(periodic cubic lattice)}. \end{cases} \tag{6.3}$$
   Conversely, violating either (a) (entering $\tilde{\lambda} \lesssim \tilde{\lambda}_{\mathrm{scr}}$) or (b) (forming a screened cluster or macroscopic void $r_v \gtrsim \tilde{\lambda}\phi_{\mathrm{macro}}^{\frac{n+2}{2}}$) forces $\delta_\phi - 1 = \Omega(1)$ by Theorems 2, 2b, and 5b.

---

## 7. Independent Numerical Verification

All theorems, bounds, asymptotic scalings, and effective-medium predictions are verified in the self-contained script `verify_all.py` (exact output recorded in `verification_output.txt`), which combines:

- A **3D periodic nonlinear PDE solver** using Full-Multigrid Nested-Iteration Damped Newton with Galerkin-consistent Symmetric Positive Definite (SPD) Multigrid-Preconditioned Conjugate Gradient (`MG-PCG`) on uniform grids up to $96^3 = 884{,}736$ degrees of freedom with sub-voxel sphere anti-aliasing, enforcing exact variational energy descent and achieving maximum $L^2$ PDE residual $4.23 \times 10^{-11}$ and maximum discrete global conservation error $|\langle\tilde{\phi}^{-(n+1)}\rangle - f_V|/f_V = 7.67 \times 10^{-12}$ across all 56 independent 3D PDE solves.
- An independent **1D conservative spherical Wigner–Seitz finite-volume Newton solver** with geometrically stretched grids resolving thin-shell layers down to $\tilde{\lambda}^2 = 10^{-14}$ for the Uzan–Lévy benchmarks ($\tilde{R} = 0.01, 0.1, 0.3$).

All 6 verification suites pass every assertion (exact numbers recorded verbatim in `verification_output.txt`):

1. **Suite 1 (Mathematical & spectral constants):** Ewald evaluation reproduces $\xi_{\mathrm{SC}} = 2.837297469481$ (ref. $2.837297479485$), Poisson–Jacobi theta splitting yields $\mathcal{Z}_4 = 16.532315959762$ ($\mathcal{Z}_4/(2\pi)^4 = 0.0106075540$), and Gauss–Kronrod quadrature confirms the finite-$R$ self-integral expansion (4.5) to $1.50 \times 10^{-5}$ relative accuracy.
2. **Suite 2 (Periodic cubic-lattice benchmarks, `arXiv:2505.03909`):**
   - For $\tilde{R} = 0.01$ ($\tilde{\lambda}^2 \in [10^{-14}, 10^{-2}]$), our effective medium (`EM`) matches the exact 1D Wigner–Seitz BVP to $\le 0.04\%$ across all 12 orders of magnitude (including right at Uzan & Lévy's $\tilde{\lambda}_{\mathrm{scr}}^2 = 10^{-8}$ transition: $1.91281$ vs. $1.91204$).
   - For $\tilde{R} = 0.1$ and $\tilde{R} = 0.3$, `EM` resolves the $+10.4\%$ and $+45.4\%$ isolated-sphere overshoot of Uzan & Lévy's analytical approximation via the exact Ewald constant $\xi_{\mathrm{SC}}$, matching 3D PDE solutions to $-0.15\%$ ($\tilde{R}=0.08, M=96, \tilde{\lambda}^2 = 10^{-8}$), $-0.11\%$ ($\tilde{R}=0.1, M=64, \tilde{\lambda}^2 = 10^{-8}$), and $+0.03\%$ ($\tilde{R}=0.1, M=64, \tilde{\lambda}^2 = 10^{-10}$), with $M=64\to 96$ grid convergence $0.041\%$ ($\tilde{\lambda}^2=10^{-6}$) and $0.072\%$ ($\tilde{\lambda}^2=10^{-8}$).
   - Across all regimes, our rigorous bounds strictly bracket every solution (`LB <= PDE <= UB`).
3. **Suite 3 (Unscreened $S(\mathbf{k})$ theory & parametric $\kappa^3$ vs. $\kappa^4$ amplification, $N = 64$, $L = 4$, $\tilde{R} = 0.15$):** At $\kappa = 0.25$ (unscreened), 3D nonlinear PDE solves yield $\delta_\phi - 1 = 7.875\times 10^{-6}$ (`Cubic64`), $5.095\times 10^{-5}$ (`RSA64`, $6.47\times$ Cubic), and $9.330\times 10^{-5}$ (`Dimers64`, $11.85\times$ Cubic, $1.83\times$ RSA), matching Theorem 4's exact $S(\mathbf{k})$ formula to within $0.7\%$–$1.6\%$.
4. **Suite 4 (Multi-particle $N = 8$ Cubic vs. RSA vs. Dimers vs. Cluster8 at $M = 96$, $n = 1$, and $M = 64$, $n = 2$):** All 22 runs strictly satisfy `LB <= PDE <= UB`, confirm the strict geometric ordering $\delta_\phi^{\mathrm{Cubic}} < \delta_\phi^{\mathrm{RSA}} < \delta_\phi^{\mathrm{Dimers}} < \delta_\phi^{\mathrm{Cluster8}}$ across transition and screened regimes (with `Cluster8` exceeding `Cubic` by $+48.7\%$ at $\tilde{\lambda}^2 = 10^{-8}$ and triggering early collective cluster screening at $\tilde{\lambda}^2 = 10^{-4}$), and match `EM` to within $0.00\%$–$2.90\%$ for both $n = 1$ and $n = 2$.
5. **Suite 5 (Statistical disordered ensemble, $N = 27$, $L = 3$, $\tilde{R} = 0.10$, $\tilde{\lambda}^2 = 10^{-6}$):** Across 8 independent RSA hard-sphere realizations, 8/8 strictly satisfy `LB <= PDE <= UB`, every realization strictly exceeds the matched $N=27$ cubic lattice ($5.2543$) by $+5.4\%$ to $+8.1\%$ (ensemble PDE mean $5.6096 \pm 0.0550$, ratio $1.0676$), configuration-by-configuration `EM` matches every realization to $< 0.6\%$ (EM mean $5.6051 \pm 0.0362$, Pearson $r(\mathrm{PDE}, \mathrm{EM}) = 0.99111$), and our closed-form $g_2(r)/S(k)$ statistical closure (Theorem 5b) gives $5.6315$ ($+0.39\%$ vs. the exact 3D PDE ensemble mean).
6. **Suite 6 (Large-void subsolution Theorem 2b):** Directly verified on the void-rich `Cluster8` configuration ($r_{\mathrm{void}} = 1.4635$): at $\tilde{\lambda}^2 = 10^{-6}$, $\tilde{\phi}_{\max}^{\mathrm{LB}} = 71.27 \le 147.05 = \tilde{\phi}_{\max}^{\mathrm{PDE}}$ and $\delta_{\mathrm{void}}^{\mathrm{LB}} = 2.1831 \le 6.2344$; at $\tilde{\lambda}^2 = 10^{-8}$, $\tilde{\phi}_{\max}^{\mathrm{LB}} = 329.60 \le 677.70$ and $\delta_{\mathrm{void}}^{\mathrm{LB}} = 10.0378 \le 28.6738$.

---

## References (All Opened and Verified)

1. H. Lévy and J.-P. Uzan, *"Testing screened scalar-tensor theories of gravity with atomic clocks"*, Phys. Rev. D **111**, 064012 (2025), https://arxiv.org/abs/2410.17292
2. J.-P. Uzan and H. Lévy, *"Scalar-tensor theories at different scales: averaging the scalar sector"* (2025), https://arxiv.org/abs/2505.03909
3. J. Khoury and A. Weltman, *"Chameleon cosmology"*, Phys. Rev. D **69**, 044026 (2004), https://arxiv.org/abs/astro-ph/0309411
4. D. F. Mota and D. J. Shaw, *"Evading Equivalence Principle Violations, Cosmological and other Experimental Constraints in Scalar Field Theories with a Strong Coupling to Matter"*, Phys. Rev. D **75**, 063501 (2007), https://arxiv.org/abs/hep-ph/0608078
5. C. Burrage and J. Sakstein, *"Tests of Chameleon Gravity"*, Living Rev. Relativ. **21**, 1 (2018), https://arxiv.org/abs/1709.09071
6. C. Briddon, T. Clifton, and P. Fleury, *"Emergent cosmological expansion in scalar-tensor theories of gravity"*, Class. Quant. Grav. **42**, 015013 (2025), https://arxiv.org/abs/2406.01397
