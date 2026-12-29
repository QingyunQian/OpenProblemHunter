# PC-4676 · A volume criterion for chameleon homogenization and finite-radius structure-factor bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4676) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12171#issuecomment-8176750445) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ce7670d0e31525c9ed09067d71c1e68b51321a6e/problems/PC-004676-chameleon-mean-field-disordered)

## 1. Formulation, Nondimensionalization, and Parameter Dictionary

### 1.1 Physical Problem

Let $D = [0, L]^3 \cong \mathbb{T}_L^3$ be a three-dimensional periodic box of volume $|D| = L^3$ containing $N$ disjoint open balls $B_i = B(\mathbf{x}_i, R)$ ($i = 1, \dots, N$) with centers $\mathbf{x}_i \in \mathbb{T}_L^3$ satisfying minimum-image separation $|\mathbf{x}_i - \mathbf{x}_j|_{\mathbb{T}} > 2R$ for $i \neq j$. The prescribed matter density is
$$\rho(\mathbf{x}) = \rho_p\,\mathbf{1}_{\Omega_p}(\mathbf{x}), \qquad \Omega_p \equiv \bigcup_{i=1}^N B_i, \qquad D_{\mathrm{vac}} \equiv D \setminus \overline{\Omega_p},$$
with constant internal density $\rho_p > 0$. Define the number density $n_p = N/L^3$, the mean interparticle spacing $d \equiv L_0 \equiv n_p^{-1/3} = L/N^{1/3}$, the dimensionless sphere radius $\tilde{R} \equiv R/d$, and the particle volume fraction
$$f_V \equiv \frac{|\Omega_p|}{|D|} = N\frac{\frac{4}{3}\pi R^3}{L^3} = \frac{4\pi}{3}\tilde{R}^3 \in (0, 1).$$
The volume-averaged density is $\langle \rho \rangle = \frac{1}{|D|}\int_D \rho(\mathbf{x})\,\mathrm{d}^3 x = f_V \rho_p$.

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

## 2. Existence, Uniqueness, Comparison Principle, and Universal Variational Bounds

### Theorem 1 (Well-Posedness, Comparison Principle, and Universal Strict Jensen Bound)

Let $\hat{\rho} \in L^\infty(\mathbb{T}_L^3)$ be non-negative, nonconstant, with $\langle\hat{\rho}\rangle = 1$ and $\sup \hat{\rho} = f_V^{-1} < \infty$. For every $\varepsilon > 0$ and $n > 0$:

1. **Existence, uniqueness, and regularity.** There exists a unique weak solution $u \in H^1_{\mathrm{per}}(\mathbb{T}_L^3)$ with $u > 0$ of (1.6). It is the unique global minimizer of the strictly convex energy functional
   $$\mathcal{J}[u] = \frac{1}{V}\int_{\mathbb{T}_L^3}\left[\frac{\varepsilon}{2}|\nabla u|^2 + \frac{1}{n}u^{-n} + \hat{\rho}(\mathbf{x})\,u\right]\mathrm{d}^3 x. \tag{2.1}$$
   Moreover, $u \in W^{2,p}_{\mathrm{per}}(\mathbb{T}_L^3)$ for every $p < \infty$ (hence $u \in C^{1,\alpha}(\mathbb{T}_L^3)$ for all $\alpha \in (0, 1)$, and, for the sphere model, smooth away from the interfaces), and $u$ satisfies the strict pointwise lower bound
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


## A volume criterion and a computable predictor

Write $p=n+1$, $\epsilon=p/\kappa^2$, $w=u-1$ and $F(x)=x-1+(x^{-p}-1)/p$. Periodicity gives
$$
 \delta_\phi-1=\langle F(u)\rangle .
$$
For fixed $p$ this is comparable, with constants depending only on $p$, to
$$
 \langle u^{-p}\mathbf1_{u<1/2}\rangle+
 \langle (u-1)^2\mathbf1_{1/2\le u\le2}\rangle+
 \langle u\mathbf1_{u>2}\rangle.
$$
Indeed the ratios on the outer intervals extend continuously to positive limits $1/p,1$, and the middle ratio tends to $(p+1)/2$ at unity. Thus all three quantities tending to zero are necessary and sufficient along arbitrary periodic sequences. This describes the actual field and allows rare high-contrast patches.

There is also a criterion in terms of the **input density alone** under a uniform envelope hypothesis. Let $a\le1\le b$ be positive bounds on $u$. One computable choice uses the zero-mean periodic Poisson solution $-\epsilon\Delta P=1-\hat\rho$. Take $a=f_V^{1/p}$ and $b=1+\max P-\min P$, since $1+P-\min P$ is a supersolution. Define
$$
 (-\epsilon\Delta+p)v=1-\hat\rho,\qquad V=\langle v^2\rangle.
$$
Set $m=p b^{-p-1},\,M=p a^{-p-1},\,D=\max(M-p,p-m)$. Then
$$
 \frac{p+1}{2 b^{p+2}(1+D/p)^2}\, V
 \ \le\ \delta_\phi-1\ \le\
 \frac{p+1}{2a^{p+2}}(1+D/m)^2\, V .
$$
In fact $c=(1-u^{-p})/(u-1)$ extended at unity is in $[m,M]$ by the mean value theorem. We have $(-\epsilon\Delta+c)w=1-\hat\rho$. Subtract the two equations, using first the constant and then the variable potential operator. Their inverse $L^2$ norms are at most $1/p$ and $1/m$ by testing against the solution. Consequently $\|v\|_2\le(1+D/p)\|w\|_2$ and $\|w\|_2\le(1+D/m)\|v\|_2$. Taylor bounds for $F$ give the claim. On any class with $a$ bounded away from zero and $b$ bounded above, $V\to0$ is therefore equivalent to $\delta_\phi\to1$. Neither the Poisson envelope nor the absence of clusters is necessary in general.

## Exact finite-radius coefficient and a uniform error estimate

If $d_P=\max P-\min P<1$, the lower comparison function $1+P-\max P$ gives $a=1-d_P$, $b=1+d_P$. The last bounds then squeeze the answer to $(p+1)V/2$ with relative error $O_p(d_P)$. By Parseval in units of the interparticle spacing,
$$
 V=\frac1{p^2 N}\sum_{k\ne0}\left(\frac{\kappa^2}{|k|^2+\kappa^2}\right)^2 W(|k|R)^2 S(k),
 \quad W(x)=3(\sin x-x\cos x)/x^3,\quad S(k)=|\sum_j e^{-ik\cdot x_j}|^2/N .
$$
Here $W(0)=1$, $k\in(2\pi/N^{1/3})\mathbb Z^3$ and $R$ is now in spacing units. Indeed a normalized ball has transform $W$ by radial integration. For the simple cubic cell at fixed $R>0$, $P$ is proportional to $\kappa^2$. Expanding the resolvent factor uniformly for the nonzero reciprocal vectors gives
$$
 \delta_\phi-1=\frac{p+1}{2p^2}\frac{\kappa^4}{(2\pi)^4}
 Z_4(R)+O_{p,R}(\kappa^6),\qquad
 Z_4(R)=\sum_{m\ne0} W(2\pi R |m|)^2/|m|^4 .
$$
Only after taking $R\to0$ does this coefficient recover the point sum, by dominated convergence. At $R=0.15$, $p=2$ the finite-radius sum is about 52 percent of the point sum and the leading estimate at $\kappa=0.25$ is about $8\times10^{-6}$. For the cutoff cube $|m|_\infty\le L$ in the test, the tail is at most $26\cdot36(2\pi R)^{-4}/(5 L^5)$ when $2\pi R L\ge1$, by $|W(x)|\le6/x^2$ and the shell count $24j^2+2$. For the point sum use $26/L$.

A disordered infinite-volume structure factor can behave differently. If the limit of the normalized sum for $p^2V$ is the integral against $S(k)d^3k/(2\pi)^3$ with $S$ bounded and continuous at zero, rescaling $k=\kappa q$ gives $p^2V\sim S(0)\kappa^3/(8\pi)$ for $S(0)>0$, using $\int_0^\infty q^2/(1+q^2)^2\,dq=\pi/4$. Passing the leading coefficient to the nonlinear mean requires vanishing relative error, for example a uniform $d_P=o(1)$ in a joint limit with the same integral asymptotic. No uniformity in particle number is inferred from fixed-cell perturbation theory.

## Limits of the comparison

The previous maximum-potential necessity claim is withdrawn. The old 1.89 comparison concerned a screened then dilute limit and is not used as a bound at finite radius or for clusters. The earlier numerical record includes ratios around 2 and 3.2, and effective-medium errors reaching about −6.3 percent. Framework 5 is an approximation and the previous ordering of cubic, random, paired and clustered samples is an empirical trend. No all-regime accuracy or ordering claim survives.


## Scope of the conclusion

Finite periodic arrangements and a conditional continuum limit. The density-only equivalence needs a uniform envelope. No universal cluster exclusion, finite-radius 1.89 bound, all-regime accuracy guarantee or disorder ordering is claimed.

[Sources and reproduction](README.md)
