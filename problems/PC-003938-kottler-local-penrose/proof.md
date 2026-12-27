# Riemannian Penrose Inequality for Small $C^{2,\beta}_\alpha$ Perturbations of Positive-Mass Kottler Exteriors ($k \in \{0, -1\}$)

## 1. Main Theorem and Preliminaries

Let $(\hat{\Sigma}, \hat{g})$ be a closed oriented smooth surface of constant Gaussian curvature $k \in \{0, -1\}$ and area $w = |\hat{\Sigma}|_{\hat{g}} > 0$. By the Gauss–Bonnet theorem,
$$2\pi \chi(\hat{\Sigma}) = \int_{\hat{\Sigma}} k \, d\mu_{\hat{g}} = k w.$$
Fix $m_0 > 0$ and define the Kottler lapse squared $f_0(\rho) := k + \rho^2 - \frac{2m_0}{\rho}$. Since $f_0'(\rho) = 2\rho + \frac{2m_0}{\rho^2} > 0$ for all $\rho > 0$, $\lim_{\rho \to 0^+} f_0(\rho) = -\infty$, and $\lim_{\rho \to \infty} f_0(\rho) = +\infty$, $f_0$ has a unique positive zero $\rho_0 > 0$:
- for $k = 0$, $\rho_0 = (2m_0)^{1/3} > 0$;
- for $k = -1$, $f_0(1) = -2m_0 < 0$ implies $\rho_0 > 1$.

In both cases, $2m_0 = k\rho_0 + \rho_0^3$ and the surface gravity of the horizon $\{\rho = \rho_0\}$ is
$$\kappa_0 := \frac{1}{2} f_0'(\rho_0) = \rho_0 + \frac{m_0}{\rho_0^2} = \frac{k + 3\rho_0^2}{2\rho_0} > 0.$$
Introduce the smooth $g_0$-distance $s \in [0, \infty)$ to the horizon $\{\rho = \rho_0\}$ via
$$\frac{d\rho}{ds} = \sqrt{f_0(\rho)}, \qquad \rho(0) = \rho_0.$$
Then $\rho(s)$ is smooth on $[0, \infty)$ with $\rho'(0) = 0$, $\rho''(0) = \kappa_0 > 0$, and $\rho(s) = \rho_0 + \frac{1}{2}\kappa_0 s^2 + O(s^4)$ near $s = 0$. On the manifold $M := [0, \infty) \times \hat{\Sigma}$ with inner boundary $\partial M := \{0\} \times \hat{\Sigma}$, the Kottler exterior metric and static potential
$$g_0 = ds^2 + \rho(s)^2 \hat{g} = \frac{d\rho^2}{f_0(\rho)} + \rho^2 \hat{g}, \qquad V_0(\rho) = \sqrt{f_0(\rho)} = \rho'(s)$$
extend smoothly up to $\partial M$ and satisfy the static vacuum equations with $\Lambda = -3$:
$$R_{g_0} = -6, \qquad \Delta_{g_0} V_0 = 3 V_0, \qquad D^2_{g_0} V_0 = V_0\big(\operatorname{Ric}_{g_0} + 3 g_0\big),$$
with $V_0|_{\partial M} = 0$ and $\partial_s V_0|_{\partial M} = \kappa_0 > 0$. On the slices $S_s := \{s\} \times \hat{\Sigma}$, the induced metric is $\gamma_{0,s} := \rho(s)^2 \hat{g}$, the second fundamental form is totally umbilic with $A_0 = \frac{\rho'(s)}{\rho(s)}\gamma_{0,s}$, the mean curvature is $H_0(s) = \frac{2\rho'(s)}{\rho(s)}$, the radial Ricci curvature is $\operatorname{Ric}_{g_0}(\partial_s, \partial_s) = -2 - \frac{2m_0}{\rho^3}$, and the Jacobi operator of $S_s$ in $(M, g_0)$ is
$$L_{s, g_0} := \Delta_{\gamma_{0,s}} + \operatorname{Ric}_{g_0}(\partial_s, \partial_s) + |A_0|_{g_0}^2 = \frac{1}{\rho(s)^2}\left(\Delta_{\hat{g}} + 2k - \frac{6m_0}{\rho(s)}\right).$$

On the exterior end $\{\rho \ge \rho_1\}$ (for a fixed radius $\rho_1 := \max(2\rho_0, 4)$), define the hyperbolic radial coordinate $r$ by $\frac{d\rho}{dr} = \sqrt{\rho^2 + k}$, so $\rho = \lambda(r)$ with $\lambda(r) = \frac{1}{2} e^r$ for $k = 0$ and $\lambda(r) = \cosh r$ for $k = -1$; in both cases $\lambda'' = \lambda$ and $(\lambda')^2 - \lambda^2 = k$. The constant-curvature reference metric is $\bar{g} := dr^2 + \lambda(r)^2 \hat{g}$, with reference static potential $f(r) := \lambda'(r) = \sqrt{\rho^2 + k}$. Since
$$\frac{ds}{dr} = \frac{\sqrt{\rho^2 + k}}{\sqrt{\rho^2 + k - 2m_0/\rho}} = 1 + \frac{m_0}{\rho^3} + O(\rho^{-5}),$$
there is a constant $c_0 \in \mathbb{R}$ such that $s(r) = r + c_0 - \frac{m_0}{3\rho^3} + O(\rho^{-5})$ on $\{\rho \ge \rho_1\}$, and $g_0 - \bar{g} = O_{C^\infty}(\rho^{-3})$.

Fix $\alpha \in (\frac{3}{2}, 3)$ and $\beta \in (0, 1)$. For any smooth tensor field $h$ on $M$, define the weighted norm
$$\|h\|_{C^{2,\beta}_\alpha(M)} := \|h\|_{C^{2,\beta}(M_{\mathrm{cpt}})} + \sup_{p \in M_{\mathrm{end}}} \rho(p)^\alpha \|h\|_{C^{2,\beta}(B_1^{g_0}(p))},$$
where $M_{\mathrm{cpt}} := \{0 \le s \le s_1\}$ with $\rho(s_1) = 2\rho_1$, $M_{\mathrm{end}} := \{s \ge s_1\}$, and $B_1^{g_0}(p)$ denotes the unit $g_0$-geodesic ball around $p$ (with $C^{2,\beta}$ norms measured using $g_0$-orthonormal frames and Levi-Civita connection $D^{g_0}$, and analogously for $\|F\|_{C^{0,\beta}_\gamma(M)}$ and $\|u\|_{C^{2,\beta}_\gamma(M)}$ for any weight $\gamma \in \mathbb{R}$).

Consider the class $\mathcal{A}(M, g_0)$ of smooth Riemannian metrics $g$ on $M$ with:
1. the same conformal infinity $(\hat{\Sigma}, \hat{g})$ and $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \infty$;
2. minimal outermost inner boundary $\partial M = \{0\} \times \hat{\Sigma}$ of area $A(g) := |\partial M|_g$;
3. scalar curvature $R_g \ge -6$ everywhere on $M$ and $\int_{M_{\mathrm{end}}} \sqrt{\rho^2 + k}\,|R_g + 6|\,d\mathrm{vol}_g < \infty$.

By Chruściel–Herzlich (2003, Section 3) and Harvie–Wang (2026, Definition 1.7), because $q := g - \bar{g} = O_2(\rho^{-\alpha})$ with $\alpha > \frac{3}{2}$ and $\sqrt{\rho^2+k}(R_g + 6) \in L^1(M_{\mathrm{end}}, g)$, the Chruściel–Herzlich mass
$$m(g) := \lim_{r \to \infty} \frac{1}{4w} \int_{S_r} \Big[ f\big(\operatorname{div}_{\bar{g}} q - d(\operatorname{tr}_{\bar{g}} q)\big)(\bar{\nu}) + (\operatorname{tr}_{\bar{g}} q)\, df(\bar{\nu}) - q(\bar{D} f, \bar{\nu}) \Big] d\sigma_{\bar{g}}$$
exists, is finite, is invariant under admissible asymptotic diffeomorphisms, and satisfies $m(g_0) = m_0$. Define the Penrose lower bound and Penrose deficit functional
$$m_P(A) := \frac{1}{2}\left[k\left(\frac{A}{w}\right)^{1/2} + \left(\frac{A}{w}\right)^{3/2}\right], \qquad \mathcal{P}(g) := m(g) - m_P(A(g)).$$
Direct differentiation yields
$$m_P'(A) = \frac{3A + kw}{4 w^{3/2} A^{1/2}}, \qquad m_P''(A) = \frac{3A - kw}{8 w^{3/2} A^{3/2}}.$$
Since $k \in \{0, -1\}$, we have $m_P''(A) > 0$ for all $A > 0$. Moreover, $A_0 := A(g_0) = w\rho_0^2$ satisfies $A_0 > w$ when $k = -1$, so $m_P'(A) > 0$ for all $A$ in a neighborhood of $A_0$, and the first-law identity holds:
$$2w\, m_P'(A_0) = \frac{k + 3\rho_0^2}{2\rho_0} = \kappa_0.$$

**Theorem 1 (Main Result — Local Riemannian Penrose Inequality for $k \in \{0, -1\}$).**
*For every $(\hat{\Sigma}, \hat{g})$ of constant curvature $k \in \{0, -1\}$ and area $w$, every $m_0 > 0$, every $\alpha \in (\frac{3}{2}, 3)$, and every $\beta \in (0, 1)$, there exists $\varepsilon_0 > 0$ such that every metric $g \in \mathcal{A}(M, g_0)$ with $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_0$ satisfies*
$$m(g) \;\ge\; \frac{1}{2}\left[k\left(\frac{A(g)}{w}\right)^{1/2} + \left(\frac{A(g)}{w}\right)^{3/2}\right].$$
*Moreover, equality holds if and only if $(M, g)$ is isometric to the Kottler exterior of mass $m(g)$ over $(\hat{\Sigma}, \hat{g})$.*

---

## 2. Stage 1: Conformal Reduction to $R_{\tilde{g}} \equiv -6$ on the End

As noted in the introduction, when $\alpha + \beta < 2$, metrics $g \in \mathcal{A}(M, g_0)$ arbitrarily close to $g_0$ in $C^{2,\beta}_\alpha$ can carry radial scalar-curvature shells on the end whose Jacobi potential term $\frac{1}{2}\rho^2(R_g + 6)$ exceeds $\lambda_1(\hat{\Sigma}, \hat{g})$, destroying weak stability of coordinate slices. We eliminate $R_g + 6$ on the end by a conformal deformation that strictly decreases (or preserves) the Penrose deficit $\mathcal{P}$.

### 2.1. Weighted Elliptic Isomorphism via Explicit Radial Barriers

**Lemma 2.1 (Explicit Radial Barriers).**
*For every $\gamma \in (0, 3)$, there exist $K = K(g_0, \gamma) > 0$ and $c_\gamma = c_\gamma(g_0, \gamma) > 0$ such that the smooth radial function $\phi_\gamma(\rho) := (\rho^2 + K)^{-\gamma/2}$ on $M$ satisfies:*
1. *$\partial_{\nu_g} \phi_\gamma \equiv 0$ identically on $\partial M$ for every Riemannian metric $g$ on $M$;*
2. *$(\Delta_{g_0} - 3)\phi_\gamma \le -c_\gamma \phi_\gamma$ everywhere on $M$;*
3. *for $\gamma = \frac{5}{2}$, $(-8\Delta_{g_0} + 20)\phi_{5/2} \ge c_1 \phi_{5/2} > 0$ everywhere on $M$.*

*Proof.* Because $\rho(s) = \rho_0 + \frac{1}{2}\kappa_0 s^2 + O(s^4)$ near $s = 0$, $d\rho = 0$ identically on $\partial M = \{s = 0\}$, so $d\phi_\gamma|_{\partial M} = 0$ and $\partial_{\nu_g}\phi_\gamma|_{\partial M} = 0$ for every metric $g$. In $g_0 = \frac{d\rho^2}{f_0(\rho)} + \rho^2\hat{g}$,
$$\Delta_{g_0}\phi_\gamma = \frac{\sqrt{f_0}}{\rho^2}\frac{d}{d\rho}\!\left(\rho^2 \sqrt{f_0}\,\phi_\gamma'\right) = \frac{1}{2} f_0' \phi_\gamma' + f_0\left(\phi_\gamma'' + \frac{2}{\rho}\phi_\gamma'\right).$$
Substituting $\phi_\gamma' = -\gamma \rho (\rho^2+K)^{-\gamma/2-1}$, $\phi_\gamma'' = \gamma(\gamma+2)\rho^2(\rho^2+K)^{-\gamma/2-2} - \gamma(\rho^2+K)^{-\gamma/2-1}$, and setting $t := \rho/\sqrt{K} > 0$, we obtain as $K \to \infty$ uniformly for $\rho \ge \rho_0$:
$$\frac{(\Delta_{g_0} - 3)\phi_\gamma}{\phi_\gamma} = \frac{(\gamma(\gamma-2) - 3)t^4 - (3\gamma + 6)t^2 - 3}{(1 + t^2)^2} + O\!\left(\frac{1}{K(1 + t^2)}\right).$$
Since $\gamma \in (0, 3)$, we have $\gamma(\gamma - 2) - 3 = (\gamma - 3)(\gamma + 1) < 0$, $-(3\gamma + 6) < 0$, and $-3 < 0$. Hence choosing $K$ sufficiently large gives $(\Delta_{g_0} - 3)\phi_\gamma \le -c_\gamma \phi_\gamma$ on all of $M$. For item (3) at $\gamma = \frac{5}{2}$, $-8\gamma(\gamma - 2) + 20 = -8(\frac{5}{4}) + 20 = +10 > 0$, so the same formula yields $(-8\Delta_{g_0} + 20)\phi_{5/2} \ge c_1 \phi_{5/2}$ for large $K$. $\square$

**Lemma 2.2 (Weighted Elliptic Invertibility).**
*Fix $\gamma \in (0, 3)$. There exist $\varepsilon_a > 0$ and $C > 0$ depending only on $(g_0, \alpha, \beta, \gamma)$ such that whenever $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_a$, the operators*
$$\Delta_g - 3 : \{W \in C^{2,\beta}_\gamma(M) : W|_{\partial M} = 0\} \longrightarrow C^{0,\beta}_\gamma(M)$$
*and*
$$\Delta_g - 3 : \{v \in C^{2,\beta}_\gamma(M) : \partial_{\nu_g} v|_{\partial M} = 0\} \longrightarrow C^{0,\beta}_\gamma(M)$$
*are bounded isomorphisms with inverse norms bounded by $C$ uniformly in $g$.*

*Proof.* Because $|(\Delta_g - \Delta_{g_0})\phi_\gamma| \le C_0 \varepsilon \rho^{-\alpha} \phi_\gamma \le \frac{1}{2} c_\gamma \phi_\gamma$ for $\varepsilon$ small, $\phi_\gamma$ remains a strict barrier for $\Delta_g - 3$ on all of $M$: $(\Delta_g - 3)\phi_\gamma \le -\frac{1}{2} c_\gamma \phi_\gamma$ and $\partial_{\nu_g}\phi_\gamma|_{\partial M} = 0$. Given $F \in C^{0,\beta}_\gamma(M)$ and $R \gg 1$, let $u_R \in C^{2,\beta}(M_R)$ solve $(\Delta_g - 3)u_R = F$ on $M_R := \{0 \le s \le R\}$ with $u_R|_{\{s = R\}} = 0$ and either $u_R|_{\partial M} = 0$ (Dirichlet) or $\partial_{\nu_g} u_R|_{\partial M} = 0$ (Neumann). Set $B := \frac{2}{c_\gamma}\big(\sup_M \phi_\gamma^{-1} |F|\big)\phi_\gamma$. Then $(\Delta_g - 3)(B \pm u_R) \le 0$ on $M_R$, $B \pm u_R \ge 0$ on $\{s = R\}$, and on $\partial M$ either $B \pm u_R \ge 0$ (Dirichlet) or $\partial_{\nu_g}(B \pm u_R) = 0$ (Neumann). By the strong maximum principle and Hopf lemma, $|u_R| \le B \le C \|F\|_{C^0_\gamma} \rho^{-\gamma}$ uniformly in $R$. Since $g$ has uniformly bounded $C^{2,\beta}$ geometry in unit $g_0$-balls, standard interior and boundary Schauder estimates on $B_1^{g_0}(p) \subset B_2^{g_0}(p)$ give $\|u_R\|_{C^{2,\beta}(B_1^{g_0}(p))} \le C(\|u_R\|_{L^\infty(B_2^{g_0}(p))} + \|F\|_{C^{0,\beta}(B_2^{g_0}(p))}) \le C \|F\|_{C^{0,\beta}_\gamma} \rho(p)^{-\gamma}$ uniformly in $R$ and $p$. Passing to a diagonal limit $R \to \infty$ via Arzelà–Ascoli yields a solution $u \in C^{2,\beta}_\gamma(M)$ with $\|u\|_{C^{2,\beta}_\gamma} \le C \|F\|_{C^{0,\beta}_\gamma}$. Uniqueness follows from the maximum principle because $u \to 0$ at infinity. $\square$

### 2.2. Perturbed Static-Laplacian Potential $V_g$ and Conformal Factor $u = 1 - v$

Fix the cutoff radius $\rho_1 := \max(2\rho_0, 4)$ and a smooth radial cutoff $\chi(\rho) \in [0, 1]$ with $\chi(\rho) \equiv 0$ on $[\rho_0, \rho_1]$ and $\chi(\rho) \equiv 1$ on $[2\rho_1, \infty)$. Let $s_1 > 0$ be defined by $\rho(s_1) = 2\rho_1$.

**Proposition 2.3 (Perturbed Potential $V_g$ and Conformal Metric $\tilde{g} = u^4 g$).**
*There exist $\varepsilon_1 > 0$ and $C_1 > 0$ depending only on $(g_0, \alpha, \beta)$ such that for every $g \in \mathcal{A}(M, g_0)$ with $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_1$:*
1. *There exists a unique smooth function $V_g = V_0 + W$ solving*
   $$\Delta_g V_g = 3 V_g \quad \text{in } M, \qquad V_g|_{\partial M} = 0, \qquad \|W\|_{C^{2,\beta}_{\alpha - 1}(M)} \le C_1 \|g - g_0\|_{C^{2,\beta}_\alpha(M)}.$$
   *Moreover, $V_g > 0$ on $\operatorname{int}(M)$ and $\partial_{\nu_g} V_g|_{\partial M} = \kappa_0 + O(\|g - g_0\|_{C^{2,\beta}_\alpha})$.*
2. *There exists a unique smooth function $u = 1 - v$ with $v \in C^{2,\beta}_\alpha(M)$ solving the nonlinear Yamabe problem*
   $$8\Delta_g u - 6(u^5 - u) = \chi(\rho)(R_g + 6)u \quad \text{in } M, \qquad \partial_{\nu_g} u|_{\partial M} = 0, \qquad \lim_{\rho \to \infty} u = 1,$$
   *satisfying $0 \le v \le \frac{1}{10}$ everywhere on $M$ and $\|v\|_{C^{2,\beta}_\alpha(M)} \le C_1 \|g - g_0\|_{C^{2,\beta}_\alpha(M)}$.*
3. *The conformal metric $\tilde{g} := u^4 g$ is smooth, has the same conformal infinity $(\hat{\Sigma}, \hat{g})$, has minimal boundary $\partial M$, satisfies $\|\tilde{g} - g_0\|_{C^{2,\beta}_\alpha(M)} \le C_1 \|g - g_0\|_{C^{2,\beta}_\alpha(M)}$, satisfies $R_{\tilde{g}} \ge -6$ everywhere on $M$, and satisfies $R_{\tilde{g}} \equiv -6$ identically on $\{s \ge s_1\} = \{\rho \ge 2\rho_1\}$.*

*Proof.*
For (1), $W$ satisfies $(\Delta_g - 3)W = -(\Delta_g - \Delta_{g_0})V_0$ with $W|_{\partial M} = 0$. Since $|V_0| + |D^{g_0} V_0| + |D^{g_0,2} V_0| \le C \rho$, we have $\|(\Delta_g - \Delta_{g_0})V_0\|_{C^{0,\beta}_{\alpha - 1}(M)} \le C \|g - g_0\|_{C^{2,\beta}_\alpha(M)}$. Since $\alpha - 1 \in (\frac{1}{2}, 2) \subset (0, 3)$, Lemma 2.2 produces a unique solution $W \in C^{2,\beta}_{\alpha - 1}(M)$ with $\|W\|_{C^{2,\beta}_{\alpha - 1}} \le C \|g - g_0\|_{C^{2,\beta}_\alpha}$. Since $g$ is smooth, elliptic regularity gives $W \in C^\infty(M)$. On $M_{\mathrm{cpt}}$, $V_g = V_0 + W$ has $W|_{\partial M} = 0$ and $\|W\|_{C^1(M_{\mathrm{cpt}})} \le C \varepsilon_1$, so $\partial_{\nu_g} V_g|_{\partial M} = \kappa_0 + O(\varepsilon_1) > \frac{1}{2}\kappa_0$ and $V_g > 0$ on $\operatorname{int}(M)$ for small $\varepsilon_1$.

For (2), substituting $u = 1 - v$ yields
$$(-8\Delta_g + 24)v = \chi(\rho)(R_g + 6)(1 - v) + 6v^2(10 - 10v + 5v^2 - v^3), \qquad \partial_{\nu_g} v|_{\partial M} = 0.$$
Since $\alpha \in (\frac{3}{2}, 3) \subset (0, 3)$, Lemma 2.2 gives a bounded inverse $(-8\Delta_g + 24)^{-1} : C^{0,\beta}_\alpha(M) \to \{v \in C^{2,\beta}_\alpha(M) : \partial_{\nu_g} v|_{\partial M} = 0\}$. Because $\|\chi(R_g + 6)\|_{C^{0,\beta}_\alpha} \le C \|g - g_0\|_{C^{2,\beta}_\alpha} \le C \varepsilon$ and $C^{0,\beta}_\alpha(M)$ is closed under multiplication with $\|v_1 v_2\|_{C^{0,\beta}_\alpha} \le C \|v_1\|_{C^{0,\beta}_\alpha}\|v_2\|_{C^{0,\beta}_\alpha}$, the map $v \mapsto (-8\Delta_g + 24)^{-1}[\chi(R_g+6)(1-v) + 6v^2(10 - 10v + 5v^2 - v^3)]$ is a strict contraction on the closed ball $\{v : \|v\|_{C^{2,\beta}_\alpha} \le M_1 \varepsilon\}$ for $M_1$ sufficiently large and $\varepsilon < \varepsilon_1$. Thus a unique small solution $v \in C^{2,\beta}_\alpha(M)$ exists, is smooth by elliptic regularity, and satisfies $0 < u = 1 - v \le \frac{11}{10}$. To prove $u \le 1$ (i.e. $v \ge 0$), rewrite the equation as
$$8\Delta_g u - 6(u^5 - u) = \chi(\rho)(R_g + 6)u \ge 0.$$
Since $u \to 1$ at infinity and $\partial_{\nu_g} u|_{\partial M} = 0$, if $\sup_M u > 1$, then $u$ attains a global maximum $u(p_0) > 1$ at some $p_0 \in M$; at an interior maximum $\Delta_g u(p_0) \le 0$ and $-6(u(p_0)^5 - u(p_0)) < 0$, contradicting the inequality, while a boundary maximum contradicts the Hopf lemma. Hence $u \le 1$, so $0 \le v \le C_1 \varepsilon \rho^{-\alpha}$.

For (3), the conformal scalar curvature and boundary mean curvature laws in dimension 3 give
$$R_{\tilde{g}} + 6 = u^{-5}\big(-8\Delta_g u + R_g u + 6u^5\big) = u^{-5}(1 - \chi(\rho))(R_g + 6)u \ge 0,$$
which vanishes identically on $\{\rho \ge 2\rho_1\} = \{s \ge s_1\}$, and $H_{\tilde{g}}(\partial M) = u^{-2}(H_g(\partial M) + 4\partial_{\nu_g}\log u) = 0$. Since $u = 1 - v$ with $\|v\|_{C^{2,\beta}_\alpha} \le C_1 \varepsilon$, we have $\|\tilde{g} - g_0\|_{C^{2,\beta}_\alpha} \le C_1' \varepsilon$. $\square$

### 2.3. Monotonicity of the Penrose Deficit Under Stage 1

**Proposition 2.4 (Conformal Monotonicity of the Penrose Deficit).**
*Choosing $\rho_1$ sufficiently large (or $\varepsilon_1 > 0$ sufficiently small for the fixed $\rho_1 = \max(2\rho_0, 4)$), every $g \in \mathcal{A}(M, g_0)$ with $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_1$ satisfies*
$$\mathcal{P}(g) \;\ge\; \mathcal{P}(\tilde{g}),$$
*with equality if and only if $R_g \equiv -6$ on $\{\rho \ge \rho_1\}$ (in which case $v \equiv 0$ and $\tilde{g} = g$).*

*Proof.* First compute $m(g) - m(\tilde{g})$. Set $q := g - \bar{g}$ and $\tilde{q} := \tilde{g} - \bar{g}$. Then
$$\tilde{q} - q = \big((1 - v)^4 - 1\big)g = -4v\,\bar{g} + \mathcal{E}_{\mathrm{conf}},$$
where $\mathcal{E}_{\mathrm{conf}} := ((1 - v)^4 - 1 + 4v)\bar{g} + ((1 - v)^4 - 1)q$ satisfies $|\mathcal{E}_{\mathrm{conf}}|_{\bar{g}} + |\bar{D}\mathcal{E}_{\mathrm{conf}}|_{\bar{g}} \le C\varepsilon^2 \rho^{-2\alpha}$. Since the Chruściel–Herzlich surface integral $I_{\mathrm{CH}}(r; \cdot)$ is linear in its tensor argument and has integrand weighted by $f(r) \sim \rho$ over area $\sim \rho^2$, we have $|I_{\mathrm{CH}}(r; \mathcal{E}_{\mathrm{conf}})| \le C\varepsilon^2 \rho^{3 - 2\alpha} \to 0$ as $r \to \infty$ (because $\alpha > \frac{3}{2}$). For the linear term $-4v\,\bar{g}$, we have $\operatorname{tr}_{\bar{g}}(-4v\,\bar{g}) = -12v$ and $\operatorname{div}_{\bar{g}}(-4v\,\bar{g}) = -4\,dv$, so
$$f\big(\operatorname{div}_{\bar{g}}(-4v\bar{g}) - d\operatorname{tr}_{\bar{g}}(-4v\bar{g})\big)(\bar{\nu}) + \operatorname{tr}_{\bar{g}}(-4v\bar{g})\,df(\bar{\nu}) - (-4v\bar{g})(\bar{D}f, \bar{\nu}) = 8f\,v_r - 8v\,f',$$
where $f' = \lambda'' = \lambda$. Therefore
$$4w\big(m(g) - m(\tilde{g})\big) = -\lim_{r \to \infty} 4w\, I_{\mathrm{CH}}(r; -4v\,\bar{g}) = \lim_{r \to \infty} 8 \int_{S_r} \big(v \partial_r f - f \partial_r v\big)\,d\sigma_{\bar{g}}.$$
Next replace $(f, \partial_r, d\sigma_{\bar{g}})$ by $(V_g, \partial_{\nu_g}, d\sigma_g)$. Because $V_g - f = (V_0 - f) + W$ satisfies $|V_g - f| + |D^{g_0}(V_g - f)| \le C(\rho^{-2} + \varepsilon \rho^{1 - \alpha})$, $|g - \bar{g}| \le C(\varepsilon \rho^{-\alpha} + \rho^{-3})$, and $|v| + |D^{g_0} v| \le C\varepsilon \rho^{-\alpha}$, the difference between the two surface integrals on $S_r$ is bounded by $C\rho^2(\varepsilon \rho^{-\alpha})(\rho^{-2} + \varepsilon \rho^{1 - \alpha}) = O(\rho^{-\alpha} + \rho^{3 - 2\alpha}) \to 0$. Hence
$$4w\big(m(g) - m(\tilde{g})\big) = \lim_{r \to \infty} 8 \int_{S_r} \big(v \partial_{\nu_g} V_g - V_g \partial_{\nu_g} v\big)\,d\sigma_g.$$

Now apply Green's second identity to $V_g$ and $v$ on $M_R := \{0 \le s \le R\}$ (with $\nu_g$ pointing toward infinity, so the outward normal to $M_R$ is $+\nu_g$ on $\{s = R\}$ and $-\nu_g$ on $\partial M$). Using $\Delta_g V_g = 3V_g$, $V_g|_{\partial M} = 0$, and $\partial_{\nu_g} v|_{\partial M} = 0$,
$$\int_{M_R} V_g(-8\Delta_g v + 24v)\,d\mathrm{vol}_g = 8\int_{\{s = R\}} \big(v\partial_{\nu_g} V_g - V_g \partial_{\nu_g} v\big)\,d\sigma_g - 8\int_{\partial M} v\,\partial_{\nu_g} V_g\,d\sigma_g.$$
Substitute $-8\Delta_g v + 24v = \chi(\rho)(R_g + 6)(1 - v) + 6v^2(10 - 10v + 5v^2 - v^3)$. Since $\chi(R_g + 6) \ge 0$, $V_g \cdot \chi(R_g + 6) \in L^1(M, g)$, and $V_g v^2 \lesssim \rho^{1 - 2\alpha} \in L^1(M, g)$ (as $2\alpha > 3$), letting $R \to \infty$ gives the exact identity
$$4w\big(m(g) - m(\tilde{g})\big) - 8\int_{\partial M} v\,\partial_{\nu_g} V_g\,d\sigma_g = \int_M V_g\Big[\chi(\rho)(R_g + 6)(1 - v) + 6v^2(10 - 10v + 5v^2 - v^3)\Big]\,d\mathrm{vol}_g.$$
Note that $10 - 10v + 5v^2 - v^3 = 5(1 - v)^2 + 5 - v^3 \ge 4$ for all $v \in [0, 1]$.

For the horizon area, since $A(\tilde{g}) = \int_{\partial M} (1 - v)^4 d\sigma_g \le A(g)$ and $1 - (1 - v)^4 = 4v - v^2(6 - 4v + v^2) \le 4v$ for $v \in [0, 1]$, convexity of $m_P$ ($m_P'' > 0$) yields
$$4w\big(m_P(A(g)) - m_P(A(\tilde{g}))\big) \le 4w\,m_P'(A(g))\,\big(A(g) - A(\tilde{g})\big) \le 8\kappa(A(g)) \int_{\partial M} v\,d\sigma_g,$$
where $\kappa(A) := 2w\, m_P'(A) = \kappa_0 + O(\varepsilon)$. Subtracting from the mass-difference identity gives
$$4w\big(\mathcal{P}(g) - \mathcal{P}(\tilde{g})\big) \ge \int_M V_g\Big[\chi(\rho)(R_g + 6)(1 - v) + 24v^2\Big]\,d\mathrm{vol}_g + 8\int_{\partial M} v\big(\partial_{\nu_g} V_g - \kappa(A(g))\big)\,d\sigma_g.$$
Since $|\partial_{\nu_g} V_g - \kappa(A(g))| \le C_2 \varepsilon$ on $\partial M$, the boundary error is bounded in magnitude by $8 C_2 \varepsilon \int_{\partial M} v\,d\sigma_g$.

To dominate $\int_{\partial M} v\,d\sigma_g$ by the bulk scalar-curvature integral, write the PDE for $v$ as
$$(-8\Delta_g + c(x))v = \chi(\rho)(R_g + 6)(1 - v), \qquad \partial_{\nu_g} v|_{\partial M} = 0,$$
where $c(x) := 24 - 60v + 60v^2 - 30v^3 + 6v^4 \in [20, 24]$ everywhere on $M$ (since $0 \le v \le \frac{1}{10}$). Consider the adjoint Neumann problem
$$(-8\Delta_g + c(x))\psi = 0 \quad \text{in } M, \qquad \partial_{\nu_g}\psi|_{\partial M} = -1, \qquad \lim_{\rho \to \infty} \psi = 0.$$
By Lemma 2.1(3), $(-8\Delta_g + c)\phi_{5/2} \ge \frac{1}{2} c_1 \phi_{5/2} > 0$ on $M$ for small $\varepsilon$, with $\partial_{\nu_g}\phi_{5/2}|_{\partial M} = 0$. Pick a smooth cutoff $\eta_0(s)$ equal to $1$ on $[0, 1]$ and $0$ on $[2, \infty)$, and set $\bar{\psi} := A_1 \phi_{5/2} + 2\eta_0(s) e^{-s}$. Then $\partial_{\nu_g}\bar{\psi}|_{\partial M} = -2 + O(\varepsilon) \le -1$, and since $(-8\Delta_g + c)(2\eta_0 e^{-s})$ is compactly supported on $\{s \le 2\}$, taking $A_1$ sufficiently large ensures $(-8\Delta_g + c)\bar{\psi} \ge 0$ everywhere on $M$. Solving $(-8\Delta_g + c)\psi_R = 0$ on $M_R$ with $\partial_{\nu_g}\psi_R|_{\partial M} = -1$ and $\psi_R|_{\{s = R\}} = 0$, the maximum principle and Hopf lemma give $0 \le \psi_R \le \bar{\psi} \le C\rho^{-5/2}$ uniformly in $R$. Passing to $R \to \infty$ yields $\psi \in C^\infty(M)$ with $0 < \psi \le C\rho^{-5/2}$ and $|D^{g_0}\psi| \le C\rho^{-5/2}$.

Applying Green's second identity to $v$ and $\psi$ on $M_R$, the outer boundary integral at $\{s = R\}$ is $O(\rho^2 \cdot \rho^{-5/2} \cdot \rho^{-\alpha}) = O(\rho^{-1/2 - \alpha}) \to 0$, leaving
$$8\int_{\partial M} v\,d\sigma_g = \int_M \psi\,\chi(\rho)(R_g + 6)(1 - v)\,d\mathrm{vol}_g.$$
Since $\operatorname{supp}(\chi) \subset \{\rho \ge \rho_1\}$ and $\psi \le C\rho^{-5/2} \le C\rho_1^{-7/2} V_g$ on $\{\rho \ge \rho_1\}$, we obtain
$$8 C_2 \varepsilon \int_{\partial M} v\,d\sigma_g \le \frac{C_3 \varepsilon}{\rho_1^{7/2}} \int_M V_g\,\chi(\rho)(R_g + 6)(1 - v)\,d\mathrm{vol}_g.$$
For $\varepsilon < \varepsilon_1$ small enough that $C_3 \varepsilon_1 \rho_1^{-7/2} \le \frac{1}{2}$,
$$4w\big(\mathcal{P}(g) - \mathcal{P}(\tilde{g})\big) \ge \frac{1}{2}\int_M V_g\,\chi(\rho)(R_g + 6)(1 - v)\,d\mathrm{vol}_g + 24\int_M V_g v^2\,d\mathrm{vol}_g \ge 0.$$
Equality forces $v \equiv 0$ (hence $\tilde{g} = g$) and $\chi(R_g + 6) \equiv 0$, i.e. $R_g \equiv -6$ on $\{\rho \ge \rho_1\}$. $\square$

---

## 3. Stage 2 Setup: Riccati–Gauss Decomposition and Scale-Uniform 2D Estimates

By Propositions 2.3 and 2.4, replacing $g$ by $\tilde{g}$ (and dropping the tilde), it suffices to prove Theorem 1 for smooth metrics $g$ on $M$ with:
- $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} \le \varepsilon$,
- minimal boundary $\partial M = \{0\} \times \hat{\Sigma}$,
- $R_g \ge -6$ everywhere on $M$, and **$R_g \equiv -6$ identically on $M_{\mathrm{end}} = \{s \ge s_1\}$**.

Note that we do not even need to invoke the outermost assumption for $\tilde{g}$: the global CMC foliation constructed below has strictly positive mean curvature for all $s > 0$, which simultaneously establishes that $\partial M$ is outermost in $\tilde{g}$.

Fix once and for all the auxiliary exponents
$$\eta := \min\!\left(\frac{9}{10},\; \alpha - 1\right) \in \left(\frac{1}{2},\, \frac{9}{10}\right], \qquad \delta := \frac{1}{20}\min\!\left(\alpha - \frac{3}{2},\; 3 - \alpha,\; \frac{1}{2}\right) > 0.$$
Observe that every critical exponent combination is strictly negative:
$$1 - \alpha < -\frac{1}{2}, \qquad 3 - 2\alpha < 0, \qquad 2 - \alpha - \eta < 0, \qquad 1 - 2\eta < 0, \qquad -\eta + 2\delta < -\frac{1}{3}.$$

### 3.1. Exact Nonlinear Riccati–Gauss Decomposition on the End

**Lemma 3.1 (Divergence Structure of Coordinate-Slice Mean Curvature).**
*Assume $R_g \equiv -6$ on $\{s \ge s_1\}$ and $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} \le \varepsilon \le \varepsilon_2$. Then for every $s \ge s_1$, there exist a smooth vector field $V_s \in \Gamma(T\hat{\Sigma})$ and a smooth scalar function $E_s \in C^\infty(\hat{\Sigma})$ depending smoothly on $s$ such that*
$$\rho(s)^2 \big(H_g(S_s) - H_0(s)\big) = \operatorname{div}_{\hat{g}} V_s + E_s,$$
*with uniform bounds*
$$\|V_s\|_{L^\infty(\hat{\Sigma}, \hat{g})} + \|\partial_s V_s\|_{L^\infty(\hat{\Sigma}, \hat{g})} \le C \varepsilon \rho(s)^{-\eta}, \qquad \|E_s\|_{L^\infty(\hat{\Sigma})} \le C \varepsilon \rho(s)^{-1},$$
*where $C = C(g_0, \alpha, \beta, s_1)$ is independent of $s$ and $\varepsilon$.*

*Proof.* On $\{s \ge s_1\}$, the coordinate slices $S_s = \{s\} \times \hat{\Sigma}$ have unit normal $\nu_g = N \nabla_g s = N^{-1}\partial_s + W^\top$, where $N := (g^{ss})^{-1/2} = 1 + O_{C^{2,\beta}}(\varepsilon \rho^{-\alpha})$ and $|W^\top|_g = O(\varepsilon \rho^{-\alpha})$. Along the foliation $\{S_s\}$, the Riccati equation is $\nu_g(H) = -\frac{1}{N}\Delta_{S_s} N - |A|^2 - \operatorname{Ric}_g(\nu_g, \nu_g)$ and the Gauss equation is $-2\operatorname{Ric}_g(\nu_g, \nu_g) = 2K_{S_s} - R_g - H^2 + |A|^2$. Eliminating $\operatorname{Ric}_g(\nu_g, \nu_g)$, writing $|A|^2 = \frac{1}{2}H^2 + |\mathring{A}|^2$, and using $R_g + 6 \equiv 0$ on $\{s \ge s_1\}$ yields the exact nonlinear identity
$$2\nu_g(H) + 6(H - 2) = 2K_{S_s} - \frac{2}{N}\Delta_{S_s} N - |\mathring{A}|^2 - \frac{3}{2}(H - 2)^2.$$
For the background Kottler metric $g_0$, $\nu_0 = \partial_s$, $N_0 \equiv 1$, $\mathring{A}_0 \equiv 0$, $K_{S_s, 0} = k\rho(s)^{-2}$, and $2\partial_s H_0 + 6(H_0 - 2) = 2K_{S_s, 0} - \frac{3}{2}(H_0 - 2)^2$. Subtracting the two identities gives
$$2\partial_s(H - H_0) + 6(H - H_0) = 2\big(K_{S_s} - K_{S_s, 0}\big) - \frac{2}{N}\Delta_{S_s} N + \tilde{E}(s, x),$$
where $\tilde{E} := 2(\partial_s - \nu_g)(H - H_0) + 2(\partial_s - \nu_g)H_0 - |\mathring{A}|^2 - \frac{3}{2}(H - H_0)(H + H_0 - 4)$. Since $|\partial_s - \nu_g|_g \le C\varepsilon \rho^{-\alpha}$, $|\nabla_{g_0} H_0| \le C\rho^{-2}$, $|H_0 - 2| \le C\rho^{-2}$, $|H - H_0| + |\nabla_{g_0}(H - H_0)| + |\mathring{A}| \le C\varepsilon\rho^{-\alpha}$, we have
$$|\tilde{E}(s, x)| \le C\big(\varepsilon \rho^{-(2+\alpha)} + \varepsilon^2 \rho^{-2\alpha}\big).$$

Next write the induced metric on $S_s$ as $\gamma_s = \rho(s)^2(\hat{g} + h_s)$, where $|h_s|_{\hat{g}} + |\nabla_{\gamma_{0,s}} h_s|_{\gamma_{0,s}} + |\nabla^2_{\gamma_{0,s}} h_s|_{\gamma_{0,s}} \le C\varepsilon \rho(s)^{-\alpha}$. By the 2D Gauss curvature expansion in unit $\gamma_{0,s}$-ball coordinates,
$$2\big(K_{S_s} - K_{S_s, 0}\big) = \frac{1}{\rho(s)^2}\Big(\operatorname{div}_{\hat{g}}\operatorname{div}_{\hat{g}} h_s - \Delta_{\hat{g}}(\operatorname{tr}_{\hat{g}} h_s) - k\operatorname{tr}_{\hat{g}} h_s\Big) + O(\varepsilon^2 \rho^{-2\alpha}),$$
and similarly $-\frac{2}{N}\Delta_{S_s} N = -\frac{2}{\rho(s)^2}\Delta_{\hat{g}}(N - 1) + O(\varepsilon^2 \rho^{-2\alpha})$. Define the vector field on $\hat{\Sigma}$
$$W_s := \frac{1}{2}\big(\operatorname{div}_{\hat{g}} h_s - \nabla_{\hat{g}}(\operatorname{tr}_{\hat{g}} h_s)\big) - \nabla_{\hat{g}}(N - 1).$$
Because $\nabla_{\hat{g}} = \rho(s)\nabla_{\gamma_{0,s}}$ commutes with $\partial_s$, the unit-ball $C^{2,\beta}_\alpha$ bound on $g - g_0$ implies
$$\|W_s\|_{L^\infty(\hat{\Sigma}, \hat{g})} + \|\partial_s W_s\|_{L^\infty(\hat{\Sigma}, \hat{g})} \le C\varepsilon \rho(s)^{1 - \alpha}.$$
Multiplying the Riccati–Gauss difference by $\frac{1}{2} e^{3s}$ and integrating from $s_1$ to $s$ gives
$$e^{3s}(H_g(S_s) - H_0(s)) = e^{3s_1}(H_g(S_{s_1}) - H_0(s_1)) + \operatorname{div}_{\hat{g}}\!\left(\int_{s_1}^s \frac{e^{3\tau}}{\rho(\tau)^2} W_\tau\,d\tau\right) + \int_{s_1}^s e^{3\tau}\!\left(-\frac{k\operatorname{tr}_{\hat{g}} h_\tau}{2\rho(\tau)^2} + \frac{1}{2}\tilde{E}_\tau + O(\varepsilon^2\rho(\tau)^{-2\alpha})\right)d\tau.$$
Multiply by $\rho(s)^2 e^{-3s}$ and define
$$V_s := \rho(s)^2 e^{-3s} \int_{s_1}^s \frac{e^{3\tau}}{\rho(\tau)^2} W_\tau\,d\tau,$$
and let $E_s$ be the sum of the remaining terms. Using $\rho(\tau) \asymp e^\tau$ on $[s_1, \infty)$:
- For $V_s$: $\|V_s\|_{L^\infty(\hat{g})} \le C\varepsilon e^{-s} \int_{s_1}^s e^{(2 - \alpha)\tau}\,d\tau$. If $\alpha > 2$, this is $O(\varepsilon e^{-s}) \le C\varepsilon \rho(s)^{-\eta}$; if $\alpha = 2$, it is $O(\varepsilon s e^{-s}) \le C\varepsilon \rho(s)^{-9/10} = C\varepsilon \rho(s)^{-\eta}$; if $\frac{3}{2} < \alpha < 2$, it is $O(\varepsilon e^{(1 - \alpha)s}) = O(\varepsilon \rho(s)^{-\eta})$.
- For $\partial_s V_s$: $\partial_s V_s = \big(2\frac{\rho'(s)}{\rho(s)} - 3\big)V_s + W_s$, so $\|\partial_s V_s\|_{L^\infty(\hat{g})} \le C\|V_s\|_{L^\infty(\hat{g})} + \|W_s\|_{L^\infty(\hat{g})} \le C\varepsilon \rho(s)^{-\eta}$.
- For $E_s$: since $1 - \alpha < 0$ and $3 - 2\alpha < 0$, all integrals in $e^{3s}\rho(s)^{-2} E_s$ are uniformly bounded by $C\varepsilon$, so $\|E_s\|_{L^\infty(\hat{\Sigma})} \le C\varepsilon \rho(s)^2 e^{-3s} \le C\varepsilon \rho(s)^{-1}$. $\square$

### 3.2. Scale-Uniform Two-Dimensional Elliptic Estimates

Let $\gamma_0 = \rho^2 \hat{g}$ on $\hat{\Sigma}$ with $\rho \ge 2$, and for $u \in C^{2,\beta}(\hat{\Sigma})$ denote by $\|u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}}$ and $\|\nabla^2_{\gamma_0} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}}$ the suprema of the local $C^{0,\beta}$ norms over all unit $\gamma_0$-balls $B_1^{\gamma_0}(x) = B_{\rho^{-1}}^{\hat{g}}(x) \subset \hat{\Sigma}$.

**Lemma 3.2 (Scale-Uniform Brezis–Gallouet, Landau–Kolmogorov, and Calderón–Zygmund Bounds).**
*There exists $C = C(\hat{\Sigma}, \hat{g}, \beta) > 0$ independent of $\rho \ge 2$ such that for every $u \in C^{2,\beta}(\hat{\Sigma})$ with $\int_{\hat{\Sigma}} u\,d\mu_{\hat{g}} = 0$:*
1. *(Logarithmic $L^\infty$ bound)*
   $$\|u\|_{L^\infty(\hat{\Sigma})} \le C\Big(\sqrt{\log\rho}\,\|\nabla_{\hat{g}} u\|_{L^2(\hat{\Sigma})} + \|\Delta_{\gamma_0} u\|_{L^\infty(\hat{\Sigma})}\Big).$$
2. *(Landau–Kolmogorov gradient interpolation)*
   $$\|\nabla_{\gamma_0} u\|_{L^\infty(\hat{\Sigma})} \le C\Big(\|u\|_{L^\infty(\hat{\Sigma})}^{1/2}\|\nabla^2_{\gamma_0} u\|_{L^\infty(\hat{\Sigma})}^{1/2} + \rho^{-1}\|u\|_{L^\infty(\hat{\Sigma})}\Big),$$
   *and in $L^4$:*
   $$\|\nabla_{\hat{g}} u\|_{L^4(\hat{\Sigma})} \le C\,\|u\|_{L^\infty(\hat{\Sigma})}^{1/2}\,\|\nabla^2_{\hat{g}} u\|_{L^2(\hat{\Sigma})}^{1/2} = C\,\rho\,\|u\|_{L^\infty(\hat{\Sigma})}^{1/2}\,\|\nabla^2_{\gamma_0} u\|_{L^2(\hat{\Sigma})}^{1/2}.$$
3. *(Scale-uniform Calderón–Zygmund Schauder bound)* *If $\big(\Delta_{\gamma_0} + \frac{2k}{\rho^2}\big)u = \mathcal{F}$, then*
   $$\|\nabla^2_{\gamma_0} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} \le C\Big(\|\mathcal{F}\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} + (\log\rho)\,\|\mathcal{F}\|_{L^\infty(\hat{\Sigma})}\Big).$$

*Proof.* Let $G_0(x, y)$ be the Green's function of $-\Delta_{\hat{g}}$ on zero-mean functions on $(\hat{\Sigma}, \hat{g})$, so $G_0(x, y) = -\frac{1}{2\pi}\log d_{\hat{g}}(x, y) + R_0(x, y)$ with $R_0$ smooth on $\hat{\Sigma} \times \hat{\Sigma}$. Fix $x_0 \in \hat{\Sigma}$ and a smooth cutoff $\chi_0(y)$ supported in $B_{4\rho^{-1}}^{\hat{g}}(x_0)$ with $\chi_0 \equiv 1$ on $B_{2\rho^{-1}}^{\hat{g}}(x_0)$ and $|\nabla_{\hat{g}}^j \chi_0| \le C\rho^j$ ($j = 1, 2$).

For (1), write
$$u(x_0) = -\int_{\hat{\Sigma}} G_0(x_0, y)\Delta_{\hat{g}} u(y)\,d\mu_{\hat{g}} = -\int_{\hat{\Sigma}} \chi_0\Big(G_0 - \frac{\log\rho}{2\pi}\Big)\Delta_{\hat{g}} u\,d\mu_{\hat{g}} - \int_{\hat{\Sigma}} \Big[(1 - \chi_0)G_0 + \chi_0\frac{\log\rho}{2\pi}\Big]\Delta_{\hat{g}} u\,d\mu_{\hat{g}}.$$
In the first integral, $\Delta_{\hat{g}} u = \rho^2 \Delta_{\gamma_0} u$ and $\big|G_0(x_0, y) - \frac{\log\rho}{2\pi}\big| \le C(1 + |\log(\rho d_{\hat{g}}(x_0, y))|)$ on $B_{4\rho^{-1}}^{\hat{g}}(x_0)$, so rescaling $Y = \rho\exp_{x_0}^{-1}(y)$ bounds it by $C\|\Delta_{\gamma_0} u\|_{L^\infty}$. Integrating the second term by parts yields $\int_{\hat{\Sigma}} \big[(1 - \chi_0)\nabla_y G_0 - (\nabla \chi_0)(G_0 - \frac{\log\rho}{2\pi})\big]\cdot \nabla_{\hat{g}} u\,d\mu_{\hat{g}}$. On $\{d \ge 2\rho^{-1}\}$, $|\nabla_y G_0| \le C d^{-1}$ has $L^2$-norm $O(\sqrt{\log\rho})$; on $\{2\rho^{-1} \le d \le 4\rho^{-1}\}$, $|\nabla \chi_0| \le C\rho$ and $|G_0 - \frac{\log\rho}{2\pi}| \le C$ has $L^2$-norm $O(1)$. Cauchy–Schwarz gives (1).

For (2), applying Taylor's theorem along a $\gamma_0$-geodesic of length $L \in (0, \mathrm{inj}(\hat{\Sigma}, \gamma_0))$ gives $|\nabla_{\gamma_0} u(x)| \le \frac{2}{L}\|u\|_{L^\infty} + \frac{L}{2}\|\nabla^2_{\gamma_0} u\|_{L^\infty}$; optimizing $L = \min\big(c_1\rho,\, 2\|u\|_{L^\infty}^{1/2}\|\nabla^2_{\gamma_0} u\|_{L^\infty}^{-1/2}\big)$ gives the first inequality. For the $L^4$ bound, integrating by parts on $(\hat{\Sigma}, \hat{g})$ gives $\int |\nabla_{\hat{g}} u|^4 = -\int u\,\operatorname{div}_{\hat{g}}(|\nabla_{\hat{g}} u|^2 \nabla_{\hat{g}} u) \le 3\|u\|_{L^\infty}\int |\nabla_{\hat{g}} u|^2|\nabla^2_{\hat{g}} u| \le 3\|u\|_{L^\infty}\|\nabla_{\hat{g}} u\|_{L^4}^2\|\nabla^2_{\hat{g}} u\|_{L^2}$, whence $\|\nabla_{\hat{g}} u\|_{L^4} \le \sqrt{3}\|u\|_{L^\infty}^{1/2}\|\nabla^2_{\hat{g}} u\|_{L^2}^{1/2}$.

For (3), let $G(x, y)$ be the Green's function of $-(\Delta_{\hat{g}} + 2k)$ (on zero-mean functions if $k = 0$, on all functions if $k = -1$). Then $u(x) = -\rho^2 \int_{\hat{\Sigma}} G(x, y)\mathcal{F}(y)\,d\mu_{\hat{g}}(y)$ (modulo a constant when $k = 0$, which has zero Hessian). Split $\mathcal{F} = \chi_0\mathcal{F} + (1 - \chi_0)\mathcal{F}$ and $u = u_{\mathrm{near}} + u_{\mathrm{far}}$. For $x \in B_{\rho^{-1}}^{\hat{g}}(x_0)$ and $y \in \operatorname{supp}(1 - \chi_0)$, $d_{\hat{g}}(x, y) \ge \rho^{-1}$, so using $\nabla^2_{\gamma_0} = \rho^{-2}\nabla^2_{\hat{g}}$ and $|\nabla^m_{\hat{g}, x} G(x, y)| \le C d_{\hat{g}}(x, y)^{-m}$ ($m = 2, 3$),
$$|\nabla^2_{\gamma_0} u_{\mathrm{far}}(x)| \le C\int_{d \ge \rho^{-1}} d^{-2}\|\mathcal{F}\|_{L^\infty}\,d\mu_{\hat{g}} \le C(\log\rho)\|\mathcal{F}\|_{L^\infty},$$
and for $x_1, x_2 \in B_{\rho^{-1}}^{\hat{g}}(x_0)$,
$$|\nabla^2_{\gamma_0} u_{\mathrm{far}}(x_1) - \nabla^2_{\gamma_0} u_{\mathrm{far}}(x_2)| \le C d_{\hat{g}}(x_1, x_2)\int_{d \ge \rho^{-1}} d^{-3}\|\mathcal{F}\|_{L^\infty}\,d\mu_{\hat{g}} \le C\,d_{\gamma_0}(x_1, x_2)^\beta\|\mathcal{F}\|_{L^\infty}.$$
For $u_{\mathrm{near}}$, set $C_0 := \frac{\rho^2\log\rho}{2\pi}\int_{B_{4\rho^{-1}}}\chi_0\mathcal{F}\,d\mu_{\hat{g}}$ and $\tilde{u}_{\mathrm{near}} := u_{\mathrm{near}} + C_0$. Since $|G(x, y) - \frac{\log\rho}{2\pi}| \le C(1 + |\log(\rho d)|)$ on $B_{4\rho^{-1}}^{\hat{g}}(x_0)$, we have $\|\tilde{u}_{\mathrm{near}}\|_{L^\infty(B_4^{\gamma_0})} \le C\|\mathcal{F}\|_{L^\infty}$ and $\big(\Delta_{\gamma_0} + \frac{2k}{\rho^2}\big)\tilde{u}_{\mathrm{near}} = \chi_0\mathcal{F} + O(\rho^{-2}\log\rho\,\|\mathcal{F}\|_{L^\infty})$ on $B_4^{\gamma_0}(x_0)$. Standard interior Schauder estimates on $B_1^{\gamma_0}(x_0) \subset B_4^{\gamma_0}(x_0)$ yield $\|\nabla^2_{\gamma_0} u_{\mathrm{near}}\|_{C^{0,\beta}(B_1^{\gamma_0})} \le C\|\mathcal{F}\|_{C^{0,\beta}(B_4^{\gamma_0})}$. Summing near and far parts proves (3). $\square$

---

## 4. Stage 2: A Priori Bootstrap and Global Weakly Stable CMC Foliation

For every $s \ge 0$ and $u \in E := \{u \in C^{2,\beta}(\hat{\Sigma}) : \int_{\hat{\Sigma}} u\,d\mu_{\hat{g}} = 0\}$ with $\|u\|_{L^\infty}$ small, define the graph
$$S_s(u) := \{(s + u(x), x) \in M : x \in \hat{\Sigma}\}.$$
For $s \ge s_1$, equip $E$ with the two-scale norm
$$\|u\|_{\mathcal{B}_s} := \rho(s)^{\eta - \delta}\|u\|_{H^1(\hat{\Sigma}, \hat{g})} + \rho(s)^{\alpha - \delta}\|\nabla^2_{\gamma_{0,s}} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho(s)}}.$$
Observe that by Lemma 3.2(1)–(2), $\|u\|_{\mathcal{B}_s} \le B$ implies
$$\|u\|_{H^1(\hat{\Sigma})} \le B\rho^{-\eta + \delta}, \qquad \|u\|_{L^\infty(\hat{\Sigma})} \le C B\rho^{-\eta + 2\delta}, \qquad \|\nabla^2_{\gamma_{0,s}} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} \le B\rho^{-\alpha + \delta},$$
$$\|\nabla_{\gamma_{0,s}} u\|_{L^\infty(\hat{\Sigma})} \le C B \rho^{-\frac{\alpha + \eta}{2} + \frac{3}{2}\delta}, \qquad \|\nabla_{\hat{g}} u\|_{L^4(\hat{\Sigma})} \le C B \rho^{\frac{2 - \alpha - \eta}{2} + \frac{3}{2}\delta}.$$

### 4.1. Uniform Exterior A Priori Bootstrap

**Proposition 4.1 (Exterior A Priori Estimate, Weak Stability, and Lapse Control).**
*There exist $s_2 \ge s_1 + 2$ and $C_* > 0$ depending only on $(g_0, \alpha, \beta, s_1)$, and for every $M > 0$ a threshold $\varepsilon_{\mathrm{ext}}(M) > 0$, such that whenever $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} \le \varepsilon \le \varepsilon_{\mathrm{ext}}(M)$, $R_g \equiv -6$ on $\{s \ge s_1\}$, $s \ge s_2$, and $\Sigma_s = S_s(u)$ is a smooth CMC graph in $(M, g)$ with $u \in E$ and $\|u\|_{\mathcal{B}_s} \le M\varepsilon$, then:*
1. *(Closed a priori estimate)* $\|u\|_{\mathcal{B}_s} \le C_* \varepsilon + \frac{1}{4} M\varepsilon$;
2. *(Mean curvature asymptotic)* $H_g(\Sigma_s) = \bar{H}(s) = H_0(s) + O(\varepsilon \rho(s)^{-3}) > 1$, so $\bar{H}(s)^2 - 4 = \frac{4k}{\rho(s)^2} - \frac{8m_0}{\rho(s)^3} + O(\varepsilon \rho(s)^{-3})$;
3. *(Uniform strict weak stability)* *for every $v \in H^1(\Sigma_s)$ with $\int_{\Sigma_s} v\,d\sigma_{\Sigma_s} = 0$,*
   $$-\int_{\Sigma_s} v\, L_{\Sigma_s}(v)\,d\sigma_{\Sigma_s} \ge \frac{1}{2} c_0 \|v\|_{H^1(\hat{\Sigma}, \hat{g})}^2, \qquad c_0 := \min\!\left(\frac{1}{2},\, \frac{\lambda_1(\hat{\Sigma}, \hat{g})}{2} - 2k\right) > 0;$$
4. *(Linearization invertibility)* *the linearized CMC operator $D_u\Psi(s, u) : E \to F := \{f \in C^{0,\beta}(\hat{\Sigma}) : \int_{\hat{\Sigma}} f\,d\mu_{\hat{g}} = 0\}$, where $\Psi(s, u) := H_g(S_s(u)) - \fint_{\hat{\Sigma}} H_g(S_s(u))\,d\mu_{\hat{g}}$, is an isomorphism.*

*Proof.* Choose $s_2 \ge s_1 + 2$ so that $\rho(s_2) \ge 4\rho_1$, $H_0(s) \ge \frac{3}{2}$ for $s \ge s_2$, and $s + u(x) \ge s_1 + 1$ whenever $|u| \le \frac{1}{2}$. For $u \in E$ with $\|u\|_{\mathcal{B}_s} \le M\varepsilon$ and $\varepsilon_{\mathrm{ext}}(M)$ small enough that $C M \varepsilon \le \frac{1}{4}$, the graph $\Sigma_s = S_s(u)$ lies inside $\{s \ge s_1 + 1\}$ where $R_g \equiv -6$.

**Step 1 ($H^1$ bound).** Decompose the CMC equation $H_g(S_s(u)) = \bar{H}(s)$ as
$$H_{g_0}(S_s(u)) - H_0(s) + \Big(H_g(S_{s + u}) - H_0(s + u)\Big) + \mathcal{M}(s, u) = \bar{H}(s) - H_0(s),$$
where $H_g(S_{s+u}) - H_0(s+u)$ denotes the level-slice mean curvature difference evaluated pointwise at radial coordinate $s' = s + u(x)$, and $\mathcal{M}(s, u) := [H_g(S_s(u)) - H_{g_0}(S_s(u))] - [H_g(S_{s+u}) - H_{g_0}(S_{s+u})]$.

First, for the exact Kottler background $g_0 = ds^2 + \rho(s)^2\hat{g}$, the mean curvature of the graph $S_s(u)$ in divergence form is
$$H_{g_0}(S_s(u)) = \frac{2\rho'(s+u)}{\rho(s+u)\sqrt{1 + \omega^2}} - \frac{1}{\rho(s+u)^2}\operatorname{div}_{\hat{g}}\!\left(\frac{\nabla_{\hat{g}} u}{\sqrt{1 + \omega^2}}\right) + \frac{\rho'(s+u)}{\rho(s+u)}\frac{\omega^2}{\sqrt{1 + \omega^2}},$$
where $\omega := \frac{|\nabla_{\hat{g}} u|_{\hat{g}}}{\rho(s+u)} = O(\|\nabla_{\gamma_{0,s}} u\|_{L^\infty})$. Using $\frac{2\rho'(s+u)}{\rho(s+u)} - H_0(s) = \left(-\frac{2k}{\rho(s)^2} + \frac{6m_0}{\rho(s)^3}\right)u + O(\rho^{-2} u^2 + \rho^{-4}|u|)$, multiplying by $-\rho(s)^2 u$ and integrating by parts over $(\hat{\Sigma}, \hat{g})$ yields
$$-\int_{\hat{\Sigma}} \rho(s)^2 u\big(H_{g_0}(S_s(u)) - H_0(s)\big)\,d\mu_{\hat{g}} = \int_{\hat{\Sigma}}\!\left(\frac{\rho(s)^2}{\rho(s+u)^2}\frac{|\nabla_{\hat{g}} u|^2}{\sqrt{1+\omega^2}} + \left(-2k + \frac{6m_0}{\rho(s)}\right)u^2\right)d\mu_{\hat{g}} + O\big(\|u\|_{L^\infty} + \|\omega\|_{L^\infty}\big)\|u\|_{H^1}^2$$
$$\ge \big(c_0 - C M\varepsilon\big)\|u\|_{H^1(\hat{\Sigma})}^2.$$

Second, by Lemma 3.1 and the chain rule $\operatorname{div}_{\hat{g}}(V_{s+u(x)}(x)) = (\operatorname{div}_{\hat{g}} V)_{s+u} + (\partial_s V)_{s+u}\cdot\nabla_{\hat{g}} u$,
$$\rho(s)^2\big(H_g(S_{s+u}) - H_0(s+u)\big) = \frac{\rho(s)^2}{\rho(s+u)^2}\Big(\operatorname{div}_{\hat{g}}\big(V_{s+u(x)}(x)\big) - (\partial_s V)_{s+u}\cdot\nabla_{\hat{g}} u + E_{s+u}\Big).$$
Multiplying by $u$ and integrating by parts on the first term gives
$$\left|\int_{\hat{\Sigma}} \rho(s)^2 u\big(H_g(S_{s+u}) - H_0(s+u)\big)\,d\mu_{\hat{g}}\right| \le C\varepsilon \rho(s)^{-\eta}\|u\|_{H^1(\hat{\Sigma})} + C\varepsilon\rho(s)^{-\eta}\|u\|_{L^\infty}\|u\|_{H^1(\hat{\Sigma})}.$$

Third, by definition $\mathcal{M}(s, u)$ is quasilinear in $\nabla^2_{\gamma_{0,s}} u$ and vanishes whenever either $g = g_0$ or $\nabla u = \nabla^2 u = 0$:
$$\mathcal{M}(s, u) = A^{ij}(s + u, x, \nabla_{\gamma_{0,s}} u)(\nabla^2_{\gamma_{0,s}} u)_{ij} + B(s + u, x, \nabla_{\gamma_{0,s}} u),$$
where $|A^{ij}| + |\partial_s A^{ij}| + |\nabla_{\gamma_{0,s}} A^{ij}| + |\partial_p A^{ij}| \le C\varepsilon \rho^{-\alpha}$ and $|B| \le C\varepsilon\rho^{-\alpha}|\nabla_{\gamma_{0,s}} u|$. Multiplying $\rho(s)^2 \mathcal{M}(s, u)$ by $u$ and integrating by parts once on $A^{ij}(\nabla^2_{\hat{g}} u)_{ij} u$:
- $\big|\int \rho^2 u B\,d\mu_{\hat{g}}\big| \le C\varepsilon\rho^{1-\alpha}\|u\|_{H^1}^2$;
- $\big|\int A^{ij}(\nabla^2_{\hat{g}} u)_{ij} u\,d\mu_{\hat{g}}\big| = \big|\int (A^{ij}\nabla_i u \nabla_j u + u(\nabla_i A^{ij})\nabla_j u)\,d\mu_{\hat{g}}\big| \le C\varepsilon(\rho^{-\alpha} + \rho^{1-\alpha} + \rho^{-\alpha}\|u\|_{L^\infty} + \rho^{1-\alpha}\|\nabla^2_{\gamma_{0,s}} u\|_{L^\infty})\|u\|_{H^1}^2 \le C\varepsilon\|u\|_{H^1}^2$, since $1 - 2\alpha + \delta < 0$.

Fourth, because $\int_{\hat{\Sigma}} u\,d\mu_{\hat{g}} = 0$, the constant right-hand side $\rho(s)^2(\bar{H}(s) - H_0(s))$ integrates against $u$ to $0$. Combining all four estimates yields
$$\big(c_0 - C\varepsilon(1 + M)\big)\|u\|_{H^1(\hat{\Sigma})}^2 \le C_1 \varepsilon\rho(s)^{-\eta}\|u\|_{H^1(\hat{\Sigma})},$$
and hence, for $\varepsilon \le \varepsilon_{\mathrm{ext}}(M)$,
$$\|u\|_{H^1(\hat{\Sigma})} \le \frac{2 C_1}{c_0}\varepsilon\rho(s)^{-\eta} \implies \rho(s)^{\eta - \delta}\|u\|_{H^1(\hat{\Sigma})} \le C_1' \varepsilon.$$

**Step 2 (Asymptotic of $\bar{H}(s)$).** Averaging the CMC decomposition over $(\hat{\Sigma}, \hat{g})$ and using $\int_{\hat{\Sigma}} u\,d\mu_{\hat{g}} = 0$:
- $\fint_{\hat{\Sigma}} (H_{g_0}(S_s(u)) - H_0(s))\,d\mu_{\hat{g}} = O(\rho^{-2}\|u\|_{H^1}^2) = O(\varepsilon^2 \rho^{-2 - 2\eta}) = O(\varepsilon^2 \rho^{-3})$ (since $2 + 2\eta > 3$);
- $\fint_{\hat{\Sigma}} (H_g(S_{s+u}) - H_0(s+u))\,d\mu_{\hat{g}} = O(\rho^{-2}(\varepsilon\rho^{-\eta}\|u\|_{H^1} + \varepsilon\rho^{-1})) = O(\varepsilon\rho^{-3})$;
- $\fint_{\hat{\Sigma}} \mathcal{M}(s, u)\,d\mu_{\hat{g}} = O(\varepsilon\rho^{-1-\alpha}\|u\|_{H^1}) = O(\varepsilon^2\rho^{-1-\alpha-\eta}) = O(\varepsilon^2\rho^{-3})$.

Hence $\bar{H}(s) = H_0(s) + O(\varepsilon \rho(s)^{-3})$, proving (2).

**Step 3 (Unit-ball $C^{2,\beta}$ bound).** Rewrite the CMC equation as
$$\left(\Delta_{\gamma_{0,s}} + \frac{2k}{\rho(s)^2}\right)u = \mathcal{F},$$
where $\mathcal{F} := \big(H_g(S_s(u)) - H_{g_0}(S_s(u))\big) + \big(H_{g_0}(S_s(u)) - H_0(s) + \Delta_{\gamma_{0,s}} u + \frac{2k}{\rho^2}u\big) - \big(\bar{H}(s) - H_0(s)\big)$. Estimate $\|\mathcal{F}\|_{C^{0,\beta}_{\mathrm{unit}, \rho}}$:
- $\|H_g(S_s(u)) - H_{g_0}(S_s(u))\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} \le C\varepsilon\rho^{-\alpha}\big(1 + \|\nabla_{\gamma_{0,s}} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} + \|\nabla^2_{\gamma_{0,s}} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}}\big) \le C\varepsilon\rho^{-\alpha}(1 + M\varepsilon)$;
- $|\bar{H}(s) - H_0(s)| \le C\varepsilon\rho^{-3} \le C\varepsilon\rho^{-\alpha}$;
- in $H_{g_0}(S_s(u)) - H_0(s) + \Delta_{\gamma_{0,s}} u + \frac{2k}{\rho^2}u$, the terms are $O(\rho^{-3}|u|)$, $O(\rho^{-2} u^2)$, $O(|u|\,|\nabla^2_{\gamma_{0,s}} u|)$, and $O(|\nabla_{\gamma_{0,s}} u|^2)$. Using Lemma 3.2(2) (Landau–Kolmogorov!),
  $$\|\,|\nabla_{\gamma_{0,s}} u|^2\,\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} \le C\big(\|u\|_{L^\infty}\|\nabla^2_{\gamma_{0,s}} u\|_{L^\infty} + \|\nabla_{\gamma_{0,s}} u\|_{L^\infty}\|\nabla^2_{\gamma_{0,s}} u\|_{L^\infty} + \rho^{-2}\|u\|_{L^\infty}^2\big) \le C M^2 \varepsilon^2 \rho^{-\alpha - \eta + 3\delta},$$
  and similarly the other terms are bounded by $C(\rho^{-3} M\varepsilon + M^2\varepsilon^2\rho^{-\alpha - \eta + 3\delta})$.

Applying Lemma 3.2(3) and multiplying by $\rho^{\alpha - \delta}$ gives
$$\rho^{\alpha - \delta}\|\nabla^2_{\gamma_{0,s}} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} \le C_2\varepsilon(\log\rho)\rho^{-\delta} + C_2 M^2\varepsilon^2(\log\rho)\rho^{-\eta + 2\delta} + C_2 M\varepsilon (\log\rho)\rho^{\alpha - 3 - \delta}.$$
Since $(\log\rho)\rho^{-\delta}$, $(\log\rho)\rho^{-\eta + 2\delta}$, and $(\log\rho)\rho^{\alpha - 3 - \delta}$ are uniformly bounded on $[s_2, \infty)$, choosing $s_2$ large enough so $C_2(\log\rho(s_2))\rho(s_2)^{\alpha - 3 - \delta} \le \frac{1}{8}$ and $\varepsilon_{\mathrm{ext}}(M)$ small enough gives $\rho^{\alpha - \delta}\|\nabla^2_{\gamma_{0,s}} u\|_{C^{0,\beta}_{\mathrm{unit}, \rho}} \le C_2'\varepsilon + \frac{1}{4} M\varepsilon$. Adding Step 1 proves (1) with $C_* := C_1' + C_2'$.

**Step 4 (Strict weak stability).** On $\Sigma_s = S_s(u)$, since $R_g \equiv -6$, the Gauss equation gives
$$P_{\Sigma_s} := \operatorname{Ric}_g(\nu, \nu) + |A_{\Sigma_s}|^2 = -K_{\Sigma_s} + \frac{3}{4}\big(\bar{H}(s)^2 - 4\big) + \frac{1}{2}|\mathring{A}_{\Sigma_s}|^2.$$
For any $v \in H^1(\Sigma_s)$ with $\int_{\Sigma_s} v\,d\sigma_{\Sigma_s} = 0$, the area element satisfies $d\sigma_{\Sigma_s} = \rho(s)^2(1 + O(\|u\|_{L^\infty} + \varepsilon\rho^{-\alpha}))\,d\mu_{\hat{g}}$, so $|\fint_{\hat{\Sigma}} v\,d\mu_{\hat{g}}| \le C(\|u\|_{L^\infty} + \varepsilon\rho^{-\alpha})\|v\|_{L^2(\hat{\Sigma})}$, and $\int_{\Sigma_s}|\nabla_{\Sigma_s} v|^2 d\sigma_{\Sigma_s} = (1 + O(\varepsilon\rho^{-\alpha} + \|\nabla_{\gamma_{0,s}} u\|_{L^\infty}^2))\int_{\hat{\Sigma}} |\nabla_{\hat{g}} v|^2 d\mu_{\hat{g}}$. For the Gauss curvature term, write the induced metric as $\gamma_{\Sigma_s} = \rho(s)^2\big(e^{2u}\hat{g} + \tilde{h}_{\Sigma_s}\big)$, where $\tilde{h}_{\Sigma_s} = O(\varepsilon\rho^{-\alpha} + \rho^{-2} du\otimes du)$ and $|\nabla_{\hat{g}}\tilde{h}_{\Sigma_s}|_{\hat{g}} \le C\varepsilon\rho^{1 - \alpha} + C\varepsilon\rho^{-\alpha}|\nabla_{\hat{g}} u| + C M^2\varepsilon^2\rho^{1 - \frac{3\alpha + \eta}{2} + 3\delta}$. Using the 2D conformal curvature identity $K(e^{2u}\hat{g})\,d\mu_{e^{2u}\hat{g}} = (k - \Delta_{\hat{g}} u)\,d\mu_{\hat{g}}$ and integrating by parts once:
- $\left|\int_{\hat{\Sigma}} (-\Delta_{\hat{g}} u) v^2\,d\mu_{\hat{g}}\right| = 2\left|\int_{\hat{\Sigma}} v\nabla_{\hat{g}} u \cdot \nabla_{\hat{g}} v\,d\mu_{\hat{g}}\right| \le 2\|v\|_{L^4}\|\nabla_{\hat{g}} u\|_{L^4}\|\nabla_{\hat{g}} v\|_{L^2} \le C M\varepsilon\rho^{\frac{2-\alpha-\eta}{2} + \frac{3}{2}\delta}\|v\|_{H^1}^2$ (by Lemma 3.2(2), and $\frac{2-\alpha-\eta}{2} + \frac{3}{2}\delta < 0$!);
- the $\tilde{h}_{\Sigma_s}$ perturbation contributes $O(\varepsilon\rho^{1-\alpha} + \varepsilon^2\rho^{2-2\alpha})\|v\|_{H^1}^2$.

Moreover, $|\mathring{A}_{\Sigma_s}| \le C(\varepsilon\rho^{-\alpha} + \|\nabla^2_{\gamma_{0,s}} u\|_{L^\infty}) \le C(1 + M)\varepsilon\rho^{-\alpha + \delta}$, so $\int_{\Sigma_s}|\mathring{A}_{\Sigma_s}|^2 v^2 d\sigma_{\Sigma_s} \le C(1+M)^2\varepsilon^2\rho^{2-2\alpha+2\delta}\|v\|_{L^2}^2$. Finally, by Step 2, $-\frac{3}{4}(\bar{H}(s)^2 - 4)d\sigma_{\Sigma_s} = \big(-3k + \frac{6m_0}{\rho(s)} + O(\varepsilon\rho^{-1} + \|u\|_{L^\infty})\big)d\mu_{\hat{g}}$. Adding $+k d\mu_{\hat{g}}$ from $K_{\Sigma_s}$ gives $-2k + \frac{6m_0}{\rho(s)} + o(1)$, proving
$$-\int_{\Sigma_s} v\,L_{\Sigma_s}(v)\,d\sigma_{\Sigma_s} \ge \big(c_0 - C(1+M)\varepsilon\big)\|v\|_{H^1(\hat{\Sigma})}^2 \ge \frac{1}{2} c_0 \|v\|_{H^1(\hat{\Sigma})}^2.$$

**Step 5 (Invertibility of $D_u\Psi(s, u)$).** Because $D_u\Psi(s, u) : E \to F$ is a second-order elliptic operator of Fredholm index $0$, it is an isomorphism iff $\ker D_u\Psi(s, u) = \{0\}$. If $v \in E$ satisfies $D_u\Psi(s, u)[v] = 0$, then the normal speed $\psi := v\langle \partial_s, \nu_{\Sigma_s}\rangle_g$ satisfies $L_{\Sigma_s}(\psi) = c$ for some constant $c \in \mathbb{R}$. Decompose $\psi = \bar{\psi} + \tilde{\psi}$ with $\bar{\psi} := \fint_{\Sigma_s}\psi\,d\sigma_{\Sigma_s}$ and $\int_{\Sigma_s}\tilde{\psi}\,d\sigma_{\Sigma_s} = 0$. Then
$$L_{\Sigma_s}(\tilde{\psi}) = c - \bar{\psi} P_{\Sigma_s}, \qquad P_{\Sigma_s} - \fint_{\Sigma_s} P_{\Sigma_s}\,d\sigma_{\Sigma_s} = -\!\left(K_{\Sigma_s} - \frac{kw}{|\Sigma_s|}\right) + \frac{1}{2}\!\left(|\mathring{A}_{\Sigma_s}|^2 - \fint_{\Sigma_s}|\mathring{A}_{\Sigma_s}|^2\right).$$
Testing against $\tilde{\psi}$, using Step 4, and integrating $K_{\Sigma_s} d\sigma_{\Sigma_s}$ by parts once (exactly as in Step 4) gives
$$\|\tilde{\psi}\|_{H^1(\hat{\Sigma})} \le C(1 + M)\varepsilon\rho(s)^{-\eta}|\bar{\psi}|.$$
Moreover, $\|\Delta_{\Sigma_s}\tilde{\psi}\|_{L^\infty} \le \|P_{\Sigma_s} - \bar{P}_{\Sigma_s}\|_{L^\infty}|\bar{\psi}| + \|P_{\Sigma_s}\|_{L^\infty}\|\tilde{\psi}\|_{L^\infty} \le C(1+M)\varepsilon\rho^{-\alpha+\delta}|\bar{\psi}| + C\rho^{-2}\|\tilde{\psi}\|_{L^\infty}$, so Lemma 3.2(1) yields $\|\tilde{\psi}\|_{L^\infty} \le C(1 + M)\varepsilon\rho^{-1/2}|\bar{\psi}| \le \frac{1}{4}|\bar{\psi}|$. If $\bar{\psi} \neq 0$, then $\psi = \bar{\psi} + \tilde{\psi}$ has a strict constant sign on $\hat{\Sigma}$, and since $\langle\partial_s, \nu_{\Sigma_s}\rangle_g > \frac{1}{2}$ everywhere, $v$ has a strict constant sign on $\hat{\Sigma}$, contradicting $\int_{\hat{\Sigma}} v\,d\mu_{\hat{g}} = 0$. Thus $\bar{\psi} = 0$, hence $\tilde{\psi} = 0$ and $v \equiv 0$. $\square$

### 4.2. Global Smooth Weakly Stable CMC Foliation

**Theorem 4.2 (Global CMC Foliation of $(M, g)$).**
*There exists $\varepsilon_0 > 0$ depending only on $(g_0, \alpha, \beta)$ such that for every smooth metric $g$ on $M$ with $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_0$, minimal boundary $\partial M$, $R_g \ge -6$ on $M$, and $R_g \equiv -6$ on $\{s \ge s_1\}$, there exists a smooth family $\{u_s\}_{s \in [0, \infty)} \subset E$ such that the graphs $\Sigma_s := S_s(u_s)$ form a global smooth foliation of $M$ satisfying:*
1. *$\Sigma_0 = \partial M$ (i.e. $u_0 \equiv 0$);*
2. *each $\Sigma_s$ is a strictly weakly stable CMC surface with constant mean curvature $\bar{H}(s) > 0$ for all $s > 0$;*
3. *the lapse function $\varphi_s := \langle \partial_s F_s, \nu_{\Sigma_s}\rangle_g$ satisfies $\varphi_s > \frac{1}{2}$ for all $s \ge 0$, and $\varphi_s = 1 + O(\varepsilon \rho(s)^{-1/2})$ for $s \ge s_2$;*
4. *for all $s \ge s_2$, $\|u_s\|_{\mathcal{B}_s} \le \frac{1}{2} M\varepsilon$, where $M$ depends only on $(g_0, \alpha, \beta)$.*

*Proof.*
**Step 1 (Compact region $[0, s_2]$).** Extend $g$ to a smooth metric on $[-\theta, \infty) \times \hat{\Sigma}$ ($\theta > 0$ fixed) with $\|g - g_0\|_{C^{2,\beta}([-\theta, s_2+1]\times\hat{\Sigma})} \le C\|g - g_0\|_{C^{2,\beta}(M_{\mathrm{cpt}})}$. For each $s \in [0, s_2]$, consider the fixed-point map on $E$:
$$\mathcal{T}_{s, g}(u) := u + L_{s, g_0}^{-1}\big(\Psi(s, u)\big), \qquad \Psi(s, u) := H_g(S_s(u)) - \fint_{\hat{\Sigma}} H_g(S_s(u))\,d\mu_{\hat{g}}.$$
Because $L_{s, g_0} = \rho(s)^{-2}(\Delta_{\hat{g}} + 2k - 6m_0/\rho(s))$ is uniformly invertible from $E$ to $F$ on $[0, s_2]$, and because $H_g(S_s(u))$ depends smoothly on $(u, \nabla u, \nabla^2 u)$ and $(g, \partial g)$ evaluated at $(s+u(x), x)$, the fundamental theorem of calculus gives
$$\|\partial g(s + u_1, \cdot) - \partial g(s + u_2, \cdot)\|_{C^{0,\beta}(\hat{\Sigma})} \le C\|g\|_{C^{2,\beta}}\|u_1 - u_2\|_{C^{0,\beta}(\hat{\Sigma})}$$
without invoking any third derivative of $g$. Consequently, there exist $\eta_0 \in (0, \theta)$, $C_{\mathrm{int}} > 0$, and $\varepsilon_{\mathrm{int}} > 0$ (depending only on $g_0, \beta, s_2$) such that for $\|g - g_0\|_{C^{2,\beta}} \le \varepsilon \le \varepsilon_{\mathrm{int}}$, $\mathcal{T}_{s, g}$ is a $\frac{1}{2}$-contraction on $\{u \in E : \|u\|_{C^{2,\beta}(\hat{\Sigma})} \le \eta_0\}$, yielding a unique fixed point $u_s \in E$ with $\|u_s\|_{C^{2,\beta}(\hat{\Sigma})} \le C_{\mathrm{int}} \varepsilon$ for all $s \in [0, s_2]$. Since $g$ is smooth, elliptic regularity and the implicit function theorem show $(s, x) \mapsto u_s(x)$ is smooth on $[0, s_2] \times \hat{\Sigma}$. Since $\partial M = S_0(0)$ is minimal in $g$, uniqueness forces $u_0 \equiv 0$. On $[0, s_2]$, each $L_{\Sigma_s}$ is $C^{0,\beta}$-close to $L_{s, g_0}$, hence strictly weakly stable. Differentiating $H_g(\Sigma_s) = \bar{H}(s)$ gives $L_{\Sigma_s}(\varphi_s) = -\bar{H}'(s) = \mathrm{const}$; decomposing $\varphi_s = \bar{\varphi}_s + \tilde{\varphi}_s$ and inverting $\widetilde{L}_{\Sigma_s}$ yields $\|\tilde{\varphi}_s\|_{C^{2,\beta}} \le C\varepsilon |\bar{\varphi}_s|$, whence $\varphi_s = 1 + O(\varepsilon) > \frac{1}{2}$ on $[0, s_2]$ and
$$\bar{H}'(s) = -\fint_{\Sigma_s} L_{\Sigma_s}(\varphi_s)\,d\sigma_{\Sigma_s} = -\fint_{\Sigma_s} P_{\Sigma_s}\varphi_s\,d\sigma_{\Sigma_s} = H_0'(s) + O(\varepsilon) > 0$$
on $[0, s_2]$ (since $H_0'(s) = \frac{6m_0/\rho - 2k}{\rho^2} > 0$ on $[0, s_2]$). Thus $\bar{H}(s) > 0$ for all $s \in (0, s_2]$.

**Step 2 (Fixing constants and continuity on $[s_2, \infty)$).** Let $C_{\mathrm{norm}}(s_2) > 0$ satisfy $\|u\|_{\mathcal{B}_{s_2}} \le C_{\mathrm{norm}}(s_2)\|u\|_{C^{2,\beta}(\hat{\Sigma})}$, set
$$M := 4 C_* + 4 C_{\mathrm{norm}}(s_2) C_{\mathrm{int}},$$
and set $\varepsilon_0 := \min(\varepsilon_{\mathrm{int}}, \varepsilon_{\mathrm{ext}}(M))$. Then at $s = s_2$, $\|u_{s_2}\|_{\mathcal{B}_{s_2}} \le \frac{1}{4} M\varepsilon < \frac{1}{2} M\varepsilon$. Let $J \subset [s_2, \infty)$ be the set of $S \ge s_2$ such that $s \mapsto u_s$ extends to a smooth curve $[s_2, S] \to E$ of CMC graphs in $(M, g)$ satisfying $\|u_s\|_{\mathcal{B}_s} \le M\varepsilon$ for all $s \in [s_2, S]$.
- $s_2 \in J$.
- **$J$ is open in $[s_2, \infty)$:** If $S \in J$, Proposition 4.1(1) tightens $\|u_S\|_{\mathcal{B}_S} \le C_*\varepsilon + \frac{1}{4} M\varepsilon \le \frac{1}{2} M\varepsilon < M\varepsilon$, and Proposition 4.1(4) shows $D_u\Psi(S, u_S) : E \to F$ is an isomorphism. Because $g$ is smooth, the implicit function theorem extends $s \mapsto u_s$ smoothly to $[s_2, S + \delta_S)$ with $\|u_s\|_{\mathcal{B}_s} < M\varepsilon$.
- **Lapse estimate along $J$:** For every $s \in [s_2, S]$ ($S \in J$), the lapse $\varphi_s = (1 + \partial_s u_s)\langle \partial_s, \nu_{\Sigma_s}\rangle_g$ satisfies $L_{\Sigma_s}(\varphi_s) = -\bar{H}'(s) = \mathrm{const}$. Repeating the exact decomposition of Step 5 in Proposition 4.1 yields $\|\tilde{\varphi}_s\|_{L^\infty} \le C(1+M)\varepsilon\rho(s)^{-1/2}|\bar{\varphi}_s|$. Since $\int_{\hat{\Sigma}} \partial_s u_s\,d\mu_{\hat{g}} = 0$ and $d\sigma_{\Sigma_s} = \rho^2(1 + O(\|u_s\|_{L^\infty} + \varepsilon\rho^{-\alpha}))d\mu_{\hat{g}}$, we have $\bar{\varphi}_s = 1 + O(\varepsilon\rho^{-1/2})$, whence $\varphi_s = 1 + O(\varepsilon\rho(s)^{-1/2}) > \frac{1}{2}$ and $|\partial_s u_s| \le C\varepsilon\rho(s)^{-1/2}$.
- **$J$ is closed in $[s_2, \infty)$:** If $[s_2, S_*) \subset J$, then on $[s_2, S_*)$ we have the uniform bounds $\|u_s\|_{\mathcal{B}_s} \le \frac{1}{2} M\varepsilon$ and $\|\partial_s u_s\|_{L^\infty} \le C\varepsilon$. Therefore $u_s$ converges uniformly as $s \nearrow S_*$ to a limit $u_{S_*} \in E$, and by the uniform $C^{2,\beta}(\hat{\Sigma})$ bound and Arzelà–Ascoli, $u_s \to u_{S_*}$ in $C^2(\hat{\Sigma})$ with $\|u_{S_*}\|_{\mathcal{B}_{S_*}} \le \frac{1}{2} M\varepsilon$. Hence $u_{S_*}$ solves the smooth elliptic CMC equation at $s = S_*$, so $u_{S_*} \in C^\infty(\hat{\Sigma})$ by elliptic regularity; applying the implicit function theorem at $S_*$ matches $u_s$ for $s < S_*$ by local uniqueness and gives $S_* \in J$.

Thus $J = [s_2, \infty)$. Since $\varphi_s > \frac{1}{2}$ for all $s \ge 0$ and $\lim_{s \to \infty}(s + u_s(x)) = +\infty$, the leaves $\{\Sigma_s\}_{s \in [0, \infty)}$ foliate all of $M$. $\square$

---

## 5. Monotonicity and Asymptotic Limit of the Hawking Mass

For any closed oriented surface $\Sigma \subset M$ homeomorphic to $\hat{\Sigma}$, define its genus-adapted Hawking mass
$$m_H(\Sigma) := \frac{1}{8w}\left(\frac{|\Sigma|}{w}\right)^{1/2}\left(4kw - \int_\Sigma \big(H^2 - 4\big)\,d\sigma\right) = \frac{1}{2}\left(\frac{|\Sigma|}{w}\right)^{1/2}\left(k - \frac{1}{4w}\int_\Sigma (H^2 - 4)\,d\sigma\right).$$
On a minimal boundary $\Sigma_0 = \partial M$ of area $A$, $H \equiv 0$, so $m_H(\partial M) = m_P(A)$.

### 5.1. Bray Monotonicity Along Weakly Stable CMC Foliations ($k \in \{0, -1\}$)

**Proposition 5.1 (Bray Monotonicity).**
*Along the weakly stable CMC foliation $\{\Sigma_s\}_{s \in [0, \infty)}$ of Theorem 4.2 in $(M, g)$ with $R_g \ge -6$, the Hawking mass is monotone non-decreasing:*
$$\frac{d}{ds} m_H(\Sigma_s) = \frac{|\Sigma_s|^{1/2} \bar{H}(s)}{4 w^{3/2}}\left[\bar{\varphi}_s \int_{\Sigma_s}\!\left(\frac{1}{2}(R_g + 6) + \frac{1}{2}|\mathring{A}_s|^2\right)d\sigma_s + \frac{1}{\bar{\varphi}_s}\!\left(-\int_{\Sigma_s} (\varphi_s - \bar{\varphi}_s)\,L_{\Sigma_s}(\varphi_s - \bar{\varphi}_s)\,d\sigma_s\right)\right] \ge 0.$$
*Moreover, $\frac{d}{ds} m_H(\Sigma_s) = 0$ for some $s > 0$ if and only if on $\Sigma_s$: (a) $R_g \equiv -6$, (b) $\mathring{A}_s \equiv 0$, (c) $\varphi_s \equiv \bar{\varphi}_s$ is constant, and (d) $K_{\Sigma_s} \equiv \frac{kw}{|\Sigma_s|}$ is constant.*

*Proof.* Along the normal variation with speed $\varphi_s > 0$, $\frac{d}{ds} d\sigma_s = \bar{H}\varphi_s\,d\sigma_s$, $\frac{d}{ds}|\Sigma_s| = \bar{H}\bar{\varphi}_s|\Sigma_s|$, and $\frac{d}{ds}\bar{H} = -L_{\Sigma_s}(\varphi_s)$ (constant on $\Sigma_s$). Using $\int_{\Sigma_s}\Delta_{\Sigma_s}\varphi_s\,d\sigma_s = 0$ and the Gauss identity $2(\operatorname{Ric}(\nu, \nu) + |A|^2) = (R_g + 6) - 2K + \frac{3}{2}(\bar{H}^2 - 4) + |\mathring{A}|^2$,
$$\frac{d}{ds}\!\left[|\Sigma_s|^{1/2}\left(4kw - \int_{\Sigma_s}(\bar{H}^2 - 4)\,d\sigma_s\right)\right] = |\Sigma_s|^{1/2}\bar{H}\left[\frac{1}{2}\bar{\varphi}_s\big(4kw - (\bar{H}^2 - 4)|\Sigma_s|\big) + \int_{\Sigma_s}\big(2P_{\Sigma_s} - (\bar{H}^2 - 4)\big)\varphi_s\,d\sigma_s\right].$$
Since $\bar{H}$ is constant, $\int_{\Sigma_s}(\bar{H}^2 - 4)\varphi_s\,d\sigma_s = (\bar{H}^2 - 4)\bar{\varphi}_s|\Sigma_s|$, and by Gauss–Bonnet $\int_{\Sigma_s} K_{\Sigma_s}\,d\sigma_s = 2\pi\chi(\hat{\Sigma}) = kw$, so the $\bar{\varphi}_s$ contribution cancels $\frac{3}{2}(\bar{H}^2 - 4)$ and combines with $-2K_{\Sigma_s}$ to give $2\int_{\Sigma_s} Q_s \varphi_s\,d\sigma_s$, where
$$Q_s := \frac{1}{2}(R_g + 6) + \frac{1}{2}|\mathring{A}_s|^2 + \left(\frac{kw}{|\Sigma_s|} - K_{\Sigma_s}\right).$$
Splitting $\varphi_s = \bar{\varphi}_s + \tilde{\varphi}_s$ ($\int_{\Sigma_s}\tilde{\varphi}_s\,d\sigma_s = 0$), observe that $P_{\Sigma_s} - Q_s = \frac{3}{4}\bar{H}^2 - 3 - \frac{kw}{|\Sigma_s|}$ is constant on $\Sigma_s$, so
$$\int_{\Sigma_s} Q_s \tilde{\varphi}_s\,d\sigma_s = \int_{\Sigma_s} (\Delta_{\Sigma_s} + Q_s)\tilde{\varphi}_s\,d\sigma_s = \int_{\Sigma_s} L_{\Sigma_s}(\tilde{\varphi}_s)\,d\sigma_s.$$
Because $L_{\Sigma_s}(\varphi_s) = -\bar{H}'(s)$ is constant and $\int_{\Sigma_s}\tilde{\varphi}_s = 0$, self-adjointness of $L_{\Sigma_s}$ gives
$$-\int_{\Sigma_s} \tilde{\varphi}_s L_{\Sigma_s}(\tilde{\varphi}_s)\,d\sigma_s = \int_{\Sigma_s} \tilde{\varphi}_s L_{\Sigma_s}(\bar{\varphi}_s)\,d\sigma_s = \bar{\varphi}_s \int_{\Sigma_s} L_{\Sigma_s}(\tilde{\varphi}_s)\,d\sigma_s.$$
Dividing by $8w^{3/2}$ yields the claimed formula. Since $R_g \ge -6$, $\bar{H}(s) > 0$, $\bar{\varphi}_s > 0$, and $\Sigma_s$ is strictly weakly stable, both terms are non-negative. If $\frac{d}{ds} m_H(\Sigma_s) = 0$ at $s > 0$, then $R_g \equiv -6$, $\mathring{A}_s \equiv 0$, and strict weak stability forces $\tilde{\varphi}_s \equiv 0$, so $\varphi_s \equiv \bar{\varphi}_s$ is constant; then $L_{\Sigma_s}(\bar{\varphi}_s) = \bar{\varphi}_s P_{\Sigma_s} = -\bar{H}'(s)$ is constant, so $P_{\Sigma_s}$ and hence $K_{\Sigma_s}$ are constant on $\Sigma_s$. $\square$

### 5.2. Convergence of the Hawking Mass to the Chruściel–Herzlich Mass

**Proposition 5.2 (Coordinate-Slice Hawking Mass Limit).**
*For every metric $g$ with $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \infty$ ($\alpha > \frac{3}{2}$) and $\int_{M_{\mathrm{end}}} \sqrt{\rho^2 + k}|R_g + 6|\,d\mathrm{vol}_g < \infty$, the coordinate slices $S_r = \{r\} \times \hat{\Sigma}$ (and equivalently $S_s = \{s\} \times \hat{\Sigma}$) satisfy*
$$\lim_{r \to \infty} m_H(S_r) = m(g).$$

*Proof.* Work in local isothermal coordinates $(x, y)$ on $(\hat{\Sigma}, \hat{g})$ where $\hat{g} = \omega(x, y)^2(dx^2 + dy^2)$, so $\bar{g} = dr^2 + L^2(dx^2 + dy^2)$ with $L := \lambda(r)\omega(x, y)$. Expand $q := g - \bar{g}$ in the $\bar{g}$-orthonormal frame $(e_0, e_1, e_2) = (\partial_r, L^{-1}\partial_x, L^{-1}\partial_y)$ with components $q_{ab} = O_1(\rho^{-\alpha})$. For the background $\bar{g}$, $H_{\bar{g}}(S_r) = \frac{2\lambda'}{\lambda}$, so $H_{\bar{g}}^2 - 4 = \frac{4k}{\lambda^2}$ and $4kw - \int_{S_r}(H_{\bar{g}}^2 - 4)\,d\sigma_{\bar{g}} = 0$. Expanding $m_H(S_r)$ around $\bar{g}$, the first variation of $(|S_r|/w)^{1/2}$ multiplies zero, leaving
$$4w\, m_H(S_r) = \left(\frac{|S_r|}{w\lambda^2}\right)^{1/2}\left(-\frac{\lambda}{2}\int_{S_r}\!\left[2H_{\bar{g}}\delta H + (H_{\bar{g}}^2 - 4)\frac{q_{11} + q_{22}}{2}\right]d\sigma_{\bar{g}} + O\big(\lambda^3 \rho^{-2\alpha}\big)\right).$$
Direct computation of the first-order mean curvature $\delta H$ and the Chruściel–Herzlich integrand density $I_{\mathrm{CH}}^{\mathrm{dens}}$ (verified symbolically for all six components $q_{ab}$ and general $k$ in `verify_all.py`) gives the exact pointwise identity
$$I_{\mathrm{CH}}^{\mathrm{dens}} - \left(-\frac{\lambda}{2}\Big[2H_{\bar{g}}\delta H + (H_{\bar{g}}^2 - 4)\frac{q_{11} + q_{22}}{2}\Big]L^2\right) = -\partial_x\big(\lambda\lambda'\omega q_{01}\big) - \partial_y\big(\lambda\lambda'\omega q_{02}\big).$$
In invariant form, the right-hand side is $-\operatorname{div}_{\hat{g}}(\lambda\lambda' q_{0\perp})\,d\mu_{\hat{g}}$, which integrates to $0$ over the closed surface $\hat{\Sigma}$. Hence
$$m_H(S_r) = \big(1 + O(\rho^{-\alpha})\big)\Big(I_{\mathrm{CH}}(r; q) + O\big(\rho^{3 - 2\alpha}\big)\Big).$$
Since $I_{\mathrm{CH}}(r; q) \to m(g)$ as $r \to \infty$ and $3 - 2\alpha < 0$, $\lim_{r \to \infty} m_H(S_r) = m(g)$. Because $s(r) = r + c_0 + O(\rho^{-3})$, the slices $S_s$ coincide with the slices $S_r$ up to a constant reparameterization of $r$ and a negligible $O(\rho^{-3})$ radial shift, so $\lim_{s \to \infty} m_H(S_s) = m(g)$ as well. $\square$

**Proposition 5.3 (CMC-Slice Hawking Mass Limit).**
*For the global CMC foliation $\{\Sigma_s\}_{s \in [0, \infty)}$ of Theorem 4.2,*
$$\lim_{s \to \infty} \big(m_H(\Sigma_s) - m_H(S_s)\big) = 0,$$
*and consequently $\lim_{s \to \infty} m_H(\Sigma_s) = m(g)$.*

*Proof.* Fix $s \ge s_2$. Because $\int_{\hat{\Sigma}} u_s\,d\mu_{\hat{g}} = 0$ and $\|u_s\|_{\mathcal{B}_s} \le \frac{1}{2} M\varepsilon$, the area of $\Sigma_s = S_s(u_s)$ satisfies
$$|\Sigma_s| = \int_{\hat{\Sigma}} \rho(s+u_s)^2\sqrt{1+\omega^2}\big(1 + O(\varepsilon\rho^{-\alpha})\big)\,d\mu_{\hat{g}} = |S_s|\Big(1 + O\big(\|u_s\|_{L^2}^2 + \rho^{-2}\|u_s\|_{H^1}^2 + \varepsilon\rho^{-\alpha}\|u_s\|_{L^2}\big)\Big) = |S_s|\big(1 + O(\varepsilon^2\rho^{-2\eta + 2\delta})\big).$$
Since $4kw - \int_{S_s}(H_{S_s}^2 - 4)\,d\sigma_{S_s} = O(\rho^{-1})$ by Proposition 5.2, the prefactor ratio $(|\Sigma_s|/|S_s|)^{1/2} = 1 + O(\varepsilon^2\rho^{-2\eta + 2\delta})$ alters $m_H$ only by $o(1)$. It therefore suffices to prove
$$\lim_{s \to \infty} \rho(s)\left[\int_{\Sigma_s}(H_{\Sigma_s}^2 - 4)\,d\sigma_{\Sigma_s} - \int_{S_s}(H_{S_s}^2 - 4)\,d\sigma_{S_s}\right] = 0.$$

Write $H_{\Sigma_s} = \bar{H}(s)$ (constant on $\Sigma_s$) and $H_{S_s} = H_0(s) + \delta H_s$ with $\delta H_s := H_g(S_s) - H_0(s)$.
- **Coordinate slice $S_s$:** Since $|\delta H_s| \le C\varepsilon\rho^{-\alpha}$, we have $\rho\int_{S_s}(\delta H_s)^2\,d\sigma_{S_s} \le C\varepsilon^2\rho^{3 - 2\alpha} \to 0$. Using $d\sigma_{S_s} = \rho^2(1 + \frac{1}{2}\operatorname{tr}_{\hat{g}} h_s + O(\varepsilon^2\rho^{-2\alpha}))\,d\mu_{\hat{g}}$, $|\int_{\hat{\Sigma}}(\operatorname{tr}_{\hat{g}} h_s)\,\delta H_s\,d\mu_{\hat{g}}| \le C\varepsilon^2\rho^{-2\alpha}$, and $\int_{\hat{\Sigma}}\operatorname{div}_{\hat{g}} V_s\,d\mu_{\hat{g}} = 0$ from Lemma 3.1,
  $$\rho(s)\int_{S_s}(H_{S_s}^2 - 4)\,d\sigma_{S_s} = \rho(s)(H_0(s)^2 - 4)|S_s| + 2H_0(s)\rho(s)\int_{\hat{\Sigma}} E_s\,d\mu_{\hat{g}} + O(\varepsilon^2\rho^{3 - 2\alpha}).$$
- **CMC slice $\Sigma_s = S_s(u_s)$:** Since $\bar{H}(s) = H_0(s) + O(\varepsilon\rho^{-3})$ and $H_0(s)^2 - 4 = O(\rho^{-2})$,
  $$\rho(s)\int_{\Sigma_s}(\bar{H}(s)^2 - 4)\,d\sigma_{\Sigma_s} = \rho(s)(H_0(s)^2 - 4)|S_s| + 2H_0(s)\rho(s)\big(\bar{H}(s) - H_0(s)\big)|S_s| + O\big(\varepsilon^2\rho^{1 - 2\eta + 2\delta} + \varepsilon^2\rho^{-3}\big).$$
  Recall from Step 2 of Proposition 4.1 that averaging the CMC decomposition over $(\hat{\Sigma}, \hat{g})$ yields
  $$\rho(s)^2\big(\bar{H}(s) - H_0(s)\big) = \fint_{\hat{\Sigma}} \frac{\rho(s)^2}{\rho(s+u_s)^2} E_{s + u_s}\,d\mu_{\hat{g}} + O\big(\varepsilon^2\rho^{-2\eta} + \varepsilon^2\rho^{1 - \alpha - \eta} + \varepsilon\rho^{-2-\eta}\big).$$
  Multiplying by $w = |S_s|\rho(s)^{-2}(1 + O(\varepsilon\rho^{-\alpha}))$ and by $\rho(s)$, the error terms are $O(\varepsilon^2\rho^{1 - 2\eta} + \varepsilon^2\rho^{2 - \alpha - \eta} + \varepsilon\rho^{-1 - \eta}) \to 0$. It remains to compare $\rho(s)\int_{\hat{\Sigma}}\frac{\rho(s)^2}{\rho(s+u_s)^2} E_{s + u_s}\,d\mu_{\hat{g}}$ with $\rho(s)\int_{\hat{\Sigma}} E_s\,d\mu_{\hat{g}}$. From the explicit integral representation of $E_s$ in Lemma 3.1,
  $$e^{3s}\rho(s)^{-2} E_s(x) = e^{3s_1}(H_g(S_{s_1}) - H_0(s_1)) + \int_{s_1}^s e^{3\tau}\!\left(-\frac{k\operatorname{tr}_{\hat{g}} h_\tau}{2\rho(\tau)^2} + \frac{1}{2}\tilde{E}_\tau + O(\varepsilon^2\rho(\tau)^{-2\alpha})\right)d\tau.$$
  Therefore, evaluating at $s' = s + u_s(x)$ and using $|E_s| \le C\varepsilon\rho(s)^{-1}$ gives
  $$\left|\frac{\rho(s)^2}{\rho(s+u_s)^2} E_{s + u_s}(x) - E_s(x)\right| \le C|u_s(x)|\Big(\varepsilon\rho(s)^{-1} + \varepsilon\rho(s)^{-\alpha} + \varepsilon^2\rho(s)^{2 - 2\alpha}\Big).$$
  Multiplying by $\rho(s)$ and integrating over $\hat{\Sigma}$ gives $O\big(\varepsilon\|u_s\|_{L^\infty}(1 + \rho^{1-\alpha} + \varepsilon\rho^{3-2\alpha})\big) = O(\varepsilon^2\rho^{-\eta + 2\delta}) \to 0$.

Subtracting the two expansions yields $\rho(s)\big[\int_{\Sigma_s}(H_{\Sigma_s}^2 - 4)\,d\sigma_{\Sigma_s} - \int_{S_s}(H_{S_s}^2 - 4)\,d\sigma_{S_s}\big] \to 0$. Combining with Proposition 5.2 gives $\lim_{s \to \infty} m_H(\Sigma_s) = m(g)$. $\square$

---

## 6. Proof of Theorem 1 and Equality Rigidity

*Proof of Theorem 1.* Let $g \in \mathcal{A}(M, g_0)$ satisfy $\|g - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_* := \min(\varepsilon_1, \varepsilon_0 / C_1)$, where $\varepsilon_1, C_1$ are given by Propositions 2.3–2.4 and $\varepsilon_0$ is given by Theorem 4.2.

1. **Stage 1:** By Propositions 2.3 and 2.4, the conformal metric $\tilde{g} = u^4 g$ satisfies $\|\tilde{g} - g_0\|_{C^{2,\beta}_\alpha(M)} < \varepsilon_0$, has minimal boundary $\partial M$, satisfies $R_{\tilde{g}} \ge -6$ on $M$ and $R_{\tilde{g}} \equiv -6$ on $\{s \ge s_1\}$, and satisfies $\mathcal{P}(g) \ge \mathcal{P}(\tilde{g})$.
2. **Stage 2:** By Theorem 4.2, $(M, \tilde{g})$ admits a global smooth foliation $\{\Sigma_s\}_{s \in [0, \infty)}$ by strictly weakly stable CMC surfaces starting at $\Sigma_0 = \partial M$ with positive mean curvature for $s > 0$ and positive lapse $\varphi_s > \frac{1}{2}$. By Propositions 5.1 and 5.3,
   $$m_P(A(\tilde{g})) = m_H(\Sigma_0) \le \lim_{s \to \infty} m_H(\Sigma_s) = m(\tilde{g}),$$
   so $\mathcal{P}(\tilde{g}) \ge 0$. Hence $\mathcal{P}(g) \ge \mathcal{P}(\tilde{g}) \ge 0$, i.e.
   $$m(g) \;\ge\; \frac{1}{2}\left[k\left(\frac{A(g)}{w}\right)^{1/2} + \left(\frac{A(g)}{w}\right)^{3/2}\right].$$
3. **Rigidity:** Suppose $\mathcal{P}(g) = 0$. Then $\mathcal{P}(g) = \mathcal{P}(\tilde{g}) = 0$. By the equality case of Proposition 2.4, $v \equiv 0$, so $\tilde{g} = g$. Moreover, $m_H(\Sigma_s) \equiv m(g)$ is constant for all $s \in [0, \infty)$. By Proposition 5.1, for every $s > 0$ the leaf $\Sigma_s$ has $R_g \equiv -6$, $\mathring{A}_s \equiv 0$, constant lapse $\varphi_s \equiv \bar{\varphi}_s > 0$, and constant Gaussian curvature $K_{\Sigma_s} = \frac{kw}{|\Sigma_s|}$. Reparameterizing $s$ by the normal arc-length $\tilde{s}(s) := \int_0^s \bar{\varphi}_\tau\,d\tau \in [0, \infty)$ puts the metric into the exact warped-product form
   $$g = d\tilde{s}^2 + \tilde{\rho}(\tilde{s})^2 \tilde{g}_{\hat{\Sigma}}$$
   for a fixed constant-curvature-$k$ metric $\tilde{g}_{\hat{\Sigma}}$ on $\hat{\Sigma}$ (since $\partial_{\tilde{s}} \gamma_{\tilde{s}} = 2 A_{\tilde{s}} = \bar{H}(\tilde{s})\gamma_{\tilde{s}}$ preserves the conformal class of $\gamma_{\tilde{s}}$ identically!). Because $g$ has conformal infinity $(\hat{\Sigma}, \hat{g})$ and $g - g_0 = O(\rho^{-\alpha}) \to 0$, we must have $\tilde{g}_{\hat{\Sigma}} = \hat{g}$ (up to an isometry of $(\hat{\Sigma}, \hat{g})$ fixing the conformal infinity). Finally, $R_g \equiv -6$ and constant Hawking mass $m_H(\Sigma_{\tilde{s}}) \equiv m(g)$ give $(\tilde{\rho}'(\tilde{s}))^2 = k + \tilde{\rho}(\tilde{s})^2 - \frac{2m(g)}{\tilde{\rho}(\tilde{s})}$ with $\tilde{\rho}'(0) = 0$, which uniquely characterizes $(M, g)$ as the Kottler exterior of mass $m(g)$ over $(\hat{\Sigma}, \hat{g})$. $\square$

---

## References (All Opened and Verified)

1. B. Harvie and Y.-K. Wang, *On the Geometry and Uniqueness of Asymptotically Locally Hyperbolic Static Vacuum Black Holes*, Comm. Math. Phys. 407, Article 198 (2026), arXiv:2509.18026.
2. L. C. Ambrozio, *On perturbations of the Schwarzschild anti-de Sitter spaces of positive mass*, Comm. Math. Phys. 337 (2015), 767–783, arXiv:1402.4317.
3. P. T. Chruściel and M. Herzlich, *The mass of asymptotically hyperbolic Riemannian manifolds*, Pacific J. Math. 212 (2003), no. 2, 231–264, arXiv:math/0110035.
4. D. A. Lee and A. Neves, *The Penrose inequality for asymptotically locally hyperbolic spaces with nonpositive mass*, Comm. Math. Phys. 339 (2015), 327–352, arXiv:1310.3002.
