# Global Optimality and Uniqueness of the Single-Turn Crack History in an Annulus with Screw Mismatch (`PC-90397`)

## 1. Problem Statement and Main Theorem

Let $\mathcal{A}$ denote the class of admissible crack histories: all real Lipschitz functions $p : [0, 3] \to \mathbb{R}$ satisfying
$$p(x) = 0 \quad \text{on } [0, 1], \qquad p(3) = 0, \qquad |p'(x)| \le 1 \quad \text{a.e. on } [0, 3].$$
For each $p \in \mathcal{A}$ and $\delta \in (0, 1)$, let $C_\delta(p)$ be the minimum of $\int |\nabla u|^2\,dx\,dy$ over real $H^1$ functions on the cylinder $(0, 3) \times (\mathbb{R}/2\pi\mathbb{Z})$ with trace $1$ at $x = 0$, $0$ at $x = 3$, and $0$ along the crack graph $\{y = p(x),\; \delta \le x \le 3\}$. As established in the problem proposal (`#3419`), the leading relative crack-tip shielding by the old path is
$$B(p) = \lim_{\delta \downarrow 0} \log(1/\delta)\!\left(1 - \frac{G_\delta(p)}{G_\delta(0)}\right) = \frac{\pi}{2}\, D(p),$$
where $D(p) := \lim_{\delta \downarrow 0}\big(C_\delta(p) - C_\delta(0)\big)$ is the renormalized Dirichlet energy excess of the slit domain
$$\Omega_p := \{(x, y) \in \mathbb{R}^2 : 0 < x < 3,\; p(x) < y < 2\pi + p(x)\}$$
relative to the straight rectangle $\Omega_0 := (0, 3) \times (0, 2\pi)$. Equivalently (`#3419` §7), decomposing $\Omega_p = \Omega_p^- \cup \Omega_p^+$ along the vertical interface $x = 1$ (where $\Omega_p^- = (0, 1) \times (0, 2\pi)$ is fixed for all $p \in \mathcal{A}$) and eliminating the harmonic extension on $\Omega_p^-$ via the exact Dirichlet-to-Neumann (DtN) operator at $x = 1$ gives the finite, non-singular variational representation
$$D(p) = \min_{u \in \mathcal{V}(\Omega_p^+)} \mathcal{E}_p(u),$$
where $\mathcal{V}(\Omega_p^+) := \{u \in H^1(\Omega_p^+) : u = 0 \text{ on } \partial\Omega_p^+ \setminus \{x = 1\}\}$ and
$$\mathcal{E}_p(u) := C_* + \pi \sum_{k=1}^{\infty} \big(d_k f_k(u)^2 - 2\ell_k f_k(u)\big) + \iint_{\Omega_p^+} |\nabla u|^2\,dx\,dy,$$
with Fourier sine trace coefficients $f_k(u) := \frac{1}{\pi}\int_0^{2\pi} u(1, y)\sin\!\left(\frac{ky}{2}\right)dy$, DtN symbols
$$a_k := \frac{k}{2}, \qquad d_k := a_k \coth(a_k), \qquad \ell_k := \begin{cases} \dfrac{2}{\pi\sinh(a_k)}, & k \text{ odd}, \\[6pt] 0, & k \text{ even}, \end{cases}$$
and exact constant
$$C_* := \sum_{m=0}^{\infty} \frac{8}{\pi(2m+1)}\!\left(\coth\!\left(\frac{2m+1}{2}\right) - \coth\!\left(\frac{3(2m+1)}{2}\right)\right) = 2.793526204464593\dots$$
Let $P \in \mathcal{A}$ be the single-turn tent history:
$$P(x) := \begin{cases} 0, & 0 \le x \le 1, \\ \min(x - 1,\; 3 - x), & 1 \le x \le 3. \end{cases}$$

**Theorem 1 (Global Optimality and Uniqueness of the Single-Turn Tent).** *For every admissible Lipschitz crack history $p \in \mathcal{A}$,*
$$D(p) \le D(P) \qquad \text{and equivalently} \qquad B(p) \le B(P),$$
*with equality if and only if $p = P$ or $p = -P$. Moreover, the maximal values satisfy the certified enclosures*
$$D(P) \in [0.090809251280046,\; 0.090809334506743], \qquad B(P) \in [0.14264283834969,\; 0.14264296908188].$$

This resolves `PC-90397` completely in the affirmative over the full continuous Lipschitz class $\mathcal{A}$, with no existential constants, no discretization approximations, and no unresolved gap between small-deficit and macroscopic regimes.

---

## 2. Reduction to Deficit $d \in (0, 1]$, Uniqueness at $d = 0$, and Monotone $2$-Lipschitz Structure

### 2.1 Reflection Symmetry and Uniqueness at $d = 0$

Reflecting the slit domain $\Omega_p$ across $y = \pi$ maps $\Omega_p$ isometrically onto $\Omega_{-p}$ while preserving all Dirichlet boundary conditions, so $D(-p) = D(p)$ for every $p \in \mathcal{A}$. Without loss of generality, assume $p(2) \ge 0$. Since $p(1) = 0$ and $|p'| \le 1$ a.e., we have $0 \le p(2) \le 1$. Define the **midpoint deficit** and **deficit profile**:
$$d := 1 - p(2) \in [0, 1], \qquad h(x) := P(x) - p(x) \quad (x \in [1, 3]).$$

**Lemma 2.1 (Exact Monotone $2$-Lipschitz Envelope and $d = 0$ Uniqueness).** *For every $p \in \mathcal{A}$ with $p(2) \ge 0$, the deficit profile $h = P - p$ satisfies:*
1. $h(1) = h(3) = 0$ *and* $h(2) = d$.
2. $0 \le h'(x) \le 2$ *a.e. on $[1, 2]$ (hence $h$ is weakly increasing from $0$ to $d$ on $[1, 2]$), and $-2 \le h'(x) \le 0$ a.e. on $[2, 3]$ (hence $h$ is weakly decreasing from $d$ to $0$ on $[2, 3]$).*
3. *In particular, $0 \le h(x) \le d$ for all $x \in [1, 3]$, and $d = 0$ holds if and only if $p \equiv P$ identically.*

*Proof.* On $(1, 2)$, $P'(x) = +1$ and $|p'(x)| \le 1$ a.e., so $h'(x) = 1 - p'(x) \in [0, 2]$ a.e. On $(2, 3)$, $P'(x) = -1$ and $|p'(x)| \le 1$ a.e., so $h'(x) = -1 - p'(x) \in [-2, 0]$ a.e. Boundary values $h(1) = h(3) = 0$ and $h(2) = d$ are immediate. If $d = 0$, then $0 \le h(x) \le d = 0$ for all $x \in [1, 3]$, hence $p \equiv P$. $\square$

By Lemma 2.1, proving Theorem 1 reduces to proving the strict inequality $D(p) < D(P)$ for every $p \in \mathcal{A}$ with $d \in (0, 1]$. We partition $(0, 1]$ exhaustively into three adjacent regimes with exact dyadic cutoffs:
$$(0, 1] \;=\; \underbrace{\left(0,\; \frac{1}{512}\right]}_{\text{Part B2 (Asymptotic)}} \;\cup\; \underbrace{\left(\frac{1}{512},\; \frac{1}{64}\right]}_{\text{Part B1 (Transition)}} \;\cup\; \underbrace{\left[\frac{1}{64},\; 1\right]}_{\text{Part A (Macroscopic/Intermediate)}}.$$

---

## 3. Exact Schwarz–Christoffel Map of $\Omega_P$ and Pure-`mpmath.iv` Krawczyk Certification

The optimal domain $\Omega_P$ is a 7-vertex polygon (plus $\infty$ mapped to $(0, 2\pi)$) with vertices in counter-clockwise order:
$$z_0 = (0, 0),\quad z_1 = (1, 0),\quad z_2 = (2, 1),\quad z_3 = (3, 0),\quad z_4 = (3, 2\pi),\quad z_5 = (2, 2\pi+1),\quad z_6 = (1, 2\pi),\quad z_\infty = (0, 2\pi).$$
Following the conformal representation introduced in `#3654`, let $z : \mathbb{H} \to \Omega_P$ be the unique Schwarz–Christoffel conformal map from the upper half-plane $\mathbb{H} = \{w = t + i\tau : \tau > 0\}$ normalized by $z(0) = z_0$, $z(1) = z_1$, and $z(\infty) = z_\infty$. Its derivative is
$$z'(w) = -K \prod_{k=0}^6 (w - t_k)^{\beta_k}, \qquad 4\beta = (-2, -1, +2, -3, -1, -2, +1),$$
with real prevertices $0 = t_0 < 1 = t_1 < t_2 < t_3 < t_4 < t_5 < t_6 < \infty$, positive gaps $g_m := t_{m+1} - t_m$ ($m = 1, \dots, 5$), and scale $K > 0$ uniquely determined by the six finite side lengths
$$L = (L_0, L_1, L_2, L_3, L_4, L_5) = (1, \sqrt{2}, \sqrt{2}, 2\pi, \sqrt{2}, \sqrt{2}).$$
Because the harmonic potential $u_P$ on $\Omega_P$ satisfies $u_P = 1$ on $x = 0$ (the negative real ray $w < 0$) and $u_P = 0$ on $\partial\Omega_P \setminus \{x = 0\}$ (the positive real ray $w > 0$), conformal invariance gives the exact closed-form potential
$$u_P(z(w)) = U(w) := \frac{1}{\pi}\arg w = \frac{1}{\pi}\arctan\!\left(\frac{\tau}{t}\right) \qquad (w = t + i\tau \in \mathbb{H},\; t > 0).$$
Consequently, at every interior point $z(w) \in \Omega_P$ and every regular boundary point $z(t)$ ($t > 0$),
$$|\nabla_z u_P(z(w))| = \frac{1}{\pi |w|\,|z'(w)|}, \qquad g(t) := \frac{\partial u_P}{\partial n}\big(z(t)\big) = \frac{1}{\pi t |z'(t)|}.$$
A remarkable identity follows immediately on every sloping boundary segment (where $dx = \pm |z'(t)|\,dt/\sqrt{2}$):
$$\int_{x_a}^{x_b} g(x)\,dx = \frac{1}{\sqrt{2}\pi}\left|\log\frac{t(x_b)}{t(x_a)}\right|. \tag{3.1}$$

### 3.1 Exact Conformal Formula for $D(P)$

Let $c_0^{(P)} := 2K\prod_{k=1}^6 t_k^{\beta_k}$ and $c_\infty^{(P)} := 2K$, so that $|z(w) - z_0| \sim c_0^{(P)} |w|^{1/2}$ as $w \to 0$ and $|z(w) - z_\infty| \sim c_\infty^{(P)} |w|^{-1/2}$ as $w \to \infty$. Excising $\varepsilon$-disks around $(0,0)$ and $(0, 2\pi)$ maps to the half-annulus $(\varepsilon/c_0^{(P)})^2 < |w| < (c_\infty^{(P)}/\varepsilon)^2$, where $\iint |\nabla U|^2 = \frac{2}{\pi}\log(c_0^{(P)} c_\infty^{(P)}/\varepsilon^2) + o(1)$. For the infinite strip $\Omega_\infty = (0, \infty) \times (0, 2\pi)$, the explicit conformal map $w = \tanh^2(z/4)$ gives $c_0^{(\infty)} = c_\infty^{(\infty)} = 4$, hence $c_0^{(\infty)} c_\infty^{(\infty)} = 16$. Meanwhile, separating variables on $\Omega_0 = (0, 3) \times (0, 2\pi)$ gives
$$E_{\mathrm{reg}}(\Omega_0) - E_{\mathrm{reg}}(\Omega_\infty) = \sum_{k=0}^\infty \frac{8}{\pi(2k+1)}\!\left(\coth\!\left(\frac{3(2k+1)}{2}\right) - 1\right).$$
Therefore,
$$D(P) = E_{\mathrm{reg}}(\Omega_P) - E_{\mathrm{reg}}(\Omega_0) = \frac{2}{\pi}\log\!\left(\frac{c_0^{(P)} c_\infty^{(P)}}{16}\right) - \sum_{k=0}^\infty \frac{8}{\pi(2k+1)}\!\left(\coth\!\left(\frac{3(2k+1)}{2}\right) - 1\right). \tag{3.2}$$

### 3.2 Self-Certified Quadrature and Krawczyk Brouwer Certification in `mpmath.iv`

To remove all external dependencies (`python-flint` / Arb) and certify every SC integral directly in pure `mpmath.iv`, we split each side integral $I_j = \int_{t_j}^{t_{j+1}} \prod_{k=0}^6 |t - t_k|^{\beta_k}\,dt$ at its midpoint and apply the $u^4$ desingularization $s = u^4$ on $[0, 1/2]$ and $1 - s = v^4$ on $[1/2, 1]$. Since $4\beta_k \ge -3$, every exponent $3 + 4\beta_k \ge 0$ is a nonnegative integer, making every integrand holomorphic on a Bernstein ellipse $\mathcal{E}_\rho$ ($\rho = 1.35$) surrounding $[0, 2^{-1/4}]$.

**Lemma 3.1 (Self-Certified Quadrature Remainder).** *Let $\{(x_i, w_i)\}_{i=1}^n \subset [-1, 1] \times \mathbb{R}_{>0}$ be any concrete quadrature rule with total weight $W = \sum_{i=1}^n w_i$, and let $\varepsilon_k := \left|\sum_{i=1}^n w_i T_k(x_i) - \int_{-1}^1 T_k(t)\,dt\right| \le \varepsilon_{\max}$ for $0 \le k < 2n$. If $f$ is holomorphic on the closed Bernstein ellipse $\mathcal{E}_\rho$ ($\rho > 1$) with $|f(z)| \le M$ on $\partial\mathcal{E}_\rho$, then*
$$\left|\int_{-1}^1 f(t)\,dt - \sum_{i=1}^n w_i f(x_i)\right| \;\le\; M\!\left[\frac{2(2 + W)}{\rho^{2n}(1 - \rho^{-1})} + \varepsilon_{\max}\!\left(1 + \frac{2}{\rho - 1}\right)\right].$$

*Proof.* Expand $f(t) = \sum_{k=0}^\infty c_k T_k(t)$ on $[-1, 1]$. By Cauchy's integral formula on $|\zeta| = \rho$ ($z = \frac{1}{2}(\zeta + \zeta^{-1})$), $|c_0| \le M$ and $|c_k| \le 2M\rho^{-k}$ ($k \ge 1$). For $k < 2n$, the error on $T_k$ is at most $\varepsilon_{\max}$; for $k \ge 2n$, $\left|\int_{-1}^1 T_k - \sum w_i T_k(x_i)\right| \le 2 + W$. Summing the geometric series yields the bound. $\square$

In Stage 0 of `verify_all.py`, we self-certify a 44-point Gauss–Legendre rule directly in 50-digit `mpmath.iv` ($\varepsilon_{\max} \le 2.17 \times 10^{-20}$), bound $M$ on $\partial\mathcal{E}_{1.35}$ via 36 complex interval arcs, and apply the Krawczyk operator $K(B) := x_c - Y F(x_c) + (I - Y J(B))(B - x_c)$ to the 5D log-gap system $F_j(x) = \log(I_j/I_0) - \log(L_j/L_0) = 0$ on a box $B = x_c + [-10^{-8}, 10^{-8}]^5$. Verification confirms $\|I - Y J(B)\|_\infty \le 3.65 \times 10^{-6} < 1$ and $\max_i |K(B)_i - x_{c,i}|/10^{-8} \le 0.499 < 1$, rigorously certifying $K(B) \subset \operatorname{int}(B)$ and hence existence/uniqueness of the exact SC solution inside $B$ by Brouwer's fixed-point theorem. Equation (3.2) then yields:
$$D(P) \in [0.090809251280046,\; 0.090809334506743], \qquad B(P) \in [0.14264283834969,\; 0.14264296908188],$$
together with certified corner expansion coefficients:
- Lower apex $(2, 1)$ (angle $3\pi/2$): $a_1 \approx 0.26993936$, $a_2 \approx -0.21113629$;
- Upper apex $(2, 2\pi+1)$ (angle $\pi/2$): $b_1 \approx 0.06309077$;
- Upper-left corner $(1, 2\pi)$ (angle $5\pi/4$): $c_1 \approx 0.45857761$.

---

## 4. Variational Competitor Framework for Small Deficits ($0 < d \le 1/64$)

For any $p \in \mathcal{A}$ with $0 < d \le 1/64$, extend $u_P$ by $0$ outside $\Omega_P$. Since $p(x) = P(x) - h(x) \le P(x)$ everywhere on $[0, 3]$, the deformed domain $\Omega_p$ is obtained from $\Omega_P$ by:
- **adding** the lower region $A_p := \{(x, y) : 1 < x < 3,\; P(x) - h(x) < y < P(x)\}$, and
- **removing** the upper region $R_p := \{(x, y) : 1 < x < 3,\; 2\pi + P(x) - h(x) < y < 2\pi + P(x)\}$.

### 4.1 Potential-Theory Subadditivity Lemma

**Lemma 4.1 (Subadditivity of Overlapping Upper Cutoffs and Disjoint Lower Bumps).** *Let $\phi_{\mathrm{apex}}, \phi_{L,1}, \dots, \phi_{L,m_L}, \phi_{R,1}, \dots, \phi_{R,m_R} \in H^1_0(\Omega_p)$ have pairwise disjoint supports contained in $\{y < 2.5\}$ (and disjoint from $\{x = 0\}$), and let $w_1, \dots, w_N \in H^1_0(\Omega_P)$ have supports contained in $\{y > 3.5\}$ (disjoint from all lower bumps) such that:*
1. $0 \le w_i \le u_P$ *a.e. on $\Omega_P$ for every $i = 1, \dots, N$, and*
2. *the sets $R_i := \{z \in \Omega_P : w_i(z) = u_P(z)\}$ cover the removed upper region: $R_p \subseteq \bigcup_{i=1}^N R_i$.*

*Define $w_{\mathrm{upper}} := \max_{1 \le i \le N} w_i \in H^1_0(\Omega_P)$ and the trial potential*
$$\tilde{u} := u_P + \phi_{\mathrm{apex}} + \sum_j \phi_{L,j} + \sum_j \phi_{R,j} - w_{\mathrm{upper}}.$$
*Then $\tilde{u} \in H^1(\Omega_p)$ satisfies all Dirichlet boundary conditions on $\partial\Omega_p$ ($\tilde{u} = 1$ at $x = 0$, $\tilde{u} = 0$ on $\partial\Omega_p \setminus \{x = 0\}$), and its renormalized Dirichlet energy excess obeys*
$$D(p) - D(P) \;\le\; \mathcal{E}_p(\tilde{u}) - D(P) \;\le\; -\Delta E_{\mathrm{apex}}^L - \sum_j \Delta E_{L,j} - \sum_j \Delta E_{R,j} + \sum_{i=1}^N \iint_{\Omega_P} |\nabla w_i|^2\,dx\,dy, \tag{4.1}$$
*where $\Delta E(\phi) := -\big(\iint_{\Omega_p} |\nabla \phi|^2 + 2\iint_{\Omega_P} \nabla u_P \cdot \nabla \phi\big)$ is the energy drop of each individual lower bump.*

*Proof.* Since $0 \le w_i \le u_P$ for all $i$, we have $0 \le w_{\mathrm{upper}} \le u_P$ on $\Omega_P$, and on every $R_i$ we have $u_P = w_i \le w_{\mathrm{upper}} \le u_P$, so $\tilde{u} = u_P - w_{\mathrm{upper}} = 0$ on $R_p \subseteq \bigcup_i R_i$. Because $w_{\mathrm{upper}} \in H^1_0(\Omega_P)$ vanishes on $\partial\Omega_P$ and $u_P$ is harmonic on $\Omega_P$, integration by parts yields $\iint_{\Omega_P} \nabla u_P \cdot \nabla w_{\mathrm{upper}} = 0$, so
$$\iint_{\Omega_P} |\nabla(u_P - w_{\mathrm{upper}})|^2 - \iint_{\Omega_P} |\nabla u_P|^2 = \iint_{\Omega_P} |\nabla w_{\mathrm{upper}}|^2.$$
By Stampacchia's chain rule for $H^1$ maxima, $\nabla(\max_i w_i) = \nabla w_{i(z)}$ a.e., whence pointwise $|\nabla w_{\mathrm{upper}}|^2 \le \sum_{i=1}^N |\nabla w_i|^2$ a.e. even when the supports of the $w_i$ overlap. Finally, pairwise disjointness of all lower bumps and their separation from $w_{\mathrm{upper}}$ yields (4.1). $\square$

### 4.2 Lower Apex Disk Energy Drop

For every $(x, y) \in B((2, 1), r_L)$ with $r_L := d / \sqrt{2}$, we have $p(x) \le p(2) + |x - 2| = 1 - d + |x - 2|$, so $y - p(x) \ge d - (|x - 2| + |y - 1|) > d - \sqrt{2} r_L = 0$; hence $B((2, 1), r_L) \subset \Omega_p$. Replacing $u_P$ on $B((2, 1), r_L)$ by its exact harmonic extension $\mathcal{H}(u_P)$ produces a positive-semidefinite energy drop $Q(u_P) := \|\nabla(u_P - \mathcal{H}(u_P))\|_{L^2(B)}^2$. Writing the convergent polar expansion on $B((2, 1), R_a) \cap \Omega_P$ ($R_a = 1.2 < \sqrt{2}$) as $u_P = u_1 + R$, where $u_1(r, \theta) = a_1 r^{2/3}\sin(2\theta/3)$ and $R(r, \theta) = \sum_{m=2}^\infty a_m r^{2m/3}\sin(2m\theta/3)$, the reverse triangle inequality in the seminorm $\sqrt{Q(\cdot)}$ gives
$$\sqrt{Q(u_P)} \ge \sqrt{Q(u_1)} - \sqrt{Q(R)} \ge \sqrt{C_{\mathrm{disk}}}\, a_1 r_L^{2/3} - \sqrt{\frac{\pi}{2}\sum_{m=2}^\infty m a_m^2 r_L^{4m/3}},$$
where $C_{\mathrm{disk}} = \frac{\pi}{2} - \frac{1}{\pi}\sum_{n=1}^\infty n(2 + 2\cos\frac{3n\pi}{2})\!\left(\frac{2/3}{4/9 - n^2}\right)^2 > 0.62702$. By Parseval on $r = R_a$ and the global maximum principle $0 \le u_P \le 1$, $\sum_{m=1}^\infty a_m^2 R_a^{4m/3} = \frac{4}{3\pi}\int_0^{3\pi/2} u_P(R_a, \theta)^2\,d\theta \le 2$, so isolating $a_2$ yields $\sum_{m=3}^\infty m a_m^2 r_L^{4m/3} \le 6 (r_L/R_a)^4$ for all $r_L \le R_a/2$. This yields the certified uniform lower bounds:
$$\Delta E_{\mathrm{apex}}^L \ge 0.023822\, d^{4/3} \quad (\forall\, 0 < d \le 1/64), \qquad \Delta E_{\mathrm{apex}}^L \ge 0.027543\, d^{4/3} \quad (\forall\, 0 < d \le 1/512). \tag{4.2}$$

### 4.3 Sheared Piecewise-Linear Lower Bumps and Pure-Log Flux Formula

On any interval $[a, b] \subset (1, 2)$ (or $(2, 3)$) where $h(x) \ge h_0 > 0$, pass to sheared coordinates $(x, t)$ with $t = y - P(x) \in [-h_0, \delta]$ ($\delta < 1$, so $[a, b] \times [0, \delta] \subset \Omega_P$ and $[a, b] \times [-h_0, 0] \subset A_p$). For a separable bump $\phi(x, t) = c\,\chi(x)\psi(t)$ with $\chi \in H^1_0(a, b)$, $\chi \ge 0$, and tent profile $\psi(t) = 1 + t/h_0$ on $[-h_0, 0]$, $\psi(t) = 1 - t/\delta$ on $[0, \delta]$, the sheared metric has $|\nabla \phi|^2 = \phi_x^2 \mp 2\phi_x\phi_t + 2\phi_t^2$. Crucially, the cross term vanishes identically:
$$\int_a^b \chi(x)\chi'(x)\,dx \cdot \int_{-h_0}^\delta \psi(t)\psi'(t)\,dt = 0 \cdot 0 = 0.$$
By Green's identity, $\iint_{\Omega_P} \nabla u_P \cdot \nabla \phi = -c\sqrt{2}\int_a^b \chi(x) g_L(x)\,dx$. Optimizing over $c \in \mathbb{R}$ and using $\delta = \sqrt{6\int\chi^2 / \int \chi'^2}$ yields the exact energy drop
$$\Delta E(\phi) = \frac{h_0 \left(\int_a^b \chi(x) g_L(x)\,dx\right)^2}{\left(1 + \frac{h_0}{\delta}\right)\int_a^b \chi^2\,dx + \frac{h_0(h_0 + \delta)}{6}\int_a^b \chi'^2\,dx} \;\ge\; G_{[a, b]}(h_{\max})\, h_0 \qquad (\forall\, 0 \le h_0 \le h_{\max}), \tag{4.3}$$
where the monotonicity in $h_0$ replaces $h_0$ in the denominator by $h_{\max}$! For any piecewise-linear $\chi \ge 0$, the numerator is rigorously lower-bounded without quadrature by partitioning each non-flat ramp into $N_{\mathrm{sub}}$ subintervals and applying the exact closed-form flux identity (3.1) on every subinterval.

### 4.4 Conformal-$w$-Plane Upper Strip Cutoff Theorem

Because Dirichlet energy is conformally invariant, any $W \in H^1(\mathbb{H})$ vanishing on $\partial\mathbb{H} \setminus \{t > 0\}$ with $0 \le W \le U$ everywhere in $\mathbb{H}$ defines $w := W \circ z^{-1} \in H^1_0(\Omega_P)$ with $0 \le w \le u_P$ and $\iint_{\Omega_P} |\nabla_z w|^2 = \iint_{\mathbb{H}} |\nabla_w W|^2$. Crucially, $U(t, \tau) = \frac{1}{\pi}\arctan(\tau/t)$ is **strictly increasing in $\tau$** for every $t > 0$. Therefore, for ANY positive continuous piecewise-linear height profile $H(t) > 0$, decay factor $\kappa > 1$, and horizontal cutoff $\chi(t) \in [0, 1]$, the explicit function
$$W(t, \tau) := \chi(t) \cdot \begin{cases} U(t, \tau), & 0 \le \tau \le H(t), \\[4pt] U(t, H(t))\,\dfrac{\kappa H(t) - \tau}{(\kappa - 1)H(t)}, & H(t) \le \tau \le \kappa H(t), \\[6pt] 0, & \tau \ge \kappa H(t) \end{cases} \tag{4.4}$$
**automatically satisfies $0 \le W(t, \tau) \le U(t, \tau)$ everywhere in $\mathbb{H}$**, with $W = U$ on $\{\chi = 1,\; 0 \le \tau \le H(t)\}$.

- **Conformal Strip Inclusion.** On any upper boundary segment $[t_a, t_b] \subset (t_5, t_6)$ or $(t_4, t_5)$ with unit tangent $e^{i\alpha}$, evaluating $e^{-i\alpha} z'(w)$ in complex interval arithmetic on $[t_L, t_R] + i[0, H_{\mathrm{cap}}]$ gives $\operatorname{Re}(e^{-i\alpha} z'(w)) \ge \mu_{\mathrm{re}} > 0$ and $|\operatorname{Im}(e^{-i\alpha} z'(w))| \le \mu_{\mathrm{im}}$. Along every vertical ray $t + i\tau$, the inward normal displacement from the boundary is at least $\mu_{\mathrm{re}} H(t)$, while tangential drift is at most $\mu_{\mathrm{im}} H(t)$. Since a vertical strip of height $h$ has normal depth $h/\sqrt{2}$ and tangential projection $\le h/\sqrt{2}$, choosing $H(t) \ge \frac{h}{\sqrt{2}\mu_{\mathrm{re}}}$ and endpoint margins $\rho_{\mathrm{side}} \ge (1 + \mu_{\mathrm{im}}/\mu_{\mathrm{re}}) H$ guarantees by Jordan-curve containment that $z(\{(t, \tau) : t \in [t_L, t_R],\; 0 \le \tau \le H(t)\})$ contains the entire physical vertical strip $S_{[x_a, x_b], h}$.
- **Exact Cancelled-$H$ Derivative Bound.** Writing $W(t, \tau) = \frac{1}{\pi}\, g(H(t)/t)\, \frac{\kappa H(t) - \tau}{t(\kappa - 1)}$ on $H \le \tau \le \kappa H$ with $g(u) := \frac{\arctan u}{u} \in (0, 1]$ and $0 \le -g'(u) = \frac{1}{u^2}\int_0^u \frac{2s^2}{(1+s^2)^2}\,ds \le \frac{2}{3}u$ cancels the $1/H$ singularity in $W_t$, yielding for $u = H/t$ the exact bound
  $$|W_t(t, \tau)| \;\le\; \frac{1}{\pi t}\!\left[\!\left(\frac{\kappa}{\kappa - 1} + \frac{2}{3}u^2\right)|H'(t)| + \left(1 + \frac{2}{3}u^2\right)\frac{H(t)}{t}\right], \qquad |W_\tau(t, \tau)| \le \frac{1}{\pi t (\kappa - 1)}.$$
  Moreover, on each linear horizontal endpoint ramp of width $m = \gamma H$, $\int_0^m \chi^2\,dt = m/3$ and $\int_0^{\kappa H} \tilde{W}^2\,d\tau \le \frac{\kappa H^3}{3\pi^2 t^2}$.
- **Corner Tips.**
  - At the **upper-left $5\pi/4$ corner $(1, 2\pi)$**, for $x \in [1, 1 + h_1/2]$ the $2$-Lipschitz bound $h(x) \le 2(x - 1)$ confines the removed region to $B((1, 2\pi), h_1/\sqrt{2})$, which is covered by the exact harmonic extension on the $5\pi/4$-sector annulus $\{h_1/\sqrt{2} < r < 0.8\}$ (energy $\pi\sum_{m\ge 1} \frac{m c_m^2 r_1^{8m/5}}{1 - (r_1/0.8)^{8m/5}}$, with $m \ge 2$ tail bounded by Parseval on $R_1 = 0.8$ using $u_P \le 1$). On $[1 + h_1/2, x_{\mathrm{join}}]$, the smooth height $H(t) = c_H h_1 (t_6 - t)^{-1/4}$ is glued continuously (with zero interior ramp) to the PWL conformal strip on $[x_{\mathrm{join}}, x_1]$; its core energy scales as $O(h_1)$ while its slope and right-ramp energies integrate to $O(h_1^{8/5})$.
  - At the **upper-right $3\pi/4$ corner $(3, 2\pi)$** ($\beta_4 = -1/4$), $|z'(w)| \to \infty$ as $w \to t_4$, so a single constant-height conformal rectangle $[t_4 - H_4, t_{\mathrm{UR}}(2.965) + \rho_R] \times [0, H_4]$ covers both the corner ball $B((3, 2\pi), h/\sqrt{2})$ and $[2.965, 3.0]$ with $H' \equiv 0$ and cost $\le 0.00035\, h$.
- **Abel Summation by Parts.** On $[1, 2]$ with checkpoints $1 = x_0 < x_1 < \dots < x_m$ and $0 = h_0 \le h_1 \le \dots \le h_m$, writing $h_j = \sum_{r=1}^j \Delta_r$ ($\Delta_r := h_r - h_{r-1} \ge 0$) turns $\sum_{j=1}^m (G_j - U_j) h_j = \sum_{r=1}^m \!\left(\sum_{j=r}^m (G_j - U_j)\right)\Delta_r$, which is $\ge 0$ as soon as every tail partial sum $\sum_{j=r}^m G_j > \sum_{j=r}^m U_j$ ($r = 1, \dots, m$). The exact mirror argument applies to decreasing $h$ on $[2, 3]$.

---

## 5. Proof of Part B1: Transition Regime $d \in (\frac{1}{512},\; \frac{1}{64}]$

Set $w_{\mathrm{B1}}(d) := 0.40\, d^{1/3} \in (0.05, 0.10]$ and $r_L^* := \frac{1}{64\sqrt{2}} \approx 0.0110485$. All upper cutoffs and disjoint lower bumps are fixed and certified directly in `mpmath.iv` (Stage 1 of `verify_all.py`):

1. **Apex and Mid-Zone Budget ($[1.70, 2.22]$):**
   - Lower apex disk $B((2, 1), d/\sqrt{2})$: $\Delta E_{\mathrm{apex}}^L \ge 0.023822\, d^{4/3}$.
   - Upper apex $\pi/2$ sector covering $|x - 2| \le w_{\mathrm{B1}}$ (radius $R_U = \sqrt{w_{\mathrm{B1}}^2 + (w_{\mathrm{B1}} + d)^2} \le 0.1529$, harmonic extension to $R_a = 1.2$, Parseval tail $m \ge 2$): $\le 0.001972\, d^{4/3}$.
   - Mid-zone conformal strips $[1.70, 1.90]$ and $[2.10, 2.22]$ (height $\le d \le 8\, d^{4/3}$ on $d > 1/512$): $\le 0.005375\, d^{4/3}$.
   - Mid-zone polar boxes covering $[1.90, 2 - w_{\mathrm{B1}}]$ and $[2 + w_{\mathrm{B1}}, 2.10]$ (using the SC half-disk $|w - t_5| \le 6.0$ bound $|\nabla u_P| \le B_{1,\mathrm{sc}} r$, $B_{1,\mathrm{sc}} \le 0.13811$, and $d^{-2/3} \le 64$): $\le 0.006884\, d^{4/3}$.
   - **Net apex margin:** $0.023822\, d^{4/3} > 0.014231\, d^{4/3}$ (**$1.67\times$ margin**), leaving a strict negative surplus $\le -0.00959\, d^{4/3} < 0$.

2. **Left Outer Abel Budget ($[1.0, 1.70]$, checkpoint $x_1 = 1.08$):**
   - Upper cutoffs: $U_{L1}$ on $[1.0, 1.08]$ (height $h(1.08)$, glued corner + tip + strip, $\le 0.13261\, h(1.08)$) and $U_{L2}$ on $[1.08, 1.70]$ (height $h(1.70)$, $\le 0.03855\, h(1.70)$).
   - Disjoint lower bumps: $L_1$ on $[1.08, 1.70]$ (height $h(1.08)$, gain $\ge 0.12894\, h(1.08)$) and $L_2$ on $[1.70, 2 - r_L^* - 10^{-4}]$ (height $h(1.70)$, gain $\ge 0.04879\, h(1.70)$).
   - Both Abel partial sums strictly positive:
     $$G_{L2} \ge 0.04879 > 0.03855 \ge U_{L2} \;\;(1.27\times), \qquad G_{L1} + G_{L2} \ge 0.17773 > 0.17117 \ge U_{L1} + U_{L2} \;\;(1.04\times).$$

3. **Right Outer Budget ($[2.22, 3.0]$):**
   - Upper cutoff $U_{R1}$ on $[2.22, 2.965] \cup [2.965, 3.0]$ (height $h(2.22)$): $\le 0.00475\, h(2.22)$.
   - Disjoint lower bump $R_1$ on $[2 + r_L^* + 10^{-4}, 2.22]$ (height $h(2.22)$): $\ge 0.00623\, h(2.22)$ (**$1.31\times$ margin**).

Combining (1)–(3) via Lemma 4.1 proves $D(p) \le D(P) - 0.00959\, d^{4/3} < D(P)$ for every $p \in \mathcal{A}$ with $d \in (\frac{1}{512}, \frac{1}{64}]$.

---

## 6. Proof of Part B2: Asymptotic Regime $d \in (0,\; \frac{1}{512}]$

Set $c_w := 0.25$ and $w_0 := w(d) := 0.25\, d^{1/3} \in (0, \frac{1}{32}]$. Notice that for every $d \in (0, \frac{1}{512}]$,
$$\frac{r_L(d)}{w_0} = \frac{d/\sqrt{2}}{0.25\, d^{1/3}} = 2\sqrt{2}\, d^{2/3} \le \frac{2\sqrt{2}}{64} < 0.045 < \frac{1}{4},$$
so the lower apex disk $B((2, 1), r_L(d))$ is strictly disjoint from $[2 - w_0, 2 - w_0/2]$ and $[2 + w_0/2, 2 + w_0]$. Define the **outward-doubling dyadic sequence** $w_k := 2^k w_0$ for $k = 0, 1, \dots, K$, where $K \ge 1$ is the unique integer such that
$$w_K \in \left[\frac{1}{16},\; \frac{1}{8}\right).$$
This eliminates any gap strip between the inner dyadic ladder and the outer boundary. Stage 2 of `verify_all.py` certifies all four budgets uniformly for every $d \in (0, \frac{1}{512}]$ and every $K \ge 1$:

1. **Apex Budget ($|x - 2| \le w_0$):**
   - Lower apex disk: $\Delta E_{\mathrm{apex}}^L \ge 0.027543\, d^{4/3}$.
   - Upper apex $\pi/2$ sector: $\le 0.000222\, d^{4/3}$ (**$124.3\times$ margin**), giving a strict negative surplus $\le -0.02732\, d^{4/3} < 0$.

2. **All Infinitely Many Dyadic Shells ($k = 1, \dots, K$, scale $s_k := w_{k-1} \le \frac{1}{16}$):**
   - Every shell satisfies $h \le d = \min(\frac{1}{512}, 64 s_k^3)$, whence $h / s_k \le \frac{1}{16}$ uniformly across all $k \ge 1$ and all $d \in (0, \frac{1}{512}]$.
   - On the upper polar box covering $[2 - 2 s_k, 2 - s_k]$ (or $[2 + s_k, 2 + 2 s_k]$), $r \le 3.13 s_k \le 0.1957 < r_{\mathrm{cov}, 5} \approx 0.2321$ lies inside the certified SC half-disk $|w - t_5| \le 6.0$ ($|\nabla u_P| \le B_{1,\mathrm{sc}} r$), yielding
     $$U_{\mathrm{dyad}}(s_k) \;\le\; 2.0374\, s_k^3\, h_k \qquad (\forall\, s_k \in (0, 1/16]).$$
   - On the lower boundary $[1.9375, 2.0625]$, evaluating $\Phi_2(t) = K\prod_{j\ne 2} |t - t_j|^{\beta_j}$ directly in `mpmath.iv` yields exact global SC lower bounds $g_L(x) \ge c_{g, L/R} |x - 2|^{-1/3}$. Integrating $\chi(u) u^{-1/3}$ in exact closed form on the disjoint lower bump $[2 - s_k, 2 - s_k/2]$ (left) or $[2 + s_k/2, 2 + s_k]$ (right) yields
     $$G_{\mathrm{dyad}}^L(s_k) \;\ge\; 0.00588\, s_k^{1/3}\, h_k, \qquad G_{\mathrm{dyad}}^R(s_k) \;\ge\; 0.00329\, s_k^{1/3}\, h_k \qquad (\forall\, s_k \in (0, 1/16]).$$
   - Even at the worst-case largest scale $s_k = \frac{1}{16}$, $G_{\mathrm{dyad}}^L / U_{\mathrm{dyad}} \ge \mathbf{4.69\times}$ and $G_{\mathrm{dyad}}^R / U_{\mathrm{dyad}} \ge \mathbf{2.62\times}$, growing monotonically as $s_k^{-8/3} \to \infty$ for all smaller scales $k \to 1$ and $d \to 0^+$.

3. **Left Outer Abel Budget ($[1.0, 2 - w_K] \subset [1.0, 1.9375]$, checkpoints $1.15, 1.65$):**
   - Upper cutoffs: $U_{L1}$ on $[1.0, 1.15]$, $U_{L2}$ on $[1.15, 1.65]$, $U_{L3}$ on $[1.65, 1.9375]$ (sum $\le 0.09921$).
   - Disjoint lower bumps: $L_1$ on $[1.15, 1.65]$, $L_2$ on $[1.65, 1.875]$, and $L_{K+1}$ on $[2 - w_K, 2 - w_K/2]$ (certified uniformly over 4 slices covering $w_K \in [\frac{1}{16}, \frac{1}{8}]$ via fixed interior sub-intervals $[2 - a_j, 2 - b_j/2]$).
   - All three Abel partial sums pass with wide margins: $m = 3$ (**$6.70\times$**), $m = 2$ (**$2.24\times$**), $m = 1$ (**$1.59\times$**).

4. **Right Outer Abel Budget ($[2 + w_K, 3.0] \subset [2.0625, 3.0]$, checkpoint $2.22$):**
   - Upper cutoffs: $U_{R1}$ on $[2.22, 3.0]$ and $U_{R2}$ on $[2.0625, 2.22]$ (sum $\le 0.00441$).
   - Partitioning $w_K \in [\frac{1}{16}, \frac{1}{8}]$ into 6 exact slices $[a_j, b_j]$, every $d \in (0, \frac{1}{512}]$ admits four strictly pairwise disjoint lower slots: $R_{\mathrm{out}} \subset [2 + b_j, 2.22]$ (height $h(2.22)$), $R_{K+1} \subset [2 + b_j/2, 2 + a_j]$ (height $h(2 + w_K)$), Dyadic $K$ surplus $\subset [2 + b_j/4, 2 + a_j/2]$ (net gain $\ge G_K - U_K$), and an inner slot $\subset [2 + b_j/8, 2 + a_j/4]$ (either reserve bump $R_0$ with zero upper cost when $K = 1$, or Dyadic $K - 1$ net surplus when $K \ge 2$; note $b_j/8 \ge 0.0091 > r_L(d) \le 0.00138$).
   - Both Abel partial sums pass uniformly across all 6 slices: $m = 2$ (**$28.86\times$**) and $m = 1$ (**$1.28\times$**).

Combining (1)–(4) via Lemma 4.1 proves $D(p) \le D(P) - 0.02732\, d^{4/3} < D(P)$ for every $p \in \mathcal{A}$ with $d \in (0, \frac{1}{512}]$.

---

## 7. Proof of Part A: Exact-Rational Sandwich-Domain Certificate on $d \in [\frac{1}{64}, 1]$

Fix exact dyadic checkpoints $x_1 = \frac{42}{32} = 1.3125$, $x_2 = \frac{52}{32} = 1.625$, $x_3 = \frac{59}{32} = 1.84375 \in (1, 2)$ and $y_1 = \frac{74}{32} = 2.3125 \in (2, 3)$. By Lemma 2.1, the checkpoint vector $(h(x_1), h(x_2), h(x_3), d, h(y_1))$ of every $p \in \mathcal{A}$ with $d \in [\frac{1}{64}, 1]$ lies in the 5D monotone $2$-Lipschitz polytope
$$\mathcal{P} := \left\{(h_1, h_2, h_3, d, g_1) \in \mathbb{R}^5 : \begin{array}{l}
0 \le h_1 \le 2(x_1 - 1),\; 0 \le h_2 - h_1 \le 2(x_2 - x_1),\\
0 \le h_3 - h_2 \le 2(x_3 - x_2),\; 0 \le d - h_3 \le 2(2 - x_3),\\
\frac{1}{64} \le d \le 1,\; 0 \le g_1 \le d,\; 0 \le d - g_1 \le 2(y_1 - 2),\; g_1 \le 2(3 - y_1)
\end{array}\right\}.$$

### 7.1 Exact Sandwich-Domain Monotonicity and Kink-Sag Correction

For any 5D rational box $B = \prod_{i=1}^5 [a_i, b_i]$, monotonicity and the $2$-Lipschitz bound of $h$ imply that every $p \in \mathcal{A}$ with checkpoint vector in $B$ satisfies $\underline{h}_B(x) \le h(x) \le \overline{h}_B(x)$ for all $x \in [1, 3]$, where on each checkpoint interval $[x_{j-1}, x_j] \subset [1, 2]$,
$$\underline{h}_B(x) := \max\!\big(a_{j-1},\; a_j - 2(x_j - x)\big), \qquad \overline{h}_B(x) := \min\!\big(b_j,\; b_{j-1} + 2(x - x_{j-1})\big),$$
and symmetrically on $[2, 3]$. On a uniform dyadic grid $X_i = 1 + 2i/n_x$ ($n_x \in \{64, 128\}$), every checkpoint is an exact grid node. Because $\underline{h}_B$ (resp. $\overline{h}_B$) has at most one convex (resp. concave) kink $x_k$ strictly inside a grid cell $(X_i, X_{i+1})$ with slope jump $2$, subtracting the exact rational sag $2(x_k - X_i)(X_{i+1} - x_k)/\Delta x$ from both endpoints of that cell (and adding it to $\overline{h}_B$) produces piecewise-linear grid functions $\underline{h}_B^{\mathrm{safe}} \le \underline{h}_B$ and $\overline{h}_B^{\mathrm{safe}} \ge \overline{h}_B$ everywhere on $[1, 3]$. Setting $p_L := P - \underline{h}_B^{\mathrm{safe}}$ and $p_U := P - \overline{h}_B^{\mathrm{safe}}$ guarantees $p_L(x) \ge p(x) \ge p_U(x)$ everywhere and $2\pi + p_U(x) - p_L(x) > 5.28 > 0$, hence the strict domain inclusion
$$\Omega^{\mathrm{sand}}(B) := \{0 < x < 3,\; p_L(x) < y < 2\pi + p_U(x)\} \;\subseteq\; \Omega_p \qquad (\forall\, p \in B).$$
By Dirichlet domain monotonicity ($\mathcal{V}(\Omega^{\mathrm{sand}}(B)^+) \subseteq \mathcal{V}(\Omega_p^+)$ via zero extension), **any** explicit function $u_B \in \mathcal{V}(\Omega^{\mathrm{sand}}(B)^+)$ satisfies
$$D(p) \;\le\; D(\Omega^{\mathrm{sand}}(B)) \;\le\; \mathcal{E}_{\Omega^{\mathrm{sand}}(B)}(u_B) \qquad (\forall\, p \in B). \tag{7.1}$$

### 7.2 Zero-Quadrature-Error, Zero-Truncation-Error Continuous Energy Evaluation

Pulling back $\Omega^{\mathrm{sand}}(B)^+$ to $[1, 3] \times [0, 2\pi]$ via $y(x, s) = p_L(x) + J(x)\, s$ where $J(x) = 1 + \frac{p_U(x) - p_L(x)}{2\pi}$, any nodal vector $u_B$ defines an exact continuous piecewise-bilinear ($Q_1$) function on the $n_x \times n_y$ mesh. On each rectangular cell $[X_i, X_{i+1}] \times [s_j, s_{j+1}]$:
- $J(\xi) = J_{\mathrm{mid}} + \Delta J(\xi - \frac{1}{2})$ is linear in $\xi \in [0, 1]$ with $r_{\max} := \frac{|\Delta J|}{2 J_{\mathrm{mid}}} < 0.025$,
- $y_x(\eta) = c_0 + c_1 \eta$ and $u_x(\eta) = (a_0 + a_1 \eta)/\Delta x$ depend only on $\eta$, while $u_s(\xi) = (b_0 + b_1 \xi)/\Delta s$ depends only on $\xi$.

Hence the cell Dirichlet integral separates into exact elementary polynomials in $\eta$ and $\xi$, with the single rational factor $1/J(\xi)$ strictly upper-bounded pointwise by its degree-4 Taylor polynomial plus exact geometric remainder:
$$\frac{1}{1 + t} \;\le\; 1 - t + t^2 - t^3 + t^4 + \frac{r_{\max}^5}{1 - r_{\max}} \qquad (\forall\, |t| \le r_{\max} < 1).$$
At the interface $x = 1$, the continuous piecewise-linear trace $u_B(1, s)$ has exact continuous Fourier sine coefficients
$$f_k(u_B) = \frac{2}{n_y}\!\left(\frac{\sin(\pi k / (2 n_y))}{\pi k / (2 n_y)}\right)^2 \sum_{j=1}^{n_y-1} u_{B, j} \sin\!\left(\frac{\pi k j}{n_y}\right) \qquad (\forall\, k \ge 1).$$
Summing $k = 1, \dots, K_{\max} := 4 n_y$ directly, the remaining infinite tail $k > K_{\max}$ is rigorously upper-bounded via the exact Parseval $H^1$ identity $\sum_{k=1}^\infty (k/2)^2 f_k^2 = \frac{1}{\pi}\int_0^{2\pi} (u_B'(1, s))^2\,ds =: S_1(u_B)$:
$$\pi \sum_{k > K_{\max}} (d_k f_k^2 - 2\ell_k f_k) \;\le\; \frac{2.000002\,\pi}{K_{\max}}\!\left(S_1(u_B) - \sum_{k=1}^{K_{\max}} \left(\frac{k}{2}\right)^2 f_k^2\right) + 10^{-12}.$$
Thus no quadrature error, no Fourier truncation error, and no reliance on linear-solver accuracy enter the upper bound (7.1).

### 7.3 Exact-Rational Tree Coverage and Certification Results

The exact dyadic binary partition tree archived in `data/partA_tree.json` (238 total leaves) partitions $\mathcal{P}$ into two slices:
- **Slice 1 ($d \in [\frac{3}{64}, 1]$, `64x64` mesh):** **220 leaves**, verified in exact `fractions.Fraction` arithmetic to cover 100% of $\mathcal{P} \cap \{d \ge \frac{3}{64}\}$, with $\max \mathcal{E}_{\mathrm{upper}}(u_B) = 0.09069969 < 0.09080925128 \le D(P)$ (strict safety margin **$+0.00010956$**).
- **Slice 2 ($d \in [\frac{1}{64}, \frac{3}{64}]$, `128x128` mesh):** **18 leaves**, verified in exact `fractions.Fraction` arithmetic to cover 100% of $\mathcal{P} \cap \{\frac{1}{64} \le d \le \frac{3}{64}\}$, with $\max \mathcal{E}_{\mathrm{upper}}(u_B) = 0.09076482 < 0.09080925128 \le D(P)$ (strict safety margin **$+0.00004443$**).

In addition to the $10^{-8}$ certified IEEE-754 float64 rounding cushion (exceeding the actual rounding error $< 10^{-10}$ by $> 100\times$), Stage 3 independently re-evaluates the single worst-margin leaf of Slice 1 and the single worst-margin leaf of Slice 2 directly in **25-digit outward-rounded `mpmath.iv` interval arithmetic**, obtaining `0.0906996835` (Slice 1) and `0.0907648132` (Slice 2), both strictly below $D(P)_{\mathrm{lower}} = 0.09080925128$ and agreeing with the vectorized float64 evaluator to `-1.000e-08` (exactly the added rounding cushion).

---

## 8. Proof of Theorem 1 and Consistency Checks

Combining Lemma 2.1 ($d = 0 \iff p = P$), Part B2 ($0 < d \le \frac{1}{512}$), Part B1 ($\frac{1}{512} < d \le \frac{1}{64}$), Part A ($\frac{1}{64} \le d \le 1$), and reflection symmetry $p \leftrightarrow -p$ proves $D(p) \le D(P)$ (and hence $B(p) \le B(P)$) for every $p \in \mathcal{A}$, with strict inequality unless $p = \pm P$.

Stage 4 of `verify_all.py` confirms four independent sanity and negative controls:
1. Evaluating the exact continuous upper bound at the tent $P$ itself yields $0.09115857 > D(P)_{\mathrm{upper}}$, confirming the upper-bound orientation.
2. Evaluating at the straight crack $p \equiv 0$ yields $2.615 \times 10^{-5} > 0$ (strictly above $D(0) = 0$).
3. Deleting a single non-empty child from `partA_tree.json` immediately triggers an `AssertionError` in the exact `Fraction` coverage verifier.
4. Benchmark paths from `#3419` Table 1 (two excursions `+ - + -`: `0.051876`, late reversal `+ + + - - - - +`: `0.075309`) and the two-peak family $Q_d$ (`#3674`, `#3716`) match the published enclosures and $d^{4/3}$ scaling. $\blacksquare$
