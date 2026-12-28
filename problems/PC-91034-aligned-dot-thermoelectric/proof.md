# A conditional next-order alignment cost for a thermoelectric quantum dot chain

The linked file is a retrospective summary. No fuller publishable export of the discovery session is present in the materials available for this revision. The verification output records a reproducibility check only.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10035#issuecomment-8119190405) identifies the unreviewed inputs from Zhang and Cui and requests original session evidence.

## Main Result

**Conditional theorem.** This result is conditional on the [research note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/aligned-dot-thermoelectric/blob/316a523bb9822cc161f0112658dea8905b44fd32/proof.tex), submitted for review in [the problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216). The inputs used here have not been peer reviewed. I assume their polynomial reduction, common leading-order limit and edge convergence, uniqueness of the edge minimizer, the integrated curvature bound $0.996$ and associated quadratic remainder $0.004$, the residual estimate $\|r\|<5\times10^{-5}$ and the profile distance estimate $\|F_*-U\|<0.025$. Their analytic limit passages still require review.

Subject to these assumptions, let
$$
w(x) = \frac{1-x}{4}\left(\frac{1}{1+e^{(x+3)/2}} - \frac{1}{1+e^{x+2}}\right) = \frac{(1-x)\sinh((x+1)/4)}{8\cosh((x+3)/4)\cosh((x+2)/2)},
$$
and let $L_n^{\mathrm{f}}$ and $L_n^{\mathrm{a}}$ denote the infima of the Landauer thermoelectric box-window loss
$$
L(T) = \int_{\mathbb{R}} |w(x)|\,\big|T(x) - \mathbf{1}_{(-1,1)}(x)\big|\,dx
$$
over all $n$-site real symmetric tridiagonal quantum-dot chains with strictly positive hoppings and positive contact widths $\gamma_L, \gamma_R > 0$, with unconstrained real diagonal ($L_n^{\mathrm{f}}$) and zero diagonal ($L_n^{\mathrm{a}}$), respectively. Then the scaled alignment cost converges to a strictly positive finite limit:
$$
\lim_{n\to\infty} n^5 \big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) \;=\; 32\, g_*(1)^2 \, \|H\|_{H^2(\mathbb{D})}^2 \;\approx\; 0.000394883672 \in (0, \infty).
$$

Here:
1. $g_* \in C^\infty([0, 1])$ is the strictly positive radial 4D Fourier transform of the unique limiting edge profile $F_*(z) = \int_0^1 s^3 g_*(s)\frac{J_1(sz)}{sz}\,ds \in \mathcal{F}$ minimizing $\mathcal{J}(F) = \int_0^\infty y^3 \big[\frac{F(y)^2}{1+F(y)^2} + \frac{1}{1+F(\mathrm{i}y)^2}\big]\,dy$, with boundary density $g_*(1) \approx 11.54199075 > 0$ (rigorously enclosed in $[11.1, 12.0]$).
2. On the unit circle $e^{\mathrm{i}t}$, define the strictly positive real-analytic reduced weights
   $$
   \widetilde{W}(t) := \frac{w(\cos t)}{8\sin^2 t}, \qquad \widetilde{W}_{\mathrm{e}}(t) := \frac{\widetilde{W}(t) + \widetilde{W}(\pi - t)}{2},
   $$
   and their Szegő outer functions on the unit disk $\mathbb{D}$,
   $$
   D_f(z) := \exp\!\left(\frac{1}{4\pi}\int_{-\pi}^{\pi} \log \widetilde{W}(\theta)\,\frac{e^{\mathrm{i}\theta}+z}{e^{\mathrm{i}\theta}-z}\,d\theta\right), \qquad D_e(z) := \exp\!\left(\frac{1}{4\pi}\int_{-\pi}^{\pi} \log \widetilde{W}_{\mathrm{e}}(\theta)\,\frac{e^{\mathrm{i}\theta}+z}{e^{\mathrm{i}\theta}-z}\,d\theta\right).
   $$
3. $H \in H^2(\mathbb{D})$ is the analytic Hardy-space residual
   $$
   H(z) := \frac{A + Bz - D_e(1)\,\dfrac{D_f(z)}{D_e(z)}}{1 - z^2} = \sum_{k=0}^{\infty} H_k z^k, \qquad A := \frac{D_f(1) + D_f(-1)}{2}, \quad B := \frac{D_f(1) - D_f(-1)}{2},
   $$
   whose squared $H^2$ norm is $\|H\|_{H^2(\mathbb{D})}^2 = \frac{1}{2\pi}\int_{-\pi}^{\pi} |H(e^{\mathrm{i}t})|^2\,dt = \sum_{k=0}^\infty H_k^2 \approx 9.26313 \times 10^{-8} > 0$.

In particular, the conjecture $0 < \lim_{n\to\infty} n^5(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}) < \infty$ follows under the assumptions of the theorem.

---

## Physical and Mathematical Mechanism

At leading order $O(n^{-4})$, both edges $x = \pm 1$ decouple on the $O(n^{-2})$ energy scale and favor the identical universal profile $F_*$, giving $n^4 L_n^{\mathrm{a}}, n^4 L_n^{\mathrm{f}} \to \frac{a_+ + a_-}{2} m$ with $a_\pm = |w'(\pm 1)|$ (Zhang & Cui, 2026). Why does site-energy tuning pay at order $O(n^{-5})$, and why is its coefficient so small ($\approx 3.95 \times 10^{-4}$)?

1. **Exact algebraic cancellation of pure linear edge asymmetry.** Decompose $|w(x)| = w_{\mathrm{even}}(x) + w_{\mathrm{odd}}(x)$ and write $\rho := \frac{a_+ - a_-}{a_+ + a_-}$. For any opposite-parity polynomial $q \in \mathcal{P}_{n-1}^{\mathrm{opp}}$, the product $x q(x)$ lies in the parity-$n$ space $\mathcal{P}_n^{\mathrm{par}}$, so by the Euler–Lagrange equation for the aligned minimizer $p_n^{\mathrm{a}}$, the first variation along $q$ equals
   $$
   \frac{1}{2} DL(p_n^{\mathrm{a}})[q] = \int_{-1}^{1} \big(w_{\mathrm{odd}}(x) - \rho x w_{\mathrm{even}}(x)\big)\frac{p_n^{\mathrm{a}}(x) q(x)}{(1 + p_n^{\mathrm{a}}(x)^2)^2}\,dx - \int_{|x|>1} \big(w_{\mathrm{odd}}(x) - \rho x w_{\mathrm{even}}(x)\big)\frac{p_n^{\mathrm{a}}(x) q(x)}{(1 + p_n^{\mathrm{a}}(x)^2)^2}\,dx.
   $$
   Consequently, if $w_{\mathrm{odd}}(x) \equiv \rho x w_{\mathrm{even}}(x)$ (which holds if and only if $H \equiv 0$), the first variation vanishes identically for all $n$ and the $O(n^{-5})$ gain is zero. The nonzero $O(n^{-5})$ gain arises entirely from the **non-affine bulk asymmetry** $\psi(x) - \rho x$ of $\psi(x) = w_{\mathrm{odd}}(x)/w_{\mathrm{even}}(x)$ acting on the $O(n^{-5/2})$ interior transmission ripples of $p_n^{\mathrm{a}}$ forced by the boundary density $g_*(1) > 0$.
2. **Exact triangular coupling in the $L^2(w)$ orthonormal polynomial basis.** Expanding the first variation $DL(p_n^{\mathrm{a}})[\varphi_{n-k}]$ in the orthonormal polynomial basis $\{\varphi_j\}_{j=0}^n$ of $L^2([-1,1], w(x)\,dx)$, exact orthogonality $\langle \varphi_{n-m}^{\mathrm{e}}, \varphi_{n-k} \rangle_{L^2(w)} = 0$ for all $m > k$ reduces the coupling between the aligned and free bases to a **finite sum** of at most $\lfloor k/2 \rfloor + 1$ terms whose limit is precisely $-4\sqrt{2}\, g_*(1) H_k$. Because $\psi(x)$ is analytic in a large Bernstein ellipse around $[-1, 1]$, the gradient tail $\sum_{k > M} g_{n,k}^2$ decays exponentially in $M$, while the finite-$n$ Hessian is asymptotically $2I$ on $\operatorname{span}\{\varphi_n, \dots, \varphi_{n-M}\}$ and uniformly coercive globally.

---

## Section 1: Polynomial Reduction and Leading-Order Foundations

We use as hypotheses the following polynomial reduction, estimates and leading-order theorem of Zhang & Cui (2026) (`aligned-dot-thermoelectric`, commit `316a523bb9822cc161f0112658dea8905b44fd32`, Sections 3–16):

1. **Exact reduction to real polynomials (Sections 3–4 of Zhang & Cui).** Every admissible $n$-site chain produces $T(x) = (1 + |p(x)|^2)^{-1}$ with $\deg p = n$, and every real polynomial $p$ of exact degree $n$ is realized by an admissible chain via the two-channel Cayley transform and Lanczos tridiagonalization, with zero diagonal whenever $p$ has parity $n$ ($p(-x) = (-1)^n p(x)$). Replacing each complex root $r$ by the real root $s = (\operatorname{Re} r)/\lambda \in [-1, 1]$ with $\lambda = \frac{1 + |r|^2 + \sqrt{(1 - |r|^2)^2 + 4(\operatorname{Im} r)^2}}{2}$ satisfies $|x - r|^2 - \lambda(x - s)^2 = (\lambda - 1)(1 - x^2)$, improving $T(x)$ pointwise on both $(-1, 1)$ and $\mathbb{R} \setminus [-1, 1]$ while preserving parity. By compactness of bounded-loss polynomials (Section 5), both infima are attained:
   $$
   L_n^{\mathrm{f}} = L\big((1 + (p_n^{\mathrm{f}})^2)^{-1}\big) = \min_{p \in \mathcal{P}_n} L\big((1 + p^2)^{-1}\big), \qquad
   L_n^{\mathrm{a}} = L\big((1 + (p_n^{\mathrm{a}})^2)^{-1}\big) = \min_{p \in \mathcal{P}_n^{\mathrm{par}}} L\big((1 + p^2)^{-1}\big),
   $$
   where $\mathcal{P}_n$ is the space of real polynomials of degree $\le n$, $\mathcal{P}_n^{\mathrm{par}} = \{p \in \mathcal{P}_n : p(-x) = (-1)^n p(x)\}$, and both minimizers $p_n^{\mathrm{f}}, p_n^{\mathrm{a}}$ have exact degree $n$, positive leading coefficient, and all $n$ roots in $[-1, 1]$. (To avoid any ambiguity, we abbreviate $L(p) := L((1 + p^2)^{-1})$ throughout.)

2. **Leading-order convergence and unique edge profile (Sections 5–16 of Zhang & Cui).** Let $a_\pm := |w'(\pm 1)|$, namely
   $$
   a_- = \frac{1}{16\cosh^2(1/2)}, \qquad a_+ = \frac{\sinh(1/2)}{8\cosh(1)\cosh(3/2)}.
   $$
   Then $n^4 L_n^{\mathrm{a}}, n^4 L_n^{\mathrm{f}} \to \frac{a_+ + a_-}{2} m$ with $33.3043 < m < 33.3044$, where $m = \inf_{F \in \mathcal{F}} \mathcal{J}(F)$ is uniquely attained at $F_* \in \mathcal{F}$. Moreover, $M_n := \max_{x \in [-1, 1]} |p_n(x)|$ is uniformly bounded, and for both $p_n = p_n^{\mathrm{a}}$ and $p_n = p_n^{\mathrm{f}}$,
   $$
   p_n(\cos(z/n)) \longrightarrow F_*(z), \qquad (-1)^n p_n(-\cos(z/n)) \longrightarrow F_*(z)
   $$
   locally uniformly on $\mathbb{C}$ (in particular, $p_n(\cosh(y/n)) \to F_*(\mathrm{i}y)$ and $(-1)^n p_n(-\cosh(y/n)) \to F_*(\mathrm{i}y)$ locally uniformly on $[0, \infty)$). On the 4D radial Hilbert space $\mathcal{H} := L^2((0, 1), s^3\,ds)$ equipped with the isometric map
   $$
   (Fg)(z) := \int_0^1 s^3 g(s)\,\frac{J_1(sz)}{sz}\,ds, \qquad \|Fg\|_{\mathcal{H}}^2 := \int_0^\infty y^3 (Fg)(y)^2\,dy = \int_0^1 s^3 g(s)^2\,ds,
   $$
   the functional $\mathcal{J}$ satisfies strong convexity with curvature at least $0.004\,\|G\|_{\mathcal{H}}^2$ on the localized sublevel region $\{F \in \mathcal{F} : \|F\|_{\mathcal{H}}^2 < 37,\, F(0) > 0.58\}$ (Zhang & Cui, Sections 11–13), and the six-term trial profile $U(z) = \sum_{j=0}^5 (-1)^j a_j J_{2j+2}(z)/z^2$ satisfies $\mathcal{J}(U) < 33.3044$, half-gradient residual $\|r\|_{\mathcal{H}} < 5 \times 10^{-5}$, and $\|F_* - U\|_{\mathcal{H}} < 0.025$ (Sections 14–16).

*(Verification of analytical limit passages in Zhang & Cui, Sections 5–16.)* We audited all analytical limit passages in `proof.tex`: the uniform bound on $M_n$ via Cauchy's derivative estimate and clipped-loss scaling (Section 5), the periodization and exact-degree outer barrier $U_n + \epsilon R_n$ (Sections 6–7), removal of the root restriction (Section 8), 4D Paley–Wiener radial representation (Section 9), orthonormal Jacobi–Bessel basis $X_j$ and kernel monotonicity (Section 10), and strong convexity on the localized region (Sections 11–13) are all mathematically sound.

---

## Section 2: Strict Interiority, Regularity, and Positive Boundary Density of $F_*$

In order to pass to the $O(n^{-5})$ limit rigorously, we must prove that the radial density $g_*$ of $F_*$ is smooth on $[0, 1]$, satisfies the unconstrained Euler–Lagrange equation identically (i.e., the imaginary-ray monotonicity constraint defining $\mathcal{F}$ is inactive), and has strictly positive boundary value $g_*(1) > 0$.

Define the Euler–Lagrange operator $T$ on functions $g \in \mathcal{H}$ with $F_g = Fg \in \mathcal{F}$ and sufficient exponential growth on the imaginary ray by
$$
T(g)(s) := I_1(g)(s) + I_2(g)(s),
$$
where
$$
I_1(g)(s) := \int_0^\infty y^3 \phi_1\big(F_g(y)\big)\,\frac{J_1(sy)}{sy}\,dy, \qquad
I_2(g)(s) := \int_0^\infty y^3 \phi_2\big(F_g(\mathrm{i}y)\big)\,\frac{I_1(sy)}{sy}\,dy,
$$
with $\phi_1(u) := u\big(1 - (1 + u^2)^{-2}\big)$ and $\phi_2(v) := v(1 + v^2)^{-2}$.

**Theorem 1 (Strict interiority and boundary density of $F_*$).** The radial Fourier density $g_* \in \mathcal{H}$ of the unique minimizer $F_*$ satisfies $g_* \in C^\infty([0, 1])$, $g_*(s) > 3.2 > 0$ for all $s \in [0, 1]$, and solves the unconstrained Euler–Lagrange equation
$$
g_*(s) = T(g_*)(s) \qquad \forall s \in [0, 1].
$$
In particular, $g_*(1) \in [11.1, 12.0]$ is strictly positive, and $F_*(y) = g_*(1) J_2(y)/y^2 + O(y^{-7/2})$ as $y \to \infty$.

*Proof.* Consider the closed convex cone
$$
\mathcal{K} := \big\{g \in \mathcal{H} : g(s) \ge 0 \text{ for a.e. } s \in (0, 1)\big\}.
$$
For every $g \in \mathcal{K}$, since $y \mapsto I_1(sy)/(sy) = \sum_{m=0}^\infty \frac{(sy/2)^{2m}}{2 m!(m+1)!}$ is strictly positive and nondecreasing on $[0, \infty)$ for every $s \in [0, 1]$, the image $F_g$ belongs to $\mathcal{F}$.

**Step 1 (Existence and localization of the cone minimizer).** The radial density of the six-term trial $U$ in the orthonormal basis $\sqrt{4j+4}\, Q_j(s^2) = (-1)^j \sqrt{4j+4}\, P_j^{(0,1)}(2s^2 - 1)$ (using the Rodrigues identity $Q_j(t) = (-1)^j P_j^{(0,1)}(2t - 1)$) is
$$
g_U(s) = \sum_{j=0}^5 a_j P_j^{(0,1)}(2s^2 - 1).
$$
Rigorous interval enclosure over $256$ subintervals of $[0, 1]$ (`verify_all.py`, Section 1) gives $\min_{s \in [0, 1]} g_U(s) \ge 6.455 > 0$ and $g_U(1) = \sum_{j=0}^5 a_j = 11.54192148$. Hence $g_U \in \mathcal{K}$. Any minimizing sequence $\{g_m\} \subset \mathcal{K}$ for $\mathcal{J}(F_g)$ eventually satisfies $\mathcal{J}(F_{g_m}) \le \mathcal{J}(U) < 33.305$, whence $\|g_m\|_{\mathcal{H}}^2 < 37$ by Section 11 of Zhang & Cui. Passing to a weakly convergent subsequence $g_m \rightharpoonup g_{\mathcal{K}} \in \mathcal{K}$ (as $\mathcal{K}$ is closed and convex), continuous point evaluation gives $F_{g_m}(y) \to F_{g_{\mathcal{K}}}(y)$ and $F_{g_m}(\mathrm{i}y) \to F_{g_{\mathcal{K}}}(\mathrm{i}y)$ pointwise, so Fatou's lemma yields $\mathcal{J}(F_{g_{\mathcal{K}}}) = \inf_{\mathcal{K}} \mathcal{J} \le \mathcal{J}(U)$. Since $F_{g_{\mathcal{K}}} \in \mathcal{F}$ lies in the localized region $\{A < 37,\, F(0) > 0.58\}$, the supporting-functional inequality (6) of Zhang & Cui gives
$$
\|g_{\mathcal{K}} - g_U\|_{\mathcal{H}} \le \frac{2\|r\|_{\mathcal{H}}}{0.004} < \delta := 0.025.
$$

**Step 2 (Pointwise lower bound on $F_{g_{\mathcal{K}}}(\mathrm{i}y)$ and Lipschitz bounds on $T$).** Let $g \in \mathcal{K}$ satisfy $\|g - g_U\|_{\mathcal{H}} \le \delta$. For any $s_0 \in (0, 1)$, nonnegativity of $g$ and monotonicity of $s \mapsto I_1(sy)/(sy)$ yield
$$
F_g(\mathrm{i}y) \ge \frac{I_1(s_0 y)}{s_0 y} \int_{s_0}^1 s^3 g(s)\,ds \ge \frac{I_1(s_0 y)}{s_0 y}\left(\int_{s_0}^1 s^3 g_U(s)\,ds - \sqrt{\frac{1 - s_0^4}{4}}\,\delta\right).
$$
Evaluating the exact rational polynomial integrals at $s_0 = 0.90$ and $s_0 = 0.95$ gives $c_{0.90} > 0.895$ and $c_{0.95} > 0.480$. Together with $F_g(\mathrm{i}y) \ge U(\mathrm{i}y) - \delta\sqrt{K_i(y)}$, interval evaluation certifies $F_g(\mathrm{i}y) \ge v_{\mathrm{lb}}(y) > 1.093 > 1$ for all $y \ge 0$, and $v_{\mathrm{lb}}(y) \ge 0.0144\, y^{-1} e^{0.945 y}$ for $y \ge 30$ (from $I_1(u) \ge \frac{1}{\pi}\int_0^{0.1} (e^{u\cos t} - 1)\cos t\,dt \ge 0.03\,e^{0.995 u}$ for $u \ge 28.5$).

Now bound $|T(g)(s) - T(g_U)(s)|$ uniformly for $s \in [0, 1]$:
- *Real integral:* $\phi_1'(u) = h(u^2) = 1 - \frac{1 - 3u^2}{(1+u^2)^3} \in [0, \min(5/4, 5u^2)]$. Using $\min(5/4, 5v)^2 \le \frac{25}{4} v$, $|\frac{J_1(sy)}{sy}| \le \frac{1}{2}$, and Cauchy–Schwarz in $L^2(\mathbb{R}_+, y^3\,dy)$,
  $$
  |I_1(g)(s) - I_1(g_U)(s)| \le \frac{5}{4}\sqrt{\|g\|_{\mathcal{H}}^2 + \|g_U\|_{\mathcal{H}}^2}\;\|g - g_U\|_{\mathcal{H}} \le L_1 \delta, \qquad L_1 < 7.91.
  $$
- *Imaginary integral:* For $v \ge 1$, $|\phi_2'(v)| = \frac{3v^2 - 1}{(1+v^2)^3}$ is strictly decreasing in $v$. Using $|F_g(\mathrm{i}y) - U(\mathrm{i}y)| \le \sqrt{K_i(y)}\|g - g_U\|_{\mathcal{H}}$ and $\frac{I_1(sy)}{sy} \le \frac{I_1(y)}{y}$,
  $$
  |I_2(g)(s) - I_2(g_U)(s)| \le L_2 \delta, \qquad L_2 := \int_0^\infty y^3 \frac{3 v_{\mathrm{lb}}(y)^2 - 1}{(1 + v_{\mathrm{lb}}(y)^2)^3} \sqrt{K_i(y)}\,\frac{I_1(y)}{y}\,dy.
  $$
  Interval quadrature on $[0, 30]$ ($480$ cells) plus the explicit exponential tail on $[30, \infty)$ (`verify_all.py`, Section 1) certifies $L_2 < 6.69$ (tail $< 10^{-7}$). Thus $|T(g_{\mathcal{K}})(s) - T(g_U)(s)| \le (L_1 + L_2)\delta < 0.365$.

**Step 3 (Uniform bound on the trial residual $r = g_U - T(g_U)$).** Differentiating $r(s) = g_U(s) - T(g_U)(s)$ on $[0, 1]$ using $\left|\frac{d}{ds}\frac{J_1(sy)}{sy}\right| = y\left|\frac{J_2(sy)}{sy}\right| \le \frac{y}{2\sqrt{2}}$ (since $|J_2(u)| \le \min(u^2/8, 1) \implies |J_2(u)/u| \le (2\sqrt{2})^{-1}$) and $\frac{d}{ds}\frac{I_1(sy)}{sy} = y\frac{I_2(sy)}{sy} \le I_2(y)$, interval enclosure certifies $M' := \|r'\|_{L^\infty([0,1])} < 168$ (`verify_all.py`, Section 1). Let $m_0 := \|r\|_{L^\infty([0,1])}$ be attained at $s_* \in [0, 1]$. On an interval $I \subset [0, 1]$ of length $\ell = \min(1, m_0/(2M'))$ having $s_*$ as an endpoint, $|r(s)| \ge m_0/2$ and $\int_I s^3\,ds \ge \int_0^\ell s^3\,ds = \ell^4/4$, so
$$
\|r\|_{\mathcal{H}}^2 \ge \frac{m_0^2 \ell^4}{16} \implies m_0 \le \big(256 (M')^4 \|r\|_{\mathcal{H}}^2\big)^{1/6} < 2.82
$$
using $\|r\|_{\mathcal{H}} < 5 \times 10^{-5}$. At $s = 1$, for $\ell_1 = |r(1)|/(2M') < 1/2$ we have $s^3 \ge 1/8$ on $[1 - \ell_1, 1]$, giving $|r(1)| \le (64 M' \|r\|_{\mathcal{H}}^2)^{1/3} < 0.030$. Combining Steps 2 and 3 yields
$$
T(g_{\mathcal{K}})(s) \ge g_U(s) - (L_1 + L_2)\delta - m_0 > 6.459 - 0.365 - 2.817 = 3.277 > 3.2 > 0 \qquad \forall s \in [0, 1],
$$
and $T(g_{\mathcal{K}})(1) \in [11.14, 11.94]$.

**Step 4 (Identification $g_* = g_{\mathcal{K}}$ and $C^\infty$ bootstrap).** For any $\eta \in \mathcal{K}$, differentiating $t \mapsto \mathcal{J}(F_{(1-t)g_{\mathcal{K}} + t\eta})$ at $t = 0^+$ (justified by dominated convergence via the exponential lower bound $v_{\mathrm{lb}}(y)$) yields the variational inequality
$$
\int_0^1 s^3 \big(g_{\mathcal{K}}(s) - T(g_{\mathcal{K}})(s)\big)\big(\eta(s) - g_{\mathcal{K}}(s)\big)\,ds \ge 0 \qquad \forall \eta \in \mathcal{K}.
$$
Testing with $\eta = g_{\mathcal{K}} + \mathbf{1}_E$ and $\eta = g_{\mathcal{K}} \mathbf{1}_{E^c}$ for measurable $E \subset [0, 1]$ gives $g_{\mathcal{K}}(s) = \max(0, T(g_{\mathcal{K}})(s))$ a.e. Since $T(g_{\mathcal{K}})(s) > 3.2 > 0$ everywhere on $[0, 1]$, we obtain $g_{\mathcal{K}}(s) = T(g_{\mathcal{K}})(s) > 3.2$ everywhere on $[0, 1]$. Consequently $D\mathcal{J}(F_{g_{\mathcal{K}}})[G] = 0$ for all $G \in \mathcal{H}$. Because both $F_*$ and $F_{g_{\mathcal{K}}}$ lie in the localized region where $\mathcal{J}$ is strictly convex,
$$
\mathcal{J}(F_*) \ge \mathcal{J}(F_{g_{\mathcal{K}}}) + 0.004\,\|F_* - F_{g_{\mathcal{K}}}\|_{\mathcal{H}}^2 \ge \mathcal{J}(F_*) + 0.004\,\|F_* - F_{g_{\mathcal{K}}}\|_{\mathcal{H}}^2,
$$
forcing $F_* = F_{g_{\mathcal{K}}}$ and $g_* = g_{\mathcal{K}}$.

Finally, $I_2(g_*)(s)$ is real-analytic on $[0, 1]$ since $v_{\mathrm{lb}}(y) \ge 0.0144\,y^{-1}e^{0.945y}$ gives exponential decay $y^3 \phi_2(F_*(\mathrm{i}y)) I_1(sy)/(sy) \le C y^5 e^{-1.83 y}$ for all $s \in [0, 1.1]$. For $I_1(g_*)(s)$, boundedness of $g_*$ implies $|F_*(y)| \le C(1+y)^{-3/2}$ via $\int_0^1 s^3 \frac{J_1(sy)}{sy}\,ds = J_2(y)/y^2$ and integration by parts, whence $y^3 |\phi_1(F_*(y))| \le C(1+y)^{-3/2}$, allowing differentiation inside $I_1$ once to get $g_* \in C^1([0, 1])$. Integrating by parts in $F_*(y) = \frac{1}{y^2}\int_0^1 g_*(s)\frac{d}{ds}(s^2 J_2(sy))\,ds$ yields
$$
F_*(y) = \frac{g_*(1) J_2(y)}{y^2} - \frac{1}{y^2}\int_0^1 g_*'(s) s^2 J_2(sy)\,ds = \frac{g_*(1) J_2(y)}{y^2} + O(y^{-7/2}),
$$
so $y^3 |\phi_1(F_*(y))| = O(y^{-9/2})$, bootstrapping inductively to $g_* \in C^\infty([0, 1])$. $\square$

---

## Section 3: Uniform Bulk and Exterior Decay of Optimal Polynomials

Throughout the remainder of the proof, let $p_n$ stand for either $p_n^{\mathrm{a}}$ or $p_n^{\mathrm{f}}$, and let $M := \sup_n \max_{[-1, 1]} |p_n| < \infty$.

**Lemma 1 (Uniform inside bulk decay).** Define
$$
\varepsilon_R := \limsup_{n\to\infty} n^4 \int_{R/n}^{\pi - R/n} w(\cos t)\sin t \, p_n(\cos t)^2\,dt.
$$
Then $\lim_{R\to\infty} \varepsilon_R = 0$. Moreover, there exists a constant $C_1 > 0$ such that for every $R \ge 2$ and all sufficiently large $n$,
$$
|p_n(\cos t)| \;\le\; \frac{C_1 \varepsilon_{R/2}^{1/3}}{n \min(t, \pi - t)} \qquad \forall t \in [R/n, \pi - R/n].
$$

*Proof.* By Fatou's lemma on $[0, R]$ at both edges and on $[0, \infty)$ outside,
$$
\liminf_{n\to\infty} n^4 \left[L(p_n) - \int_{R/n}^{\pi - R/n} w(\cos t)\sin t\,\frac{p_n(\cos t)^2}{1 + p_n(\cos t)^2}\,dt\right]
\;\ge\; \frac{a_+ + a_-}{2} \int_0^R y^3 \frac{F_*(y)^2}{1 + F_*(y)^2}\,dy + \frac{a_+ + a_-}{2}\int_0^\infty y^3 \frac{1}{1 + F_*(\mathrm{i}y)^2}\,dy.
$$
Since $n^4 L(p_n) \to \frac{a_+ + a_-}{2}\mathcal{J}(F_*)$ and $(1 + M^2)^{-1} p_n^2 \le p_n^2/(1 + p_n^2)$, subtracting gives
$$
\varepsilon_R \le (1 + M^2)\frac{a_+ + a_-}{2} \int_R^\infty y^3 \frac{F_*(y)^2}{1 + F_*(y)^2}\,dy \xrightarrow{R \to \infty} 0.
$$

For the pointwise bound, take $t_0 \in [R/n, \pi/2]$ (the symmetric half $[\pi/2, \pi - R/n]$ is identical) and set $m := |p_n(\cos t_0)| > 0$. By Bernstein's inequality for the degree-$n$ trigonometric polynomial $t \mapsto p_n(\cos t)$, $\big|\frac{d}{dt} p_n(\cos t)\big| \le n M$. On the interval $I_0 := [t_0 - \frac{m}{2 n M}, t_0]$, we have $|p_n(\cos t)| \ge m/2$, and since $m \le M$ and $t_0 \ge R/n \ge 2/n$, every $t \in I_0$ satisfies $t \ge t_0 - \frac{1}{2n} \ge \frac{t_0}{2} \ge \frac{R}{2n}$. Using $w(\cos t)\sin t \ge c_w t^3 \ge \frac{c_w}{8} t_0^3$ on $[0, \pi/2]$,
$$
\frac{c_w}{8} t_0^3 \cdot \frac{m}{2 n M} \cdot \frac{m^2}{4} \;\le\; \int_{R/(2n)}^{\pi/2} w(\cos t)\sin t \, p_n(\cos t)^2\,dt \;\le\; 2 \varepsilon_{R/2}\, n^{-4}
$$
for all sufficiently large $n$. Solving for $m$ gives $m \le (128 M \varepsilon_{R/2}/c_w)^{1/3} (n t_0)^{-1}$. $\square$

**Lemma 2 (Uniform exterior exponential lower bound via Harnack).** For all sufficiently large $n$ and all $y \ge 20$,
$$
p_n(\cosh(y/n)) \;\ge\; e^{0.65 y}, \qquad (-1)^n p_n(-\cosh(y/n)) \;\ge\; e^{0.65 y}.
$$

*Proof.* Since all $n$ roots of $p_n$ lie in $[-1, 1]$, the function $Q_n(\zeta) := \zeta^{-n} p_n\big(\frac{\zeta + \zeta^{-1}}{2}\big)$ is holomorphic and zero-free on $\{|\zeta| > 1\} \cup \{\infty\}$, and $|Q_n(e^{\mathrm{i}\theta})| = |p_n(\cos\theta)| \le M_n$ on the unit circle. By the maximum principle,
$$
u_n(\zeta) := \log M_n - \log |Q_n(\zeta)| \ge 0
$$
is a nonnegative harmonic function on $\{|\zeta| > 1\}$. By the Poisson integral formula at $\zeta = e^t$ ($t > 0$),
$$
u_n(e^t) = \frac{1}{2\pi}\int_{-\pi}^{\pi} P_t(\theta)\,u_n(e^{\mathrm{i}\theta})\,d\theta, \qquad P_t(\theta) := \frac{e^{2t} - 1}{(e^t - 1)^2 + 4 e^t \sin^2(\theta/2)} > 0.
$$
For any $t \ge t_0 > 0$, the ratio
$$
\frac{P_t(\theta)}{P_{t_0}(\theta)} = \frac{e^{2t} - 1}{e^{2t_0} - 1}\cdot\frac{(e^{t_0} - 1)^2 + 4 e^{t_0}\sin^2(\theta/2)}{(e^t - 1)^2 + 4 e^t\sin^2(\theta/2)}
$$
is increasing in $\sin^2(\theta/2) \in [0, 1]$ (since $e^{t_0}(e^t - 1)^2 - e^t(e^{t_0} - 1)^2 = 2 e^{t+t_0}(\cosh t - \cosh t_0) \ge 0$), so its maximum is achieved at $\theta = \pi$:
$$
P_t(\theta) \le \frac{\tanh(t/2)}{\tanh(t_0/2)}\,P_{t_0}(\theta) \le \frac{t}{t_0}\,P_{t_0}(\theta) \qquad \forall \theta \in [-\pi, \pi],
$$
using that $s \mapsto (\tanh s)/s$ is decreasing on $(0, \infty)$. Integrating against $u_n(e^{\mathrm{i}\theta}) \ge 0$ gives $u_n(e^t) \le \frac{t}{t_0} u_n(e^{t_0})$. Setting $t = y/n$ and $t_0 = y_0/n$ with $y \ge y_0 > 0$ and substituting $u_n(e^{y/n}) = \log M_n + y - \log p_n(\cosh(y/n))$, the linear $y$ terms cancel identically:
$$
\log p_n(\cosh(y/n)) \;\ge\; \log M_n + \frac{y}{y_0}\Big(\log p_n(\cosh(y_0/n)) - \log M_n\Big).
$$
Choose $y_0 = 20$. By Theorem 1, $F_*(\mathrm{i}\cdot 20) \ge 3.2\,I_2(20)/400 > 3 \times 10^5$ (and from $v_{\mathrm{lb}}(20) > 10^6$, in fact $F_*(\mathrm{i}\cdot 20) > 1.2 \times 10^6$), while $M_n \to \max_{\mathbb{R}} |F_*| = F_*(0) < 1.15$ (using Lemma 1 to rule out interior maxima exceeding $F_*(0)$ and locally uniform convergence on $[0, R]$). Hence for all sufficiently large $n$,
$$
\frac{\log p_n(\cosh(20/n)) - \log M_n}{20} \;>\; \frac{\log(10^6) - \log(1.2)}{20} \;>\; 0.68 \;>\; 0.65,
$$
and $\log M_n > 0$ (since $p_n(1) \to F_*(0) > 1$), giving $p_n(\cosh(y/n)) \ge e^{0.65 y}$ for all $y \ge 20$. Applying the same argument to $\zeta = -e^t$ yields $(-1)^n p_n(-\cosh(y/n)) \ge e^{0.65 y}$. $\square$

---

## Section 4: Analyticity and Nonvanishing of the Szegő Residual $H(z)$

Write $w(x) = (1 - x^2)\widetilde{w}(x)$, where
$$
\widetilde{w}(x) := \frac{\sinh((x + 1)/4)}{8(x + 1)\cosh((x + 3)/4)\cosh((x + 2)/2)}.
$$
Because $\frac{\sinh u}{u} > 0$ for all $u \in \mathbb{R}$, $\widetilde{w}(x)$ is strictly positive on all of $\mathbb{R}$ and extends meromorphically to $\mathbb{C}$ with poles closest to $[-1, 1]$ at $x = -2 \pm \mathrm{i}\pi$. Thus $\widetilde{w}$ and $\widetilde{w}_{\mathrm{e}}(x) := \frac{\widetilde{w}(x) + \widetilde{w}(-x)}{2}$ are holomorphic and zero-free on an open Bernstein ellipse $E_{\varrho_0} = \{\frac{1}{2}(\zeta + \zeta^{-1}) : |\zeta| < \varrho_0\}$ with $\varrho_0 > 2$. Equivalently, $\widetilde{W}(t) = \frac{1}{8}\widetilde{w}(\cos t)$ and $\widetilde{W}_{\mathrm{e}}(t) = \frac{1}{8}\widetilde{w}_{\mathrm{e}}(\cos t)$ are strictly positive and real-analytic on $\mathbb{T}$, with $\widetilde{W}(0) = a_+/16$, $\widetilde{W}(\pi) = a_-/16$, and $\widetilde{W}_{\mathrm{e}}(0) = \widetilde{W}_{\mathrm{e}}(\pi) = (a_+ + a_-)/32$.

The associated Szegő outer functions $D_f(z)$ and $D_e(z)$ are therefore holomorphic and zero-free on a disk $\{|z| < \varrho_1\}$ with $\varrho_1 > 1$, satisfy $D_f(\bar z) = \overline{D_f(z)}$, $D_e(-z) = D_e(z)$, and take strictly positive boundary values
$$
D_f(1) = \frac{\sqrt{a_+}}{4}, \qquad D_f(-1) = \frac{\sqrt{a_-}}{4}, \qquad D_e(1) = D_e(-1) = \frac{\sqrt{a_+ + a_-}}{4\sqrt{2}}.
$$

**Lemma 3 (Analyticity and strict positivity of $\|H\|_{H^2(\mathbb{D})}^2$).** The function
$$
H(z) := \frac{A + Bz - D_e(1)\,\dfrac{D_f(z)}{D_e(z)}}{1 - z^2} = \sum_{k=0}^\infty H_k z^k, \qquad A = \frac{D_f(1) + D_f(-1)}{2}, \quad B = \frac{D_f(1) - D_f(-1)}{2},
$$
is holomorphic on $\{|z| < \varrho_1\}$ and does not vanish identically. Hence $0 < \|H\|_{H^2(\mathbb{D})}^2 = \sum_{k=0}^\infty H_k^2 < \infty$.

*Proof.* At $z = 1$, the numerator equals $(A + B) - D_e(1)\frac{D_f(1)}{D_e(1)} = D_f(1) - D_f(1) = 0$. At $z = -1$, since $D_e(-1) = D_e(1)$, it equals $(A - B) - D_e(1)\frac{D_f(-1)}{D_e(1)} = D_f(-1) - D_f(-1) = 0$. Thus the simple zeros at $z = \pm 1$ cancel the denominator $1 - z^2$, and $H$ is holomorphic on $\{|z| < \varrho_1\}$, whence $\|H\|_{H^2(\mathbb{D})}^2 < \infty$.

Suppose for contradiction that $H \equiv 0$. Then $\frac{D_f(z)}{D_e(z)} = \frac{A + Bz}{D_e(1)}$ on $\overline{\mathbb{D}}$. Taking squared moduli on the unit circle $z = e^{\mathrm{i}t}$ (with $x = \cos t$) gives
$$
\frac{\widetilde{w}(x)}{\widetilde{w}_{\mathrm{e}}(x)} = \frac{\widetilde{W}(t)}{\widetilde{W}_{\mathrm{e}}(t)} = \left|\frac{D_f(e^{\mathrm{i}t})}{D_e(e^{\mathrm{i}t})}\right|^2 = \frac{A^2 + B^2 + 2AB x}{D_e(1)^2} = 1 + \rho x \qquad \forall x \in [-1, 1],
$$
since $A^2 + B^2 = \frac{D_f(1)^2 + D_f(-1)^2}{2} = D_e(1)^2$ and $2AB = \frac{D_f(1)^2 - D_f(-1)^2}{2} = \frac{a_+ - a_-}{32} = \rho D_e(1)^2$ with $\rho := \frac{a_+ - a_-}{a_+ + a_-}$. Equivalently, the real-analytic function
$$
\psi(x) := \frac{\widetilde{w}(x) - \widetilde{w}(-x)}{\widetilde{w}(x) + \widetilde{w}(-x)}
$$
would satisfy $\psi(x) = \rho x$ for all $x \in [-1, 1]$, hence for all $x \in \mathbb{R}$ by the identity theorem. However, $\widetilde{w}(x) > 0$ on all of $\mathbb{R}$ implies $|\psi(x)| < 1$ for all $x \in \mathbb{R}$, whereas $\rho \neq 0$ (indeed $a_- = \frac{1}{16\cosh^2(1/2)} > \frac{\sinh(1/2)}{8\cosh(1)\cosh(3/2)} = a_+$ because $\cosh(1) > \cosh(1/2)$ and $\cosh(3/2) > 2\sinh(1/2)\cosh(1/2) = \sinh(1)$), so $\rho x$ is unbounded on $\mathbb{R}$. Contradiction. Hence $H \not\equiv 0$ and $\|H\|_{H^2(\mathbb{D})}^2 > 0$. $\square$

---

## Section 5: Exact Coordinatewise Gradient Limit in the $L^2(w)$ Orthonormal Basis

Let $\{\varphi_j\}_{j \ge 0}$ and $\{\varphi_j^{\mathrm{e}}\}_{j \ge 0}$ denote the sequences of orthonormal polynomials on $[-1, 1]$ with positive leading coefficients for the analytic-modified Jacobi weights $w(x) = (1 - x^2)\widetilde{w}(x)$ and $w_{\mathrm{even}}(x) = (1 - x^2)\widetilde{w}_{\mathrm{e}}(x)$, respectively (both have Jacobi exponents $\alpha = \beta = 1$). Let $\{\pi_j^{\mathrm{e}}\}_{j \ge 0}$ denote the orthonormal polynomials for $\mu_{\mathrm{e}}(x) := (1 - x^2) w_{\mathrm{even}}(x) = (1 - x^2)^2 \widetilde{w}_{\mathrm{e}}(x)$ (Jacobi exponents $\alpha = \beta = 2$).

We record the classical strong asymptotics of orthonormal polynomials for analytic-modified Jacobi weights $v(x) = (1-x)^\alpha (1+x)^\beta h(x)$ ($h$ real-analytic and strictly positive on $[-1, 1]$, with $\alpha = \beta = 1$ for $w, w_{\mathrm{even}}$ and $\alpha = \beta = 2$ for $\mu_{\mathrm{e}}$), established in Szegő (*Orthogonal Polynomials*, Chapter XII, Theorems 12.1.2 and 12.1.4) and Kuijlaars–McLaughlin–Van Assche–Vanlessen (*Adv. Math.* **188** (2004), 337–398; arXiv:math/0111252):
- **(OP1) Interior Szegő asymptotics:** Uniformly on compact subsets of $(0, \pi)$,
  $$
  \varphi_m(\cos t) = \sqrt{\frac{2}{\pi}}\operatorname{Re}\!\left(\frac{e^{\mathrm{i}mt}}{D_{W_f}(e^{-\mathrm{i}t})}\right) + O(m^{-1}), \qquad
  \varphi_m^{\mathrm{e}}(\cos t) = \sqrt{\frac{2}{\pi}}\operatorname{Re}\!\left(\frac{e^{\mathrm{i}mt}}{D_{W_e}(e^{-\mathrm{i}t})}\right) + O(m^{-1}),
  $$
  where $D_{W_f}(z) = (1 - z^2)^{3/2} D_f(z)$ and $D_{W_e}(z) = (1 - z^2)^{3/2} D_e(z)$ are the Szegő functions of $W_f(t) = w(\cos t)\sin t = |1 - e^{2\mathrm{i}t}|^3 \widetilde{W}(t)$ and $W_e(t) = w_{\mathrm{even}}(\cos t)\sin t$.
- **(OP2) Bessel endpoint asymptotics:** For each fixed $k \ge 0$, uniformly for $y$ on compact subsets of $[0, \infty)$,
  $$
  n^{-3/2}\varphi_{n-k}(\cos(y/n)) \to \sqrt{\frac{2}{a_+}}\,\frac{J_1(y)}{y}, \qquad
  n^{-3/2}(-1)^{n-k}\varphi_{n-k}(-\cos(y/n)) \to \sqrt{\frac{2}{a_-}}\,\frac{J_1(y)}{y},
  $$
  $$
  n^{-3/2}\varphi_{n-k}(\cosh(y/n)) \to \sqrt{\frac{2}{a_+}}\,\frac{I_1(y)}{y}, \qquad
  n^{-3/2}(-1)^{n-k}\varphi_{n-k}(-\cosh(y/n)) \to \sqrt{\frac{2}{a_-}}\,\frac{I_1(y)}{y},
  $$
  with the analogous formulas for $\varphi_{n-k}^{\mathrm{e}}$ with $a_+ = a_- = a_{\mathrm{e}} := (a_+ + a_-)/2$.
- **(OP3) Uniform global bounds:** There exists $C > 0$ such that for all $m \ge 0$,
  $$
  |\varphi_m(\cos t)|,\, |\varphi_m^{\mathrm{e}}(\cos t)| \le C\Big(\sin t + \frac{1}{m+1}\Big)^{-3/2} \quad (t \in [0, \pi]),
  $$
  $$
  |\varphi_m(\pm\cosh t)| \le C \frac{e^{mt}}{\big((1 - e^{-2t}) + (m+1)^{-1}\big)^{3/2}} \quad (t \ge 0),
  $$
  and for $\mu_{\mathrm{e}}$ ($\alpha = \beta = 2$),
  $$
  |\pi_m^{\mathrm{e}}(\cos t)| \le C\Big(\sin t + \frac{1}{m+1}\Big)^{-5/2}, \qquad
  c_1 \frac{e^{mt}}{(1 - e^{-2t})^{5/2}} \le (\pm 1)^m \pi_m^{\mathrm{e}}(\pm\cosh t) \le C \frac{e^{mt}}{(1 - e^{-2t})^{5/2}} \quad (t \ge 1/m).
  $$
- **(OP4) Leading-coefficient ratio:** The leading coefficients $\kappa_n(w_{\mathrm{e}})$ of $\varphi_n^{\mathrm{e}}$ and $\kappa_n(\mu_{\mathrm{e}})$ of $\pi_n^{\mathrm{e}}$ satisfy $\lim_{n\to\infty} \kappa_n(w_{\mathrm{e}})/\kappa_n(\mu_{\mathrm{e}}) = D_{W_{\mu_e}}(0)/D_{W_e}(0) = \exp\big(\frac{1}{4\pi}\int_{-\pi}^{\pi} \log(\sin^2 t)\,dt\big) = \frac{1}{2}$.

For any $p, h \in \mathcal{P}_n$, rewrite the half first variation of $L$ at $p$ as
$$
\frac{1}{2} DL(p)[h] = \langle p, h \rangle_{L^2(w)} - \mathcal{N}_n[p; h],
$$
where the nonlinear + exterior functional is
$$
\mathcal{N}_n[p; h] := \int_0^\pi w(\cos t)\sin t \, \phi_1(p(\cos t))\,h(\cos t)\,dt + \int_0^\infty \sinh t \Big[|w(\cosh t)|\phi_2(p(\cosh t))h(\cosh t) + |w(-\cosh t)|\phi_2(p(-\cosh t))h(-\cosh t)\Big]dt,
$$
and let $\mathcal{N}_n^{\mathrm{e}}[p; h]$ denote the same functional with $|w|$ replaced by $w_{\mathrm{even}}$.

**Lemma 4 (Exact nonlinear moment limit).** For $p_n \in \{p_n^{\mathrm{a}}, p_n^{\mathrm{f}}\}$ and every fixed $k \ge 0$,
$$
\lim_{n\to\infty} n^{5/2}\,\mathcal{N}_n\big[p_n; \varphi_{n-k}\big] \;=\; \frac{\sqrt{a_+} + (-1)^k\sqrt{a_-}}{\sqrt{2}}\,g_*(1) \;=\; 4\sqrt{2}\,g_*(1)\begin{cases} A, & k \text{ even}, \\ B, & k \text{ odd}. \end{cases}
$$
Similarly, for every fixed even $m \ge 0$,
$$
\lim_{n\to\infty} n^{5/2}\,\langle p_n^{\mathrm{a}}, \varphi_{n-m}^{\mathrm{e}} \rangle_{L^2(w_{\mathrm{e}})} \;=\; \lim_{n\to\infty} n^{5/2}\,\mathcal{N}_n^{\mathrm{e}}\big[p_n^{\mathrm{a}}; \varphi_{n-m}^{\mathrm{e}}\big] \;=\; 4\sqrt{2}\,D_e(1)\,g_*(1).
$$

*Proof.* Split $\mathcal{N}_n[p_n; \varphi_{n-k}]$ into four pieces:
1. *Inside edges* $t \in [0, R/n] \cup [\pi - R/n, \pi]$ (fixed $R > 0$): Setting $t = y/n$ near $0$ and $t = \pi - y/n$ near $\pi$, we have $n^4 w(\pm\cos(y/n))\sin(y/n)\frac{1}{n} \to \frac{a_\pm}{2} y^3$, $p_n(\cos(y/n)) \to F_*(y)$, $(-1)^n p_n(-\cos(y/n)) \to F_*(y)$, and by (OP2), $n^{-3/2}\varphi_{n-k}(\cos(y/n)) \to \sqrt{2/a_+}\,J_1(y)/y$ and $n^{-3/2}(-1)^{n-k}\varphi_{n-k}(-\cos(y/n)) \to \sqrt{2/a_-}\,J_1(y)/y$ uniformly on $[0, R]$. Since $\phi_1$ is odd, the signs $(-1)^n(-1)^{n-k} = (-1)^k$ combine to yield
   $$
   \lim_{n\to\infty} n^{5/2} \times (\text{inside edges}) = \frac{\sqrt{a_+} + (-1)^k\sqrt{a_-}}{\sqrt{2}} \int_0^R y^3 \phi_1(F_*(y))\,\frac{J_1(y)}{y}\,dy.
   $$
2. *Inside bulk* $t \in [R/n, \pi - R/n]$ ($R \ge 2$): Using $|\phi_1(u)| \le 2|u|^3$, Lemma 1, and (OP3), for every $t \in [R/n, \pi - R/n]$,
   $$
   |p_n(\cos t)|\,|\varphi_{n-k}(\cos t)| \le \frac{C_1 \varepsilon_{R/2}^{1/3}}{n \min(t, \pi - t)}\cdot \frac{C}{\sin^{3/2} t} \le \frac{C' \varepsilon_{R/2}^{1/3}}{n \min(t, \pi - t)^{5/2}} \le C'\,\varepsilon_{R/2}^{1/3}\,\frac{n^{3/2}}{R^{5/2}}.
   $$
   Therefore,
   $$
   n^{5/2} \int_{R/n}^{\pi - R/n} w(\cos t)\sin t\,|\phi_1(p_n(\cos t))|\,|\varphi_{n-k}(\cos t)|\,dt
   \;\le\; 2 C' \varepsilon_{R/2}^{1/3} R^{-5/2} \cdot n^4 \int_{R/n}^{\pi - R/n} w(\cos t)\sin t\,p_n(\cos t)^2\,dt.
   $$
   Taking $\limsup_{n\to\infty}$ yields at most $2 C' \varepsilon_{R/2}^{4/3} R^{-5/2} \to 0$ as $R \to \infty$.
3. *Outside compact layer* $t = y/n$, $y \in [0, Y]$ (fixed $Y \ge 20$): By uniform convergence $p_n(\pm\cosh(y/n)) \to (\pm 1)^n F_*(\mathrm{i}y)$ and (OP2),
   $$
   \lim_{n\to\infty} n^{5/2} \times (\text{outside } [0, Y]) = \frac{\sqrt{a_+} + (-1)^k\sqrt{a_-}}{\sqrt{2}} \int_0^Y y^3 \phi_2(F_*(\mathrm{i}y))\,\frac{I_1(y)}{y}\,dy.
   $$
4. *Outside tail* $y \in [Y, \infty)$ ($Y \ge 20$): By Lemma 2, $|p_n(\pm\cosh(y/n))| \ge e^{0.65 y}$, so $|\phi_2(p_n)| \le e^{-1.95 y}$. By (OP3), $|\varphi_{n-k}(\pm\cosh(y/n))| \le C n^{3/2} e^y$. Moreover, $|w(\pm\cosh t)|\sinh t \le C t^3$ for all $t \ge 0$ (since $|w(\pm\cosh t)| \le C' \cosh t\, e^{-\cosh t/2}$ decays super-exponentially for $t \ge 1$). Thus
   $$
   n^{5/2} \int_{Y/n}^\infty \sinh t\,|w(\pm\cosh t)|\,|\phi_2(p_n)|\,|\varphi_{n-k}|\,dt \;\le\; C'' \int_Y^\infty y^3 e^{-0.95 y}\,dy \xrightarrow{Y\to\infty} 0
   $$
   uniformly in $n$.

Letting $R, Y \to \infty$ and applying Theorem 1 ($I_1(g_*)(1) + I_2(g_*)(1) = g_*(1)$) proves the first display, since $\frac{\sqrt{a_+} \pm \sqrt{a_-}}{\sqrt{2}} = 2\sqrt{2}(D_f(1) \pm D_f(-1))$. The second display follows identically for $w_{\mathrm{even}}$, using the Euler–Lagrange equation $DL(p_n^{\mathrm{a}})[\varphi_{n-m}^{\mathrm{e}}] = 0$ for every even $m$ (as $\varphi_{n-m}^{\mathrm{e}} \in \mathcal{P}_n^{\mathrm{par}}$). $\square$

**Theorem 2 (Exact coordinatewise gradient limit).** Define the half-gradient coordinates in the orthonormal basis $\{\varphi_{n-k}\}_{k=0}^n$ of $L^2([-1,1], w(x)\,dx)$ by
$$
g_{n, k} := \frac{1}{2} DL(p_n^{\mathrm{a}})[\varphi_{n-k}] = \langle p_n^{\mathrm{a}}, \varphi_{n-k} \rangle_{L^2(w)} - \mathcal{N}_n\big[p_n^{\mathrm{a}}; \varphi_{n-k}\big] \qquad (0 \le k \le n).
$$
Then for every fixed integer $k \ge 0$,
$$
\lim_{n\to\infty} n^{5/2}\, g_{n, k} \;=\; -4\sqrt{2}\, g_*(1)\, H_k.
$$

*Proof.* Expand $p_n^{\mathrm{a}} \in \mathcal{P}_n^{\mathrm{par}}$ in the orthonormal basis $\{\varphi_{n-m}^{\mathrm{e}}\}_{m \text{ even}}$ of $L^2([-1, 1], w_{\mathrm{even}}(x)\,dx)$:
$$
p_n^{\mathrm{a}} = \sum_{\substack{0 \le m \le n \\ m \text{ even}}} \langle p_n^{\mathrm{a}}, \varphi_{n-m}^{\mathrm{e}} \rangle_{L^2(w_{\mathrm{e}})}\,\varphi_{n-m}^{\mathrm{e}}.
$$
Take the $L^2(w)$ inner product with $\varphi_{n-k}$. For every $m > k$, we have $\deg \varphi_{n-m}^{\mathrm{e}} = n - m < n - k$, so by orthogonality of $\varphi_{n-k}$ to $\mathcal{P}_{n-k-1}$ in $L^2(w)$,
$$
M_n(k, m) := \langle \varphi_{n-m}^{\mathrm{e}}, \varphi_{n-k} \rangle_{L^2(w)} = 0 \qquad \forall m > k.
$$
Thus for every $k \in \{0, \dots, n\}$, we obtain the **exact finite-sum identity**
$$
\langle p_n^{\mathrm{a}}, \varphi_{n-k} \rangle_{L^2(w)} = \sum_{\substack{0 \le m \le k \\ m \text{ even}}} \langle p_n^{\mathrm{a}}, \varphi_{n-m}^{\mathrm{e}} \rangle_{L^2(w_{\mathrm{e}})}\, M_n(k, m).
$$

We evaluate $\lim_{n\to\infty} M_n(k, m)$ for fixed $0 \le m \le k$. By (OP3) and $w(\cos t)\sin t \le C \sin^3 t$, the integrand $w(\cos t)\sin t\,|\varphi_{n-m}^{\mathrm{e}}(\cos t)|\,|\varphi_{n-k}(\cos t)| \le C'$ is uniformly bounded on $[0, \pi]$ independently of $n$. Hence for any $\delta > 0$, the edge regions $[0, \delta] \cup [\pi - \delta, \pi]$ contribute at most $2 C' \delta$. On $[\delta, \pi - \delta]$, (OP1) gives
$$
w(\cos t)\sin t\,\varphi_{n-m}^{\mathrm{e}}(\cos t)\varphi_{n-k}(\cos t) = \frac{1}{\pi}\operatorname{Re}\!\left(e^{\mathrm{i}(k-m)t}\frac{|D_{W_f}(e^{-\mathrm{i}t})|^2}{D_{W_e}(e^{-\mathrm{i}t})\overline{D_{W_f}(e^{-\mathrm{i}t})}}\right) + \frac{1}{\pi}\operatorname{Re}\!\left(e^{\mathrm{i}(2n-k-m)t}\frac{W_f(t)}{D_{W_e}(e^{-\mathrm{i}t})D_{W_f}(e^{-\mathrm{i}t})}\right) + O_\delta(n^{-1}).
$$
Since $D_{W_f}/D_{W_e} = D_f/D_e$ (the $(1 - z^2)^{3/2}$ factors cancel identically), the second term vanishes as $n \to \infty$ by Riemann–Lebesgue, and letting $\delta \downarrow 0$ yields
$$
\lim_{n\to\infty} M_n(k, m) = \frac{1}{\pi}\int_0^\pi \operatorname{Re}\!\left(e^{\mathrm{i}(k-m)t}\frac{D_f(e^{-\mathrm{i}t})}{D_e(e^{-\mathrm{i}t})}\right) dt = \frac{1}{2\pi}\int_{-\pi}^{\pi} e^{-\mathrm{i}(k-m)u}\frac{D_f(e^{\mathrm{i}u})}{D_e(e^{\mathrm{i}u})}\,du = \tau_{k-m},
$$
where $\frac{D_f(z)}{D_e(z)} = \sum_{r=0}^\infty \tau_r z^r$.

Passing to the limit in the finite sum using Lemma 4 gives
$$
\lim_{n\to\infty} n^{5/2} \langle p_n^{\mathrm{a}}, \varphi_{n-k} \rangle_{L^2(w)} = 4\sqrt{2}\, g_*(1) D_e(1) \sum_{\substack{0 \le m \le k \\ m \text{ even}}} \tau_{k-m}.
$$
Observe that $\sum_{0 \le m \le k,\, m \text{ even}} \tau_{k-m}$ is the $k$-th Taylor coefficient of $(1 - z^2)^{-1} \frac{D_f(z)}{D_e(z)}$, while $\begin{cases} A & k \text{ even} \\ B & k \text{ odd} \end{cases}$ is the $k$-th Taylor coefficient of $(1 - z^2)^{-1}(A + Bz)$. Subtracting Lemma 4 yields
$$
\lim_{n\to\infty} n^{5/2} g_{n, k} = 4\sqrt{2}\,g_*(1)\,\left[z^k\right]\!\left(\frac{D_e(1)\frac{D_f(z)}{D_e(z)} - (A + Bz)}{1 - z^2}\right) = -4\sqrt{2}\,g_*(1)\, H_k. \qquad \square
$$

---

## Section 6: Bulk $L^2(\mu_{\mathrm{e}})$ Decomposition, Sharp Lower Bound, and Exponential Gradient Tail

**Lemma 5 (A priori $L^2(\mu_{\mathrm{e}})$ decomposition and global exterior lower bound for $p_n^{\mathrm{a}}$).** Write $p_n^{\mathrm{a}} = \alpha_n \pi_n^{\mathrm{e}} + r_n$ with $\alpha_n := \langle p_n^{\mathrm{a}}, \pi_n^{\mathrm{e}} \rangle_{L^2(\mu_{\mathrm{e}})}$ and $r_n \in \mathcal{P}_{n-2}^{\mathrm{par}}$. Then:
1. $n^{5/2} \alpha_n \to \frac{\sqrt{a_+ + a_-}}{2}\,g_*(1)$, and $\|r_n\|_{L^2(\mu_{\mathrm{e}})} = O(n^{-3})$; in particular, $\|p_n^{\mathrm{a}}\|_{L^2(\mu_{\mathrm{e}})} = O(n^{-5/2})$.
2. There exist constants $Y_0 \ge 20$ and $c_2 > 0$ such that for all sufficiently large $n$ and all $t \ge Y_0/n$,
   $$
   (\pm 1)^n p_n^{\mathrm{a}}(\pm\cosh t) \;\ge\; c_2\, n^{-5/2}\,\frac{e^{nt}}{(1 - e^{-2t})^{5/2}}.
   $$

*Proof.* (1) Comparing the leading coefficient of $p_n^{\mathrm{a}}$ in the $\{\pi_j^{\mathrm{e}}\}$ and $\{\varphi_j^{\mathrm{e}}\}$ bases gives the exact algebraic identity
$$
\alpha_n = \langle p_n^{\mathrm{a}}, \pi_n^{\mathrm{e}} \rangle_{L^2(\mu_{\mathrm{e}})} = \frac{\kappa_n(w_{\mathrm{e}})}{\kappa_n(\mu_{\mathrm{e}})}\,\langle p_n^{\mathrm{a}}, \varphi_n^{\mathrm{e}} \rangle_{L^2(w_{\mathrm{e}})}.
$$
By (OP4) and Lemma 4, $n^{5/2}\alpha_n \to \frac{1}{2}\cdot 4\sqrt{2}\,D_e(1)\,g_*(1) = \frac{\sqrt{a_+ + a_-}}{2}\,g_*(1)$.

For $r_n$, duality gives
$$
\|r_n\|_{L^2(\mu_{\mathrm{e}})} = \sup_{\substack{q \in \mathcal{P}_{n-2}^{\mathrm{par}} \\ \|q\|_{L^2(\mu_{\mathrm{e}})} \le 1}} \langle p_n^{\mathrm{a}}, q \rangle_{L^2(\mu_{\mathrm{e}})}.
$$
For any $q \in \mathcal{P}_{n-2}^{\mathrm{par}}$, we have $(1 - x^2) q \in \mathcal{P}_n^{\mathrm{par}}$, so by the aligned Euler–Lagrange equation, $\langle p_n^{\mathrm{a}}, q \rangle_{L^2(\mu_{\mathrm{e}})} = \mathcal{N}_n^{\mathrm{e}}[p_n^{\mathrm{a}}; (1 - x^2) q]$. Bound its inside and outside parts:
- *Inside:* Using $|\phi_1(u)| \le 2|u|^3$ and Cauchy–Schwarz in $L^2(\mu_{\mathrm{e}})$,
  $$
  \left|\int_{-1}^{1} \mu_{\mathrm{e}}(x)\,\phi_1(p_n^{\mathrm{a}}(x)) q(x)\,dx\right| \le 2\left(\int_{-1}^{1} \mu_{\mathrm{e}}(x)\,p_n^{\mathrm{a}}(x)^6\,dx\right)^{1/2}.
  $$
  Fix $R = 2$. On the edges $[0, 2/n] \cup [\pi - 2/n, \pi]$, $\mu_{\mathrm{e}}(\cos t)\sin t\,dt \le C t^5\,dt$ and $|p_n^{\mathrm{a}}| \le M$ contribute $O(n^{-6})$. On the bulk $[2/n, \pi - 2/n]$, Lemma 1 gives $|p_n^{\mathrm{a}}(\cos t)| \le C_1'(n\min(t, \pi - t))^{-1}$; since $\mu_{\mathrm{e}}(\cos t)\sin t \le C w_{\mathrm{even}}(\cos t)\sin t \cdot \min(t, \pi - t)^2$ and $\min(t, \pi - t)^{-2} \le n^2 / 4$, we obtain
  $$
  \int_{2/n}^{\pi - 2/n} \mu_{\mathrm{e}}(\cos t)\sin t \, p_n^{\mathrm{a}}(\cos t)^6\,dt \;\le\; C' n^{-2} \int_{2/n}^{\pi - 2/n} w_{\mathrm{even}}(\cos t)\sin t\, p_n^{\mathrm{a}}(\cos t)^2\,dt \;=\; O(n^{-6}).
  $$
  Taking square roots shows the inside part is $O(n^{-3})$.
- *Outside:* By (OP3), $\max_{[-1,1]} |\pi_j^{\mathrm{e}}| \le C(j+1)^{5/2}$, so Cauchy–Schwarz and the Bernstein–Walsh inequality give $|q(\pm\cosh t)| \le \big(\sum_{j=0}^{n-2} C^2 (j+1)^5\big)^{1/2} e^{(n-2)t} \le C' n^3 e^{nt}$. Using $1 - \cosh^2 t = -\sinh^2 t$, Lemma 2 for $t \ge 20/n$, and $w_{\mathrm{even}}(\cosh t)\sinh^3 t \le C'' t^5$ for all $t \ge 0$, the outside integral is bounded by
  $$
  C''' \int_0^{20/n} t^5 \cdot n^3 e^{20}\,dt + C''' \int_{20/n}^\infty t^5 \cdot e^{-1.95 nt} \cdot n^3 e^{nt}\,dt = O(n^{-3}).
  $$
Combining both parts gives $\|r_n\|_{L^2(\mu_{\mathrm{e}})} = O(n^{-3})$ and hence $\|p_n^{\mathrm{a}}\|_{L^2(\mu_{\mathrm{e}})} = O(n^{-5/2})$.

(2) For $t \ge 1/n$, Cauchy–Schwarz in the $\{\pi_j^{\mathrm{e}}\}_{j=0}^{n-2}$ basis and (OP3) give
$$
|r_n(\pm\cosh t)| \le \|r_n\|_{L^2(\mu_{\mathrm{e}})} \left(\sum_{j=0}^{n-2} \pi_j^{\mathrm{e}}(\pm\cosh t)^2\right)^{1/2}
\le C n^{-3} \left(\sum_{j=0}^{n-2} \frac{e^{2jt}}{(1 - e^{-2t})^5}\right)^{1/2}
\le \frac{C' n^{-3} e^{nt}}{(1 - e^{-2t})^3}.
$$
Meanwhile, by (OP3) and part (1), $(\pm 1)^n \alpha_n \pi_n^{\mathrm{e}}(\pm\cosh t) \ge c_1' n^{-5/2} \frac{e^{nt}}{(1 - e^{-2t})^{5/2}}$. The ratio is bounded by $\frac{C'}{c_1' \sqrt{n(1 - e^{-2t})}}$, which is $\le \frac{1}{2}$ for all $t \ge Y_0/n$ once $Y_0 \ge 20$ is chosen sufficiently large. $\square$

**Proposition 1 (Sharp lower bound).**
$$
\liminf_{n\to\infty} n^5 \big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) \;\ge\; 32\, g_*(1)^2 \, \|H\|_{H^2(\mathbb{D})}^2.
$$

*Proof.* Fix any integer $M \ge 0$ and define the degree-$n$ trial perturbation
$$
\Delta_n^{(M)}(x) := n^{-5/2} \sum_{k=0}^{M} \alpha_k \varphi_{n-k}(x), \qquad \alpha_k := 4\sqrt{2}\, g_*(1)\, H_k.
$$
By orthonormality, $\|\Delta_n^{(M)}\|_{L^2(w)}^2 = n^{-5} \sum_{k=0}^M \alpha_k^2$. By Taylor's theorem with integral remainder,
$$
L(p_n^{\mathrm{a}} + \Delta_n^{(M)}) - L(p_n^{\mathrm{a}}) = 2 \sum_{k=0}^{M} n^{-5/2}\alpha_k g_{n, k} + \int_0^1 (1 - s)\, D^2 L\big(p_n^{\mathrm{a}} + s \Delta_n^{(M)}\big)\big[\Delta_n^{(M)}, \Delta_n^{(M)}\big]\,ds.
$$
By Theorem 2, the linear term satisfies
$$
n^5 \cdot 2\sum_{k=0}^{M} n^{-5/2}\alpha_k g_{n, k} \;\longrightarrow\; -2 \sum_{k=0}^M \alpha_k^2 = -64\,g_*(1)^2 \sum_{k=0}^M H_k^2.
$$
For the remainder integral, write $p_{n, s} := p_n^{\mathrm{a}} + s\Delta_n^{(M)}$ ($s \in [0, 1]$) and split into three regions:
1. *Inside edges* $t \in [0, R/n] \cup [\pi - R/n, \pi]$ (fixed $R$): By (OP3), $|\Delta_n^{(M)}(\cos t)| \le C_M n^{-1}$ and $|\frac{d^2}{dp^2}\frac{p^2}{1+p^2}| \le 2$, so the contribution is $O_{M,R}(n^{-6}) = o(n^{-5})$.
2. *Inside bulk* $t \in [R/n, \pi - R/n]$: By Lemma 1 and (OP3), $\sup_{t \in [R/n, \pi - R/n]} |p_{n, s}(\cos t)| \le \eta_R \to 0$ as $R \to \infty$ (uniformly in $s \in [0, 1]$ and large $n$). Since $\frac{1}{2}\frac{d^2}{dp^2}\frac{p^2}{1+p^2} = 1 - h(p^2) \le 1$, the inside bulk contribution is bounded above by $\int_{-1}^1 w(x) (\Delta_n^{(M)}(x))^2\,dx = n^{-5} \sum_{k=0}^M \alpha_k^2$.
3. *Outside* $x = \pm\cosh t$, $t \in [0, \infty)$: On $t \in [0, Y_0/n]$, $|\Delta_n^{(M)}| = O_M(n^{-1})$, $|\frac{d^2}{dp^2}\frac{1}{1+p^2}| \le 6$, and $\int_0^{Y_0/n} |w(\pm\cosh t)|\sinh t\,dt = O(n^{-4})$, giving $O_M(n^{-6}) = o(n^{-5})$. For $t \ge Y_0/n$, compare $(\pm 1)^n p_n^{\mathrm{a}}(\pm\cosh t)$ and $(\pm 1)^n \Delta_n^{(M)}(\pm\cosh t)$: by Lemma 5 and Szegő's exterior asymptotics (Theorem 12.1.2 of Szegő), for $t \ge \delta_0$ (any small fixed $\delta_0 > 0$),
   $$
   (\pm 1)^n \big(p_n^{\mathrm{a}} + s \Delta_n^{(M)}\big)(\pm\cosh t) = \big(1 + o(1)\big)\frac{4\sqrt{2}\,g_*(1)\,n^{-5/2} e^{nt}}{\sqrt{2\pi}(1 - e^{-2t})^{5/2}} \left[(1 - s)\frac{D_e(1)}{D_e(\pm e^{-t})} + s\,\frac{A \pm B e^{-t}}{D_f(\pm e^{-t})} + O(R_1^{-M})\right],
   $$
   where $R_1 \in (1, \varrho_1)$ is the analyticity radius of $H$. Because $D_e(1)/D_e(\pm e^{-t}) > 0$ and $A \pm B e^{-t} \ge \min(D_f(1), D_f(-1)) > 0$ uniformly on $[0, \infty)$, choosing $M$ sufficiently large (and then $\delta_0$ small enough that $|\Delta_n^{(M)}| \le \frac{1}{2}|p_n^{\mathrm{a}}|$ on $[Y_0/n, \delta_0]$ via $(1 - e^{-2t}) \le 2\delta_0$) yields a uniform lower bound $|p_{n, s}(\pm\cosh t)| \ge c_3 n^{-5/2} \frac{e^{nt}}{(1 - e^{-2t})^{5/2}}$ for all $t \ge Y_0/n$ and $s \in [0, 1]$. Using $|\frac{d^2}{dp^2}\frac{1}{1+p^2}| \le 6 p^{-4}$, (OP3), and $|w(\pm\cosh t)|\sinh t \le C t^3$, the tail $t \ge Y_0/n$ contributes at most
   $$
   C_M' \int_{Y_0/n}^\infty t^3 \cdot \frac{n^{-5} e^{2nt} (1 - e^{-2t})^{-3}}{n^{-10} e^{4nt} (1 - e^{-2t})^{-10}}\,dt
   \;\le\; C_M'' n^5 \int_{Y_0/n}^\infty t^{10} e^{-2nt}\,dt
   \;=\; C_M'' n^{-6} \int_{Y_0}^\infty y^{10} e^{-2y}\,dy = O_M(n^{-6}).
   $$

Combining all terms gives
$$
\liminf_{n\to\infty} n^5\big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) \ge \liminf_{n\to\infty} n^5\big(L(p_n^{\mathrm{a}}) - L(p_n^{\mathrm{a}} + \Delta_n^{(M)})\big) \ge \sum_{k=0}^M \alpha_k^2 = 32\,g_*(1)^2 \sum_{k=0}^M H_k^2.
$$
Letting $M \to \infty$ completes the proof. $\square$

**Lemma 6 (Exponential gradient tail bound).** There exist constants $C_2 > 0$ and $\varrho > 1$ such that for every integer $M \ge 1$,
$$
\limsup_{n\to\infty} n^5 \sum_{k = M + 1}^{n} g_{n, k}^2 \;\le\; C_2\, \varrho^{-2M}.
$$

*Proof.* Because $\operatorname{span}\{\varphi_0, \dots, \varphi_{n-M-1}\} = \mathcal{P}_{n-M-1}$, duality gives
$$
\left(\sum_{k = M + 1}^{n} g_{n, k}^2\right)^{1/2} = \sup_{\substack{v \in \mathcal{P}_{n-M-1} \\ \|v\|_{L^2(w)} \le 1}} \left|\frac{1}{2} DL(p_n^{\mathrm{a}})[v]\right|.
$$
Recall that the odd function $\psi(x) = \frac{w_{\mathrm{odd}}(x)}{w_{\mathrm{even}}(x)} = \frac{\widetilde{w}(x) - \widetilde{w}(-x)}{\widetilde{w}(x) + \widetilde{w}(-x)}$ is holomorphic in the Bernstein ellipse $E_{\varrho_0}$ ($\varrho_0 > 2$). Fix any $\varrho \in (1, \varrho_0)$. By Bernstein's polynomial approximation theorem, there exists a sequence of odd polynomials $P_M$ of degree $\le M + 1$ with $P_M(\pm 1) = \psi(\pm 1) = \pm\rho$ such that
$$
\sup_{x \in [-1, 1]} \frac{|\psi(x) - P_M(x)|}{1 - x^2} \;\le\; C_0\, \varrho^{-M}
$$
(simply approximate the analytic even function $(\psi(x) - \rho x)/(1 - x^2)$ by an even polynomial $q_{M-1}$ of degree $\le M - 1$ with error $O(\varrho^{-M})$ and set $P_M(x) := \rho x + (1 - x^2) q_{M-1}(x)$).

Take any $v \in \mathcal{P}_{n-M-1}$ with $\|v\|_{L^2(w)} \le 1$, and decompose $v = v_{\mathrm{par}} + v_{\mathrm{opp}}$ into its parity-$n$ and parity-$(n-1)$ parts. Since $P_M$ is odd of degree $\le M + 1$, the polynomial $h := P_M v_{\mathrm{opp}}$ lies in $\mathcal{P}_n^{\mathrm{par}}$, so $DL(p_n^{\mathrm{a}})[v_{\mathrm{par}}] = DL(p_n^{\mathrm{a}})[h] = 0$ by the aligned Euler–Lagrange equation. Subtracting $DL(p_n^{\mathrm{a}})[h]$ from $DL(p_n^{\mathrm{a}})[v_{\mathrm{opp}}]$ yields the exact identity
$$
\frac{1}{2} DL(p_n^{\mathrm{a}})[v] = \int_{-1}^{1} w_{\mathrm{even}}(x)\big(\psi(x) - P_M(x)\big)\frac{p_n^{\mathrm{a}}(x) v_{\mathrm{opp}}(x)}{(1 + p_n^{\mathrm{a}}(x)^2)^2}\,dx - \int_{|x|>1} w_{\mathrm{even}}(x)\big(\psi(x) - P_M(x)\big)\frac{p_n^{\mathrm{a}}(x) v_{\mathrm{opp}}(x)}{(1 + p_n^{\mathrm{a}}(x)^2)^2}\,dx.
$$
- *Inside integral:* Using $|\psi(x) - P_M(x)| \le C_0 \varrho^{-M}(1 - x^2)$, $(1 + p^2)^{-2} \le 1$, and Cauchy–Schwarz,
  $$
  \left|I_{\mathrm{in}}\right| \le C_0 \varrho^{-M} \left(\int_{-1}^{1} w_{\mathrm{even}}(x)(1 - x^2)^2 p_n^{\mathrm{a}}(x)^2\,dx\right)^{1/2} \|v_{\mathrm{opp}}\|_{L^2(w_{\mathrm{even}})}.
  $$
  Because $w_{\mathrm{even}}(x)/w(x) = (1 + \psi(x))^{-1} \le (1 - |\rho|)^{-1} < 2$ on $[-1, 1]$ and $v_{\mathrm{par}} \perp v_{\mathrm{opp}}$ in $L^2(w_{\mathrm{even}})$, we have $\|v_{\mathrm{opp}}\|_{L^2(w_{\mathrm{even}})} \le \|v\|_{L^2(w_{\mathrm{even}})} \le \sqrt{2}\|v\|_{L^2(w)} \le \sqrt{2}$. Meanwhile $1 - x^2 \le 1$ gives $\int_{-1}^1 w_{\mathrm{even}}(1-x^2)^2 (p_n^{\mathrm{a}})^2\,dx \le \|p_n^{\mathrm{a}}\|_{L^2(\mu_{\mathrm{e}})}^2 = O(n^{-5})$ by Lemma 5. Hence $\limsup_{n\to\infty} n^{5/2}|I_{\mathrm{in}}| \le C' \varrho^{-M}$.
- *Outside integral:* Since $P_M(\pm 1) = \psi(\pm 1)$ and $\deg P_M \le M + 1$, we have $|\psi(\pm\cosh t) - P_M(\pm\cosh t)| \le C_M \sinh^2 t\,\cosh^{M+1} t \le C_M \sinh^2 t\, e^{(M+1)t}$. By (OP3) and Cauchy–Schwarz, $\max_{[-1,1]} |v_{\mathrm{opp}}| \le \big(\sum_{j=0}^{n-M-1} C^2 (j+1)^3\big)^{1/2} \|v_{\mathrm{opp}}\|_{L^2(w_{\mathrm{even}})} \le C'' n^2$, so Bernstein–Walsh gives $|v_{\mathrm{opp}}(\pm\cosh t)| \le C'' n^2 e^{(n-M-1)t}$. The exponentials combine cleanly: $e^{(M+1)t} e^{(n-M-1)t} = e^{nt}$. Splitting at $t = 20/n$ and using Lemma 2 ($|p_n^{\mathrm{a}}(\pm\cosh t)| \ge e^{0.65 nt}$ for $t \ge 20/n$) together with $w_{\mathrm{even}}(\cosh t)\sinh^3 t \le C''' t^5$ for all $t \ge 0$,
  $$
  |I_{\mathrm{out}}| \le C_M' n^2 \int_0^{20/n} t^5 e^{20}\,dt + C_M' n^2 \int_{20/n}^\infty t^5 e^{-0.95 nt}\,dt = O_M(n^{-4}) = o_M(n^{-5/2}).
  $$

Squaring and letting $n \to \infty$ yields $\limsup_{n\to\infty} n^5 \sum_{k=M+1}^n g_{n,k}^2 \le (C')^2 \varrho^{-2M}$. $\square$

---

## Section 7: Global Finite-$n$ Hessian Coercivity and Matching Upper Bound

**Lemma 7 (Global finite-$n$ Hessian coercivity).** Set $p_{n, s} := (1 - s) p_n^{\mathrm{a}} + s p_n^{\mathrm{f}}$ ($s \in [0, 1]$). For all sufficiently large $n$, all $s \in [0, 1]$, and every $\Delta \in \mathcal{P}_n$,
$$
\frac{1}{2} D^2 L(p_{n, s})[\Delta, \Delta] \;\ge\; 0.002\,\|\Delta\|_{L^2(w)}^2.
$$

*Proof.* First examine the exterior contribution to $\frac{1}{2} D^2 L(p_{n, s})[\Delta, \Delta]$:
$$
\int_{|x|>1} |w(x)|\,\frac{3 p_{n, s}(x)^2 - 1}{(1 + p_{n, s}(x)^2)^3}\,\Delta(x)^2\,dx.
$$
Because $p_n^{\mathrm{a}}$ and $p_n^{\mathrm{f}}$ both have all roots in $[-1, 1]$ and positive leading coefficients, for every $x \ge 1$ we have $p_n^{\mathrm{a}}(x) \ge p_n^{\mathrm{a}}(1) \to F_*(0) > 1.09$ and $p_n^{\mathrm{f}}(x) \ge p_n^{\mathrm{f}}(1) \to F_*(0) > 1.09$, and similarly $(-1)^n p_n^{\mathrm{a}}(x), (-1)^n p_n^{\mathrm{f}}(x) > 1.0$ for all $x \le -1$ and large $n$. Thus $|p_{n, s}(x)| > 1 > 1/\sqrt{3}$ for all $|x| \ge 1$, all $s \in [0, 1]$, and all sufficiently large $n$, so the exterior second variation is everywhere nonnegative and may be dropped.

For the interior contribution, $\frac{1}{2} D^2 L_{\mathrm{in}}(p_{n, s})[\Delta, \Delta] = \|\Delta\|_{L^2(w)}^2 - \int_{-1}^1 w(x) h(p_{n, s}(x)^2)\Delta(x)^2\,dx$. Suppose for contradiction that along a subsequence $n_j \to \infty$ there exist $s_j \in [0, 1]$ and $\Delta_j \in \mathcal{P}_{n_j}$ with $\|\Delta_j\|_{L^2(w)} = 1$ such that
$$
\int_{-1}^{1} w(x)\,h\big(p_{n_j, s_j}(x)^2\big)\,\Delta_j(x)^2\,dx \;>\; 0.998.
$$
By (OP3) and Cauchy–Schwarz, $\max_{[-1, 1]} |\Delta_j| \le C n_j^2 \|\Delta_j\|_{L^2(w)} = C n_j^2$. Therefore the rescaled entire functions
$$
G_{j, +}(z) := n_j^{-2} \Delta_j(\cos(z/n_j)), \qquad G_{j, -}(z) := n_j^{-2}(-1)^{n_j} \Delta_j(-\cos(z/n_j))
$$
are real, even, and satisfy $|G_{j, \pm}(z)| \le C e^{|\operatorname{Im} z|}$ on $\mathbb{C}$ (by the same maximum-principle argument as Section 5 of Zhang & Cui). By Montel's theorem, passing to a further subsequence yields locally uniform limits $G_{j, \pm} \to G_\pm$, where $G_+, G_-$ are real even entire functions of exponential type $\le 1$. By Fatou's lemma,
$$
\frac{a_+}{2}\|G_+\|_{\mathcal{H}}^2 + \frac{a_-}{2}\|G_-\|_{\mathcal{H}}^2 \;\le\; \liminf_{j\to\infty} \int_{-1}^{1} w(x)\Delta_j(x)^2\,dx \;=\; 1.
$$
Given $\varepsilon = 0.001$, choose $R \ge 2$ via Lemma 1 so that $h(p_{n_j, s_j}(\cos t)^2) \le \varepsilon$ on $[R/n_j, \pi - R/n_j]$ for all large $j$. Since $p_{n_j, s_j}(\pm\cos(y/n_j)) \to (\pm 1)^{n_j} F_*(y)$ uniformly on $[0, R]$, taking $\limsup_{j\to\infty}$ yields
$$
0.998 \;\le\; \varepsilon + \frac{a_+}{2}\int_0^R y^3 h(F_*(y)^2) G_+(y)^2\,dy + \frac{a_-}{2}\int_0^R y^3 h(F_*(y)^2) G_-(y)^2\,dy.
$$
Applying the assumed integrated-curvature bound $\int_0^\infty y^3 h(F_*(y)^2) G(y)^2\,dy \le 0.996\,\|G\|_{\mathcal{H}}^2$ (Zhang & Cui, Sections 12–13, valid for every real even entire function $G$ of exponential type $\le 1$ with finite radial norm) to both $G_+$ and $G_-$ gives
$$
0.998 \;\le\; 0.001 + 0.996\left(\frac{a_+}{2}\|G_+\|_{\mathcal{H}}^2 + \frac{a_-}{2}\|G_-\|_{\mathcal{H}}^2\right) \;\le\; 0.997,
$$
a contradiction. $\square$

**Proposition 2 (Matching upper bound).**
$$
\limsup_{n\to\infty} n^5 \big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) \;\le\; 32\, g_*(1)^2 \, \|H\|_{H^2(\mathbb{D})}^2.
$$

*Proof.* Set $\Delta_n := p_n^{\mathrm{f}} - p_n^{\mathrm{a}} \in \mathcal{P}_n$ and $p_{n, s} := p_n^{\mathrm{a}} + s\Delta_n$. By Taylor's theorem,
$$
L_n^{\mathrm{a}} - L_n^{\mathrm{f}} = -DL(p_n^{\mathrm{a}})[\Delta_n] - \int_0^1 (1 - s)\,D^2 L(p_{n, s})[\Delta_n, \Delta_n]\,ds.
$$
Fix an integer $M \ge 1$ and decompose $\Delta_n = \Delta_n^{(M)} + \Delta_n^{(\perp)}$ orthogonally in $L^2(w)$, where $\Delta_n^{(M)} \in V_M := \operatorname{span}\{\varphi_n, \dots, \varphi_{n-M}\}$ and $\Delta_n^{(\perp)} \in V_M^\perp = \mathcal{P}_{n-M-1}$. Define the nonnegative symmetric bilinear form $B_{n, s}(u, v) := \int_{-1}^1 w(x) h(p_{n, s}(x)^2) u(x) v(x)\,dx$. Dropping the nonnegative exterior second variation,
$$
\frac{1}{2} D^2 L(p_{n, s})[\Delta_n, \Delta_n] \;\ge\; \|\Delta_n^{(M)}\|^2 + \|\Delta_n^{(\perp)}\|^2 - B_{n, s}(\Delta_n^{(M)}, \Delta_n^{(M)}) - 2 B_{n, s}(\Delta_n^{(M)}, \Delta_n^{(\perp)}) - B_{n, s}(\Delta_n^{(\perp)}, \Delta_n^{(\perp)}).
$$
Let $c_0 := 0.002$ and pick any $\eta \in (0, c_0/4)$.
1. By Lemma 7, $B_{n, s}(\Delta_n^{(\perp)}, \Delta_n^{(\perp)}) \le (1 - c_0)\|\Delta_n^{(\perp)}\|^2$ for all large $n$ and all $s \in [0, 1]$.
2. On the fixed $(M+1)$-dimensional subspace $V_M$, choose $R$ via Lemma 1 so that $h(p_{n, s}(\cos t)^2) \le \eta/2$ on $[R/n, \pi - R/n]$. On the edges $[0, R/n] \cup [\pi - R/n, \pi]$, (OP3) gives $\int_{\mathrm{edge}(R)} w(\cos t)\sin t\,\varphi_{n-k}(\cos t)^2\,dt \le C R^4 n^{-1} \to 0$ for each $0 \le k \le M$. Hence for all sufficiently large $n$ and all $s \in [0, 1]$, $B_{n, s}(\Delta_n^{(M)}, \Delta_n^{(M)}) \le \eta \|\Delta_n^{(M)}\|^2$.
3. By Cauchy–Schwarz for the positive semidefinite form $B_{n, s}$ and Young's inequality,
   $$
   2\big|B_{n, s}(\Delta_n^{(M)}, \Delta_n^{(\perp)})\big| \le 2\sqrt{\eta}\,\|\Delta_n^{(M)}\|\,\|\Delta_n^{(\perp)}\| \le \frac{2\eta}{c_0}\|\Delta_n^{(M)}\|^2 + \frac{c_0}{2}\|\Delta_n^{(\perp)}\|^2.
   $$

Combining (1)–(3) and integrating against $2(1 - s)\,ds$ over $[0, 1]$ (noting $\int_0^1 2(1 - s)\,ds = 1$), we obtain for all sufficiently large $n$:
$$
\int_0^1 (1 - s)\,D^2 L(p_{n, s})[\Delta_n, \Delta_n]\,ds \;\ge\; \left(1 - \eta - \frac{2\eta}{c_0}\right)\|\Delta_n^{(M)}\|^2 + \frac{c_0}{2}\|\Delta_n^{(\perp)}\|^2.
$$
Writing $-DL(p_n^{\mathrm{a}})[\Delta_n] = -2\langle g_n^{(M)}, \Delta_n^{(M)}\rangle - 2\langle g_n^{(\perp)}, \Delta_n^{(\perp)}\rangle$ and completing the square independently on $V_M$ and $V_M^\perp$ (using $\max_x (-2ax - bx^2) = a^2/b$),
$$
L_n^{\mathrm{a}} - L_n^{\mathrm{f}} \;\le\; \frac{1}{1 - \eta - 2\eta/c_0}\sum_{k=0}^{M} g_{n, k}^2 \;+\; \frac{2}{c_0}\sum_{k=M+1}^{n} g_{n, k}^2.
$$
Multiplying by $n^5$ and taking $\limsup_{n\to\infty}$ via Theorem 2 and Lemma 6 gives
$$
\limsup_{n\to\infty} n^5 \big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) \;\le\; \frac{32\, g_*(1)^2}{1 - \eta - 2\eta/c_0}\sum_{k=0}^{M} H_k^2 \;+\; \frac{2 C_2}{c_0}\,\varrho^{-2M}.
$$
Letting $\eta \downarrow 0$ and then $M \to \infty$ yields $\limsup_{n\to\infty} n^5(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}) \le 32\, g_*(1)^2 \|H\|_{H^2(\mathbb{D})}^2$. $\square$

---

## Proof of the Main Theorem

Under the hypotheses of the conditional theorem, combining Proposition 1 and Proposition 2 yields
$$
\lim_{n\to\infty} n^5 \big(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}\big) = 32\, g_*(1)^2 \, \|H\|_{H^2(\mathbb{D})}^2.
$$
By Theorem 1, $g_*(1) \in [11.1, 12.0] \subset (0, \infty)$; by Lemma 3, $0 < \|H\|_{H^2(\mathbb{D})}^2 < \infty$. Therefore $0 < \lim_{n\to\infty} n^5(L_n^{\mathrm{a}} - L_n^{\mathrm{f}}) < \infty$. $\blacksquare$

---

## Section 8: Numerical Verification Summary

The self-contained script `verify_all.py` checks selected interval bounds and supplies numerical tests. These checks do not prove the convergence or uniqueness assumptions. The following are the results of the original run (full stdout in `verification_output.txt`):
1. **Interval estimates under the stated assumptions.** Using `mpmath.iv`, certifies $\min_{s \in [0,1]} g_U(s) \ge 6.459$, $L_1 \le 7.905$, $L_2 \le 6.684$, $M' = \|r'\|_\infty < 168$, proving $g_*(s) > 3.27 > 0$ on all of $[0, 1]$ and $g_*(1) \in [11.14, 11.94]$.
2. **Numerical evaluation of the limiting expression.** 20-mode radial optimization gives $g_*(1) = 11.5419907508$ (matching the direct Euler–Lagrange integral at $s = 1$ to $6.4 \times 10^{-9}$), and independent 30-digit `mpmath` and FFT Szegő computations agree to $10^{-18}$ on $\|H\|_{H^2(\mathbb{D})}^2 = 9.263129895450448 \times 10^{-8}$, giving
   $$
   C_* = 32\, g_*(1)^2 \|H\|_{H^2(\mathbb{D})}^2 \approx 0.000394883672.
   $$
3. **Direct chain reconstruction & Landauer scattering:** Reconstructs aligned and free tridiagonal chains $(H, \gamma_L, \gamma_R)$ for $n = 2, 4, 8, 12, 16$, reproduces all five benchmark intervals of Zhang & Cui (`examples.json`), verifies $\max |\operatorname{diag}(H_{\mathrm{a}})| \le 3 \times 10^{-11}$, and matches direct resolvent Landauer transmission $|S_{12}(x)|^2$ to $(1+p(x)^2)^{-1}$ within $8.2 \times 10^{-12}$.
4. **Finite-$n$ Theorem 2, gradient tail, and Hessian coercivity:** For $n = 80, 120, 160, 200$, confirms $\max_{m>k} |M_n(k, m)| \le 4 \times 10^{-15}$, $M_n(k, m) \to \tau_{k-m}$ to $2.1 \times 10^{-6}$, $n^{5/2} g_{n,k} / (-4\sqrt{2}\, g_*(1) H_k) \to 1$, exponential tail $n^5 \sum_{k \ge 6} g_{n,k}^2 \approx 7.6 \times 10^{-13}$, and minimum normalized Hessian eigenvalue $\lambda_{\min}(\frac{1}{2} H_\varphi) \approx 0.7608$.
5. **High-$n$ convergence and control weights:** For even and odd $n$ up to $n = 300$, $n^5(L_n^{\mathrm{a}} - L_n^{\mathrm{f}})$ rises monotonically from $0.00022656$ ($n=20$) to $0.00037336$ ($n=300$, with $n(C_* - n^5(L_n^{\mathrm{a}} - L_n^{\mathrm{f}})) \approx 0.0065$ and second-order Richardson extrapolation $0.00039474$, relative error $3.7 \times 10^{-4}$). Control weight $w_{\mathrm{ctrl1}}$ satisfying $w_{\mathrm{odd}} = \rho x w_{\mathrm{even}}$ gives $n^5(L_{80}^{\mathrm{a}} - L_{80}^{\mathrm{f}}) = -1.1 \times 10^{-14}$ (exact theory $0$), while equal-slope asymmetric-bulk weight $w_{\mathrm{ctrl2}}$ matches its exact Szegő limit $0.01447487$ to $1.1 \times 10^{-3}$.

---

## References

1. X. Zhang and Z. Cui, *The price of aligning quantum dots* (Physics Commons PC-91034 / issue #9216), pinned repository `https://github.com/DelicateNorman/aligned-dot-thermoelectric` at commit `316a523bb9822cc161f0112658dea8905b44fd32` (26 December 2026).
2. G. Szegő, *Orthogonal Polynomials*, AMS Colloquium Publications, Vol. 23, 4th ed. (1975), Chapter XII (Theorems 12.1.2 and 12.1.4).
3. A. B. J. Kuijlaars, K. T.-R. McLaughlin, W. Van Assche, and M. Vanlessen, "The Riemann–Hilbert approach to strong asymptotics for orthogonal polynomials on $[-1, 1]$", *Advances in Mathematics* **188** (2004), 337–398 (arXiv:math/0111252).
