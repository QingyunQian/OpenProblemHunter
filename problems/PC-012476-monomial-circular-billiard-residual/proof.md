# Complete Proof for PC-012476: Leading Reflection Residual for a Monomial Deformation of a Circular Billiard

## 1. Main Results and Direct Answer

Fix an integer $n \ge 3$ and a sufficiently small nonzero real parameter $\varepsilon$ so that the algebraic oval
$$\Gamma_\varepsilon = \bigl\{(x, y) \in \mathbb{R}^2 : x^2 + y^2 + \varepsilon y^n = 1\bigr\}$$
is smooth and strictly convex near the unit circle, with $2\pi$-periodic support function $h_\varepsilon(\psi)$ in outward normal angle $\psi \in \mathbb{T} = \mathbb{R}/2\pi\mathbb{Z}$ and radius of curvature $\rho_\varepsilon(\psi) = h_\varepsilon(\psi) + h''_\varepsilon(\psi) > 0$. Consider rotation numbers $1/q$ ($\omega = 2\pi/q$) with integer periods $q \ge 3$ (restricted to even $q$ when $n$ is even), for which the Koudjinan–Ram\'irez-Ros persistence order is
$$\chi = \chi(n, q) = \begin{cases}
1 + 2\lceil (q - n)/(2n)\rceil, & \text{$n$ odd, $q$ odd}, \\
2\lceil q/(2n)\rceil, & \text{$n$ odd, $q$ even}, \\
\lceil q/n \rceil, & \text{$n$ even, $q$ even},
\end{cases}$$
so that $\chi(n, q) = q/n + O(1)$. Let
$$\varphi_\varepsilon^{[1/q]}(t) = t - \frac{\pi}{q} + \sum_{k=1}^{m} \varepsilon^k \varphi_k^{[1/q]}(t)$$
be the perturbative $1/q$-caustic lift truncated as a polynomial in $\varepsilon$ at the highest order $m = m(q) \ge \chi(n, q) - 1$ preceding the first nonzero resonant obstruction, normalized so that every $\varphi_k^{[1/q]}$ and $\theta_k^{[1/q]}$ has vanishing $q\mathbb{Z}$-Fourier modes, with $\psi(t) = (\varphi_\varepsilon^{[1/q]}(t+\omega)+\varphi_\varepsilon^{[1/q]}(t))/2$ and $\theta(t) = (\varphi_\varepsilon^{[1/q]}(t+\omega)-\varphi_\varepsilon^{[1/q]}(t))/2$. Define the reflection residual
$$E_\varepsilon^{[1/q]}(t) = A(t+\omega) + A(t) - B(t+\omega) + B(t), \qquad A(t) = h'_\varepsilon(\psi(t))\sin\theta(t), \quad B(t) = h_\varepsilon(\psi(t))\cos\theta(t),$$
and $M_\varepsilon(q) = \sup_{t \in \mathbb{R}} |E_\varepsilon^{[1/q]}(t)|$.

Define the critical algebraic pinch threshold and associated negative offset:
$$\varepsilon_*(n) := \frac{2(n-2)^{\frac{n}{2}-1}}{n^{n/2}} \in (0, 1), \qquad \xi_0(n) := \frac{1}{n}\log\varepsilon_*(n) = \frac{1}{n}\log\!\left(\frac{2(n-2)^{\frac{n}{2}-1}}{n^{n/2}}\right) < 0.$$

**Answer to PC-012476: NO.** The conjectured $q^{-3}$ asymptotic formula
$$M_\varepsilon(q) = |A_\varepsilon(q)|\,q^{-3}\,\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \xi(\Gamma_\varepsilon)\Bigr]\Bigr)\,(1 + o(1)) \qquad (q \to +\infty) \tag{1.1}$$
**fails for every integer $n \ge 3$ and every sufficiently small nonzero real $\varepsilon$.**

Why it fails is conceptually transparent and quantitatively exact: because $\varphi_\varepsilon^{[1/q]}(t)$ is **truncated as a polynomial in $\varepsilon$** at degree $m$, the reflection residual $E_\varepsilon^{[1/q]}(t)$ is **not** governed by the exponentially small resonant obstruction $\mu_{q\mathbb{Z}}\{E_\varepsilon^{[1/q]}\}$ (whose exponential rate $\log(1/|\varepsilon|)/n + \chi_n$ has $\chi_n > 0$ and controls the length-spectrum splitting $\Delta^{(1,q)}$ of Mart\'in–Ram\'irez-Ros–Tamarit-Sariol [2, 3]). Instead, $E_\varepsilon^{[1/q]}(t)$ is overwhelmingly dominated by the **non-resonant truncation tail** of the Lazutkin parametrization $\Psi_\varepsilon^{\mathrm{Laz}}(t)$ of $\Gamma_\varepsilon$. That series converges precisely on the disk $|\varepsilon| < \varepsilon_*(n)$ bounded by the algebraic pinch singularity $\varepsilon_c = -\varepsilon_*(n)$ (and $+\varepsilon_*(n)$ for odd $n$) where $\Gamma_\varepsilon$ develops a corner of opening angle $2\arctan\sqrt{n-2}$. At this corner singularity, $(\Psi_\varepsilon^{\mathrm{Laz}})''(t)$ blows up as $(\varepsilon - \varepsilon_c)^{-1/3}$ on a boundary layer of width $(\varepsilon - \varepsilon_c)^{1/6}$, causing its $k$-th Taylor coefficient to scale as $\kappa_n k^{-2/3} \varepsilon_*(n)^{-k}$ with $\kappa_n > 0$. Combining this $k^{-2/3} \sim q^{-2/3}$ factor with the $O(\omega^3) = O(q^{-3})$ scaling of the Bialy–Mironov reflection operator produces the true polynomial power **$q^{-11/3}$** (strictly steeper than $q^{-3}$) and the **negative, $\varepsilon$-independent** exponential offset $\xi_0(n) = \frac{1}{n}\log\varepsilon_*(n) < 0$.

More precisely, we prove two main theorems.

### Theorem 1 (Exact Leading Asymptotics of $M_\varepsilon(q)$)
Fix $n \ge 3$ and any real $\varepsilon$ with $0 < |\varepsilon| < \varepsilon_*(n)$. Let $C(\varepsilon) := \frac{1}{2\pi}\int_0^{2\pi} \rho_\varepsilon(\psi)^{1/3}\,d\psi > 0$, let $(\varepsilon_{\mathrm{dom}}, \psi_{\mathrm{dom}}) = (-\varepsilon_*(n), \pi/2)$ if $n$ is even and $(\operatorname{sgn}(\varepsilon)\varepsilon_*(n), -\operatorname{sgn}(\varepsilon)\pi/2)$ if $n$ is odd, and let $\kappa_n > 0$ be the explicit elliptic Hankel-contour constant defined in (3.10) below.

1. Along any sequence of admissible periods $q \to +\infty$ for which the truncation order satisfies $m(q) = \frac{q}{n}(1 + o(1))$ (in particular whenever $m(q) = \chi(n, q) - 1$),
   $$M_\varepsilon(q) = \frac{2\pi^3\,\kappa_n\,C(\varepsilon)\,\rho_\varepsilon(\psi_{\mathrm{dom}})^{2/3}}{|1 - \varepsilon/\varepsilon_{\mathrm{dom}}|}\;q^{-3}\,(m(q)+1)^{-2/3}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{m(q)+1}\,\bigl(1 + o(1)\bigr). \tag{1.2}$$
2. In particular, when the first nonzero resonant obstruction occurs at the generic Koudjinan–Ram\'irez-Ros order $\chi(n, q)$ (so $m(q) = \chi(n, q) - 1$),
   $$M_\varepsilon(q) = |B_\varepsilon(q)|\,q^{-11/3}\,\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \xi_0(n)\Bigr]\Bigr)\,\bigl(1 + o(1)\bigr) \qquad (q \to +\infty), \tag{1.3}$$
   where the prefactor
   $$|B_\varepsilon(q)| := \frac{2\pi^3 n^{2/3}\,\kappa_n\,C(\varepsilon)\,\rho_\varepsilon(\psi_{\mathrm{dom}})^{2/3}}{|1 - \varepsilon/\varepsilon_{\mathrm{dom}}|}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{\chi(n, q) - q/n} > 0 \tag{1.4}$$
   is strictly positive and purely periodic in $q$ (of period $n$ for even $n$ restricted to even $q$, and period $2n$ for odd $n$).

### Theorem 2 (Unconditional Disproof of the Conjectured $q^{-3}$ Formula)
Fix any integer $n \ge 3$. Without assuming $m(q) = \chi(n, q) - 1$ (using only $m(q) \ge \chi(n, q) - 1$ from [1, Theorem 2]), there is **no** $\varepsilon_0 > 0$ such that for all real $\varepsilon$ with $0 < |\varepsilon| < \varepsilon_0$ there exist a real constant $\xi(\Gamma_\varepsilon)$ having a finite limit $\lim_{\varepsilon \to 0}\xi(\Gamma_\varepsilon) \in \mathbb{R}$ and a bounded nonzero constant or oscillatory (periodic or quasiperiodic in $q$) prefactor $A_\varepsilon(q)$ satisfying (1.1) as $q \to +\infty$.

---

## 2. Exact Algebraic Geometry and $\Delta$-Domain Analyticity of $h_\varepsilon$ and $\rho_\varepsilon$

We first establish the exact domain of strict convexity and complex-$\varepsilon$ analyticity of the support function $h_\varepsilon(\psi)$ and radius of curvature $\rho_\varepsilon(\psi)$ for every $n \ge 3$.

### Lemma 2.1 (Exact Strict Convexity Interval $(-\varepsilon_*(n), \varepsilon_*(n))$)
For every integer $n \ge 3$, the connected component of $\Gamma_\varepsilon = \{x^2 + y^2 + \varepsilon y^n = 1\}$ containing the unit circle at $\varepsilon = 0$ is a smooth strictly convex closed oval for all real $\varepsilon \in (-\varepsilon_*(n), \varepsilon_*(n))$, and develops a corner singularity at $(0, y_c)$ (where $y_c := \sqrt{n/(n-2)}$) when $\varepsilon = -\varepsilon_*(n)$ (and symmetrically at $(0, -y_c)$ when $n$ is odd and $\varepsilon = +\varepsilon_*(n)$).

*Proof.* Write $r(y) := 1 - y^2 - \varepsilon y^n$, $A(y) := -\frac{1}{2}r'(y) = y + \frac{n}{2}\varepsilon y^{n-1}$, and $B(y) := A'(y) = 1 + \frac{n(n-1)}{2}\varepsilon y^{n-2}$. On the oval, $x^2 = r(y)$, the outward normal direction is proportional to $(x, A(y))$, and the curvature is $\kappa(y) = p(y)/q(y)^{3/2}$ where
$$p(y) := A(y)^2 + r(y)\,B(y), \qquad q(y) := r(y) + A(y)^2.$$
A simultaneous root of $r(y) = 0$ and $A(y) = 0$ with $y \neq 0$ requires $\varepsilon y^{n-2} = -2/n$ and $1 - y^2(1 - 2/n) = 0$, hence $y^2 = n/(n-2) = y_c^2$ and $|\varepsilon| = (2/n)y_c^{-(n-2)} = \varepsilon_*(n)$. Therefore, for every $\varepsilon \in (-\varepsilon_*(n), \varepsilon_*(n))$, $r(y)$ has unique simple roots $y_-(\varepsilon) < 0 < y_+(\varepsilon)$ enclosing $0$, with $r(y) > 0$ on $(y_-, y_+)$ and $A(y_+) > 0 > A(y_-)$, so $q(y) > 0$ everywhere on $[y_-, y_+]$.

Differentiating $p(y)$ directly and using $r'(y) = -2A(y)$ and $A'(y) = B(y)$ gives the exact identity
$$p'(y) = 2A(y)B(y) + r'(y)B(y) + r(y)B'(y) = r(y)\,B'(y) = \frac{n(n-1)(n-2)}{2}\,\varepsilon\,y^{n-3}\,r(y). \tag{2.1}$$
- If $\varepsilon < 0$ and $n$ is even: $p(-y) = p(y)$, and for $y \in (0, y_+)$ we have $p'(y) < 0$, so $p(y) \ge p(y_+) = A(y_+)^2 > 0$ on $[-y_+, y_+]$.
- If $\varepsilon < 0$ and $n$ is odd: $n - 3$ is even, so $\varepsilon y^{n-3} \le 0$ on all of $[y_-, y_+]$; thus $p'(y) \le 0$ on $[y_-, y_+]$ and $p(y) \ge p(y_+) = A(y_+)^2 > 0$.
- If $\varepsilon > 0$ and $n$ is odd: the reflection $(y, \varepsilon) \mapsto (-y, -\varepsilon)$ reduces to $\varepsilon < 0$.
- If $\varepsilon > 0$ and $n$ is even: $p(-y) = p(y)$ and $p'(y) > 0$ on $(0, y_+)$, so $p(y) \ge p(0) = 1 > 0$ on $[-y_+, y_+]$.

Hence $p(y) > 0$ and $\kappa(y) > 0$ everywhere on $\Gamma_\varepsilon$ for all $\varepsilon \in (-\varepsilon_*(n), \varepsilon_*(n))$. $\square$

### Lemma 2.2 (Exact Branch-Point Locus, Rouch\'e Bound, and $\Delta$-Domain Analyticity)
Fix $n \ge 3$. Let $\Sigma_n := \{-\varepsilon_*(n)\}$ if $n$ is even and $\Sigma_n := \{-\varepsilon_*(n), +\varepsilon_*(n)\}$ if $n$ is odd.
1. For every real $\psi \in \mathbb{T}$ and every complex $\varepsilon$ in the open disk $\mathbb{D}_{\varepsilon_*(n)} := \{|\varepsilon| < \varepsilon_*(n)\}$, the normal-angle coordinates $(x(\varepsilon;\psi), y(\varepsilon;\psi))$ of $\Gamma_\varepsilon$ extend holomorphically in $\varepsilon$ from $\varepsilon = 0$ (where $x = \cos\psi$, $y = \sin\psi$) and satisfy the sharp bound
   $$|y(\varepsilon; \psi)| \le \bigl|y\bigl(-\operatorname{sgn}(\sin\psi)^n |\varepsilon|;\,\psi\bigr)\bigr| < y_c, \qquad |z(\varepsilon; \psi)| := |\varepsilon|\,|y(\varepsilon; \psi)|^{n-2} < \frac{2}{n}. \tag{2.2}$$
2. Moreover, $h_\varepsilon(\psi)$ and $\rho_\varepsilon(\psi)$ extend holomorphically in $\varepsilon$ to a $\Delta$-domain
   $$\mathcal{D}_{\eta, \theta_0} := \bigl\{\varepsilon \in \mathbb{C} : |\varepsilon| < \varepsilon_*(n) + \eta,\; |\arg(\varepsilon/\varepsilon_c - 1)| > \theta_0 \text{ for all } \varepsilon_c \in \Sigma_n\bigr\}$$
   for some $\eta > 0$ and any $\theta_0 \in (0, \pi/2)$, uniformly in $\psi \in \mathbb{T}$, with $\rho_\varepsilon(\psi) \neq 0$ on $\mathcal{D}_{\eta, \theta_0} \times \mathbb{T}$.
3. On the entire open disk $|\varepsilon| < \varepsilon_*(n)$ and for every $\psi \in \mathbb{T}$,
   $$\bigl|\arg \rho_\varepsilon(\psi)\bigr| < \frac{3\pi}{2}, \qquad \operatorname{Re}\bigl(\rho_\varepsilon(\psi)^{1/3}\bigr) > 0, \tag{2.3}$$
   and consequently $I(\varepsilon) := \int_0^{2\pi} \rho_\varepsilon(\psi)^{1/3}\,d\psi$ satisfies $\operatorname{Re} I(\varepsilon) > 0$ on the entire closed disk $|\varepsilon| \le \varepsilon_*(n)$ (and $I(\varepsilon) \neq 0$ on $\mathcal{D}_{\eta, \theta_0}$ after shrinking $\eta > 0$).

*Proof.* By the symmetries $x \mapsto -x$ ($\psi \mapsto \pi - \psi$) and $(y, \varepsilon) \mapsto (-y, (-1)^n \varepsilon)$ ($\psi \mapsto -\psi$), it suffices to treat $\psi \in (0, \pi/2]$; at $\psi = 0$ we have $y \equiv 0$, $x \equiv 1$, $h_\varepsilon(0) \equiv 1$, $\rho_\varepsilon(0) \equiv 1$. Set $c := \cot\psi \ge 0$. From the defining system
$$x^2 + y^2 + \varepsilon y^n = 1, \qquad x\sin\psi = \Bigl(y + \frac{n}{2}\varepsilon y^{n-1}\Bigr)\cos\psi,$$
eliminating $x = c\,y(1 + \frac{n}{2}z)$ with $z := \varepsilon y^{n-2}$ yields the polynomial equation $F(y, \varepsilon; \psi) = 0$, where
$$F(y, \varepsilon; \psi) := y^2\,D(-z; c^2) - 1, \qquad D(u; c^2) := \Bigl(1 - \frac{n}{2}u\Bigr)^2 c^2 + 1 - u = a - b u + d u^2, \tag{2.4}$$
with $a := c^2 + 1$, $b := n c^2 + 1$, and $d := \frac{n^2}{4}c^2$.

**Step 1: Exact algebraic factorization of the critical locus.** Since $y\,\partial_y z = (n-2)z$, the branch-point condition $F = \partial_y F = 0$ becomes
$$\frac{n-1}{2}n^2 c^2 z^2 + n(n c^2 + 1)z + 2(c^2 + 1) = 0.$$
Its discriminant is the exact perfect square
$$\Delta = n^2(n c^2 + 1)^2 - 4(n-1)n^2 c^2(c^2 + 1) = n^2\bigl((n-2)c^2 - 1\bigr)^2, \tag{2.5}$$
giving exactly two algebraic branches of critical values:
- **Branch 1:** $z_1 = -2/n$, for which $D(-z_1; c^2) = 1 - 2/n = y_c^{-2}$ independently of $\psi$, so $y_1^2 = y_c^2$ and $\varepsilon \in \Sigma_n$ (hence $|\varepsilon| = \varepsilon_*(n)$).
- **Branch 2:** $z_2 = -\frac{2(c^2+1)}{(n-1)n c^2}$, for which direct algebraic simplification gives the exact factorization
  $$D(-z_2; c^2) = \frac{(n-2)\bigl(n(n-2)c^2 - 1\bigr)(c^2 + 1)}{(n-1)^2 n c^2}. \tag{2.6}$$
Furthermore, substituting $x = c y(1 + \frac{n}{2}z)$ into $p(y)$ gives
$$p(y) = y^2\Bigl(1 + \frac{n}{2}z\Bigr)^2\Bigl[1 + c^2\Bigl(1 + \frac{n(n-1)}{2}z\Bigr)\Bigr], \tag{2.7}$$
so $p(y) = 0$ (and likewise $R_{\mathrm{norm}} = y(1 + \frac{n}{2}z)\csc\psi = 0$) occurs **if and only if** $(y, \varepsilon)$ lies on Branch 1 or Branch 2!

**Step 2: Sharp Rouch\'e bound $|y(\varepsilon; \psi)| \le y(-|\varepsilon|; \psi)$.** Fix $r \in (0, \varepsilon_*(n))$ and $\psi \in (0, \pi/2]$. By Lemma 2.1, at the real parameter $\varepsilon = -r \in (-\varepsilon_*(n), 0)$ the principal sheet has a unique smooth positive solution $R := y(-r; \psi) \in (0, y_c)$ with $u_0 := r R^{n-2} \in (0, 2/n)$ and $R^2 D(u_0; c^2) = 1$. Consider any complex $\varepsilon$ with $|\varepsilon| = r$ and any $y \in \mathbb{C}$ on the circle $|y| = R$, so $u := -\varepsilon y^{n-2} = u_0 e^{i\theta}$ for some $\theta \in \mathbb{R}$. Direct expansion gives
$$\bigl|D(u_0 e^{i\theta}; c^2)\bigr|^2 - D(u_0; c^2)^2 = 2u_0(1 - \cos\theta)\bigl[b(a + d u_0^2) - 2 a d u_0(1 + \cos\theta)\bigr]. \tag{2.8}$$
Since $1 + \cos\theta \le 2$, the bracket is bounded below by $Q(c^2, u_0) := a b - 4 a d u_0 + b d u_0^2$. Writing $u_0 = \frac{2}{n}(1 - s)$ with $s = 1 - \frac{n}{2}u_0 \in (0, 1)$, algebra gives the exact identity
$$Q(c^2, u_0) = 1 - (n-2)c^2 + 2(n-1)c^2 s + c^2(n c^2 + 1)s^2. \tag{2.9}$$
We prove $Q(c^2, u_0) > 0$ for all $c^2 \ge 0$ and all $r \in (0, \varepsilon_*(n))$:
- If $c^2 \le \frac{1}{n-2}$, then $1 - (n-2)c^2 \ge 0$ and $2(n-1)c^2 s + c^2(nc^2+1)s^2 \ge 0$, with strict inequality since $s > 0$ (and at $c^2 = 0$, $Q = 1$).
- If $c^2 > \frac{1}{n-2}$ and $s \ge \frac{n-2}{2(n-1)}$, then $-(n-2) + 2(n-1)s \ge 0$, so $Q \ge 1 + c^2(nc^2+1)s^2 > 1 > 0$.
- If $c^2 > \frac{1}{n-2}$ and $0 < s < \frac{n-2}{2(n-1)}$: since $r < \varepsilon_*(n)$, we have $R^{n-2} = u_0/r > u_0/\varepsilon_*(n) = (1-s)y_c^{n-2}$, hence $R^{-2} < \frac{n-2}{n}(1-s)^{-\alpha}$ with $\alpha := \frac{2}{n-2} \in (0, 2]$. Using $R^{-2} = D(u_0; c^2) = c^2 s^2 + \frac{n-2}{n} + \frac{2}{n}s$, we obtain
  $$(n-2)c^2 < \frac{(n-2)^2}{n s^2}\bigl[(1-s)^{-\alpha} - 1 - \alpha s\bigr] = \sum_{j=0}^{\infty} \frac{2(\alpha+2)\cdots(\alpha+j+1)}{(j+2)!}\,s^j.$$
  On the other hand, $\bigl[1 - \frac{2(n-1)}{n-2}s\bigr]^{-1} = \bigl[1 - (\alpha+2)s\bigr]^{-1} = \sum_{j=0}^{\infty}(\alpha+2)^j s^j$. Comparing term by term: the $j=0$ terms both equal $1$; for $j=1$, $\frac{2(\alpha+2)}{6} = \frac{1}{3}(\alpha+2) < \alpha+2$; and for every $j \ge 1$ the consecutive ratio of the left-hand series is $\frac{\alpha+j+2}{j+3} \le \frac{2+j+2}{j+3} \le \frac{5}{4} < 2 < \alpha+2$. Therefore $(n-2)c^2 < [1 - \frac{2(n-1)}{n-2}s]^{-1}$, which rearranges directly to
  $$1 - (n-2)c^2 + 2(n-1)c^2 s > 0 \implies Q(c^2, u_0) > 0.$$

Thus $|D(u_0 e^{i\theta}; c^2)| \ge D(u_0; c^2) = R^{-2}$ for all $\theta \in \mathbb{R}$, with strict inequality whenever $\theta \notin 2\pi\mathbb{Z}$. For any $R' \in (R, y_c)$ sufficiently close to $R$, $|y^2 D(-z; c^2)| > 1$ strictly on $|y| = R'$; since $D(-z; c^2)$ has no zeros in $|u| \le u_0 < 2/n$ (indeed $D(u_0; c^2) > 0$ and $|D(u; c^2)| \ge D(|u|; c^2) > 0$ by the same inequality applied at radius $|u|$), Rouch\'e's theorem on $|y| = R'$ shows that $F(y, \varepsilon; \psi) = 0$ has exactly two roots in $|y| < R'$, matching the two simple roots $\pm\sin\psi$ at $\varepsilon = 0$. Letting $R' \downarrow R$ proves $|y(\varepsilon; \psi)| \le R = y(-|\varepsilon|; \psi) < y_c$ and $|z(\varepsilon; \psi)| \le u_0 < 2/n$.

Moreover, since $p(y(-r; \psi)) > 0$ by Lemma 2.1, equation (2.7) at $\varepsilon = -r$ implies $\frac{n(n-1)}{2}\frac{c^2}{1+c^2}u_0 < 1$, which gives $|z(\varepsilon; \psi)| \le u_0 < |z_2|$ for every $\psi \in (0, \pi/2]$ and $|\varepsilon| < \varepsilon_*(n)$. Hence the principal sheet avoids both Branch 1 and Branch 2 on the entire open disk $\mathbb{D}_{\varepsilon_*(n)}$, so $y(\varepsilon; \psi)$, $h_\varepsilon(\psi)$, and $\rho_\varepsilon(\psi)$ are holomorphic and non-vanishing on $\mathbb{D}_{\varepsilon_*(n)} \times \mathbb{T}$.

**Step 3: Boundary extension to a $\Delta$-domain.** On $|\varepsilon| = \varepsilon_*(n)$ with $\varepsilon \notin \Sigma_n$:
- For $c^2 > \frac{1}{n-2}$, setting $u := (n-2)c^2 > 1$, the modulus of the Branch-2 critical value satisfies $\log(|\varepsilon_2|/\varepsilon_*(n)) = \frac{n}{2}\log(u+n-2) + \frac{n-2}{2}\log(nu-1) - \frac{n}{2}\log u + \text{const}$, whose derivative is
  $$g'(u) = \frac{n(n-2)(u-1)^2}{2 u (u+n-2)(nu-1)} > 0,$$
  so $|\varepsilon_2(\psi)| > \varepsilon_*(n)$ strictly; and Branch 1 only meets $|\varepsilon| = \varepsilon_*(n)$ at $\Sigma_n$.
- For $c^2 \le \frac{1}{n-2}$ and $\varepsilon \notin \Sigma_n$, on $|y| = y_c$ we have $u = -\varepsilon y^{n-2} = \frac{2}{n}e^{i\theta}$ and $Q(c^2, 2/n) = 1 - (n-2)c^2 \ge 0$; equality in (2.8) requires $\cos\theta = 1$, i.e. $u = 2/n$ and hence $\varepsilon y^{n-2} = -2/n$, $y^2 = y_c^2$, forcing $\varepsilon \in \Sigma_n$. Thus for $\varepsilon \notin \Sigma_n$, $|y(\varepsilon; \psi)| < y_c$ strictly, so the principal sheet stays strictly away from both Branch 1 and Branch 2. By compactness of $\{|\varepsilon| = \varepsilon_*(n),\, |\arg(\varepsilon/\varepsilon_c - 1)| \ge \theta_0\} \times \mathbb{T}$ and the implicit function theorem, $h_\varepsilon(\psi)$ and $\rho_\varepsilon(\psi)$ extend holomorphically with $\rho_\varepsilon \neq 0$ to $\mathcal{D}_{\eta, \theta_0}$ for some $\eta > 0$.

**Step 4: Proof of $|\arg\rho_\varepsilon(\psi)| < \frac{3\pi}{2}$ and $\operatorname{Re} I(\varepsilon) > 0$.** Using $R_{\mathrm{norm}} = y(1 + \frac{n}{2}z)\csc\psi$ and (2.7), we factor
$$\rho_\varepsilon(\psi) = \frac{R_{\mathrm{norm}}^3}{p(y)} = \frac{y}{\sin\psi}\cdot\Bigl(1 + \frac{n}{2}z\Bigr)\cdot\frac{1 + c^2}{1 + c^2 + \frac{n(n-1)}{2}c^2 z}. \tag{2.10}$$
For any $|\varepsilon| < \varepsilon_*(n)$ and $\psi \in (0, \pi/2]$:
1. Since $|z| \le u_0 < 2/n$, $\operatorname{Re}(1 + \frac{n}{2}z) > 0$, hence $|\arg(1 + \frac{n}{2}z)| < \frac{\pi}{2}$.
2. Since $\frac{n(n-1)}{2}\frac{c^2}{1+c^2}|z| \le \frac{n(n-1)}{2}\frac{c^2}{1+c^2}u_0 < 1$, $\operatorname{Re}\bigl(1 + \frac{n(n-1)}{2}\frac{c^2}{1+c^2}z\bigr) > 0$, hence $\bigl|\arg\frac{1+c^2}{1+c^2+\frac{n(n-1)}{2}c^2 z}\bigr| < \frac{\pi}{2}$.
3. Set $w := 1 + \frac{n}{2}z$, so $\operatorname{Re} w > 0$ and $D(-z; c^2) = c^2 w^2 + \frac{2}{n}w + \frac{n-2}{n}$. Whenever $\operatorname{Im} w \neq 0$, both $\operatorname{Im}(c^2 w^2) = 2 c^2 (\operatorname{Re} w)(\operatorname{Im} w)$ and $\operatorname{Im}(\frac{2}{n}w) = \frac{2}{n}\operatorname{Im} w$ have the exact same sign as $\operatorname{Im} w$, so $\operatorname{Im} D(-z; c^2) \neq 0$. Whenever $\operatorname{Im} w = 0$, $z \in (-2/n, 2/n)$ is real and $D(-z; c^2) > \frac{n-2}{n} > 0$. Therefore $D(-z; c^2)$ never touches $(-\infty, 0]$, so $|\arg D(-z; c^2)| < \pi$. Since $(y/\sin\psi)^2 = (1 + c^2)/D(-z; c^2)$ equals $+1$ at $\varepsilon = 0$, continuity yields $|\arg(y/\sin\psi)| = \frac{1}{2}|\arg D(-z; c^2)| < \frac{\pi}{2}$.

Summing the three bounds in (2.10) gives $|\arg\rho_\varepsilon(\psi)| < \frac{3\pi}{2}$ everywhere on $\mathbb{D}_{\varepsilon_*(n)} \times \mathbb{T}$. Taking the principal cube root gives $|\arg(\rho_\varepsilon(\psi)^{1/3})| < \frac{\pi}{2}$, i.e. $\operatorname{Re}(\rho_\varepsilon(\psi)^{1/3}) > 0$ pointwise on $\mathbb{T}$, and hence $\operatorname{Re} I(\varepsilon) = \int_0^{2\pi}\operatorname{Re}(\rho_\varepsilon(\psi)^{1/3})\,d\psi > 0$ for all $|\varepsilon| < \varepsilon_*(n)$. On the boundary $|\varepsilon| = \varepsilon_*(n)$, $\operatorname{Re}(\rho_\varepsilon(\psi)^{1/3}) \ge 0$ everywhere and equals $1 > 0$ at $\psi = 0$, so $\operatorname{Re} I(\varepsilon) > 0$ on the entire closed disk $|\varepsilon| \le \varepsilon_*(n)$ (including at $\Sigma_n$). By continuity and compactness, $I(\varepsilon) \neq 0$ on $\mathcal{D}_{\eta, \theta_0}$ for sufficiently small $\eta > 0$. $\square$

---

## 3. Lazutkin Parametrization and Corner Boundary-Layer Singularity Analysis

For $\varepsilon \in \mathcal{D}_{\eta, \theta_0}$, define the Lazutkin normal-angle map $T_\varepsilon : \mathbb{T} \to \mathbb{T}$ by
$$T_\varepsilon(\psi) := \frac{\pi}{2} + \frac{2\pi}{I(\varepsilon)}\int_{\pi/2}^{\psi} \rho_\varepsilon(v)^{1/3}\,dv, \qquad I(\varepsilon) = \int_0^{2\pi} \rho_\varepsilon(v)^{1/3}\,dv = 2\pi C(\varepsilon). \tag{3.1}$$
Because $\Gamma_\varepsilon$ is symmetric under $x \mapsto -x$, $\rho_\varepsilon(\pi - \psi) = \rho_\varepsilon(\psi)$, so $T_\varepsilon(\pi - \psi) = \pi - T_\varepsilon(\psi)$. For real $\varepsilon \in (-\varepsilon_*(n), \varepsilon_*(n))$, $T'_\varepsilon(\psi) = \rho_\varepsilon(\psi)^{1/3}/C(\varepsilon) > 0$, so $T_\varepsilon$ is a real-analytic circle diffeomorphism whose inverse $\Psi_\varepsilon^{\mathrm{Laz}}(t) := T_\varepsilon^{-1}(t)$ satisfies the Lazutkin differential equation and zero-mean normalization:
$$\rho_\varepsilon\bigl(\Psi_\varepsilon^{\mathrm{Laz}}(t)\bigr)\,\bigl((\Psi_\varepsilon^{\mathrm{Laz}})'(t)\bigr)^3 \equiv C(\varepsilon)^3, \qquad \int_0^{2\pi}\bigl(\Psi_\varepsilon^{\mathrm{Laz}}(t) - t\bigr)\,dt = 0. \tag{3.2}$$
By Lemma 2.2(3), $\operatorname{Re}(\rho_\varepsilon(\psi)^{1/3}) > 0$ on $\mathbb{D}_{\varepsilon_*(n)} \times \mathbb{T}$, so $T'_\varepsilon(\psi) = \rho_\varepsilon(\psi)^{1/3}/C(\varepsilon) \neq 0$, and $T_\varepsilon$ is injective on $\mathbb{T}$ because $\int_{\psi_1}^{\psi_2} \rho_\varepsilon(v)^{1/3}\,dv$ has strictly positive real part for all $0 < \psi_2 - \psi_1 < 2\pi$. Hence $T_\varepsilon$ is a holomorphic embedding of $\mathbb{T}$ into $\mathbb{C}/2\pi\mathbb{Z}$ for every $\varepsilon \in \mathcal{D}_{\eta, \theta_0}$, and $\Psi_\varepsilon^{\mathrm{Laz}}(t)$ extends holomorphically in $(\varepsilon, t)$ to $\mathcal{D}_{\eta, \theta_0} \times \mathbb{T}$ (and for each $\varepsilon \in \mathcal{D}_{\eta, \theta_0}$ to a complex strip $|\operatorname{Im} t| < \sigma(\varepsilon)$).

### Lemma 3.1 (Corner Boundary-Layer Asymptotics and Strip Width near $\varepsilon_c$)
Fix $n \ge 3$, consider the critical point $\varepsilon_c = -\varepsilon_*(n)$ (with identical results at $+\varepsilon_*(n)$ near $t = -\pi/2$ for odd $n$ via the symmetry $(y, \varepsilon, \psi, t) \mapsto (-y, -\varepsilon, -\psi, -t)$), and set $\delta := \varepsilon - \varepsilon_c$ in the sector $|\arg\delta| \le \pi - \theta_0$ ($\theta_0 \in (0, \pi/2)$) with $|\delta|$ sufficiently small. Let $I_c := I(\varepsilon_c) > 0$,
$$\gamma_n := \frac{I_c}{2\pi}\bigl((n-2)y_c^n\bigr)^{-1/6} > 0, \qquad u_0 := \arcsin\!\left(\frac{1}{\sqrt{n-1}}\right) = \arctan\!\left(\frac{1}{\sqrt{n-2}}\right), \qquad w_0 := \frac{K(1/\sqrt{n-1})}{\sqrt{n-1}\,\gamma_n},$$
where $K(k) = \int_0^{\pi/2}(1 - k^2\sin^2\phi)^{-1/2}\,d\phi$ is the complete elliptic integral of the first kind. Then:
1. **(Inner-cap elliptic limit)** Define the elliptic profile
   $$\Phi_n(w) := (n-1)\gamma_n^2 \sin(u(w))\cos(u(w)), \qquad \sin u(w) := \frac{1}{\sqrt{n-1}}\,\operatorname{sn}\!\Bigl(\sqrt{n-1}\,\gamma_n w,\;\frac{1}{\sqrt{n-1}}\Bigr). \tag{3.3}$$
   For any fixed compact set $W \subset \{w \in \mathbb{C} : |w| < w_0\}$, uniformly for $w \in W$ as $\delta \to 0$ in $|\arg\delta| \le \pi - \theta_0$:
   $$\delta^{1/3}\,(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}})''\Bigl(\frac{\pi}{2} - w\delta^{1/6}\Bigr) = \Phi_n(w) + O\bigl(|\delta|^{1/6}\bigr). \tag{3.4}$$
2. **(Global uniform bounds and complex-$t$ strip width)** There exist constants $c_n, C_n > 0$ depending only on $(n, \theta_0)$ such that for all $\delta \neq 0$ with $\varepsilon_c + \delta \in \mathcal{D}_{\eta, \theta_0}$, $\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}}(t)$ extends holomorphically to the strip $|\operatorname{Im} t| < \sigma(\delta) := c_n |\delta|^{1/3}$ and satisfies uniformly on $|\operatorname{Im} t| \le \sigma(\delta)$:
   $$\bigl|(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}})'(t)\bigr| \le C_n |\delta|^{-1/6}, \qquad \bigl|(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}})'(t)\bigr|^{-1} \le C_n, \qquad \bigl|(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}})''(t)\bigr| \le C_n |\delta|^{-1/3}, \tag{3.5}$$
   and more generally $\bigl|\partial_t^r \Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}}(t)\bigr| \le C_{n,r} |\delta|^{-(r-1)/3}$ for all $r \ge 2$ (and $h_{\varepsilon_c+\delta}(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}}(t))$ is uniformly $O(1)$ with $r$-th $t$-derivative $O(|\delta|^{-(r-1)/3})$).

*Proof.* Set $\xi := y_c - y$ and $u := \frac{\pi}{2} - \psi$ (so $c = \tan u$). Expanding $r(y)$, $A(y)$, $B(y)$ around $(y, \varepsilon) = (y_c, \varepsilon_c)$ using $\varepsilon_c y_c^{n-2} = -2/n$ and $r''(y_c) = 2(n-2)$:
$$r(y) = (n-2)\xi^2 - \delta y_c^n + O(\xi^3, \delta\xi), \qquad A(y) = (n-2)\xi + O(\xi^2, \delta), \qquad B(y) = -(n-2) + O(\xi, \delta).$$

*Region I (Inner cap: $|u| \le u_0 - \eta_1$).* Here $x = A(y)\tan u = (n-2)\xi\tan u + O(\xi^2, \delta)$. Substituting into $x^2 = r(y)$ gives
$$(n-2)\xi^2\bigl(1 - (n-2)\tan^2 u\bigr) = \delta y_c^n\bigl(1 + O(|\delta|^{1/2})\bigr) \implies \xi = \sqrt{\frac{\delta y_c^n}{n-2}}\,\frac{\cos u}{\sqrt{1 - (n-1)\sin^2 u}}\,\bigl(1 + O(|\delta|^{1/2})\bigr).$$
Using $q(y) = A(y)^2\sec^2 u = (n-2)^2 \xi^2 \sec^2 u (1 + O(|\delta|^{1/2}))$ and $p(y) = A(y)^2 + r(y)B(y) = (n-2)\delta y_c^n + O(|\delta|^{3/2})$ (the $O(\xi^2)$ terms cancel identically because $A^2 + (n-2)\xi^2(-(n-2)) = 0$!), we obtain uniformly on compact subsets of $\{|u| < u_0\}$:
$$\rho_{\varepsilon_c+\delta}\Bigl(\frac{\pi}{2} - u\Bigr) = \frac{q^{3/2}}{p} = \sqrt{(n-2)y_c^n}\,\delta^{1/2}\,\bigl(1 - (n-1)\sin^2 u\bigr)^{-3/2}\,\bigl(1 + O(|\delta|^{1/2})\bigr). \tag{3.6}$$
Furthermore, splitting $I(\varepsilon_c+\delta) = \int_0^{2\pi} \rho_{\varepsilon_c+\delta}(\psi)^{1/3}\,d\psi$ into the outer arc (where $\rho_{\varepsilon_c+\delta} \to \rho_{\varepsilon_c} > 0$) and the inner cap + transition layer (where $\int \rho^{1/3} d\psi = O(|\delta|^{1/6})$) yields $I(\varepsilon_c + \delta) = I_c + O(|\delta|^{1/6})$. Integrating $\rho^{1/3}$ from $u = 0$ gives
$$\frac{\pi}{2} - T_{\varepsilon_c+\delta}\Bigl(\frac{\pi}{2} - u\Bigr) = \gamma_n^{-1}\delta^{1/6}\int_0^u \frac{dv}{\sqrt{1 - (n-1)\sin^2 v}}\,\bigl(1 + O(|\delta|^{1/6})\bigr). \tag{3.7}$$
Setting $w = (\frac{\pi}{2} - t)\delta^{-1/6}$ and inverting (3.7) gives $\sin u(w) = \frac{1}{\sqrt{n-1}}\operatorname{sn}(\sqrt{n-1}\gamma_n w, 1/\sqrt{n-1}) + O(|\delta|^{1/6})$ uniformly on compact subsets of $\{|w| < w_0\}$. From (3.2) and (3.6),
$$(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}})'(t) = \frac{I(\varepsilon_c+\delta)}{2\pi}\,\rho_{\varepsilon_c+\delta}\Bigl(\frac{\pi}{2} - u\Bigr)^{-1/3} = \gamma_n\,\delta^{-1/6}\sqrt{1 - (n-1)\sin^2 u}\,\bigl(1 + O(|\delta|^{1/6})\bigr).$$
Differentiating with respect to $t$ using $du/dt = -(\Psi^{\mathrm{Laz}})'$ gives
$$(\Psi_{\varepsilon_c+\delta}^{\mathrm{Laz}})''(t) = -\frac{1}{2}\frac{d}{du}\bigl[((\Psi^{\mathrm{Laz}})')^2\bigr] = \delta^{-1/3}\,(n-1)\gamma_n^2\sin u\cos u + O(|\delta|^{-1/6}),$$
establishing (3.4).

*Region II (Corner transition layer: $|u - u_0| = O(|\delta|^{1/3})$).* Near $u = u_0$ ($c^2 = \frac{1}{n-2}$), the quadratic coefficient in $F(y, \varepsilon; \psi) = 0$ vanishes and the cubic term enters: setting $\xi = \delta^{1/3}\tilde\xi$ and $\psi - \psi_0 = \delta^{1/3}\tilde w$ (with $\psi_0 = \frac{\pi}{2} - u_0 = \arctan\sqrt{n-2}$), the local normal equation reduces to $a_1 \tilde\xi^3 + a_2 \tilde w \tilde\xi^2 = a_3$ with $a_1, a_2, a_3 > 0$, while $q \sim c_q \delta^{2/3}\tilde\xi^2$ and $p \sim \delta(c_{p1}\tilde\xi^3 + c_{p2})$ (with $c_{p1}, c_{p2} > 0$). Hence $\rho = q^{3/2}/p = \Theta(1)$ is bounded above and below uniformly for $|\arg\delta| \le \pi - \theta_0$, with $\partial_\psi^r \rho = O(|\delta|^{-r/3})$. Since $T'_\varepsilon = \rho^{1/3}/C(\varepsilon) = \Theta(1)$ on this layer, the inverse $\Psi^{\mathrm{Laz}}$ satisfies $\Psi' = \Theta(1)$, $\Psi'' = -\frac{1}{3}C(\varepsilon)^2 \rho^{-5/3}\rho' = O(|\delta|^{-1/3})$, and analyticity holds on a complex-$t$ disk of radius $c_n |\delta|^{1/3}$ around every real point of the layer.

*Region III (Outer smooth arc: $|\psi| \le \psi_0 - \eta_1$).* Here $\rho_{\varepsilon_c+\delta}(\psi)$ stays uniformly bounded away from $0$ and $\infty$ with $O(1)$ derivatives of all orders, so $(\Psi^{\mathrm{Laz}})' = \Theta(1)$ and $\partial_t^r \Psi^{\mathrm{Laz}} = O(1)$ on a fixed $O(1)$ complex-$t$ strip.

Combining Regions I, II, and III (noting that in Region I, $|T'_\varepsilon| \ge c |\delta|^{1/6}$ on the strip $|\operatorname{Im} u| \le c' |\delta|^{1/6}$, giving a $t$-strip of width $\gtrsim |\delta|^{1/3}$, and $|(\Psi^{\mathrm{Laz}})'| \ge c$ everywhere because $\rho_\varepsilon$ is bounded above uniformly on $\mathcal{D}_{\eta, \theta_0}$) yields (3.5) and the higher-derivative bounds by Cauchy's estimates on disks of radius $\frac{1}{2}c_n|\delta|^{1/3}$. $\square$

### Proposition 3.2 (Exact Singularity Analysis for $(\Psi_k^{\mathrm{Laz}})''(t)$)
Let $\Psi_\varepsilon^{\mathrm{Laz}}(t) = t + \sum_{k=1}^{\infty} \varepsilon^k \Psi_k^{\mathrm{Laz}}(t)$. Define the Hankel-contour function
$$G_n(\sigma) := \frac{1}{2\pi i}\int_{\mathcal{H}} \bigl(\varepsilon_*(n) z\bigr)^{-1/3}\,\Phi_n\!\Bigl(\sigma\bigl(\varepsilon_*(n) z\bigr)^{-1/6}\Bigr)\,e^z\,dz \qquad (\sigma > 0), \tag{3.8}$$
where $\mathcal{H}$ is the counterclockwise Hankel contour around $(-\infty, 0]$ consisting of two rays $\arg z = \pm \frac{2\pi}{3}$ joined by a circular arc $|z| = R_0$ chosen with $R_0 > (\sigma / w_0)^6 / \varepsilon_*(n)$ so that $|w| = \sigma(\varepsilon_*(n)|z|)^{-1/6} < w_0$ everywhere on $\mathcal{H}$. Then:
1. $G_n(\sigma)$ is real-valued, smooth, and bounded on $(0, \infty)$, with small-$\sigma$ expansion
   $$G_n(\sigma) = \frac{(n-1)\gamma_n^3}{\sqrt{\pi\,\varepsilon_*(n)}}\,\sigma + O(\sigma^3) \qquad (\sigma \to 0^+), \tag{3.9}$$
   so that
   $$\kappa_n := \sup_{\sigma > 0} |G_n(\sigma)| > 0 \tag{3.10}$$
   is strictly positive and finite for every $n \ge 3$.
2. As $k \to +\infty$,
   $$\sup_{t \in \mathbb{T}} \bigl|(\Psi_k^{\mathrm{Laz}})''(t)\bigr| = \kappa_n\,k^{-2/3}\,\varepsilon_*(n)^{-k}\,\bigl(1 + O(k^{-1/6})\bigr). \tag{3.11}$$

*Proof.* By Lemma 2.2, $\Psi_\varepsilon^{\mathrm{Laz}}(t)$ is holomorphic on $\mathcal{D}_{\eta, \theta_0}$. For $k \ge 1$ and $t \in \mathbb{T}$, deform the Cauchy contour in $(\Psi_k^{\mathrm{Laz}})''(t) = \frac{1}{2\pi i}\oint (\Psi_\varepsilon^{\mathrm{Laz}})''(t)\,\varepsilon^{-k-1}\,d\varepsilon$ to the boundary of $\mathcal{D}_{\eta, \theta_0}$ indented at $\varepsilon_c \in \Sigma_n$ by Hankel loops $\mathcal{H}_{k, \varepsilon_c}$ of radius $R_0 \varepsilon_*(n)/k$ (with rays at angle $\pm 2\pi/3$ around the branch cut). The outer arc $|\varepsilon| = \varepsilon_*(n) + \eta$ contributes $O((\varepsilon_*(n)+\eta)^{-k})$, exponentially smaller than $\varepsilon_*(n)^{-k}$.

For the upper bound: by (3.5), $|(\Psi_\varepsilon^{\mathrm{Laz}})''(t)| \le C_n |\delta|^{-1/3}$ on $\mathcal{H}_{k, \varepsilon_c}$. Substituting $\varepsilon = \varepsilon_c(1 - z/k)$ gives $|\delta| = \varepsilon_*(n)|z|/k$, $|d\varepsilon/\varepsilon^{k+1}| = \varepsilon_*(n)^{-k} k^{-1} |1 - z/k|^{-k-1}|dz| \le C \varepsilon_*(n)^{-k} k^{-1} e^{\operatorname{Re} z}|dz|$ on the Hankel rays, hence $\sup_{t \in \mathbb{T}} |(\Psi_k^{\mathrm{Laz}})''(t)| \le C'_n k^{-2/3} \varepsilon_*(n)^{-k}$. Moreover, for any $t$ at distance $\ge \Lambda k^{-1/6}$ from $\pm\pi/2$ ($\Lambda \to \infty$), choosing $R_0$ large pushes the point into Region III on the outer rays and yields $\lim_{\Lambda \to \infty} \limsup_{k \to \infty} k^{2/3}\varepsilon_*(n)^k \sup_{|t \mp \pi/2| \ge \Lambda k^{-1/6}} |(\Psi_k^{\mathrm{Laz}})''(t)| = 0$.

For the inner cap $t = \frac{\pi}{2} - \sigma k^{-1/6}$ (and symmetrically $t = -\frac{\pi}{2} + \sigma k^{-1/6}$ at $+\varepsilon_*(n)$ for odd $n$; note that the two singularities live at separated angles $\pm\pi/2$ and do not interfere to leading order!): substituting $\varepsilon = -\varepsilon_*(n)(1 - z/k)$ gives $\delta = \varepsilon_*(n) z/k$, $w = \sigma(\varepsilon_*(n) z)^{-1/6}$, and $\frac{d\varepsilon}{\varepsilon^{k+1}} = (-1)^k \varepsilon_*(n)^{-k} k^{-1} e^z(1 + O(z^2/k))\,dz$. Choosing $R_0 > (\sigma / (0.85 w_0))^6/\varepsilon_*(n)$ ensures $|w| \le 0.85 w_0 < w_0$ everywhere on $\mathcal{H}$, so (3.4) applies uniformly on $\mathcal{H}$ and dominated convergence yields
$$(-1)^k k^{2/3}\varepsilon_*(n)^k\,(\Psi_k^{\mathrm{Laz}})''\Bigl(\frac{\pi}{2} - \sigma k^{-1/6}\Bigr) = G_n(\sigma) + O(k^{-1/6})$$
uniformly on compact intervals of $\sigma > 0$. Taking the supremum over $\sigma > 0$ proves (3.11). Finally, as $w \to 0$, $\sin u(w) = \gamma_n w + O(w^3)$, so $\Phi_n(w) = (n-1)\gamma_n^3 w + O(w^3)$; substituting into (3.8) and using Hankel's formula $\frac{1}{2\pi i}\int_{\mathcal{H}} z^{-1/2} e^z\,dz = 1/\Gamma(1/2) = 1/\sqrt{\pi}$ gives (3.9), hence $\kappa_n > 0$. $\square$

---

## 4. Exact Finite-$q$ Non-Resonant Solution via Jacobi Factorization and Contraction Mapping

This section bridges the $\omega \to 0$ Lazutkin curve $\Psi_\varepsilon^{\mathrm{Laz}}$ and the finite-$q$ perturbative lift $\varphi_\varepsilon^{[1/q]}$.

### Lemma 4.1 (Exact $O(\omega^3)$ Reflection Expansion and Higher-Order Normal Form)
Write $\varphi(t) = F(t - \omega/2)$ for a smooth $2\pi$-periodic lift $F(t) - t$. Then as $\omega \to 0$:
$$E_\varepsilon^{[1/q]}(\varphi)\!\left(s - \frac{\omega}{2}\right) = \frac{\omega^3}{12\,F'(s)}\,\frac{d}{ds}\Bigl[\rho_\varepsilon\bigl(F(s)\bigr)\,(F'(s))^3\Bigr] + \sum_{j=2}^{J} \omega^{2j+1}\,\mathcal{M}_{2j+1}[h_\varepsilon, F](s) + R_{2J+3}(s), \tag{4.1}$$
where each $\mathcal{M}_{2j+1}$ is a differential polynomial in $h_\varepsilon(F), \dots, h_\varepsilon^{(2j+1)}(F)$ and $F', \dots, F^{(2j+1)}$. Moreover, for any fixed $J \ge 1$ and $\varepsilon \in \mathcal{D}_{\eta, \theta_0}$, there exists a unique $J$-th order Marvizi–Melrose / Lazutkin normal-form lift
$$F_\varepsilon^{(J)}(t) := \Psi_\varepsilon^{\mathrm{Laz}}(t) + \sum_{j=1}^{J} \omega^{2j}\,\Psi_\varepsilon^{(2j)}(t), \qquad \int_0^{2\pi}\Psi_\varepsilon^{(2j)}(t)\,dt = 0, \tag{4.2}$$
such that $\varphi_*^{(J)}(t) := F_\varepsilon^{(J)}(t - \omega/2)$ satisfies $E_\varepsilon^{[1/q]}(\varphi_*^{(J)})(t) = O(\omega^{2J+3})$. On the $\Delta$-domain $\mathcal{D}_{\eta, \theta_0}$ with strip width $\sigma(\delta) = c_n |\delta|^{1/3}$, each correction satisfies uniformly on $|\operatorname{Im} t| \le \frac{1}{2}\sigma(\delta)$:
$$\bigl|\Psi_\varepsilon^{(2j)}(t)\bigr| \le C_{n,j}\,|\delta|^{-2j/3}, \qquad \bigl|E_\varepsilon^{[1/q]}(\varphi_*^{(J)})(t)\bigr| \le C_{n,J}\,\omega^{2J+3}\,|\delta|^{-(2J+2)/3}. \tag{4.3}$$

*Proof.* Set $\varphi_0 = F(s-\omega)$, $\varphi_1 = F(s)$, $\varphi_2 = F(s+\omega)$, $\psi_0 = (\varphi_0+\varphi_1)/2$, $\theta_0 = (\varphi_1-\varphi_0)/2$, $\psi_1 = (\varphi_1+\varphi_2)/2$, $\theta_1 = (\varphi_2-\varphi_1)/2$. Expanding $A_1 + A_0 - B_1 + B_0$ in powers of $\omega$ around $s$: all even powers $\omega^{2r}$ vanish identically by the reflection symmetry $\omega \mapsto -\omega$ (which swaps $(\psi_0, \theta_0) \leftrightarrow (\psi_1, -\theta_1)$, negating $A_1 + A_0$ and negating $-B_1 + B_0$); the $\omega^1$ term is $h'(F)F' - h'(F)F' \equiv 0$; and direct Taylor expansion at $\omega^3$ gives
$$[\omega^3]\,E = \frac{1}{12}F'(s)\Bigl[\bigl(h'(F) + h'''(F)\bigr)(F')^2 + 3\bigl(h(F) + h''(F)\bigr)F''\Bigr] = \frac{1}{12\,F'(s)}\,\frac{d}{ds}\Bigl[\rho_\varepsilon(F)\,(F')^3\Bigr].$$
Linearizing $[\omega^3]\,E$ around $F = \Psi_\varepsilon^{\mathrm{Laz}}$ (using $\rho_\varepsilon(\Psi^{\mathrm{Laz}})((\Psi^{\mathrm{Laz}})')^3 = C(\varepsilon)^3$) gives the scalar second-order linear ODE
$$L_{\mathrm{Laz}}(u) := \frac{1}{12\,(\Psi^{\mathrm{Laz}})'}\frac{d}{ds}\!\left[\frac{3 C(\varepsilon)^3}{(\Psi^{\mathrm{Laz}})'}\,u' + \rho'_\varepsilon(\Psi^{\mathrm{Laz}})((\Psi^{\mathrm{Laz}})')^3 u\right],$$
which simplifies via $\rho'_\varepsilon(\Psi^{\mathrm{Laz}})((\Psi^{\mathrm{Laz}})')^4 + 3\rho_\varepsilon(\Psi^{\mathrm{Laz}})((\Psi^{\mathrm{Laz}})')^2(\Psi^{\mathrm{Laz}})'' = 0$ to the exact divergence form
$$L_{\mathrm{Laz}}(u) = \frac{C(\varepsilon)^3}{4\,(\Psi^{\mathrm{Laz}})'(s)}\,\frac{d^2}{ds^2}\!\left(\frac{u(s)}{(\Psi^{\mathrm{Laz}})'(s)}\right). \tag{4.4}$$
Moreover, the exact flux identity $\int_0^{2\pi} E_\varepsilon^{[1/q]}(\varphi)(t)\,\varphi'(t+\omega)\,dt \equiv 0$ (which holds for **every** smooth lift $\varphi$, because $E_\varepsilon^{[1/q]}(\varphi)(t) = \partial_2 S(\varphi(t), \varphi(t+\omega)) + \partial_1 S(\varphi(t+\omega), \varphi(t+2\omega))$ and $\int_0^{2\pi}\frac{d}{dt} S(\varphi(t), \varphi(t+\omega))\,dt = 0$) guarantees that at every order $\omega^{2j+1}$, the right-hand side multiplied by $(\Psi^{\mathrm{Laz}})'$ has zero mean over $\mathbb{T}$. Therefore (4.4) can be integrated twice uniquely with zero mean for $\Psi_\varepsilon^{(2j)}$ at every $j = 1, \dots, J$. Tracking derivatives via Lemma 3.1(2) (where each $\partial_t$ costs $|\delta|^{-1/3}$ on $|\operatorname{Im} t| \le \frac{1}{2}\sigma(\delta)$) yields (4.3). $\square$

### Lemma 4.2 (Exact Discrete Sturm–Liouville / Jacobi Factorization and Explicit Inverse of $\Pi_{\mathrm{nr}}\mathcal{J}_*$)
Let $\mathcal{F}_{q, \varepsilon}(\varphi) := E_\varepsilon^{[1/q]}(\varphi)$, and consider the **Non-Resonant Bialy–Mironov (NR-BM)** equation
$$\Pi_{\mathrm{nr}}\bigl[\mathcal{F}_{q, \varepsilon}(\varphi)\bigr] = 0, \qquad \mu_{q\mathbb{Z}}\!\left\{\varphi(t) - t + \frac{\pi}{q}\right\} = 0, \tag{4.5}$$
where $\Pi_{\mathrm{nr}} = I - \mu_{q\mathbb{Z}}$ projects onto the non-resonant Fourier modes $\mathbb{Z} \setminus q\mathbb{Z}$. Let $\varphi_* := \varphi_*^{(J)}$ be the $J$-th normal-form lift from Lemma 4.1 (shifted by a $q\mathbb{Z}$-mode adjustment of size $O(e^{-c\sigma(\delta)q})$ so that $\mu_{q\mathbb{Z}}\{\varphi_* - t + \pi/q\} = 0$), and let $\mathcal{J}_* := D\mathcal{F}_{q, \varepsilon}(\varphi_*)$ be the linearization of $\mathcal{F}_{q, \varepsilon}$ at $\varphi_*$.
1. **(Exact Jacobi factorization)** For every smooth $2\pi$-periodic function $w(t)$, setting $v(t) = \varphi_*'(t)\,w(t)$ gives the exact identity
   $$\varphi_*'(t+\omega)\,(\mathcal{J}_* v)(t) = \delta\bigl(p_*(t)\,\delta\{w\}(t)\bigr) + r_*(t)\,w(t+\omega), \tag{4.6}$$
   where
   $$p_*(t) := \frac{1}{2}\rho_\varepsilon(\psi_*(t))\sin\theta_*(t)\,\varphi_*'(t)\,\varphi_*'(t+\omega) = \frac{\omega}{4}C(\varepsilon)^3\Bigl(1 + O\bigl(\omega^2|\delta|^{-2/3}\bigr)\Bigr), \tag{4.7}$$
   and $r_*(t) := \varphi_*'(t+\omega)\,\frac{d}{dt}\mathcal{F}_{q, \varepsilon}(\varphi_*)(t) = O(\omega^{2J+3}|\delta|^{-(2J+3)/3})$.
2. **(Explicit inverse on the difference-weighted Wiener algebra)** For any strip width $\sigma > 0$, define the Wiener algebra $W_\sigma := \{u(t) = \sum_{l \in \mathbb{Z}} \hat u_l e^{ilt} : \|u\|_\sigma := \sum_l |\hat u_l| e^{\sigma|l|} < \infty\}$ and the difference-weighted norm $\|u\|_{1, \sigma} := \|u\|_\sigma + \frac{1}{\omega}\|\delta u\|_\sigma$. On the closed subspace $W_\sigma^{\mathrm{nr}} := \{u \in W_\sigma : \mu_{q\mathbb{Z}}\{u\} = 0\}$, the operator $\Pi_{\mathrm{nr}}\mathcal{J}_* : W_{1, \sigma}^{\mathrm{nr}} \to W_\sigma^{\mathrm{nr}}$ is invertible whenever $q$ is sufficiently large and $\omega^2|\delta|^{-2/3}$ is sufficiently small, with explicit norm bound
   $$\bigl\|(\Pi_{\mathrm{nr}}\mathcal{J}_*)^{-1}\bigr\|_{W_\sigma^{\mathrm{nr}} \to W_{1, \sigma}^{\mathrm{nr}}} \le C_n\,q^3\,|\delta|^{-2/3}. \tag{4.8}$$

*Proof.* Since $\mathcal{F}_{q, \varepsilon}(\varphi)(t) = \partial_2 S_\varepsilon(\varphi(t), \varphi(t+\omega)) + \partial_1 S_\varepsilon(\varphi(t+\omega), \varphi(t+2\omega))$, linearizing at $\varphi_*$ gives
$$(\mathcal{J}_* v)(t) = a_*(t)\,v(t) + b_*(t)\,v(t+\omega) + a_*(t+\omega)\,v(t+2\omega),$$
where $a_*(t) = \partial_{12} S_\varepsilon(\varphi_*(t), \varphi_*(t+\omega)) = \frac{1}{2}\rho_\varepsilon(\psi_*(t))\sin\theta_*(t)$. Differentiating $\mathcal{F}_{q, \varepsilon}(\varphi_*)(t)$ in $t$ yields $(\mathcal{J}_* \varphi_*')(t) = \frac{d}{dt}\mathcal{F}_{q, \varepsilon}(\varphi_*)(t)$. Substituting $v = \varphi_*' w$, multiplying by $\varphi_*'(t+\omega)$, and subtracting $w(t+\omega)\varphi_*'(t+\omega)(\mathcal{J}_* \varphi_*')(t)$ immediately gives (4.6) with $p_*(t) = a_*(t)\varphi_*'(t)\varphi_*'(t+\omega)$ and $r_*(t) = \varphi_*'(t+\omega)\frac{d}{dt}\mathcal{F}_{q, \varepsilon}(\varphi_*)(t)$. On $\varphi_* = \varphi_*^{(J)}$, $\sin\theta_*(t) = \frac{\omega}{2}\varphi_*'(t+\omega/2)(1 + O(\omega^2|\delta|^{-2/3}))$, so (3.2) yields (4.7).

To invert $\Pi_{\mathrm{nr}}\mathcal{J}_*(v) = f$ for $f, v \in W_\sigma^{\mathrm{nr}}$, write $v = \varphi_*' w$ and decompose $w = \tilde w + \alpha$ with $\tilde w \in W_\sigma^{\mathrm{nr}}$ and $\alpha = \mu_{q\mathbb{Z}}\{w\}$ ($2\pi/q$-periodic). Since $\mu_{q\mathbb{Z}}\{\varphi_*'\} = 1 + O(e^{-c\sigma q}) \neq 0$, the condition $\mu_{q\mathbb{Z}}\{v\} = 0$ uniquely determines $\alpha = -\mu_{q\mathbb{Z}}\{\varphi_*'\tilde w\}/\mu_{q\mathbb{Z}}\{\varphi_*'\}$. Because $\alpha$ is $2\pi/q$-periodic, $\delta\{\alpha\} \equiv 0$. Writing $\mathcal{J}_*(v) = f + \beta$ with $\beta$ $2\pi/q$-periodic and multiplying by $\varphi_*'(t+\omega)$ turns (4.6) into
$$\delta\bigl(p_*\,\delta\{\tilde w\}\bigr) + r_*(\tilde w + \alpha)(t+\omega) = \varphi_*'(t+\omega)\,(f + \beta).$$
First invert the principal part $\delta(p_*\,\delta\{\tilde w\}) = \varphi_*'(t+\omega)(f + \beta) =: g$! Applying $\mu_{q\mathbb{Z}}$ (using $\mu_{q\mathbb{Z}}\circ\delta = 0$) uniquely fixes $\beta = -\mu_{q\mathbb{Z}}\{\varphi_*'(t+\omega)f\}/\mu_{q\mathbb{Z}}\{\varphi_*'(t+\omega)\}$. Then $G := \delta^{-1} g \in W_\sigma^{\mathrm{nr}}$ is well-defined and satisfies $p_*\,\delta\{\tilde w\} = G + \gamma$ for a unique $2\pi/q$-periodic $\gamma$. Dividing by $p_*$ (which is bounded away from $0$ by (4.7)) and applying $\mu_{q\mathbb{Z}}$ uniquely fixes $\gamma = -\mu_{q\mathbb{Z}}\{G/p_*\}/\mu_{q\mathbb{Z}}\{1/p_*\}$, yielding the closed-form principal inverse
$$\delta\{\tilde w\} = \frac{G + \gamma}{p_*}, \qquad \tilde w = \delta^{-1}\!\left(\frac{G + \gamma}{p_*}\right). \tag{4.9}$$
On $W_\sigma^{\mathrm{nr}}$, $\delta^{-1}$ is diagonal in Fourier modes with $\|\delta^{-1}\|_{W_\sigma^{\mathrm{nr}} \to W_\sigma^{\mathrm{nr}}} = \frac{1}{2\sin(\pi/q)} \le \frac{q}{4}$, and $\mu_{q\mathbb{Z}}$ has norm $1$. Since $\|u\|_{W_{\sigma/2}} \le C \sigma^{-1/2} \|u\|_{H^\infty(\mathbb{T}_\sigma)}$ and $\|1/p_*\|_{W_{\sigma/2}} \le C q |\delta|^{-1/6}$ while $\|\varphi_*'\|_{W_{\sigma/2}} \le C |\delta|^{-1/3}$, formula (4.9) gives $\|\tilde w\|_{W_{\sigma/2}} \le C q^3 |\delta|^{-1/2}\|f\|_{W_{\sigma/2}}$ and $\frac{1}{\omega}\|\delta\tilde w\|_{W_{\sigma/2}} \le C q \cdot q^2 |\delta|^{-1/2} \|f\|_{W_{\sigma/2}}$, hence $\|v\|_{1, \sigma/2} \le C_n q^3 |\delta|^{-2/3}\|f\|_{W_{\sigma/2}}$. Finally, the perturbation $r_*$ has norm $O(q^{-(2J+3)}|\delta|^{-(2J+3)/3})$, so multiplying by the principal inverse yields a Neumann-series perturbation of size $O(q^{-2J}|\delta|^{-(2J+5)/3}) \ll 1$ for $J \ge 2$ on $|\delta| \ge M/q$. This proves (4.8). $\square$

### Proposition 4.3 (Holomorphic Existence of $\varphi_{q, \varepsilon}^{\mathrm{nr}}$ on Compact Disks and on the Hankel $\Delta$-Domain)
Fix $n \ge 3$.
1. **(Compact disk)** For any fixed $R \in (0, \varepsilon_*(n))$, there exist $q_0(R) \ge 3$ and $C_R > 0$ such that for all $q \ge q_0(R)$, the NR-BM equation (4.5) has a unique holomorphic solution $\varphi_{q, \varepsilon}^{\mathrm{nr}}(t) = t - \frac{\pi}{q} + \sum_{k=1}^{\infty} \varepsilon^k \tilde\varphi_k^{[1/q]}(t)$ on $\{|\varepsilon| \le R\} \times \mathbb{T}_{\sigma_R}$ (for a fixed strip width $\sigma_R > 0$) satisfying $\|\varphi_{q, \varepsilon}^{\mathrm{nr}} - \Psi_\varepsilon^{\mathrm{Laz}}(\cdot - \omega/2)\|_{1, \sigma_R} \le C_R q^{-2}$.
2. **(Hankel $\Delta$-domain)** There exist constants $M_0, q_0, C > 0$ (depending only on $n, \theta_0$) such that for all $q \ge q_0$, $\varphi_{q, \varepsilon}^{\mathrm{nr}}(t)$ extends holomorphically to the Hankel $\Delta$-domain
   $$\mathcal{D}_{q, M_0} := \Bigl\{\varepsilon \in \mathcal{D}_{\eta, \theta_0} : \operatorname{dist}(\varepsilon, \Sigma_n) \ge \frac{M_0}{q}\Bigr\}$$
   with strip width $\frac{1}{2}\sigma(\delta) = \frac{1}{2}c_n|\delta|^{1/3}$, and satisfies uniformly for $\varepsilon \in \mathcal{D}_{q, M_0}$:
   $$\bigl\|\varphi_{q, \varepsilon}^{\mathrm{nr}} - \Psi_\varepsilon^{\mathrm{Laz}}(\cdot - \omega/2)\bigr\|_{C^2(\mathbb{T})} \le C\,q^{-2}\,|\delta|^{-4/3}. \tag{4.10}$$
3. **(Exact agreement with perturbative coefficients)** For every $q \ge q_0$ and every $1 \le k \le m(q)$, the $k$-th Taylor coefficient $\tilde\varphi_k^{[1/q]}(t)$ of $\varphi_{q, \varepsilon}^{\mathrm{nr}}(t)$ coincides identically with the perturbative $1/q$-caustic coefficient $\varphi_k^{[1/q]}(t)$ of Koudjinan–Ram\'irez-Ros [1].

*Proof.* Write $\varphi = \varphi_*^{(J)} + v$ with $v \in W_{1, \sigma/2}^{\mathrm{nr}}$ and reformulate (4.5) as the fixed-point equation
$$v = \mathcal{T}_q(v) := -(\Pi_{\mathrm{nr}}\mathcal{J}_*)^{-1}\,\Pi_{\mathrm{nr}}\Bigl[\mathcal{F}_{q, \varepsilon}(\varphi_*^{(J)}) + \mathcal{N}_q(v)\Bigr],$$
where $\mathcal{N}_q(v) := \mathcal{F}_{q, \varepsilon}(\varphi_*^{(J)} + v) - \mathcal{F}_{q, \varepsilon}(\varphi_*^{(J)}) - \mathcal{J}_* v$ is purely quadratic and higher order in $(v, \delta v)$. Expanding $\sigma\{h'_\varepsilon(\psi)\sin\theta\} - \delta\{h_\varepsilon(\psi)\cos\theta\}$ in $(\delta\psi, \delta\theta) = (\frac{1}{2}\sigma v, \frac{1}{2}\delta v)$ and using $\|\delta v\|_{\sigma/2} \le \omega \|v\|_{1, \sigma/2}$ together with $\delta(fg) = \tau(f)\delta g + (\delta f)g$, every quadratic term in $\mathcal{N}_q(v)$ gains at least one factor of $\omega$:
$$\|\mathcal{N}_q(v)\|_{\sigma/2} \le C_1\,\omega\,|\delta|^{-4/3}\,\|v\|_{1, \sigma/2}^2, \qquad \|\mathcal{N}_q(v_1) - \mathcal{N}_q(v_2)\|_{\sigma/2} \le C_1\,\omega\,|\delta|^{-4/3}\,(\|v_1\|_{1, \sigma/2} + \|v_2\|_{1, \sigma/2})\,\|v_1 - v_2\|_{1, \sigma/2}$$
provided $\|v\|_{1, \sigma/2} \le c' |\delta|^{1/3}$ (so $\psi_* + \delta\psi$ stays inside the analyticity strip of $h_\varepsilon$).

- **On a compact disk $|\varepsilon| \le R < \varepsilon_*(n)$** (where $|\delta| \ge \varepsilon_*(n) - R = \Theta(1)$): take $J = 1$ (so $\varphi_*^{(1)}$ cancels both the $O(\omega^3)$ and $O(\omega^5)$ terms, leaving residual $O(\omega^7) = O(q^{-7})$). By (4.3) and (4.8), $\|\mathcal{T}_q(0)\|_{1, \sigma_R} \le C_2 q^3 \cdot q^{-7} = C_2 q^{-4}$. On the ball $\|v\|_{1, \sigma_R} \le 2 C_2 q^{-4}$, the Lipschitz constant of $\mathcal{T}_q$ is bounded by $C q^3 \cdot q^{-1} \cdot q^{-4} = C q^{-2} \le \frac{1}{2}$ for all $q \ge q_0(R)$.
- **On the Hankel $\Delta$-domain $\mathcal{D}_{q, M_0}$** (where $|\delta| \ge M_0/q$): take $J = 4$, so by (4.3) $\|\mathcal{F}_{q, \varepsilon}(\varphi_*^{(4)})\|_{\sigma/2} \le C q^{-11} |\delta|^{-10/3}$ (indeed $\varphi_*^{(4)}$ cancels through $O(\omega^{11})$, so the bound $O(q^{-11}|\delta|^{-10/3})$ holds with room to spare). Hence $\|\mathcal{T}_q(0)\|_{1, \sigma/2} \le C q^3 |\delta|^{-2/3} \cdot q^{-11} |\delta|^{-10/3} = C q^{-8} |\delta|^{-4} \le C M_0^{-4} q^{-4}$. On the ball $\|v\|_{1, \sigma/2} \le \rho_q := 2 C M_0^{-4} q^{-4}$, we have $\rho_q \ll |\delta|^{1/3}$, and the Lipschitz constant of $\mathcal{T}_q$ is bounded by
  $$C' q^3 |\delta|^{-2/3} \cdot (q^{-1}|\delta|^{-4/3}) \cdot \rho_q = C'' q^{-2} |\delta|^{-2} M_0^{-4} \le C'' M_0^{-6} \le \frac{1}{2}$$
  once $M_0$ is chosen sufficiently large.

In both cases, the Banach Contraction Mapping Theorem yields a unique fixed point $v = v_{q, \varepsilon} \in W_{1, \sigma/2}^{\mathrm{nr}}$ depending holomorphically on $\varepsilon$ (as the uniform limit of holomorphic Picard iterates starting from $v_0 = 0$). Since $\varphi_{q, \varepsilon}^{\mathrm{nr}} - \Psi_\varepsilon^{\mathrm{Laz}}(\cdot - \omega/2) = \sum_{j=1}^4 \omega^{2j}\Psi_\varepsilon^{(2j)}(\cdot - \omega/2) + v_{q, \varepsilon}$, differentiating twice via Cauchy's estimate on $|\operatorname{Im} t| \le \frac{1}{2}\sigma(\delta)$ (where each derivative costs $O(|\delta|^{-1/3})$ and $\|\Psi_\varepsilon^{(2)}\| = O(|\delta|^{-2/3})$) yields (4.10). On the Hankel contour $|\delta| \sim M_0/q$, this finite-$q$ correction has size $q^{-2}|\delta|^{-4/3} = O(q^{-2/3}) \ll q^{+1/3} = \Theta(|\delta|^{-1/3})$, smaller than the leading Lazutkin second derivative by a full factor of $O(q^{-1})$.

Finally, for assertion (3): expanding $\varphi_{q, \varepsilon}^{\mathrm{nr}}$ as a power series in $\varepsilon$ around $\varepsilon = 0$, its Taylor coefficients $\tilde\varphi_k^{[1/q]}$ satisfy $\mu_{q\mathbb{Z}}\{\tilde\varphi_k^{[1/q]}\} = 0$ and the exact projected recurrence $\Pi_{\mathrm{nr}}\{\sigma(\mathcal{Q}_k) - \delta(\mathcal{R}_k)\} = 0$ for all $k \ge 1$. For $k = 1, \dots, m(q)$, by definition of $m(q)$ the resonant obstructions $\mu_{q\mathbb{Z}}\{\mathcal{Q}_k\}$ vanish identically, so $\tilde\varphi_k^{[1/q]}$ satisfies the exact unprojected recurrence of [1, Proposition 8] with the same unique normalization, and hence $\tilde\varphi_k^{[1/q]} \equiv \varphi_k^{[1/q]}$ for all $1 \le k \le m(q)$. $\square$

---

## 5. Proofs of Theorems 1 and 2

### Proof of Theorem 1
Fix $n \ge 3$ and real $\varepsilon$ with $0 < |\varepsilon| < \varepsilon_*(n)$. Let $q \ge q_0$ be admissible and let $m = m(q) \ge \chi(n, q) - 1$ be finite. By Proposition 4.3(3), the truncated candidate lift is the $m$-th Taylor polynomial in $\varepsilon$ of $\varphi_{q, \varepsilon}^{\mathrm{nr}}(t)$:
$$\varphi_\varepsilon^{[1/q]}(t) = \varphi_{q, \varepsilon}^{\mathrm{nr}}(t) - r_m(t), \qquad r_m(t) := \sum_{k=m+1}^{\infty} \varepsilon^k \tilde\varphi_k^{[1/q]}(t). \tag{5.1}$$

**Step 1: Exact decomposition of $E_\varepsilon^{[1/q]}(\varphi_\varepsilon^{[1/q]})$.** Substituting (5.1) into $\mathcal{F}_{q, \varepsilon}$ gives
$$E_\varepsilon^{[1/q]}(\varphi_\varepsilon^{[1/q]})(t) = \underbrace{\mathcal{F}_{q, \varepsilon}(\varphi_{q, \varepsilon}^{\mathrm{nr}})(t)}_{=: \, E_{\mathrm{res}}(t)} - (\mathcal{J}_{\mathrm{nr}}\,r_m)(t) + \mathcal{N}_{\mathrm{nr}}(-r_m)(t), \tag{5.2}$$
where $\mathcal{J}_{\mathrm{nr}} := D\mathcal{F}_{q, \varepsilon}(\varphi_{q, \varepsilon}^{\mathrm{nr}})$.

**Step 2: Stretched-exponential suppression of the resonant part $E_{\mathrm{res}}(t)$.** By (4.5), $E_{\mathrm{res}}(t) = \mu_{q\mathbb{Z}}\{\mathcal{F}_{q, \varepsilon}(\varphi_{q, \varepsilon}^{\mathrm{nr}})\}(t)$ contains only $q\mathbb{Z}$-Fourier modes. For every $\zeta \in \mathcal{D}_{q, M_0}$, $\mathcal{F}_{q, \zeta}(\varphi_{q, \zeta}^{\mathrm{nr}})(t)$ is holomorphic on the strip $|\operatorname{Im} t| \le \frac{1}{2}c_n|\delta|^{1/3}$ with uniform norm $\le C$. Therefore its nonzero $q\mathbb{Z}^\star$-Fourier modes $E_{\mathrm{res}}^\star$ decay stretched-exponentially: $\|E_{\mathrm{res}}^\star\|_\infty \le C\exp(-\frac{1}{4}c_n|\delta|^{1/3}q)$. To control the $0$-th Fourier mode $\hat E_{\mathrm{res}, 0}$, apply the exact flux identity $\int_0^{2\pi} \mathcal{F}_{q, \zeta}(\varphi_{q, \zeta}^{\mathrm{nr}})(t)\,(\varphi_{q, \zeta}^{\mathrm{nr}})'(t+\omega)\,dt = 0$; writing $\mathcal{F}_{q, \zeta}(\varphi_{q, \zeta}^{\mathrm{nr}}) = \hat E_{\mathrm{res}, 0} + E_{\mathrm{res}}^\star$ and using $\frac{1}{2\pi}\int_0^{2\pi}(\varphi_{q, \zeta}^{\mathrm{nr}})'(t+\omega)\,dt = 1$ gives
$$\hat E_{\mathrm{res}, 0} = -\frac{1}{2\pi}\int_0^{2\pi} E_{\mathrm{res}}^\star(t)\,(\varphi_{q, \zeta}^{\mathrm{nr}})'(t+\omega)\,dt,$$
hence $|\hat E_{\mathrm{res}, 0}| \le C|\delta|^{-1/6}\|E_{\mathrm{res}}^\star\|_\infty$. Combining both parts yields
$$\sup_{t \in \mathbb{T}} \bigl|\mu_{q\mathbb{Z}}\{\mathcal{F}_{q, \zeta}(\varphi_{q, \zeta}^{\mathrm{nr}})\}(t)\bigr| \le C\,\exp\bigl(-c_1 M_0^{1/3}\,q^{2/3}\bigr) \qquad (\zeta \in \mathcal{D}_{q, M_0}). \tag{5.3}$$

Now, because $\varphi_{q, \zeta}^{\mathrm{nr}}$ agrees with $\varphi_\zeta^{[1/q]}$ up to order $\zeta^m$ and all resonant obstructions up to order $m$ vanish, the holomorphic function $\zeta \mapsto \mu_{q\mathbb{Z}}\{\mathcal{F}_{q, \zeta}(\varphi_{q, \zeta}^{\mathrm{nr}})\}(t)$ vanishes to order $m + 1$ at $\zeta = 0$. Applying Cauchy's integral formula on the boundary $\partial\mathcal{D}_{q, M_0}$ (when $m \le 2q$) gives
$$\sup_{t \in \mathbb{T}} |E_{\mathrm{res}}(t)| = \sup_{t \in \mathbb{T}} \left|\frac{\varepsilon^{m+1}}{2\pi i}\oint_{\partial\mathcal{D}_{q, M_0}} \frac{\mu_{q\mathbb{Z}}\{\mathcal{F}_{q, \zeta}(\varphi_{q, \zeta}^{\mathrm{nr}})\}(t)}{\zeta^{m+1}(\zeta - \varepsilon)}\,d\zeta\right| \le C(\varepsilon)\,e^{-c_2 q^{2/3}}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{m+1}, \tag{5.4}$$
which is stretched-exponentially smaller than $q^{-11/3}(|\varepsilon|/\varepsilon_*(n))^{m+1}$.

**Step 3: Exact Hankel-contour evaluation of $r_m''(t)$ and $(\mathcal{J}_{\mathrm{nr}} r_m)(t)$.** By Cauchy's remainder theorem on $\partial\mathcal{D}_{q, M_0}$,
$$r_m(t) = \frac{\varepsilon^{m+1}}{2\pi i}\oint_{\partial\mathcal{D}_{q, M_0}} \frac{\varphi_{q, \zeta}^{\mathrm{nr}}(t)}{\zeta^{m+1}(\zeta - \varepsilon)}\,d\zeta. \tag{5.5}$$
Assume $m = \frac{q}{n}(1 + o(1))$ (so $m + 1 \sim q/n$). Split $\varphi_{q, \zeta}^{\mathrm{nr}}(t) = \Psi_\zeta^{\mathrm{Laz}}(t - \omega/2) + \Delta\varphi_{q, \zeta}(t)$. By Proposition 4.3(2), on $\partial\mathcal{D}_{q, M_0}$ we have $\|\Delta\varphi_{q, \zeta}''\|_{C^0(\mathbb{T})} \le C q^{-2} |\delta|^{-4/3}$. Integrating over the Hankel loops of radius $M_0/q$ around $\Sigma_n$ (using $|\zeta| = \varepsilon_*(n)(1 + O(1/q))$ so $|\zeta|^{-(m+1)} = O(\varepsilon_*(n)^{-(m+1)})$) gives
$$\left\|\frac{\varepsilon^{m+1}}{2\pi i}\oint_{\partial\mathcal{D}_{q, M_0}} \frac{\Delta\varphi_{q, \zeta}''(t)}{\zeta^{m+1}(\zeta - \varepsilon)}\,d\zeta\right\|_{C^0(\mathbb{T})} \le C(\varepsilon)\,q^{-2}\,q^{+1/3}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{m+1} = C(\varepsilon)\,q^{-5/3}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{m+1},$$
which is smaller than the leading term $O(q^{-2/3}(|\varepsilon|/\varepsilon_*(n))^{m+1})$ by a full factor of $O(q^{-1})$!

For the leading Lazutkin integral $\frac{\varepsilon^{m+1}}{2\pi i}\oint_{\partial\mathcal{D}_{q, M_0}} \frac{(\Psi_\zeta^{\mathrm{Laz}})''(t - \omega/2)}{\zeta^{m+1}(\zeta - \varepsilon)}\,d\zeta$: on the Hankel loop around each $\varepsilon_c \in \Sigma_n$, we expand $\frac{1}{\zeta - \varepsilon} = \frac{1}{\varepsilon_c - \varepsilon} + O(|\delta|) = \frac{1}{\varepsilon_c(1 - \varepsilon/\varepsilon_c)} + O(|\delta|)$. Repeating the exact change of variables $\zeta = \varepsilon_c(1 - z/(m+1))$ from Proposition 3.2 (with $M_0$ fixed large so $R_0 = M_0(m+1)/(q\varepsilon_*(n)) \approx M_0/(n\varepsilon_*(n))$ is arbitrarily large and fixed!) shows that:
- For **even $n$**, there is a single dominant singularity $\varepsilon_c = -\varepsilon_*(n)$ located at angle $t \approx \pm\pi/2$, yielding
  $$r_m''\!\left(\frac{\pi}{2} + \frac{\omega}{2} - \sigma(m+1)^{-1/6}\right) = \frac{(-\varepsilon/\varepsilon_*(n))^{m+1}}{1 + \varepsilon/\varepsilon_*(n)}\,(m+1)^{-2/3}\,\bigl(G_n(\sigma) + o(1)\bigr), \tag{5.6}$$
  and similarly at $-\pi/2$;
- For **odd $n$**, there are two singularities $\varepsilon_c = -\varepsilon_*(n)$ (producing peaks near $t = +\pi/2$ with denominator $1 + \varepsilon/\varepsilon_*(n)$) and $\varepsilon_c = +\varepsilon_*(n)$ (producing peaks near $t = -\pi/2$ with denominator $1 - \varepsilon/\varepsilon_*(n)$). Since $\varepsilon \neq 0$, $|1 - \varepsilon/\varepsilon_{\mathrm{dom}}| = 1 - |\varepsilon|/\varepsilon_*(n) < 1 + |\varepsilon|/\varepsilon_*(n)$, so the global supremum over $t \in \mathbb{T}$ is achieved uniquely near $t_{\mathrm{dom}} := \psi_{\mathrm{dom}} = -\operatorname{sgn}(\varepsilon)\pi/2$.

Finally, apply $\mathcal{J}_{\mathrm{nr}}$ to $r_m$. By Lemma 4.1 (and Proposition 4.3(1) at fixed $\varepsilon$, where $\varphi_{q, \varepsilon}^{\mathrm{nr}}(t) = \Psi_\varepsilon^{\mathrm{Laz}}(t - \omega/2) + O(q^{-2})$ in $C^3(\mathbb{T})$!), on functions $r_m$ whose $r$-th derivative scales as $O(q^{r/6}\|r_m\|_\infty)$ (since the peak has width $\Delta t \sim q^{-1/6}$ while $\omega = 2\pi/q \ll q^{-1/6}$!):
$$(\mathcal{J}_{\mathrm{nr}}\,r_m)\!\left(s - \frac{\omega}{2}\right) = \frac{\omega^3}{4}\,\frac{C(\varepsilon)^3}{(\Psi_\varepsilon^{\mathrm{Laz}})'(s)}\,\frac{d^2}{ds^2}\!\left(\frac{r_m(s)}{(\Psi_\varepsilon^{\mathrm{Laz}})'(s)}\right) + O\bigl(q^{-11/3 - 1/3}\bigr)\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{m+1}.$$
Because $(\Psi_\varepsilon^{\mathrm{Laz}})'(s)$ is smooth and $O(1)$ at fixed $\varepsilon$, while $r_m''$ is $O(q^{1/6})$ larger than $r_m'$ and $O(q^{1/3})$ larger than $r_m$, we have
$$\frac{d^2}{ds^2}\!\left(\frac{r_m(s)}{(\Psi_\varepsilon^{\mathrm{Laz}})'(s)}\right) = \frac{r_m''(s)}{(\Psi_\varepsilon^{\mathrm{Laz}})'(s)} + O\bigl(q^{-1/6}\|r_m''\|_\infty\bigr),$$
and near $s = \psi_{\mathrm{dom}} + O(q^{-1/6})$,
$$\frac{C(\varepsilon)^3}{\bigl((\Psi_\varepsilon^{\mathrm{Laz}})'(s)\bigr)^2} = C(\varepsilon)\,\rho_\varepsilon\bigl(\Psi_\varepsilon^{\mathrm{Laz}}(s)\bigr)^{2/3} = C(\varepsilon)\,\rho_\varepsilon(\psi_{\mathrm{dom}})^{2/3} + O(q^{-1/6}),$$
since $\Psi_\varepsilon^{\mathrm{Laz}}(\psi_{\mathrm{dom}}) = \psi_{\mathrm{dom}}$ by reflection symmetry $x \mapsto -x$! Meanwhile the quadratic remainder $\mathcal{N}_{\mathrm{nr}}(-r_m)$ is $O(q^{-3} \|r_m''\|_\infty^2)$, exponentially smaller than $\|(\mathcal{J}_{\mathrm{nr}} r_m)\|_\infty$. Taking $\sup_{t \in \mathbb{T}}$ in (5.2) and using $\frac{\omega^3}{4} = \frac{(2\pi/q)^3}{4} = 2\pi^3 q^{-3}$ yields (1.2). Substituting $m(q) + 1 = \chi(n, q) = \frac{q}{n} + (\chi(n, q) - \frac{q}{n})$ gives $(m(q)+1)^{-2/3} = n^{2/3} q^{-2/3}(1 + O(q^{-1}))$ and
$$\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{\chi(n,q)} = \left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{\chi(n,q) - q/n}\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \frac{\log\varepsilon_*(n)}{n}\Bigr]\Bigr),$$
which proves (1.3)–(1.4). Since $\chi(n, q) - q/n$ depends only on $q \bmod n$ (even $n$) or $q \bmod 2n$ (odd $n$), $|B_\varepsilon(q)|$ is strictly positive and purely periodic in $q$. $\square$

### Proof of Theorem 2
Fix $n \ge 3$ and suppose for contradiction that there exists $\varepsilon_0 \in (0, \frac{1}{4}\varepsilon_*(n))$ such that for every real $\varepsilon$ with $0 < |\varepsilon| < \varepsilon_0$, the conjectured asymptotic (1.1) holds with a real constant $\xi(\Gamma_\varepsilon)$ having finite limit $\lim_{\varepsilon \to 0}\xi(\Gamma_\varepsilon) \in \mathbb{R}$ and a bounded nonzero constant or oscillatory (periodic or quasiperiodic in $q$) prefactor $A_\varepsilon(q)$.

First, observe that any bounded nonzero constant, periodic, or quasiperiodic sequence $A_\varepsilon(q)$ (i.e., Bohr almost periodic and not identically zero on admissible $q$) satisfies two elementary properties:
1. There exists $C_\varepsilon < \infty$ such that $|A_\varepsilon(q)| \le C_\varepsilon$ for all admissible $q$;
2. There exist $\delta_\varepsilon > 0$ and an infinite (in fact relatively dense) set $S_\varepsilon$ of admissible $q$ such that $|A_\varepsilon(q)| \ge \delta_\varepsilon$ for all $q \in S_\varepsilon$.

Also, for the polynomial truncation $\varphi_\varepsilon^{[1/q]}$ to exist for all large $q$, the first nonzero resonant obstruction order $m(q) + 1$ must be finite for all sufficiently large admissible $q$ (otherwise (1.1) fails immediately because $M_\varepsilon(q)$ is not defined as a finite polynomial truncation). Crucially, $m(q) \ge \chi(n, q) - 1$ is determined purely by the formal Taylor obstructions $\mu_{q\mathbb{Z}}\{\mathcal{Q}_k^{[1/q]}\} = 0$, and therefore **$m(q)$ depends only on $(n, q)$ and is completely independent of $\varepsilon$**.

We first establish a uniform upper bound valid for **every** finite $m(q) \ge \chi(n, q) - 1$ and every $0 < |\varepsilon| < \varepsilon_0 < \frac{1}{4}\varepsilon_*(n)$:
$$M_\varepsilon(q) \le K(\varepsilon)\,q^{-11/3}\,\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \xi_0(n)\Bigr]\Bigr) \qquad (\forall\,q \ge q_1). \tag{5.7}$$
Indeed:
- If $\chi(n, q) - 1 \le m(q) \le 2q$: applying the Hankel-contour Cauchy integral (5.5) and (5.4) on $\partial\mathcal{D}_{q, M_0}$ (where $|\zeta| \ge \varepsilon_*(n)(1 - M'_0/q)$ implies $|\zeta|^{-(m+1)} \le e^{3 M'_0}\varepsilon_*(n)^{-(m+1)}$) yields
  $$M_\varepsilon(q) \le K_1(\varepsilon)\,q^{-3}\,(m(q)+1)^{-2/3}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{m(q)+1} \le K_2(\varepsilon)\,q^{-11/3}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{\chi(n,q)},$$
  which gives (5.7).
- If $m(q) > 2q$: applying Proposition 4.3(1) and Schwarz's lemma on the compact disk $|\zeta| \le R := \frac{1}{2}\varepsilon_*(n)$ gives
  $$M_\varepsilon(q) \le C_R\,q^{-3}\,\left(\frac{|\varepsilon|}{R}\right)^{m(q)+1} \le C_R\,q^{-3}\,\left(\frac{2|\varepsilon|}{\varepsilon_*(n)}\right)^{2q}. \tag{5.8}$$
  Since $0 < |\varepsilon| < \frac{1}{4}\varepsilon_*(n)$ and $n \ge 3$, we have $2\log\frac{\varepsilon_*(n)}{2|\varepsilon|} > \frac{1}{n}\log\frac{\varepsilon_*(n)}{|\varepsilon|}$ (indeed $2\log\frac{\varepsilon_*}{2|\varepsilon|} - \frac{1}{n}\log\frac{\varepsilon_*}{|\varepsilon|} = \bigl(2 - \frac{1}{n}\bigr)\log\frac{\varepsilon_*}{|\varepsilon|} - 2\log 2 \ge \frac{5}{3}\log 4 - \log 4 = \frac{2}{3}\log 4 > 0$), so the right-hand side of (5.8) is exponentially smaller than the right-hand side of (5.7).

Now set $d(q) := m(q) + 1 - \chi(n, q) \in \mathbb{Z}_{\ge 0}$, and consider the two exhaustive cases for $\lambda := \liminf_{q \to \infty} d(q)/q \in [0, +\infty]$:

- **Case 1 ($\lambda = 0$).** There exists a subsequence $q_j \to +\infty$ along which $d(q_j)/q_j \to 0$, i.e., $m(q_j) = \frac{q_j}{n}(1 + o(1))$. Fix any $\varepsilon \in (0, \varepsilon_0)$. By Theorem 1(1), along $q_j$ we have
  $$\lim_{j \to \infty} \frac{\log M_\varepsilon(q_j)}{q_j} = -\frac{\log(1/|\varepsilon|)}{n} - \xi_0(n).$$
  On the other hand, by (1.1) and the uniform upper bound $|A_\varepsilon(q_j)| \le C_\varepsilon$,
  $$\limsup_{j \to \infty} \frac{\log M_\varepsilon(q_j)}{q_j} \le -\frac{\log(1/|\varepsilon|)}{n} - \xi(\Gamma_\varepsilon).$$
  Combining these yields $\xi(\Gamma_\varepsilon) \le \xi_0(n)$. Now restrict to $q \in S_\varepsilon$ (where $|A_\varepsilon(q)| \ge \delta_\varepsilon > 0$). Comparing the lower bound from (1.1) with the uniform upper bound (5.7) gives, for all sufficiently large $q \in S_\varepsilon$,
  $$\frac{1}{2}\delta_\varepsilon\,q^{-3}\,\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \xi(\Gamma_\varepsilon)\Bigr]\Bigr) \le M_\varepsilon(q) \le K(\varepsilon)\,q^{-11/3}\,\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \xi_0(n)\Bigr]\Bigr).$$
  Since $\xi(\Gamma_\varepsilon) \le \xi_0(n)$, we have $\exp(q[\xi(\Gamma_\varepsilon) - \xi_0(n)]) \le 1$, and therefore
  $$\frac{1}{2}\delta_\varepsilon \le K(\varepsilon)\,q^{-2/3} \longrightarrow 0 \qquad (q \in S_\varepsilon,\; q \to +\infty),$$
  contradicting $\delta_\varepsilon > 0$.

- **Case 2 ($\lambda > 0$).** Choose $c := \min(\lambda/2, 1) > 0$. Then $m(q) + 1 \ge (\frac{1}{n} + c)q$ for all sufficiently large $q$ (independently of $\varepsilon$). Fix $R := \frac{1}{2}\varepsilon_*(n)$. By Proposition 4.3(1) and Schwarz's lemma on $|\zeta| \le R$, for every $\varepsilon \in (0, \varepsilon_0)$ and all sufficiently large $q$,
  $$M_\varepsilon(q) \le C_R\,q^{-3}\,\left(\frac{|\varepsilon|}{R}\right)^{m(q)+1} \le C_R\,q^{-3}\,\exp\!\Bigl(-q\Bigl(\frac{1}{n} + c\Bigr)\log\frac{R}{|\varepsilon|}\Bigr).$$
  Comparing with (1.1) along $q \in S_\varepsilon$ and taking $-\frac{1}{q}\log$ as $q \to +\infty$ yields
  $$\frac{\log(1/|\varepsilon|)}{n} + \xi(\Gamma_\varepsilon) \ge \Bigl(\frac{1}{n} + c\Bigr)\log\frac{R}{|\varepsilon|} = \frac{\log(1/|\varepsilon|)}{n} + c\log\frac{1}{|\varepsilon|} - \Bigl(\frac{1}{n} + c\Bigr)\log\frac{1}{R},$$
  hence
  $$\xi(\Gamma_\varepsilon) \ge c\log\frac{1}{|\varepsilon|} - \Bigl(\frac{1}{n} + c\Bigr)\log\frac{1}{R} \longrightarrow +\infty \qquad (\varepsilon \to 0),$$
  contradicting the requirement that $\xi(\Gamma_\varepsilon)$ has a finite limit as $\varepsilon \to 0$.

Both cases yield a contradiction, completing the proof of Theorem 2. $\square$

---

## 6. Explicit Quantitative Constants and Comparison with the Length Spectrum

The table below lists the exact pinch radius $\varepsilon_*(n)$, the true negative exponential offset $\xi_0(n) = \frac{1}{n}\log\varepsilon_*(n)$ of $M_\varepsilon(q)$, the corner Lazutkin integral $I_c(n)$, the Hankel-contour constant $\kappa_n$, and (for comparison) the positive length-spectrum exponent $\chi_n > 0$ numerically measured in Mart\'in–Ram\'irez-Ros–Tamarit-Sariol [3, Table 2]:

| $n$ | $\varepsilon_*(n)$ | $\xi_0(n) = \frac{1}{n}\log\varepsilon_*(n)$ | $I_c(n)$ | $\kappa_n$ | $\chi_n$ (length spectrum [3]) |
|---|---|---|---|---|---|
| $3$ | $2/(3\sqrt{3}) \approx 0.38490018$ | $-0.31825708$ | $5.14914090$ | $0.21981597$ | $+0.30\ldots$ |
| $4$ | $1/4 = 0.25000000$ | $-0.34657359$ | $4\log(\sqrt{3}+\sqrt{2}) \approx 4.58486334$ | $0.24667606$ | $+0.17\ldots$ |
| $5$ | $2 \cdot 3^{3/2}/5^{5/2} \approx 0.18590320$ | $-0.33650583$ | $5.52108061$ | $0.44535798$ | $+0.15\ldots$ |
| $6$ | $4/27 \approx 0.14814815$ | $-0.31825708$ | $4.97695205$ | $0.42265431$ | $+0.15\ldots$ |
| $7$ | $2 \cdot 5^{5/2}/7^{7/2} \approx 0.12320033$ | $-0.29913479$ | $5.66849194$ | $0.61770955$ | $+0.18\ldots$ |
| $8$ | $27/256 = 0.10546875$ | $-0.28116757$ | $5.17977175$ | $0.56811018$ | $+0.19\ldots$ |

Notice the striking contrast:
1. **Different polynomial power:** $M_\varepsilon(q)$ decays as **$q^{-11/3}$**, whereas the length-spectrum splitting $\Delta^{(1,q)}$ and the resonant Melnikov projection $\mu_{q\mathbb{Z}}\{E_\varepsilon^{[1/q]}\}$ scale as $q^{-3}$.
2. **Different exponential rate:** $M_\varepsilon(q)$ decays with the **negative, $\varepsilon$-independent** offset $\xi_0(n) = \frac{1}{n}\log\varepsilon_*(n) < 0$ (and in fact **diverges exponentially** as $q \to +\infty$ for even $n$ and $\varepsilon > \varepsilon_*(n)$, even though $\Gamma_\varepsilon$ remains smooth and strictly convex for all $\varepsilon > 0$!), whereas the resonant splitting $\Delta^{(1,q)}$ decays with the strictly larger positive offset $\chi_n > 0$.
3. **Resonant vs. non-resonant separation:** At $n = 4, q = 20$, the non-resonant truncation residual is already $8.4 \times 10^3$ times larger than the resonant obstruction $\mu_{q\mathbb{Z}}\{E_\varepsilon^{[1/q]}\}$, and this ratio grows exponentially as $\exp(q(\chi_n - \xi_0(n)))$ (e.g. $\sim e^{0.52 q}$ for $n = 4$).

---

## References

1. C. E. Koudjinan and R. Ram\'irez-Ros, *High-order persistence of resonant caustics in perturbed circular billiards*, Ergodic Theory Dynam. Systems (2025), https://arxiv.org/abs/2503.07488
2. P. Mart\'in, R. Ram\'irez-Ros, and A. Tamarit-Sariol, *On the length and area spectrum of analytic convex domains*, Nonlinearity **29**:198–231 (2016), https://arxiv.org/abs/1410.1623
3. P. Mart\'in, R. Ram\'irez-Ros, and A. Tamarit-Sariol, *Exponentially small asymptotic formulas for the length spectrum in some billiard tables*, Experimental Mathematics **25**:416–440 (2016), https://arxiv.org/abs/1504.08243
