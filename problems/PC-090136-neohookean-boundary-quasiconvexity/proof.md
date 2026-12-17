# Rigorous Two-Sided Quantitative Bounds for Boundary Quasiconvexity of a Compressed Incompressible Neo-Hookean Half-Plane (PC-90136)

## 1. Problem Formulation and Main Result

Let $H := \{(X_1, X_2) \in \mathbb{R}^2 : X_2 \le 0\}$ be the closed reference half-plane, let $0 < \lambda \le 1$, and let $F_\lambda := \operatorname{diag}(\lambda, \lambda^{-1})$. For a deformation $\phi : H \to \mathbb{R}^2$ with neo-Hookean energy density $W(F) = \frac{1}{2}|F|^2$ (Frobenius norm, shear modulus $\mu = 1$), call $\phi$ **admissible** ($\phi \in \mathcal{A}_\lambda$) if:
1. $\phi \in C^\infty(H; \mathbb{R}^2)$ (smooth up to the boundary $\partial H = \{X_2 = 0\}$),
2. $\phi$ is **globally injective** on all of $H$,
3. $\det D\phi(X) \equiv 1$ on $H$, and
4. $\phi(X) = F_\lambda X$ outside a bounded subset of $H$.

Define the excess energy and critical stretch threshold:
$$\Delta_\lambda(\phi) := \int_H \bigl[W(D\phi) - W(F_\lambda)\bigr]\,dX, \qquad \lambda_c := \sup\bigl\{\lambda \in (0, 1] : \exists\, \phi \in \mathcal{A}_\lambda \text{ with } \Delta_\lambda(\phi) < 0\bigr\}.$$
Writing $\phi = F_\lambda(\mathrm{id} + u)$ for nonzero $u \in C_c^\infty(H; \mathbb{R}^2)$ with $\det(I + Du) \equiv 1$, we have $\operatorname{div} u = -\det Du$ and $\int_H \partial_{X_1} u_1\,dX = 0$ by compact support, yielding the exact scale-free variational identity
$$2\lambda^2 \Delta_\lambda(\phi) = \lambda^4 A(u) - B(u), \qquad A(u) := \int_H |\nabla u_1|^2\,dX, \qquad B(u) := \int_H \bigl(2\det Du - |\nabla u_2|^2\bigr)\,dX.$$
Since $A(u) = 0$ forces $u_1 \equiv 0$ and $\partial_{X_2} u_2 \equiv 0$ (hence $u \equiv 0$ by compact support),
$$\lambda_c^4 = \sup\left\{\frac{B(u)}{A(u)} : u \in C_c^\infty(H; \mathbb{R}^2) \setminus \{0\},\; \det(I + Du) \equiv 1,\; \mathrm{id} + u \text{ injective on } H\right\}.$$
Dropping global injectivity defines the larger overlapping threshold
$$\lambda_{\mathrm{ov}}^4 := \sup\left\{\frac{B(u)}{A(u)} : u \in C_c^\infty(H; \mathbb{R}^2) \setminus \{0\},\; \det(I + Du) \equiv 1\right\} \ge \lambda_c^4.$$

Prior to this work, the best *rigorous* lower bound was the Biot wrinkling scale $\sqrt{s} \approx 0.543689$ ($s^3 + s^2 + 3s - 1 = 0$), Lonati & Riccobelli (`arXiv:2612.24194v1`, Table 1) reported an *uncertified* numerical energy sign change between $\lambda = 0.640$ (negative) and $\lambda = 0.641$ (positive), and only the qualitative upper bound $\lambda_c < 1$ was known via Friesecke–James–Müller geometric rigidity (without an explicit constant).

### Theorem 1 (Main Result — Certified Two-Sided Quantitative Enclosure)
The sharp boundary-quasiconvexity threshold $\lambda_c$ and the non-injective supremum $\lambda_{\mathrm{ov}}$ satisfy the rigorous, unconditionally certified two-sided enclosure
$$0.6465 = \frac{1293}{2000} < \lambda_c \le \lambda_{\mathrm{ov}} \le 0.999139 < 1.$$

Specifically:
- **Part A (Certified Smooth Globally Injective Lower Bound):** There exists an explicit smooth, compactly supported, globally injective, area-preserving deformation $\tilde\phi_{\varepsilon,\delta} \in \mathcal{A}_{\lambda_\star}$ at $\lambda_\star = \frac{1293}{2000} = 0.6465$ with $\Delta_{\lambda_\star}(\tilde\phi_{\varepsilon,\delta}) < 0$. All positivity, free-boundary enclosure, and negative-energy inequalities are certified using exact rational arithmetic and outward-rounded interval arithmetic (`mpmath.iv`) in `verify_all.py`. This improves the previous rigorous lower bound by $+0.1028$ and rigorously exceeds Lonati & Riccobelli's uncertified $0.640$–$0.641$ numerical transition by $+0.0065$.
- **Part B (First Explicit Quantitative Upper Bound):** For every nonzero $u \in C_c^\infty(H; \mathbb{R}^2)$ with $\det(I + Du) \equiv 1$ (without requiring injectivity or symmetry),
  $$\frac{A(u)}{A(u) - B(u)} \le 290.6758, \qquad \lambda_c \le \lambda_{\mathrm{ov}} \le \left(1 - \frac{1}{290.6758}\right)^{1/4} < 0.999139 < 1.$$
  The proof is completely elementary and self-contained in 2D complex analysis, using the Beurling–Ahlfors $L^2$-isometry, Bergman projection, an explicit holomorphic Disk Lemma, horizontal Plancherel (producing the Catalan generating function), and Fubini's theorem.

> **Remark (Uncertified High-Resolution Numerical Exploration).** Distinct from the rigorously certified lower bound $\lambda_\star = 0.6465$ in Theorem 1, unconstrained 64-bit numerical optimization in the same multi-harmonic injective family with cosine modes $k = 0, \dots, 10$ ($N = 18$, $\kappa = 1.9999$) reaches $\lambda_{\mathrm{eff}} \approx 0.647298$ (with positive margins on $q$, $\partial_\vartheta H$, and $H(t,\pi) - \pi/2$). This numerical observation is NOT claimed as certified, but strongly suggests that the true sharp threshold $\lambda_c$ exceeds $0.647$.

---

## 2. Proof of Part A: Certified Lower Bound $\lambda_c > 0.6465$

### 2.1 Scale-Free Affine Decoupling
Let $\lambda_0 \in (0, 1]$ be an auxiliary reference stretch and suppose $\phi : H \to \mathbb{R}^2$ satisfies $\phi(X) = F_{\lambda_0} X$ outside a bounded set, $\det D\phi \equiv 1$, and global injectivity on $H$. For any target stretch $\lambda \in (0, 1]$, define the affine rescaling
$$\tilde\phi(X) := F_\lambda F_{\lambda_0}^{-1} \phi(X) = \Bigl(\frac{\lambda}{\lambda_0}\phi_1(X),\; \frac{\lambda_0}{\lambda}\phi_2(X)\Bigr).$$
Since $F_\lambda F_{\lambda_0}^{-1} \in SL(2, \mathbb{R})$ is a global area-preserving linear diffeomorphism, $\tilde\phi$ inherits smoothness, global injectivity on $H$, $\det D\tilde\phi \equiv 1$, and agrees with $F_\lambda X$ outside the same bounded set. Its excess energy satisfies
$$2\Delta_\lambda(\tilde\phi) = \frac{\lambda^2}{\lambda_0^2} E_1(\phi) + \frac{\lambda_0^2}{\lambda^2} E_2(\phi), \qquad E_1(\phi) := \int_H \bigl(|\nabla \phi_1|^2 - \lambda_0^2\bigr)\,dX, \qquad E_2(\phi) := \int_H \bigl(|\nabla \phi_2|^2 - \lambda_0^{-2}\bigr)\,dX.$$
Multiplying by $\lambda^2 \lambda_0^2 > 0$, we define the rescaled excess energy
$$E_{\mathrm{tot}}(\lambda) := 2\lambda^2 \lambda_0^2 \Delta_\lambda(\tilde\phi) = \lambda^4 E_1(\phi) + \lambda_0^4 E_2(\phi).$$
Thus $\Delta_\lambda(\tilde\phi) < 0 \iff E_{\mathrm{tot}}(\lambda) < 0$. Allowing $\lambda_0 \ne \lambda$ decouples the geometric aspect ratio of the transition zone from the target stretch $\lambda$.

### 2.2 Generalized Multi-Harmonic Mixed-Coordinate Deformation
Introduce polar coordinates on $H \setminus \{0\}$ measured from the negative $X_2$-axis:
$$X(R, \Theta) = \bigl(R\sin\Theta,\; -R\cos\Theta\bigr), \qquad R > 0,\quad \Theta \in \left[-\tfrac{\pi}{2}, \tfrac{\pi}{2}\right].$$
We construct $\phi$ on the right quadrant $\overline{H_+} = \{\Theta \in [0, \pi/2]\}$ and extend to $\Theta \in [-\pi/2, 0]$ by odd–even reflection symmetry:
$$\phi_1(R, -\Theta) = -\phi_1(R, \Theta), \qquad \phi_2(R, -\Theta) = \phi_2(R, \Theta).$$
Fix parameters $\kappa \in (1, 2)$, $\alpha > 0$, $\lambda_0 \in (0, 1)$, and $T > 0$ (with inner radius $R_i = 1$ and outer radius $R_o = e^T$). Define the exact angular-stretch profiles on $\vartheta \in [0, \pi]$:
$$\Xi_a(\vartheta; k) := \frac{1}{k}\operatorname{atan2}(\sin\vartheta, a^2\cos\vartheta), \qquad \Phi_a(\vartheta; k) := \partial_\vartheta \Xi_a(\vartheta; k) = \frac{a^2}{k(a^4\cos^2\vartheta + \sin^2\vartheta)},$$
and abbreviate $\Xi_{\lambda_0}(\vartheta) := \Xi_{\lambda_0}(\vartheta; 1)$, $\Phi_{\lambda_0}(\vartheta) := \Phi_{\lambda_0}(\vartheta; 1)$, $\Xi_\alpha(\vartheta) := \Xi_\alpha(\vartheta; \kappa)$, $\Phi_\alpha(\vartheta) := \Phi_\alpha(\vartheta; \kappa)$. Notice that $\Xi_{\lambda_0}(0) = \Xi_\alpha(0) = 0$, $\Xi_{\lambda_0}(\pi) = \pi$, and $\Xi_\alpha(\pi) = \pi/\kappa$.

We partition $H$ into three regions with $t := \ln R$:

1. **Inner crease core ($0 \le R \le 1$, i.e. $t \le 0$):**
   $$\phi(R, \Theta) = -h e_2 + \frac{R}{\sqrt{\kappa}}\bigl(\alpha\sin(\kappa\Theta) e_1 - \alpha^{-1}\cos(\kappa\Theta) e_2\bigr),$$
   where $h := d(0)$ is the vertical tip displacement defined below. Direct differentiation gives $\det D\phi = \frac{1}{R}\frac{\partial(\phi_1,\phi_2)}{\partial(R,\Theta)} \equiv 1$ on $0 < R \le 1$. Writing $\phi = -h e_2 + r(\sin\vartheta e_1 - \cos\vartheta e_2)$, we have equivalently $\Theta = \Xi_\alpha(\vartheta)$ and $r = e^t \sqrt{\Phi_\alpha(\vartheta)}$.

2. **Outer affine state ($R \ge e^T$, i.e. $t \ge T$):**
   $$\phi(X) = F_{\lambda_0} X = \bigl(\lambda_0 X_1,\; \lambda_0^{-1} X_2\bigr),$$
   which in polar coordinates satisfies $\Theta = \Xi_{\lambda_0}(\vartheta)$, $d(t) \equiv 0$, and $r = e^t \sqrt{\Phi_{\lambda_0}(\vartheta)}$.

3. **Transition annulus ($1 \le R \le e^T$, i.e. $t \in [0, T]$):**
   Following Lonati & Riccobelli (`arXiv:2612.24194v1`, Section 3) and generalizing their single-harmonic ansatz to a full cosine Fourier series with dimensionless tip velocity $v(t) := e^{-t} d'(t)$, we prescribe $C^2$-matched profile functions $\beta, v, c_0, \dots, c_K \in C^\infty([0, T])$ (with $K = 6$) satisfying
   $$\beta(0) = 0,\quad \beta(T) = 1,\quad \beta'(0) = \beta''(0) = \beta'(T) = \beta''(T) = 0,$$
   $$v(0) = v'(0) = v''(0) = v(T) = v'(T) = v''(T) = 0,$$
   $$c_k(0) = c_k'(0) = c_k''(0) = c_k(T) = c_k'(T) = c_k''(T) = 0 \qquad (k = 0, \dots, K).$$
   Set
   $$d(t) := -\int_t^T e^s v(s)\,ds \quad (d(T) = 0,\; h := d(0)),$$
   $$q(t, \vartheta) := \beta(t)\Phi_{\lambda_0}(\vartheta) + \bigl(1 - \beta(t)\bigr)\Phi_\alpha(\vartheta) + c_0(t) + \sum_{k=1}^K c_k(t)\cos(k\vartheta),$$
   and define the deformation in mixed coordinates $(t, \vartheta) \in [0, T] \times [0, \pi]$ by
   $$\phi(t, \vartheta) = -d(t) e_2 + r(t, \vartheta)\bigl(\sin\vartheta\,e_1 - \cos\vartheta\,e_2\bigr), \qquad r(t, \vartheta) := e^t \sqrt{q(t, \vartheta)}, \qquad \Theta = H(t, \vartheta),$$
   where
   $$H(t, \vartheta) := \Xi_\alpha(\vartheta) + \Bigl(\beta(t) + \tfrac{1}{2}\beta'(t)\Bigr)\bigl(\Xi_{\lambda_0}(\vartheta) - \Xi_\alpha(\vartheta)\bigr) + \Bigl(c_0(t) + \tfrac{1}{2}c_0'(t)\Bigr)\vartheta + \sum_{k=1}^K \Bigl(c_k(t) + \tfrac{1}{2}c_k'(t)\Bigr)\frac{\sin(k\vartheta)}{k} + v(t)\sqrt{q(t,\vartheta)}\sin\vartheta.$$

#### Lemma 2.1 (Exact Area Preservation & Interface Regularity)
Suppose $q(t, \vartheta) > 0$ and $\partial_\vartheta H(t, \vartheta) > 0$ on $[0, T] \times [0, \pi]$. Then:
1. For every $(t, \vartheta) \in [0, T] \times [0, \pi]$,
   $$\partial_\vartheta H(t, \vartheta) = q(t, \vartheta) + \frac{1}{2}\partial_t q(t, \vartheta) + v(t)\partial_\vartheta\bigl(\sqrt{q(t, \vartheta)}\sin\vartheta\bigr),$$
   and the mixed-coordinate Jacobian ratio satisfies
   $$\frac{\partial(\phi_1, \phi_2)/\partial(t, \vartheta)}{\partial(X_1, X_2)/\partial(t, \vartheta)} = \frac{r \partial_t r + d'(t)\bigl(r\cos\vartheta + \partial_\vartheta r\sin\vartheta\bigr)}{e^{2t}\partial_\vartheta H} = \frac{e^{2t}\bigl(q + \tfrac{1}{2}\partial_t q + v\,\partial_\vartheta(\sqrt{q}\sin\vartheta)\bigr)}{e^{2t}\partial_\vartheta H} \equiv 1.$$
   Hence $\det D\phi \equiv 1$ identically everywhere on the transition annulus.
2. At $\vartheta = \pi$, all sine terms vanish and
   $$H(t, \pi) = \pi\left[\frac{1}{\kappa} + \left(1 - \frac{1}{\kappa}\right)\Bigl(\beta(t) + \tfrac{1}{2}\beta'(t)\Bigr) + c_0(t) + \tfrac{1}{2}c_0'(t)\right],$$
   which depends solely on $\kappa, \beta, c_0$.
3. Because $\beta, v, c_k$ match their endpoint values up to second derivatives at $t = 0$ and $t = T$, $q$ matches $\Phi_\alpha, \Phi_{\lambda_0}$ in $C^2$, $d$ matches $h, 0$ in $C^2$, and $H$ matches $\Xi_\alpha, \Xi_{\lambda_0}$ in $C^1$. Consequently $\phi$ is $C^1$ across the interfaces $R = 1$ and $R = e^T$ (and $C^\infty$ inside each region).

*Proof.* Direct differentiation of $H(t, \vartheta)$ in $\vartheta$ uses $\partial_\vartheta \Xi_{\lambda_0} = \Phi_{\lambda_0}$, $\partial_\vartheta \Xi_\alpha = \Phi_\alpha$, and $\partial_\vartheta(\sin(k\vartheta)/k) = \cos(k\vartheta)$ to yield the stated formula for $\partial_\vartheta H$. Computing the $2 \times 2$ determinants $\frac{\partial(\phi_1,\phi_2)}{\partial(t,\vartheta)}$ and $\frac{\partial(X_1,X_2)}{\partial(t,\vartheta)}$ gives the exact Jacobian ratio $1$. The endpoint formulas follow immediately from $\sin(k\pi) = 0$ and the $C^2$ vanishing of $\beta - \mathbf{1}_{t=T}$, $v$, $c_k$ and their first two derivatives at $t = 0, T$. $\square$

### 2.3 Exact Rational Candidate (`cand_T6.5`)
We set $u := t/T \in [0, 1]$, quintic smoothstep $S(u) := u^3(10 - 15u + 6u^2)$, and sextic bubble $G(u) := 64 u^3(1 - u)^3$, which satisfy $S(0)=0$, $S(1)=1$, $S'(0)=S''(0)=S'(1)=S''(1)=0$ and $G^{(j)}(0) = G^{(j)}(1) = 0$ for $j = 0, 1, 2$. We parametrize
$$\beta(Tu) = S(u) + G(u)\sum_{j=0}^{9} a_{\beta, j} T_j(2u - 1), \quad v(Tu) = G(u)\sum_{j=0}^{9} a_{v, j} T_j(2u - 1), \quad c_k(Tu) = G(u)\sum_{j=0}^{9} a_{c,k,j} T_j(2u - 1)$$
for $k = 0, \dots, 6$, where $T_j$ are the Chebyshev polynomials of the first kind. Every scalar and Chebyshev coefficient is chosen to be an **exact rational number**:
$$\kappa = \frac{1998}{1000} = \frac{999}{500}, \qquad \lambda_0 = \frac{78056}{100000}, \qquad \alpha = \frac{104761}{100000}, \qquad T = \frac{650000}{100000} = \frac{13}{2},$$
with $10^5$-scaled exact integer Chebyshev coefficients $(a_{\cdot, 0}, \dots, a_{\cdot, 9})$:

| Profile | $10^5 \cdot (a_0, a_1, a_2, a_3, a_4, a_5, a_6, a_7, a_8, a_9)$ |
| :--- | :--- |
| $\beta$ | $(413,\; 1535,\; -462,\; 24,\; 1040,\; 1229,\; -196,\; -1035,\; 1210,\; 1656)$ |
| $v$ | $(-17993,\; 3104,\; -9574,\; -6290,\; 11,\; 3838,\; 330,\; 610,\; 260,\; 310)$ |
| $c_0$ | $(-1010,\; 5951,\; -653,\; -3682,\; 3663,\; 77,\; -2065,\; 536,\; 2482,\; 845)$ |
| $c_1$ | $(10219,\; -5317,\; -3443,\; 8369,\; -4293,\; -213,\; 2944,\; -184,\; -5135,\; -2957)$ |
| $c_2$ | $(5314,\; -2529,\; -3679,\; 3307,\; 1328,\; 57,\; -2988,\; 794,\; 2949,\; 573)$ |
| $c_3$ | $(660,\; 3606,\; 880,\; -2595,\; 688,\; 332,\; 1091,\; 462,\; -2060,\; -244)$ |
| $c_4$ | $(-476,\; 754,\; 410,\; 1059,\; 1808,\; -1296,\; 574,\; -964,\; 1168,\; -570)$ |
| $c_5$ | $(-541,\; -476,\; -1163,\; -1558,\; -465,\; -328,\; -221,\; 65,\; -311,\; 157)$ |
| $c_6$ | $(266,\; 538,\; 472,\; 488,\; 335,\; 30,\; 275,\; -224,\; 159,\; -153)$ |

### 2.4 Self-Contained Proof of Global Injectivity on $H$

#### Proposition 2.2 (Global Injectivity from Three Strict Inequalities)
Suppose that for all $(t, \vartheta) \in [0, T] \times [0, \pi]$:
$$\text{(I)}\quad q(t, \vartheta) \ge q_\star > 0, \qquad \text{(II)}\quad \partial_\vartheta H(t, \vartheta) \ge m_\star > 0, \qquad \text{(III)}\quad H(t, \pi) - \frac{\pi}{2} \ge p_\star > 0.$$
Then $\phi$ is well-defined and **globally injective on all of $H$**.

*Proof.* Extend $q, d, v, H$ continuously to all $t \in \mathbb{R}$ by setting $(q, d, v, H) = (\Phi_\alpha, h, 0, \Xi_\alpha)$ for $t \le 0$ and $(\Phi_{\lambda_0}, 0, 0, \Xi_{\lambda_0})$ for $t \ge T$. Since $\Phi_\alpha, \Phi_{\lambda_0} > 0$, $\kappa \in (1, 2)$, and $\beta, v, c_k$ match to second order at $t = 0, T$, the unified representation $\phi(t, \vartheta) = C(t) + r(t, \vartheta)(\sin\vartheta, -\cos\vartheta)$ with $C(t) := (0, -d(t))$ and $r(t, \vartheta) := e^t \sqrt{q(t, \vartheta)} > 0$ is $C^2$ in $t$ on all of $\mathbb{R} \times [0, \pi]$, and satisfies $\partial_\vartheta H(t, \vartheta) > 0$ and $H(t, \pi) > \pi/2$ for ALL $t \in \mathbb{R}$.

1. *Well-definedness and half-plane separation:* For each $t \in \mathbb{R}$, $\vartheta \mapsto H(t, \vartheta)$ strictly increases from $H(t, 0) = 0$ to $H(t, \pi) > \pi/2$, so by the Implicit Function Theorem there is a unique inverse $\vartheta = f(t, \Theta) \in [0, \vartheta_b(t)]$ for $\Theta \in [0, \pi/2]$, where $\vartheta_b(t) := f(t, \pi/2) \in (0, \pi)$ is the unique solution of $H(t, \vartheta_b(t)) = \pi/2$. For every $X \in H_+ = \{X_1 > 0, X_2 \le 0\}$, we have $\Theta \in (0, \pi/2]$ and hence $\vartheta \in (0, \vartheta_b(t)] \subset (0, \pi)$, so $\phi_1(X) = r(t, \vartheta)\sin\vartheta > 0$. By odd–even symmetry, $\phi(H_+) \subset \{y_1 > 0\}$, $\phi(H_-) \subset \{y_1 < 0\}$, and $\phi(\{X_1 = 0, X_2 \le 0\}) \subset \{y_1 = 0\}$. Hence it suffices to show that $\phi$ is injective on $\overline{H_+}$.

2. *Uniqueness of $(t, \vartheta)$ for every $y_0 \in \{y_1 \ge 0\}$:* For each $t \in \mathbb{R}$, the curve $\Gamma_t := \{\phi(t, \vartheta) : \vartheta \in [0, \pi]\}$ is star-shaped around $C(t)$ with radius $r(t, \vartheta) > 0$ and strictly increasing angle $\vartheta \in [0, \pi]$; thus for fixed $t$, $\vartheta \mapsto \phi(t, \vartheta)$ is injective. Fix any point $y_0 = (y_1, y_2) \in \{y_1 \ge 0\}$ and define the continuous radial-excess function on the open set $U(y_0) := \{t \in \mathbb{R} : y_0 \ne C(t)\}$ by
   $$\psi_{y_0}(t) := |y_0 - C(t)| - r\bigl(t,\, \vartheta_{y_0}(t)\bigr), \qquad \vartheta_{y_0}(t) := \operatorname{atan2}\bigl(y_1,\, -y_2 - d(t)\bigr) \in [0, \pi].$$
   Clearly $y_0 \in \Gamma_t \iff t \in U(y_0)$ and $\psi_{y_0}(t) = 0$. Moreover, if $t_0 \notin U(y_0)$ (i.e. $y_0 = C(t_0)$), then $\psi_{y_0}(t) \to -r(t_0, \cdot) < 0$ as $t \to t_0$, so $\psi_{y_0}$ is strictly negative on an open neighborhood of $\mathbb{R} \setminus U(y_0)$.

   Now let $t \in U(y_0)$ be ANY zero of $\psi_{y_0}$, so $y_0 = \phi(t, \vartheta)$ for a unique $\vartheta \in [0, \pi]$. Writing $F_t(y) := |y - C(t)| - r(t, \operatorname{atan2}(y_1, -y_2 - d(t)))$, we verify $\nabla_y F_t(\phi(t,\vartheta)) = \frac{1}{r(t,\vartheta)}(\partial_\vartheta \phi_2, -\partial_\vartheta \phi_1)$: indeed, differentiating $F_t(\phi(t, \vartheta)) \equiv 0$ in $\vartheta$ gives $\nabla_y F_t \cdot \partial_\vartheta \phi = 0$, while differentiating along the ray $\rho \mapsto C(t) + \rho(\sin\vartheta, -\cos\vartheta)$ gives $\nabla_y F_t \cdot (\sin\vartheta, -\cos\vartheta) = 1$, matching $\frac{1}{r}(\partial_\vartheta\phi_2\sin\vartheta + \partial_\vartheta\phi_1\cos\vartheta) = \frac{1}{r} r = 1$. Differentiating $F_t(\phi(t,\vartheta)) \equiv 0$ in $t$ therefore yields (for $\vartheta \in (0, \pi)$, and directly by one-line differentiation of $|y_2 + d(t)| - r(t, 0)$ and $|y_2 + d(t)| - r(t, \pi)$ at $\vartheta = 0, \pi$):
   $$\psi_{y_0}'(t) = \partial_t F_t(y_0) = -\nabla_y F_t(\phi(t,\vartheta))\cdot \partial_t \phi(t,\vartheta) = -\frac{1}{r(t,\vartheta)}\frac{\partial(\phi_1, \phi_2)}{\partial(t, \vartheta)} = -\frac{e^{2t}}{r(t,\vartheta)}\partial_\vartheta H(t,\vartheta) < 0.$$
   Suppose for contradiction that $\psi_{y_0}$ has two zeros $t_1 < t_2$. Set $t_2' := \inf\{t > t_1 : \psi_{y_0}(t) = 0\}$. Since $\psi_{y_0}'(t_1) < 0$, $\psi_{y_0} < 0$ on $(t_1, t_1 + \epsilon)$, so $t_2' > t_1$. Since $\psi_{y_0}$ is strictly negative near $\mathbb{R} \setminus U(y_0)$, $t_2' \in U(y_0)$, so $\psi_{y_0}$ is $C^1$ near $t_2'$ with $\psi_{y_0}(t_2') = 0$ and $\psi_{y_0}(t) < 0$ on $(t_2' - \epsilon, t_2')$. Thus $\psi_{y_0}'(t_2') \ge 0$, contradicting $\psi_{y_0}'(t_2') < 0$.

3. *Separation of the crease tip $X = 0$:* At $y_0 = \phi(0) = (0, -h)$, we have $C(t) \equiv (0, -h)$ for all $t \le 0$, so $\psi_{y_0}(t) < 0$ for all $t \le 0$. If $\psi_{y_0}(t_2) = 0$ for some $t_2 > 0$, taking $t_2' = \inf\{t > 0 : \psi_{y_0}(t) = 0\} > 0$ yields the exact same contradiction $\psi_{y_0}'(t_2') \ge 0$.

Therefore every $y_0 \in \{y_1 \ge 0\}$ has at most one preimage in $\overline{H_+}$, proving global injectivity on $H$. $\square$

### 2.5 Self-Contained Proof of $C^\infty$ Regularization
Our explicit trial $\tilde\phi = F_{\lambda_\star} F_{\lambda_0}^{-1} \phi$ is $C^1$ across $R = 1, e^T$ and has a crease-tip singularity at $R = 0$ (since $\kappa \ne 1$). We now prove that whenever hypotheses (I)–(III) of Proposition 2.2 hold and $\Delta_{\lambda_\star}(\tilde\phi) < 0$, there exist genuinely admissible $C^\infty(H)$ perturbations $\tilde\phi_{\varepsilon,\delta} \in \mathcal{A}_{\lambda_\star}$ with $\Delta_{\lambda_\star}(\tilde\phi_{\varepsilon,\delta}) < 0$.

#### Proposition 2.3 ($C^\infty$ Smoothing Preserving Global Injectivity, $\det D\tilde\phi_{\varepsilon,\delta} \equiv 1$, and $\Delta_{\lambda_\star} < 0$)
Assume (I)–(III) of Proposition 2.2 hold and $\Delta_{\lambda_\star}(\tilde\phi) < 0$. Then for sufficiently small $\delta > 0$ and $\varepsilon > 0$, there exists $\tilde\phi_{\varepsilon,\delta} \in \mathcal{A}_{\lambda_\star}$ such that $\Delta_{\lambda_\star}(\tilde\phi_{\varepsilon,\delta}) < 0$.

*Proof.* We perform two localized smoothings (simplifying Appendix B of Lonati & Riccobelli `arXiv:2612.24194v1` at the interfaces by exploiting the strict margin $H(t, \pi) - \pi/2 \ge p_\star > 0$):

1. **Interface smoothing ($C^1 \to C^\infty$ on $H \setminus \{0\}$):** Fix a smooth non-decreasing cutoff $\chi \in C^\infty(\mathbb{R}; [0, 1])$ with $\chi \equiv 0$ on $(-\infty, 1/2]$ and $\chi \equiv 1$ on $[1, \infty)$. For $\delta \in (0, T/4)$, set $\chi_\delta(t) := \chi(t/\delta)\chi((T-t)/\delta)$ and define
   $$\beta_\delta(t) := \chi(t/\delta)\Bigl[1 - \chi((T-t)/\delta)\bigl(1 - \beta(t)\bigr)\Bigr], \qquad v_\delta(t) := \chi_\delta(t) v(t), \qquad c_{k,\delta}(t) := \chi_\delta(t) c_k(t).$$
   Then $(\beta_\delta, v_\delta, c_{k,\delta})$ agrees identically with $(0, 0, 0)$ for $t \le \delta/2$, with $(1, 0, 0)$ for $t \ge T - \delta/2$, and with $(\beta, v, c_k)$ on $[\delta, T - \delta]$. Because $\beta(t) = O(t^3)$ near $t = 0$, $1 - \beta(t) = O((T-t)^3)$ near $t = T$, and $v(t), c_k(t) = O(t^3(T-t)^3)$, the Leibniz rule with $|\chi^{(m)}(\cdot/\delta)| = O(\delta^{-m})$ gives
   $$\|\beta_\delta - \beta\|_{C^2([0, T])} + \|v_\delta - v\|_{C^2([0, T])} + \sum_{k=0}^K \|c_{k,\delta} - c_k\|_{C^2([0, T])} = O(\delta) \xrightarrow{\;\delta \to 0^+\;} 0.$$
   Setting $d_\delta(t) := -\int_t^T e^s v_\delta(s)\,ds$, $h_\delta := d_\delta(0)$, and defining $q_\delta, H_\delta, \phi_\delta$ by the exact formulas of Section 2.2, we have $q_\delta \to q$ in $C^2([0,T]\times[0,\pi])$, $H_\delta \to H$ in $C^1([0,T]\times[0,\pi])$, and $D\phi_\delta \to D\phi$ uniformly on the compact annulus $1 \le R \le e^T$. Thus for sufficiently small $\delta > 0$:
   - $q_\delta \ge q_\star/2 > 0$, $\partial_\vartheta H_\delta \ge m_\star/2 > 0$, and $H_\delta(t, \pi) - \pi/2 \ge p_\star/2 > 0$ on $[0, T] \times [0, \pi]$;
   - by Lemma 2.1 and Proposition 2.2, $\phi_\delta$ is $C^\infty$ on $H \setminus \{0\}$, globally injective on $H$, satisfies $\det D\phi_\delta \equiv 1$, agrees identically with $F_{\lambda_0} X$ for $R \ge e^{T-\delta/2}$, agrees identically with the exact core map (with shift $-h_\delta e_2$) for $0 < R \le e^{\delta/2}$, and satisfies $\Delta_{\lambda_\star}(\tilde\phi_\delta) < 0$.

2. **Crease-tip smoothing in $B_\varepsilon(0)$ ($\phi_\delta \to \phi_{\varepsilon,\delta} \in C^\infty(H)$):** Fix $\delta > 0$ from Step 1. Following Lonati & Riccobelli (Appendix B.1, Eq. (B.1)), fix a non-decreasing cutoff $\eta \in C^\infty([0,1]; [0,1])$ equal to $0$ near $0$ and $1$ near $1$, and choose $\nu > \frac{\kappa - 1}{2 - \kappa}\|\eta'\|_\infty > 0$. For any $\varepsilon \in (0, 1)$, set $R_- := \varepsilon e^{-\nu}$, $s(R) := \ln(R/R_-) \in [0, \nu]$ for $R \in [R_-, \varepsilon]$, and
   $$Q(s) := 1 - \left(1 - \frac{1}{\kappa}\right)\eta\left(\frac{s}{\nu}\right), \qquad a(s) := \left(Q(s) + \frac{1}{2}Q'(s)\right)^{-1}.$$
   Since $Q(s) \in [1/\kappa, 1]$ and $Q'(s) \le 0$, we have $\frac{1}{a(s)} \le Q(s) \le 1$ and
   $$\frac{1}{a(s)} \ge \frac{1}{\kappa} - \frac{\kappa - 1}{2\kappa\nu}\|\eta'\|_\infty > \frac{1}{\kappa} - \frac{2 - \kappa}{2\kappa} = \frac{1}{2} \implies 1 \le a(s) < 2 \quad \forall\, s \in [0, \nu].$$
   Define $g_\varepsilon : H \cap B_1(0) \to \mathbb{R}^2$ (with $e_r(\theta) := (\sin\theta, -\cos\theta)$) by
   $$g_\varepsilon(R, \Theta) := \begin{cases} R e_r(\Theta), & 0 \le R \le R_-, \\ R\sqrt{Q(s(R))}\,e_r\bigl(a(s(R))\Theta\bigr), & R_- < R < \varepsilon, \\ \frac{R}{\sqrt{\kappa}} e_r(\kappa\Theta), & \varepsilon \le R \le 1, \end{cases}$$
   and define $\phi_{\varepsilon,\delta} := -h_\delta e_2 + F_\alpha g_\varepsilon$ on $H \cap B_1(0)$, keeping $\phi_{\varepsilon,\delta} := \phi_\delta$ for $R \ge 1$. Then:
   - *Smoothness:* $g_\varepsilon(X) = X$ near $R = 0$ and agrees identically with the core map near $R = \varepsilon$, so $\phi_{\varepsilon,\delta} \in C^\infty(H)$.
   - *Exact incompressibility:* On $(R_-, \varepsilon)$, the polar Jacobian is $\frac{1}{R}\partial_R\bigl(\frac{1}{2}R^2 Q(s)\bigr)\cdot a(s) = \bigl(Q(s) + \frac{1}{2}Q'(s)\bigr)a(s) \equiv 1$, hence $\det D\phi_{\varepsilon,\delta} \equiv 1$.
   - *Global injectivity:* The radius $\rho_\varepsilon(R) := |g_\varepsilon(R, \Theta)| = R\sqrt{Q(s(R))}$ satisfies $\partial_s \rho_\varepsilon = \frac{R}{a(s)\sqrt{Q(s)}} > 0$, so distinct $R \in (0, \varepsilon)$ map to disjoint concentric circular arcs strictly inside the open disk $B_{\varepsilon/\sqrt{\kappa}}(0)$ (which is disjoint from $g_\varepsilon(H \cap \{R \ge \varepsilon\})$ since $\rho_\varepsilon \ge \varepsilon/\sqrt{\kappa}$ there, and hence from $\phi_\delta(H \cap \{R \ge 1\})$ by Step 1). On each circle of fixed $R$, $a(s)\Theta$ maps $[-\pi/2, \pi/2]$ bijectively into $(- \pi, \pi)$ since $1 \le a(s) < 2$. Thus $\phi_{\varepsilon,\delta}$ is globally injective on all of $H$.
   - *Controlled energy:* Because $Dg_\varepsilon(R, \Theta)$ depends only on $s = \ln(R/R_-) \in [0, \nu]$ and $\Theta$ (scale-invariant in $R$), $\|Dg_\varepsilon\|_{L^\infty(H \cap B_\varepsilon(0))} \le C(\kappa, \nu, \eta)$ is independent of $\varepsilon$. Therefore $\bigl|\Delta_{\lambda_\star}(\tilde\phi_{\varepsilon,\delta}) - \Delta_{\lambda_\star}(\tilde\phi_\delta)\bigr| \le C'\,\operatorname{Area}(H \cap B_\varepsilon(0)) = O(\varepsilon^2) \to 0$ as $\varepsilon \to 0^+$.

Choosing $\varepsilon > 0$ sufficiently small yields $\tilde\phi_{\varepsilon,\delta} := F_{\lambda_\star} F_{\lambda_0}^{-1} \phi_{\varepsilon,\delta} \in \mathcal{A}_{\lambda_\star}$ with $\Delta_{\lambda_\star}(\tilde\phi_{\varepsilon,\delta}) < 0$. $\square$

### 2.6 Exact Divergence-Cancelled and Zero-Cancellation Energy Formulation
To eliminate catastrophic $O(e^{2T}) \sim 10^6$ base-state cancellation during rigorous interval integration near $u = 1$, we transform $E_{\mathrm{tot}}(\lambda_\star)$ algebraically before integrating.

First, because $\phi_1(X) - \lambda_0 X_1$ vanishes identically for $R \ge e^T$, the Fundamental Theorem of Calculus in $X_1$ gives $\int_H (\partial_{X_1}\phi_1 - \lambda_0)\,dX = 0$. Adding $2\lambda_0(1 - \lambda_\star^4)\int_H (\partial_{X_1}\phi_1 - \lambda_0)\,dX = 0$ and writing $\psi := F_{\lambda_0}^{-1} \phi = \mathrm{id} + u$ (so $\phi_1 = \lambda_0(X_1 + u_1)$, $\phi_2 = \lambda_0^{-1}(X_2 + u_2)$, and $\det(I + Du) = 1 \implies \operatorname{div} u = -\det Du$) yields the **purely quadratic** integrand:
$$E_{\mathrm{tot}}(\lambda_\star) = \lambda_0^2 \int_H \Bigl[\lambda_\star^4 |\nabla u_1|^2 + |\nabla u_2|^2 - 2\det Du\Bigr]\,dX = E_{\mathrm{core}}(\lambda_\star) + I_{\mathrm{tz}}(\lambda_\star).$$
Here the core contribution ($R \le 1$) evaluates in exact closed form:
$$E_{\mathrm{core}}(\lambda_\star) = \lambda_\star^4 E_{1,\mathrm{core}} + \lambda_0^4 E_{2,\mathrm{core}} + 2\lambda_0(1 - \lambda_\star^4) I_{\mathrm{div,core}},$$
with $J_c := \frac{\pi}{2} + \frac{\sin(\kappa\pi)}{2\kappa}$, $J_s := \frac{\pi}{2} - \frac{\sin(\kappa\pi)}{2\kappa}$,
$$E_{1,\mathrm{core}} = \frac{1}{2}\Bigl(\alpha^2\bigl(\kappa J_c + \tfrac{J_s}{\kappa}\bigr) - \pi\lambda_0^2\Bigr), \qquad E_{2,\mathrm{core}} = \frac{1}{2}\Bigl(\alpha^{-2}\bigl(\kappa J_s + \tfrac{J_c}{\kappa}\bigr) - \pi\lambda_0^{-2}\Bigr),$$
$$I_{\mathrm{div,core}} = \int_{H \cap B_1(0)} (\partial_{X_1}\phi_1 - \lambda_0)\,dX = \frac{\alpha}{\sqrt{\kappa}}\left(\frac{-2\kappa\cos(\kappa\pi/2)}{\kappa^2 - 1}\right) - \frac{\pi}{2}\lambda_0.$$

On the transition zone $u = t/T \in [0, 1]$, $\vartheta \in [0, \vartheta_b(u)]$ (doubled by left–right symmetry, with Jacobian $dX = e^{2t}\partial_\vartheta H\,dt\,d\vartheta = T e^{2Tu}\partial_\vartheta H\,du\,d\vartheta$), set $\varphi := \Xi_{\lambda_0}(\vartheta)$ (so $\sin\varphi = \frac{\sin\vartheta\sqrt{\Phi_{\lambda_0}}}{\lambda_0}$, $\cos\varphi = \lambda_0\cos\vartheta\sqrt{\Phi_{\lambda_0}}$), $\tilde q := q / \Phi_{\lambda_0} = 1 + \delta\tilde q$, $\delta H := H - \varphi$, and $\tilde H_\vartheta := \partial_\vartheta H / \Phi_{\lambda_0} = 1 + \delta\tilde H_\vartheta$. In the orthonormal frame $Q(\varphi) = \begin{pmatrix} \sin\varphi & \cos\varphi \\ -\cos\varphi & \sin\varphi \end{pmatrix}$, the displacement gradient satisfies
$$Du = D\psi - I = Q(\varphi)\Bigl[(I + G)R(\delta H) - I\Bigr]Q(\varphi)^T, \qquad R(\delta H) = \begin{pmatrix} \cos\delta H & \sin\delta H \\ -\sin\delta H & \cos\delta H \end{pmatrix}, \qquad G = \begin{pmatrix} dU_R & dV_R \\ dU_T & dV_T \end{pmatrix},$$
where every entry of $G$ vanishes identically at the outer affine state without cancellation:
$$dU_R = \frac{\delta\tilde q}{\sqrt{\tilde q}+1} + \frac{\partial_t \tilde q}{2\sqrt{\tilde q}} + \lambda_0 v \cos\varphi - \frac{\partial_t H}{\tilde H_\vartheta}\tilde B_R, \qquad dU_T = -\lambda_0 v \sin\varphi - \frac{\partial_t H}{\tilde H_\vartheta}\sqrt{\tilde q},$$
$$dV_R = \frac{\tilde B_R}{\tilde H_\vartheta}, \qquad dV_T = \frac{\frac{\delta\tilde q}{\sqrt{\tilde q}+1} - \delta\tilde H_\vartheta}{\tilde H_\vartheta}, \qquad \tilde B_R := \frac{\partial_\vartheta \tilde q}{2\Phi_{\lambda_0}\sqrt{\tilde q}}.$$
Because right-multiplication by the orthogonal matrices $Q(\varphi)^T$ and $R(\delta H)^T$ preserves Frobenius norms, determinants, and row norms, we obtain the exact algebraic reduction (verified symbolically in `verify_all.py` Block 1):
$$\lambda_\star^4 |\nabla u_1|^2 + |\nabla u_2|^2 - 2\det Du = (dU_R - dV_T)^2 + (dV_R + dU_T)^2 - (1 - \lambda_\star^4)(p_1^2 + p_2^2),$$
where, using $1 - \cos\delta H = 2\sin^2(\delta H/2)$,
$$p_1 := \sin\varphi\Bigl(dU_R + 2\sin^2\tfrac{\delta H}{2}\Bigr) + \cos\varphi\bigl(dU_T - \sin\delta H\bigr), \qquad p_2 := \sin\varphi\bigl(dV_R + \sin\delta H\bigr) + \cos\varphi\Bigl(dV_T + 2\sin^2\tfrac{\delta H}{2}\Bigr).$$
Thus $I_{\mathrm{tz}}(\lambda_\star) = \int_0^1 \int_0^{\vartheta_b(u)} F(u, \vartheta)\,d\vartheta\,du$ with $F(u, \vartheta) := 2 T e^{2Tu} \lambda_0^2 \partial_\vartheta H \bigl[(dU_R - dV_T)^2 + (dV_R + dU_T)^2 - (1 - \lambda_\star^4)(p_1^2 + p_2^2)\bigr]$.

### 2.7 Rigorous Interval Certification (`verify_all.py`, Blocks 1–5)
All computations for `cand_T6.5` use outward-rounded 18-digit interval arithmetic (`mpmath.iv`, `dps = 18`) with exact rational inputs, centered Taylor-jet evaluation of the degree-15 Chebyshev profiles, and explicit remainder terms:
- **`[CERT 1]` (Free-boundary containment):** Partitioning $[0, 1]$ into 200 subintervals and evaluating the centered Taylor polynomial of $H(Tu, \pi) - \pi/2$ certifies
  $$\min_{t \in [0, T]} \Bigl(H(t, \pi) - \frac{\pi}{2}\Bigr) \ge 9.041980 \times 10^{-4} > 0.$$
- **`[CERT 2]` (Positivity & invertibility):** An adaptive quadtree over $[0, 1] \times [0, \pi]$ (412 boxes) certifies
  $$\min_{[0, T] \times [0, \pi]} q(t, \vartheta) \ge 0.262375 > 0, \qquad \min_{[0, T] \times [0, \pi]} \partial_\vartheta H(t, \vartheta) \ge 0.252265 > 0.$$
  By Lemma 2.1 and Proposition 2.2, $\phi$ is exact area-preserving and globally injective on $H$.
- **`[CERT 3]` (Strictly negative excess energy at $\lambda_\star = 1293/2000 = 0.6465$):** Partitioning $[0, 1]$ into $M = 64$ chunks, each chunk $[u_a, u_b]$ is split via a Moore–Krawczyk enclosure of $\vartheta_b(u)$ into:
  1. a fixed-$\vartheta$ rectangle $[u_a, u_b] \times [0, \vartheta_{\mathrm{base}}]$ integrated by Boole's rule in $u$ (remainder $-\frac{h^7}{2688} c_{6,u}$) and adaptive Simpson's rule in $\vartheta$ (remainder $-\frac{h_\vartheta^5}{120} c_{4,\vartheta}$), and
  2. an adaptive staircase boundary strip $\{(u, \vartheta) : \vartheta_{\mathrm{base}} \le \vartheta \le \vartheta_b(u)\}$ using 2D midpoint quadrature (remainder $\frac{h_u^3}{12} c_{2,u} + \frac{h_\vartheta^3}{12} c_{2,\vartheta}$) on peeled rectangles plus an $O(h^3)$ linear-cancellation area enclosure on residual strips.
  The certified enclosure from `verify_all.py` (recorded verbatim in `verification_output.txt`, 221.53s across 64 chunks, 1755 boundary-strip leaves) yields:
  $$E_{\mathrm{core}}\!\left(\frac{1293}{2000}\right) \in [-0.3885098770,\; -0.3885098770], \qquad I_{\mathrm{tz}}\!\left(\frac{1293}{2000}\right) \in [0.3260798432,\; 0.3596969111],$$
  $$E_{\mathrm{tot}}\!\left(\frac{1293}{2000}\right) \in [-0.06243003,\; -0.02881297] \implies E_{\mathrm{tot}}\!\left(\frac{1293}{2000}\right) \le -0.02881297 < 0.$$
  (Total interval width $3.3617 \times 10^{-2}$, maximum chunk width $1.2206 \times 10^{-3}$.)

By Proposition 2.3, there exists $\tilde\phi_{\varepsilon,\delta} \in \mathcal{A}_{0.6465}$ with $\Delta_{0.6465}(\tilde\phi_{\varepsilon,\delta}) < 0$, proving $\lambda_c > 0.6465$.

---

## 3. Proof of Part B: First Explicit Quantitative Upper Bound $\lambda_c \le \lambda_{\mathrm{ov}} \le 0.999139 < 1$

Let $u = (u_1, u_2) \in C_c^\infty(H; \mathbb{R}^2) \setminus \{0\}$ satisfy $\det(I + Du) \equiv 1$ on $H$ (we do **not** assume $\mathrm{id} + u$ is injective).

### 3.1 Complex Wirtinger Formulation, Beurling–Ahlfors, and Bergman Projection
Identify $X = (x, y) \in H$ with $z = x + i y \in \overline{\mathbb{C}_-}$ ($H^\circ = \{y < 0\}$), set $f := u_1 + i u_2$, and define the Wirtinger derivatives
$$g := \partial f = \frac{1}{2}(\partial_x - i\partial_y)f, \qquad h := \bar\partial f = \frac{1}{2}(\partial_x + i\partial_y)f.$$
Direct algebraic expansion (verified in `verify_all.py` Block 1) gives the exact pointwise identities on $H$:
$$|1 + g|^2 - |h|^2 = \det(I + Du) = 1 \implies |1 + g|^2 = 1 + |h|^2,$$
$$A(u) - B(u) = \int_H \bigl(|\nabla u_1|^2 + |\nabla u_2|^2 - 2\det Du\bigr)\,dA = 4\|h\|_{L^2(H)}^2,$$
$$|\nabla u_1|^2 = |g|^2 + |h|^2 + 2\operatorname{Re}(gh) \implies A(u) \le \bigl(\|g\|_{L^2(H)} + \|h\|_{L^2(H)}\bigr)^2.$$
Note that $\|h\|_{L^2(H)} > 0$: otherwise $\bar\partial f \equiv 0$ on $H^\circ$, so $f$ is holomorphic with compact support in $H$, forcing $f \equiv 0$ by the identity theorem.

Extend $h$ by zero outside $H$ to $\tilde h := h\mathbf{1}_H \in L^2(\mathbb{C})$, and let $g_0 := \mathcal{B}(\tilde h) \in L^2(\mathbb{C})$ be its Beurling–Ahlfors transform, defined on the Fourier side by $\widehat{g_0}(\xi) = \frac{\xi_1 - i\xi_2}{\xi_1 + i\xi_2}\widehat{\tilde h}(\xi)$. By Plancherel, $\|g_0\|_{L^2(H)} \le \|g_0\|_{L^2(\mathbb{C})} = \|\tilde h\|_{L^2(\mathbb{C})} = \|h\|_{L^2(H)}$. Moreover, in $\mathcal{D}'(H^\circ)$,
$$\bar\partial(g - g_0) = \bar\partial\partial f - \partial \tilde h = \bar\partial\partial f - \partial\bar\partial f = 0.$$
By Weyl's lemma, $g - g_0$ lies in the Bergman space $A^2(H) := \mathcal{O}(H^\circ) \cap L^2(H)$ (a closed subspace of $L^2(H)$). Let $F := P_{A^2(H)} g \in A^2(H)$ be the orthogonal projection of $g$ onto $A^2(H)$ and set $g_\perp := g - F \perp A^2(H)$. Since $g - g_0 \in A^2(H)$, orthogonality gives
$$\|g_\perp\|_{L^2(H)} = \operatorname{dist}_{L^2(H)}(g, A^2(H)) \le \|g - (g - g_0)\|_{L^2(H)} = \|g_0\|_{L^2(H)} \le \|h\|_{L^2(H)},$$
and $\|g\|_{L^2(H)}^2 = \|F\|_{L^2(H)}^2 + \|g_\perp\|_{L^2(H)}^2$. Pointwise on $H^\circ$, using the reverse triangle inequality and $\sqrt{1 + t^2} - 1 \le t$ ($t \ge 0$),
$$\bigl|\,|1 + F| - 1\,\bigr| \le \bigl|\,|1 + g| - 1\,\bigr| + |F - g| = \bigl(\sqrt{1 + |h|^2} - 1\bigr) + |g_\perp| \le |h| + |g_\perp|.$$
By Minkowski's inequality,
$$\bigl\|\,|1 + F| - 1\,\bigr\|_{L^2(H)} \le \|h\|_{L^2(H)} + \|g_\perp\|_{L^2(H)} \le 2\|h\|_{L^2(H)}. \tag{3.1}$$

### 3.2 Explicit Quantitative Disk Lemma for Holomorphic Functions
For a disk $B_r = \{|z| < r\}$ (with $\mathbb{D} = B_1$), denote the area-normalized $L^2$-norm by $\|v\|_{L^2_{\mathrm{avg}}(B_r)} := \left(\frac{1}{\pi r^2}\int_{B_r} |v|^2\,dA\right)^{1/2}$.

#### Lemma 3.1 (Explicit Holomorphic Rigidity on $\mathbb{D}$)
Let $r \in (0, 1)$ and $\varepsilon_0 \in (0, 1)$ be parameters such that the quantities defined below satisfy $a_{0,\min} > M > 0$. Let $\Psi(z) = \sum_{n=0}^\infty a_n z^n$ be holomorphic on an open neighborhood of $\overline{\mathbb{D}}$, and set
$$\varepsilon := \bigl\|\,|\Psi| - 1\,\bigr\|_{L^2_{\mathrm{avg}}(\mathbb{D})}, \qquad J_r(\Psi) := \bigl\|\Psi - a_0\bigr\|_{L^2_{\mathrm{avg}}(B_r)}^2 = \sum_{n=1}^\infty \frac{|a_n|^2 r^{2n}}{n + 1}.$$
Define:
$$R(\varepsilon) := \frac{16}{\sqrt{3}}\,\varepsilon + 8\varepsilon^2, \qquad W(r) := \frac{1}{8}\left(\frac{r^2}{(1 - r^2)^2} + \frac{3r^2}{1 - r^2} - 2\ln(1 - r^2)\right),$$
$$M := \sqrt{W(r)\,R(\varepsilon_0)}, \qquad a_{0,\min} := \sqrt{(1 - \varepsilon_0)^2 - \frac{3}{8}R(\varepsilon_0)}, \qquad \rho := \frac{M}{a_{0,\min}} < 1, \qquad q := \frac{\rho}{1 + \sqrt{1 - \rho^2}} < 1,$$
$$D_L^2(\varepsilon_0) := \frac{3}{8}r^2\left(\frac{16}{\sqrt{3}\,\varepsilon_0} + 8\right), \qquad D_S^2(\varepsilon_0) := \frac{2}{r^2(1 - q)^2}, \qquad D_0^2 := \max\bigl(D_L^2(\varepsilon_0),\; D_S^2(\varepsilon_0)\bigr).$$
Then unconditionally
$$J_r(\Psi) \le D_0^2\,\varepsilon^2. \tag{3.2}$$

*Proof.* Set $\eta(\rho) := (1 - \rho^2)^2$ on $\overline{\mathbb{D}}$, so $\eta = \partial_\rho \eta = 0$ on $\partial\mathbb{D}$ and $\Delta\eta(\rho) = 16\rho^2 - 8$. Since $\Delta(|\Psi|^2 - 1) = 4|\Psi'|^2$, Green's second identity yields
$$\frac{1}{\pi}\int_{\mathbb{D}} \eta(\rho)\,4|\Psi'(z)|^2\,dA = \frac{1}{\pi}\int_{\mathbb{D}} (\Delta\eta)\bigl(|\Psi|^2 - 1\bigr)\,dA.$$
Expanding $\Psi'(z) = \sum_{n=1}^\infty n a_n z^{n-1}$ by Parseval on concentric circles, the left-hand side equals
$$\sum_{n=1}^\infty |a_n|^2 \left(2\int_0^1 (1 - \rho^2)^2 \cdot 4n^2 \rho^{2n-1}\,d\rho\right) = \sum_{n=1}^\infty c_n |a_n|^2, \qquad c_n := \frac{8n}{(n + 1)(n + 2)}.$$
On the right-hand side, $|\Psi|^2 - 1 = 2(|\Psi| - 1) + (|\Psi| - 1)^2$, $|\Delta\eta| \le 8$, and $\|\Delta\eta\|_{L^2_{\mathrm{avg}}(\mathbb{D})} = \bigl(2\int_0^1 (16\rho^2 - 8)^2\rho\,d\rho\bigr)^{1/2} = \frac{8}{\sqrt{3}}$. Applying Cauchy–Schwarz to the linear term and $L^\infty$ to the quadratic term gives
$$\sum_{n=1}^\infty c_n |a_n|^2 \le 2\cdot\frac{8}{\sqrt{3}}\varepsilon + 8\varepsilon^2 = R(\varepsilon). \tag{3.3}$$

- **Case 1 ($\varepsilon > \varepsilon_0$):** For every $n \ge 1$, $\frac{r^{2n}/(n+1)}{c_n} = \frac{n+2}{8n}r^{2n} \le \frac{3}{8}r^2$. Hence by (3.3),
  $$J_r(\Psi) \le \frac{3}{8}r^2 R(\varepsilon) = \frac{3}{8}r^2\left(\frac{16}{\sqrt{3}\,\varepsilon} + 8\right)\varepsilon^2 \le D_L^2(\varepsilon_0)\,\varepsilon^2.$$

- **Case 2 ($0 \le \varepsilon \le \varepsilon_0$):** Set $w(z) := \Psi(z) - a_0 = \sum_{n=1}^\infty a_n z^n$. For every $|z| \le r$, Cauchy–Schwarz and (3.3) give
  $$|w(z)| \le \sum_{n=1}^\infty |a_n| r^n \le \left(\sum_{n=1}^\infty \frac{r^{2n}}{c_n}\right)^{1/2}\left(\sum_{n=1}^\infty c_n |a_n|^2\right)^{1/2} \le \sqrt{W(r)\,R(\varepsilon_0)} = M,$$
  since $\sum_{n=1}^\infty \frac{r^{2n}}{c_n} = \frac{1}{8}\sum_{n=1}^\infty \left(n + 3 + \frac{2}{n}\right)r^{2n} = W(r)$. Next, by the triangle inequality on $\mathbb{D}$, $\|\Psi\|_{L^2_{\mathrm{avg}}(\mathbb{D})} \ge 1 - \varepsilon \ge 1 - \varepsilon_0$, while Parseval and $\frac{1}{n+1} \le \frac{3}{8}c_n$ yield
  $$\|\Psi\|_{L^2_{\mathrm{avg}}(\mathbb{D})}^2 = |a_0|^2 + \sum_{n=1}^\infty \frac{|a_n|^2}{n + 1} \le |a_0|^2 + \frac{3}{8}R(\varepsilon_0) \implies |a_0| \ge \sqrt{(1 - \varepsilon_0)^2 - \frac{3}{8}R(\varepsilon_0)} = a_{0,\min}.$$
  Multiplying $\Psi$ by a unimodular constant leaves $|\Psi|$, $\varepsilon$, and $J_r(\Psi)$ unchanged, so assume $a_0 = |a_0| \ge a_{0,\min} > M$. For every $z \in B_r$, $\Psi(z) = a_0 + w(z) \in \overline{B(a_0, M)}$ has polar representation $R(z)e^{i\theta(z)}$ with $|\sin\theta(z)| \le M/a_0 \le \rho < 1$, $\cos\theta(z) \ge \sqrt{1 - \rho^2} > 0$, and $|\tan(\theta(z)/2)| = \frac{|\sin\theta|}{1+\cos\theta} \le q < 1$. Using the exact trigonometric identity
  $$|a_0 + w| - a_0 - \operatorname{Re} w = R(1 - \cos\theta) = (R\sin\theta)\tan(\theta/2) = (\operatorname{Im} w)\tan(\theta/2),$$
  we write $|\Psi| - 1 = (a_0 - 1) + \operatorname{Re} w + (\operatorname{Im} w)\tan(\theta/2)$ on $B_r$ and apply the zero-mean orthogonal projection $P_\perp u := u - \frac{1}{\pi r^2}\int_{B_r} u\,dA$ in $L^2_{\mathrm{avg}}(B_r)$. Because $P_\perp(a_0 - 1) = 0$, $P_\perp(\operatorname{Re} w) = \operatorname{Re} w$ (by the mean-value property of harmonic functions with $w(0) = 0$), and $\|P_\perp u\|_{L^2_{\mathrm{avg}}(B_r)} \le \|u\|_{L^2_{\mathrm{avg}}(B_r)}$, we obtain
  $$\|\operatorname{Re} w\|_{L^2_{\mathrm{avg}}(B_r)} \le \bigl\|\,|\Psi| - 1\,\bigr\|_{L^2_{\mathrm{avg}}(B_r)} + q\|\operatorname{Im} w\|_{L^2_{\mathrm{avg}}(B_r)} \le \frac{\varepsilon}{r} + q\|\operatorname{Im} w\|_{L^2_{\mathrm{avg}}(B_r)}.$$
  By Parseval on $B_r$, $\|\operatorname{Re} w\|_{L^2_{\mathrm{avg}}(B_r)} = \|\operatorname{Im} w\|_{L^2_{\mathrm{avg}}(B_r)} = \sqrt{\frac{1}{2}J_r(\Psi)}$, so $(1 - q)\sqrt{\frac{1}{2}J_r(\Psi)} \le \frac{\varepsilon}{r}$ and hence $J_r(\Psi) \le \frac{2}{r^2(1-q)^2}\varepsilon^2 = D_S^2(\varepsilon_0)\,\varepsilon^2$. $\square$

### 3.3 Exact Catalan–Plancherel and Fubini Integration on $H$
Fix $\gamma \in (0, 1)$. For each $z_0 = x_0 + i y_0 \in H^\circ$ ($y_0 < 0$), set $\rho_0 := \gamma |y_0|$ and define $\Psi_{z_0}(\zeta) := 1 + F(z_0 + \rho_0 \zeta)$ on $\overline{\mathbb{D}}$. Since $\overline{B(z_0, \rho_0)} \subset H^\circ$, $\Psi_{z_0}$ is holomorphic on a neighborhood of $\overline{\mathbb{D}}$ with Taylor coefficients $a_n(z_0) = \frac{\rho_0^n}{n!}F^{(n)}(z_0)$ ($n \ge 1$). Integrating Lemma 3.1 over $z_0 \in H^\circ$:

1. **Right-hand side (Exact Fubini weight):** By Tonelli's theorem,
   $$\int_{H^\circ} \varepsilon(\Psi_{z_0})^2\,dA(z_0) = \int_{H^\circ} w_\gamma(z)\,\bigl(|1 + F(z)| - 1\bigr)^2\,dA(z),$$
   where for any $z = x + i y \in H^\circ$, integrating over $x_0$ with $(x_0 - x)^2 < \gamma^2 y_0^2 - (y_0 - y)^2$ (requiring $\frac{|y|}{1+\gamma} < |y_0| < \frac{|y|}{1-\gamma}$) and substituting $u = |y|/|y_0| \in [1-\gamma, 1+\gamma]$ gives the constant weight
   $$w_\gamma(z) = \frac{2}{\pi\gamma^2}\int_{1-\gamma}^{1+\gamma}\frac{\sqrt{\gamma^2 - (u - 1)^2}}{u}\,du = \frac{2}{\pi\gamma^2}\int_0^\pi \left(1 - \gamma\cos\phi - \frac{1 - \gamma^2}{1 + \gamma\cos\phi}\right)\,d\phi = \frac{2\bigl(1 - \sqrt{1 - \gamma^2}\bigr)}{\gamma^2} =: W_\gamma,$$
   using $u = 1 + \gamma\cos\phi$ and the standard integral $\int_0^\pi \frac{d\phi}{1+\gamma\cos\phi} = \frac{\pi}{\sqrt{1-\gamma^2}}$.

2. **Left-hand side (Exact Catalan–Plancherel identity):** For any $\delta > 0$, define the vertically shifted function $F_\delta(z) := F(z - i\delta) \in A^2(H)$. By Cauchy estimates on disks of radius $\delta/2$, $F_\delta$ has uniformly bounded horizontal $L^2$-norms $\sup_{y \le 0}\int_{\mathbb{R}} |F_\delta(x+iy)|^2\,dx < \infty$. By the Paley–Wiener theorem on $H^\circ = \{y < 0\}$, its horizontal Fourier transform $\widehat{F_\delta}(\omega, y) = \int_{\mathbb{R}} F_\delta(x+iy)e^{i\omega x}\,dx$ vanishes for $\omega < 0$ and satisfies $\widehat{F_\delta^{(n)}}(\omega, y) = (-i\omega)^n \widehat{F_\delta}(\omega, 0) e^{-\omega|y|}$ for $\omega > 0$. By Plancherel in $x$ and Tonelli's theorem:
   $$\|F_\delta\|_{L^2(H)}^2 = \frac{1}{2\pi}\int_0^\infty |\widehat{F_\delta}(\omega, 0)|^2 \frac{d\omega}{2\omega},$$
   $$\int_{H^\circ} \frac{|y|^{2n}}{(n!)^2}|F_\delta^{(n)}(z)|^2\,dA(z) = \frac{1}{2\pi}\int_0^\infty |\widehat{F_\delta}(\omega, 0)|^2 \frac{\omega^{2n}}{(n!)^2}\left(\int_0^\infty t^{2n} e^{-2\omega t}\,dt\right)d\omega = 4^{-n}\binom{2n}{n}\|F_\delta\|_{L^2(H)}^2,$$
   since $\int_0^\infty t^{2n} e^{-2\omega t}\,dt = \frac{(2n)!}{(2\omega)^{2n+1}}$. Substituting $\tilde y = y - \delta$ on the left gives $\int_{-\infty}^{-\delta}\int_{\mathbb{R}} \frac{(|\tilde y|-\delta)^{2n}}{(n!)^2}|F^{(n)}(x+i\tilde y)|^2\,dx\,d\tilde y$; letting $\delta \downarrow 0$, both sides increase monotonically to their limits by the Monotone Convergence Theorem, yielding
   $$\int_{H^\circ} \frac{|y|^{2n}}{(n!)^2}|F^{(n)}(z)|^2\,dA(z) = 4^{-n}\binom{2n}{n}\|F\|_{L^2(H)}^2 \qquad \forall\, n \ge 1.$$
   Multiplying by $\frac{(\gamma r)^{2n}}{n+1}$ and summing over $n \ge 1$ via Tonelli's theorem gives the Catalan generating function ($C_n = \frac{1}{n+1}\binom{2n}{n}$):
   $$\int_{H^\circ} J_r(\Psi_{z_0})\,dA(z_0) = \left(\sum_{n=1}^\infty C_n \frac{(\gamma r)^{2n}}{4^n}\right)\|F\|_{L^2(H)}^2 = \alpha(\gamma r)\|F\|_{L^2(H)}^2, \qquad \alpha(s) := \frac{2\bigl(1 - \sqrt{1 - s^2}\bigr)}{s^2} - 1.$$

### 3.4 Closing the Quantitative Bound with Double-Pythagorean Rationals
Combining Lemma 3.1 with Sections 3.1 and 3.3 yields
$$\|F\|_{L^2(H)} \le K\,\bigl\|\,|1 + F| - 1\,\bigr\|_{L^2(H)} \le 2K\|h\|_{L^2(H)}, \qquad K := D_0\sqrt{\frac{W_\gamma}{\alpha(\gamma r)}}.$$
Consequently $\|g\|_{L^2(H)} = \sqrt{\|F\|_{L^2(H)}^2 + \|g_\perp\|_{L^2(H)}^2} \le \sqrt{4K^2 + 1}\,\|h\|_{L^2(H)}$. Using $A(u) \le (\|g\|_{L^2(H)} + \|h\|_{L^2(H)})^2$ and $A(u) - B(u) = 4\|h\|_{L^2(H)}^2 > 0$,
$$\frac{A(u)}{A(u) - B(u)} \le \frac{\bigl(\sqrt{4K^2 + 1} + 1\bigr)^2}{4}, \qquad \frac{B(u)}{A(u)} \le 1 - \frac{4}{\bigl(\sqrt{4K^2 + 1} + 1\bigr)^2}.$$

Choose the double-Pythagorean rational triple
$$\gamma = \frac{24}{25}, \qquad r = \frac{5}{8}, \qquad \varepsilon_0 = \frac{37}{500} = 0.074.$$
Then $1 - \gamma^2 = (7/25)^2$ and $s = \gamma r = \frac{3}{5}$ satisfies $1 - s^2 = (4/5)^2$, yielding exact rational geometric factors:
$$W_{24/25} = \frac{2(1 - 7/25)}{(24/25)^2} = \frac{25}{16}, \qquad \alpha(3/5) = \frac{2(1 - 4/5)}{(3/5)^2} - 1 = \frac{1}{9}, \qquad \sqrt{\frac{W_\gamma}{\alpha(\gamma r)}} = \frac{15}{4}.$$
Evaluated in 50-digit outward-rounded interval arithmetic (`verify_all.py`, Block 6 `[CERT 4]`):
- $R(\varepsilon_0) \le 0.7273907187$, $W(5/8) \le 0.4957074139$,
- $M \le 0.6004772869 < a_{0,\min} \ge 0.7646597155$, $\rho \le 0.7852869384$, $q \le 0.4850048927$,
- $D_S(\varepsilon_0) \le 4.3937149454 < D_L(\varepsilon_0) \in [4.4111091996, 4.4111091996]$, hence $D_0 = D_L(\varepsilon_0)$,
- $K = \frac{15}{4} D_L(\varepsilon_0) \le 16.5416594984$,
- $\frac{A(u)}{A(u) - B(u)} \le 290.6757134109$, and therefore
$$\lambda_c \le \lambda_{\mathrm{ov}} \le \left(1 - \frac{1}{290.6757134109}\right)^{1/4} \le 0.9991388232 < 0.999139 < 1.$$
This completes the proof of Theorem 1. $\square$
