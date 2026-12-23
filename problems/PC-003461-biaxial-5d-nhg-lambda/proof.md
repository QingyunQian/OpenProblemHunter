# PC-003461 · Positive cosmological constant rigidity and negative cosmological constant bifurcation

## Summary of Results

Partial result. For positive cosmological constant we obtain the classification below. For negative cosmological constant we prove existence of additional local branches. Neither global continuation nor a list of all negative-curvature solutions up to isometry is asserted.

- **Theorem 1 ($`\Lambda > 0`$ — Complete Classification & Affine-$`\Gamma`$ Rigidity).** For every $`\Lambda > 0`$, every smooth nonstatic $`U(1)^2`$-invariant vacuum near-horizon geometry on a compact locally $`S^3`$ cross-section — across **all** 2D base curvatures $`A \in \mathbb{R}`$ ($`\mathrm{AdS}_2`$, $`\mathbb{R}^{1,1}`$, $`\mathrm{dS}_2`$) and both pole regimes (Case A: $`P > 0`$ on $`[x_0, x_1]`$; Case B: $`P`$ vanishing at one pole) — satisfies $`\Gamma''(x) \equiv 0`$. Exhaustive root classification establishes a closed-form global bijection onto the complete degenerate 5D **Kerr–dS$`_5`$** family (Hawking, Hunter & Taylor-Robinson 1999): equal-spin and doubly-spinning extremal black holes, ultracold horizons, doubly-spinning rotating Nariai horizons, and the Case B singly-spinning rotating Nariai limit ($`k = 0`$, $`x_2 = -x_1`$), together with all compatible smooth lens-space quotients $`L(p,q)`$ ($`\gcd(p,q)=1`$).
- **Theorem 2 (Coordinate-Free Local Kerr–(A)dS$`_5`$ Obstruction Invariant).** On every solution of the reduced system,

  ```math
  \frac{d}{dx}\bigl[\Gamma^2(h^2 + \Lambda)\bigr] = \frac{1}{Q}\frac{d}{dx}\bigl(Q^2\Gamma''\bigr),
  ```

  and the purely intrinsic scalar

  ```math
  \mathcal{J} \;\equiv\; \operatorname{div}_\gamma\!\left(h - \frac{d(h^2)}{2(h^2+\Lambda)}\right) \;=\; -\frac{1}{2}\,\Delta_\gamma\log\bigl[\Gamma^2(h^2+\Lambda)\bigr]
  ```

  depends only on $`(\gamma, h, \Lambda)`$ and vanishes **identically** on the entire 5D Kerr–(A)dS$`_5`$ family (equal-spin and unequal-spin, arbitrary $`\Lambda`$).
- **Theorem 3 ($`\Lambda < 0`$ — Refutation of Affine-$`\Gamma`$ Rigidity and Existence of Infinitely Many Non-Kerr-AdS$`_5`$ Families).** For $`\Lambda < 0`$, the answer to the uniqueness question (*"Are all such data locally isometric to a near-horizon geometry of the known rotating five-dimensional Kerr–(A)dS family?"*) and to Lucietti's (2018) conjecture that affine $`\Gamma(x)`$ is the most general is **NO**. Linearizing the master ODE about equal-spin extremal Kerr–AdS$`_5`$ produces the $`SO(6)`$-invariant **zonal Laplacian** $`-\Delta_{S^6}`$ on the compact smooth 6-sphere $`S^6`$ with simple eigenvalues $`\lambda_n = n(n+5)`$ and Jacobi eigenfunctions $`\phi_n(x) = P_n^{(2,2)}(x)`$. By the **Crandall–Rabinowitz (1971)** bifurcation theorem on $`C^{2,\alpha}_{\mathrm{zonal}}(S^6) \to C^{0,\alpha}_{\mathrm{zonal}}(S^6)`$, at every integer $`n \ge 1`$ a real-analytic one-parameter branch of smooth compact nonstatic $`U(1)^2`$-invariant vacuum near-horizon geometries on $`S^3`$ (and on every lens space $`L(p,q)`$ with $`\gcd(p,q)=1`$) bifurcates off extremal Kerr–AdS$`_5`$ at $`C_n^2 = \bigl(3 + \frac{10}{n(n+5)}\bigr)|\Lambda|\Gamma_0`$, strictly inside the regular subluminal region $`0 < g^2 r_+^2 < 1/2`$, $`0 < g^2 a^2 < 1`$. Every branch is **not locally isometric** to Kerr–AdS$`_5`$ (nor to any affine-$`\Gamma`$ solution) because the intrinsic invariant has nonzero leading term

  ```math
  \mathcal{J}_1^{(n)}(x) = -\frac{\alpha_n^2}{2 U_0^{(n)}}\frac{d^2}{dx^2}\bigl[(1-x^2)^2 P_n^{(2,2)}(x)\bigr] \not\equiv 0
  ```

  (a polynomial of degree $`n + 2 \ge 3`$ for every $`n \ge 1`$).

All algebraic identities, the closed-form Kerr–dS$`_5`$ bijection, the $`S^6`$ spectral structure, exact rational perturbative expansions ($`n = 1`$ supercritical pitchfork and $`n = 2`$ transcritical), high-precision finite-amplitude Chebyshev spectral continuations ($`M = 48`$ and $`M = 64`$ with full 5D Ricci residual $`\le 1.2 \times 10^{-12}`$), and the smooth unequal-spin ($`a_1 \in [0, 0.8]`$) continuation of the $`n = 1`$ bifurcation locus are independently verified in [verify_all.py](verify_all.py) (see [verification_output.txt](verification_output.txt)).

---

## 1. Conventions and Exact $`U(1)^2`$ Near-Horizon Reduction

### 1.1 Sign Conventions

A five-dimensional smooth degenerate Killing horizon in vacuum GR with cosmological constant $`\Lambda \neq 0`$ satisfies $`\mathrm{Ric}(g) = \Lambda g`$ (so $`\mathrm{AdS}_5`$ of radius $`L`$ has $`\Lambda = -4/L^2 < 0`$, and $`\mathrm{dS}_5`$ / $`S^5`$ of radius $`L`$ has $`\Lambda = +4/L^2 > 0`$). In Gaussian null coordinates $`(v, r, y^a)`$ ($`a = 1, 2, 3`$), the near-horizon metric is

$$
g = r^2 F(y)\,dv^2 + 2\,dv\,dr + 2 r h_a(y)\,dv\,dy^a + \gamma_{ab}(y)\,dy^a dy^b,
$$

where $`(H, \gamma)`$ is a compact connected smooth Riemannian 3-manifold whose universal cover is $`S^3`$. The 5D vacuum Einstein equation $`\mathrm{Ric}(g) = \Lambda g`$ reduces to the horizon equations (Kunduri & Lucietti 2013; Lucietti 2018, Eq. (2)):

$$
\mathrm{Ric}(\gamma)_{ab} = \frac{1}{2} h_a h_b - \nabla_{(a} h_{b)} + \Lambda \gamma_{ab}, \qquad F = \frac{1}{2} h_a h^a - \frac{1}{2} \nabla_a h^a + \Lambda.
$$

Suite 1 of `verify_all.py` verifies $`\mathrm{Ric}(g) = (-4/L^2) g`$ on $`\mathrm{AdS}_5`$ and $`\mathrm{Ric}(g) = +4 g`$ on unit $`S^5`$ across all 15 components.

### 1.2 Volume-Orbit Coordinate and Master ODE

Suppose $`U(1)^2`$ acts effectively and isometrically on $`(H, \gamma)`$, preserving $`(F, h)`$. Following Kunduri & Lucietti (2009) and Lucietti (2018, Eqs. (4)–(9)), let $`\Gamma(x) \equiv \exp(\lambda)`$ be the positive scalar entering the exact Hodge decomposition of the invariant 1-form $`h`$ on $`(H, \gamma)`$:

$$
h = -d\log\Gamma + \beta, \qquad \operatorname{div}_\gamma(\Gamma\beta) = 0,
$$

where the nonstatic assumption means $`\beta \not\equiv 0`$ (equivalently $`k \neq 0`$ or $`P \not\equiv 0`$ below, i.e., $`dh \not\equiv 0`$ or non-gradient $`h`$). In the volume-orbit coordinate $`x`$ adapted to the $`T^2`$-action with Killing coordinates $`(\phi_1, \phi_2)`$ aligned along $`\beta^\sharp = \Gamma^{-1}\partial_{\phi_1}`$, the horizon metric takes unit-determinant form ($`\det\gamma = 1`$):

$$
\gamma = \frac{\Gamma(x)}{Q(x)}\,dx^2 + P(x)\bigl(d\phi_1 + w(x)\,d\phi_2\bigr)^2 + \frac{Q(x)}{\Gamma(x) P(x)}\,d\phi_2^2,
$$

with $`h = -\frac{\Gamma'}{\Gamma}\,dx + \frac{P}{\Gamma}(d\phi_1 + w\,d\phi_2)`$ and $`F = -A\Gamma + P`$, where $`A \in \mathbb{R}`$ is the constant 2D base curvature ($`A > 0`$: $`\mathrm{AdS}_2`$; $`A = 0`$: $`\mathbb{R}^{1,1}`$; $`A < 0`$: $`\mathrm{dS}_2`$). The 5D near-horizon metric is

$$
g_5 = \Gamma(x)\bigl(-A r^2 dv^2 + 2\,dv\,dr\bigr) + \frac{\Gamma(x)}{Q(x)}\,dx^2 + P(x)\bigl(d\phi_1 + w(x)\,d\phi_2 + r\,dv\bigr)^2 + \frac{Q(x)}{\Gamma(x) P(x)}\,d\phi_2^2,
$$

with $`\det(g_5) = -\Gamma(x)^2`$.

Suites 2 and 3 of `verify_all.py` verify symbolically that $`\det\gamma = 1`$, $`\operatorname{div}_\gamma(\Gamma\beta) = 0`$, all 6 components of the 3D horizon equation, and all 15 components of the 5D equation $`\mathrm{Ric}(g_5) - \Lambda g_5 = 0`$ reduce identically to the coupled ODE system:
1. **Metric function $`Q`$:**

   ```math
   Q''(x) = -2A - 6\Lambda\Gamma(x). \tag{1}
   ```

2. **Fiber norm $`P`$:**

   ```math
   P(x) = \Gamma(x)\left(\frac{Q(x)\Gamma'(x)}{\Gamma(x)}\right)' + 2\Gamma(x)\bigl(A + \Lambda\Gamma(x)\bigr) = Q\Gamma'' + Q'\Gamma' - \frac{Q(\Gamma')^2}{\Gamma} + 2\Gamma(A + \Lambda\Gamma). \tag{2}
   ```

3. **Twist function $`w`$ and conserved constant $`k`$:**

   ```math
   (w')^2 = \frac{1}{P^2}\left[\frac{1}{\Gamma}\left(\frac{Q P'}{P}\right)' + 2\Lambda + \frac{P}{\Gamma^2}\right], \qquad w'(x) = \frac{k}{\Gamma(x) P(x)^2}, \tag{3}
   ```

   where $`k^2 = \Gamma^2 P^4 (w')^2`$ satisfies $`\frac{d}{dx}(k^2) \equiv 0`$ identically modulo (1)–(4).
4. **Master fourth-order ODE for $`\Gamma`$** (independent of $`A`$):

   ```math
   \frac{d}{dx}\!\left(\frac{Q^3}{\Gamma}\,\Gamma'''\right) = 10\Lambda Q^2 \Gamma''. \tag{4}
   ```

In `section2_3d_horizon_reduction` we also verify the exact algebraic identity linking the $`(x,x)`$ horizon component $`E_{xx}`$ to the $`P`$-equation:

$$
\bigl(E_{xx} + \tfrac{1}{QP}E_{\phi_1\phi_1}\bigr)\big|_{(w')^2, Q''} + \frac{P - P_{\mathrm{def}}}{2\Gamma Q} + \frac{\bigl[(\Gamma P')' + (2\Gamma'' - (\Gamma')^2/\Gamma)P\bigr]}{2\Gamma P} = 0,
$$

and substituting $`P = P_{\mathrm{def}}`$ yields $`\frac{Q^2}{\Gamma^2}\bigl[(\Gamma P')' + (2\Gamma'' - (\Gamma')^2/\Gamma)P\bigr] = \bigl(\frac{Q^3}{\Gamma}\Gamma'''\bigr)' - 10\Lambda Q^2\Gamma''`$. In `section3_5d_near_horizon` we verify $`E_{vv} - r^2 E_{\phi_1\phi_1} + A r^2 E_{vr} \equiv 0`$ and all 15 components of $`\mathrm{Ric}(g_5) - \Lambda g_5 = 0`$.

### 1.3 Fixed-$`\Lambda`$ Scale Isometry

For any $`\mu > 0`$, the transformation

$$
(x, \Gamma, Q, P, A, w, k) \;\mapsto\; \bigl(\mu x,\, \mu\Gamma,\, \mu^3 Q,\, \mu^2 P,\, \mu A,\, \mu^{-1} w,\, \mu^2 k\bigr) \tag{5}
$$

(accompanied by $`r \mapsto \mu^{-1} r`$, $`\phi_1 \mapsto \mu^{-1}\phi_1`$, $`\phi_2 \mapsto \mu^{-2}\phi_2`$, $`v \mapsto v`$) leaves $`\Lambda`$ and the entire ODE system (1)–(4) invariant and acts as an exact 5D isometry. This is verified symbolically in Suite 4 (`Equal-spin Kerr-dS_5 bijection & fixed-Lambda scale isometry verified`).

### 1.4 Smoothness at the Two Poles $`x_0 < x_1`$

For $`H`$ compact with universal cover $`S^3`$, the orbit space is a closed interval $`[x_0, x_1]`$ with $`Q(x) > 0`$ on $`(x_0, x_1)`$ and simple zeros $`Q(x_0) = Q(x_1) = 0`$ with $`Q'(x_0) > 0`$, $`Q'(x_1) < 0`$. Because $`\Gamma > 0`$ is smooth on $`[x_0, x_1]`$ and $`Q \in C^\infty([x_0, x_1])`$, the two smooth-closing regimes at the endpoints are:
- **Case A ($`P > 0`$ everywhere on $`[x_0, x_1]`$):** At both poles $`x_i`$ ($`i=0,1`$), the shrinking Killing vector is $`e_i = d_i\bigl(\partial_{\phi_2} - w(x_i)\partial_{\phi_1}\bigr)`$ with

  ```math
  d_0 = \frac{2\Gamma(x_0)\sqrt{P(x_0)}}{Q'(x_0)} > 0, \qquad d_1 = \frac{2\Gamma(x_1)\sqrt{P(x_1)}}{-Q'(x_1)} > 0.
  ```

  Linear independence of $`e_0, e_1`$ (required for $`S^3`$ / $`L(p,q)`$ topology rather than $`S^1 \times S^2`$) holds if and only if $`\Delta w = w(x_1) - w(x_0) \neq 0`$, which is guaranteed whenever $`k^2 > 0`$.
- **Case B ($`P`$ vanishes simply at one pole, say $`x_1`$, while $`P(x_0) > 0`$):** From (3), finiteness of $`w'`$ requires $`k = 0`$ (hence $`w \equiv 0`$, static twist). The fiber metric is $`P(x)\,d\phi_1^2 + \frac{Q(x)}{\Gamma(x)P(x)}\,d\phi_2^2`$. At $`x_1`$, $`Q(x_1) = P(x_1) = 0`$ with $`Q'(x_1) < 0`$, $`P'(x_1) < 0`$, so $`\frac{Q}{\Gamma P}`$ stays strictly positive and finite while $`P`$ vanishes simply; the shrinking Killing vector is $`e_1 = d_1\partial_{\phi_1}`$ with $`d_1 = \frac{2\sqrt{\Gamma(x_1)}}{\sqrt{(-Q'(x_1))(-P'(x_1))}} > 0`$. At $`x_0`$, $`e_0 = d_0\partial_{\phi_2}`$ with $`d_0 = \frac{2\Gamma(x_0)\sqrt{P(x_0)}}{Q'(x_0)} > 0`$. (If $`P`$ vanished at *both* poles, $`e_0`$ and $`e_1`$ would both be multiples of $`\partial_{\phi_1}`$, giving $`S^1 \times S^2`$ topology instead of locally $`S^3`$; hence both-pole vanishing is excluded by topology.)

In either case, whenever $`e_0, e_1`$ are linearly independent, the torus identification lattice $`\Lambda_{S^3} = \operatorname{span}_{\mathbb{Z}}\{2\pi e_0, 2\pi e_1\}`$ produces a smooth compact $`H \cong S^3`$, and for every pair of coprime integers $`(p, q)`$ with $`p \ge 1`$, use the superlattice

$$
\Lambda_{L(p,q)}=\Lambda_{S^3}+\mathbb Z\,\frac{2\pi}{p}(e_0+q e_1).
$$

Its quotient by the original period lattice is cyclic of order $`p`$. For a vector in this new lattice to lie on the first axis, the multiple $`m`$ of the new generator must satisfy $`mq=0\bmod p`$, hence $`p\mid m`$. On the second axis $`m=0\bmod p`$ is immediate. Both periods thus remain primitive and no nonidentity deck element has a fixed point even at the poles. This gives the smooth quotient $`L(p,q)`$ in the convention of phase weights $`(1,q)`$.

---

## 2. Theorem 1: Complete Classification for $`\Lambda > 0`$

**Theorem 1.** *Let $`\Lambda > 0`$ and let $`(H, \gamma, h, F)`$ be any smooth compact nonstatic $`U(1)^2`$-invariant vacuum near-horizon geometry ($`\mathrm{Ric}(g) = \Lambda g`$) with $`H`$ locally isometric in topology to $`S^3`$ (i.e., $`S^3`$ or any lens space $`L(p,q)`$), for arbitrary base curvature $`A \in \mathbb{R}`$. Then $`\Gamma''(x) \equiv 0`$ on $`[x_0, x_1]`$, and $`(H, \gamma, h, F)`$ is globally isometric to the near-horizon geometry of a member of the degenerate 5D Kerr–dS$`_5`$ family (equal-spin or doubly-spinning extremal black hole, ultracold horizon, doubly-spinning rotating Nariai horizon, or singly-spinning rotating Nariai horizon) or one of its smooth lens-space quotients $`L(p,q)`$.*

### Proof

**Step 1 (Global affine-$`\Gamma`$ rigidity via integration by parts).**  
Multiply the master ODE (4) by $`\Gamma''(x)`$ and integrate over $`[x_0, x_1]`$:

$$
\int_{x_0}^{x_1} \Gamma''(x)\,\frac{d}{dx}\!\left(\frac{Q(x)^3}{\Gamma(x)}\,\Gamma'''(x)\right) dx = 10\Lambda \int_{x_0}^{x_1} Q(x)^2\,\bigl(\Gamma''(x)\bigr)^2\,dx.
$$

Integrating the left-hand side by parts yields

$$
\left[\frac{Q(x)^3}{\Gamma(x)}\,\Gamma''(x)\,\Gamma'''(x)\right]_{x_0}^{x_1} - \int_{x_0}^{x_1} \frac{Q(x)^3}{\Gamma(x)}\,\bigl(\Gamma'''(x)\bigr)^2\,dx = 10\Lambda \int_{x_0}^{x_1} Q(x)^2\,\bigl(\Gamma''(x)\bigr)^2\,dx.
$$

Because $`\Gamma(x) > 0`$ and $`Q(x)`$ are smooth on the closed interval $`[x_0, x_1]`$ with $`Q(x_0) = Q(x_1) = 0`$ (and $`\Gamma'', \Gamma'''`$ are bounded up to both endpoints in both Case A and Case B), the boundary term vanishes identically. Rearranging gives

$$
\int_{x_0}^{x_1} \left[\frac{Q(x)^3}{\Gamma(x)}\,\bigl(\Gamma'''(x)\bigr)^2 + 10\Lambda\, Q(x)^2\,\bigl(\Gamma''(x)\bigr)^2\right] dx = 0.
$$

Notice that this identity is **completely independent of $`A \in \mathbb{R}`$** and holds simultaneously in Case A and Case B. Since $`\Lambda > 0`$, $`\Gamma(x) > 0`$, and $`Q(x) > 0`$ on $`(x_0, x_1)`$, both terms in the integrand are continuous and nonnegative. Hence

$$
\Gamma''(x) \equiv 0 \qquad \text{for all } x \in [x_0, x_1].
$$

(The integration-by-parts identity is sanity-checked symbolically in Suite 4 of `verify_all.py`.)

**Step 2 (Case $`\Gamma(x) \equiv \Gamma_0 > 0`$, equal-spin Kerr–dS$`_5`$).**  
From (1)–(3), $`Q(x) = \alpha(1 - x^2)`$ with $`\alpha \equiv A + 3\Lambda\Gamma_0 > 0`$ (by shifting/scaling $`x`$ to $`[-1, 1]`$), $`P(x) = 2\Gamma_0(A + \Lambda\Gamma_0)`$, and $`k^2 = 4\Gamma_0^2 P^2\bigl(\frac{2\alpha}{\Gamma_0} - 2\Lambda\bigr) = 8\Gamma_0 P^2(A + 2\Lambda\Gamma_0)`$. Positivity $`P > 0`$ requires $`A > -\Lambda\Gamma_0`$, which automatically implies $`\alpha > 2\Lambda\Gamma_0 > 0`$ and $`k^2 > 0`$. Setting

$$
\xi \equiv \frac{A + \Lambda\Gamma_0}{A + 2\Lambda\Gamma_0} \in (0, 1) \quad\Longleftrightarrow\quad \frac{A}{\Lambda\Gamma_0} = \frac{2\xi - 1}{1 - \xi},
$$

gives an exact bijection onto the equal-spin ($`a = b`$) Hawking–Hunter–Taylor-Robinson (HHT) degenerate Kerr–dS$`_5`$ family with $`L \equiv \Lambda/4 > 0`$, $`L r_0^2 = \frac{1-\xi}{2}`$, and $`a^2 = b^2 = \xi r_0^2`$:
- $`\xi \in (1/2, 1)`$ ($`A > 0`$): extremal equal-spin Kerr–dS$`_5`$ black hole;
- $`\xi = 1/2`$ ($`A = 0`$): ultracold equal-spin Kerr–dS$`_5`$ horizon;
- $`\xi \in (0, 1/2)`$ ($`-\Lambda\Gamma_0 < A < 0`$): equal-spin rotating Nariai Kerr–dS$`_5`$ horizon;
- $`\xi \to 0^+`$ ($`A \to (-\Lambda\Gamma_0)^+`$): static Nariai limit ($`P \to 0`$).

Suite 4 verifies symbolically that $`f_{\mathrm{eq}}(u) = (u + \xi r_0^2)^2(1 - \frac{\Lambda}{4}u)/u`$ satisfies $`f_{\mathrm{eq}}'(r_0^2) = 0`$ and $`f_{\mathrm{eq}}''(r_0^2) = \frac{\Lambda(1+\xi)(2\xi-1)}{2(1-\xi)}`$, whose sign matches $`\operatorname{sgn}(A)`$ identically. Suite 3 verifies all 15 components of $`\mathrm{Ric}(g_5) = \Lambda g_5`$ for arbitrary $`\Lambda`$ and $`\Gamma_0, \alpha`$.

**Step 3 (Non-constant affine $`\Gamma(x) = a_1 x + a_0 > 0`$, exhaustive root classification).**  
Replacing $`x \mapsto \tilde{x} = a_1 x + a_0`$, $`\tilde{Q}(\tilde{x}) = a_1^2 Q(x)`$, $`\tilde{\phi}_1 = \phi_1`$, $`\tilde{\phi}_2 = a_1^{-1}\phi_2`$, $`\tilde{w} = a_1 w`$ sets $`\Gamma(x) = x > 0`$ on $`[x_0, x_1]`$ with $`0 < x_0 < x_1`$. By (1), $`Q''(x) = -2A - 6\Lambda x`$, so $`Q`$ is a cubic polynomial with leading term $`-\Lambda x^3`$ vanishing at $`x_0, x_1`$:

$$
Q(x) = -\Lambda x^3 - A x^2 + c_1 x + c_2 = -\Lambda(x - x_0)(x - x_1)(x - x_2),
$$

where $`A = -\Lambda(x_0 + x_1 + x_2)`$, $`c_1 = -\Lambda(x_0 x_1 + x_0 x_2 + x_1 x_2)`$, and $`c_2 = \Lambda x_0 x_1 x_2`$. Positivity $`Q(x) > 0`$ on $`(x_0, x_1)`$ with $`\Lambda > 0`$ forces the third root to satisfy $`x_2 < x_0`$. From (2)–(3) (verified identically in Suite 4):

$$
P(x) = A x - \frac{c_2}{x} = -\Lambda\frac{(x_0 + x_1 + x_2)x^2 + x_0 x_1 x_2}{x},
$$

$$
P(x_0) = -\Lambda(x_0 + x_1)(x_0 + x_2), \qquad P(x_1) = -\Lambda(x_0 + x_1)(x_1 + x_2),
$$

$$
h^2(x) = -\Lambda + \frac{c_1}{x^2}, \qquad k^2 = -4 c_2(A c_1 - \Lambda c_2) = 4\Lambda^3(-x_0 x_1 x_2)(x_0 + x_1)(x_0 + x_2)(x_1 + x_2).
$$

We exhaustively test every possible value of $`x_2 < x_0`$ (with $`0 < x_0 < x_1`$, $`\Lambda > 0`$):

| Regime of $`x_2 < x_0`$ | Sign of $`P(x_0), P(x_1)`$ | Sign of $`k^2`$ | Verdict |
| :--- | :--- | :--- | :--- |
| $`x_2 > 0`$ | $`P(x_0) < 0, P(x_1) < 0`$ | $`k^2 < 0`$ | Excluded |
| $`x_2 = 0`$ | $`P(x) = -\Lambda(x_0+x_1)x < 0`$ | $`k^2 = 0`$ | Excluded |
| $`-x_0 \le x_2 < 0`$ | $`P(x_0) \le 0, P(x_1) < 0`$ | $`k^2 \ge 0`$ | Excluded |
| $`-x_1 < x_2 < -x_0`$ | $`P(x_0) > 0, P(x_1) < 0`$ | $`k^2 < 0`$ | Excluded |
| $`x_2 = -x_1`$ | $`P(x_0) = \Lambda(x_1^2-x_0^2) > 0,\, P(x_1) = 0`$ | $`k^2 = 0`$ | **Regular (Case B): singly-spinning rotating Nariai Kerr–dS$`_5`$** |
| $`x_2 < -x_1`$ | $`P(x_0) > 0, P(x_1) > 0`$ | $`k^2 > 0`$ | **Regular (Case A): doubly-spinning Kerr–dS$`_5`$** |

In the Case A regime $`x_2 < -x_1`$, the numerator $`-(x_0+x_1+x_2)x^2 - x_0 x_1 x_2`$ of $`P(x)`$ is **linear in $`x^2`$** and strictly positive at both endpoints $`x_0^2`$ and $`x_1^2`$, so $`P(x) > 0`$ holds strictly on the entire closed interval $`[x_0, x_1]`$. Moreover, $`k^2 > 0`$ guarantees $`\Delta w \neq 0`$, so $`e_0, e_1`$ are linearly independent and close smoothly to $`S^3`$ and every lens space $`L(p,q)`$.

In the Case B regime $`x_2 = -x_1`$, we have $`k = 0`$ ($`w \equiv 0`$), $`A = -\Lambda x_0 < 0`$, $`Q(x) = \Lambda(x - x_0)(x_1^2 - x^2)`$, and $`P(x) = \Lambda x_0(x_1^2 - x^2)/x`$. Both $`Q`$ and $`P`$ vanish simply at $`x_1`$, with $`Q(x)/(xP(x)) = (x - x_0)/x_0 > 0`$ remaining strictly positive at $`x_1`$, and the polar periods are strictly positive:

$$
d_0 = \frac{2 x_0}{\sqrt{\Lambda(x_1^2 - x_0^2)}}, \qquad d_1 = \frac{1}{\Lambda\sqrt{x_0(x_1 - x_0)}}.
$$

Hence $`e_0 = d_0\partial_{\phi_2}`$ and $`e_1 = d_1\partial_{\phi_1}`$ are orthogonal and linearly independent, closing smoothly to $`S^3`$ and every $`L(p,q)`$. All 15 components of $`\mathrm{Ric}(g_5) = \Lambda g_5`$ for this family vanish identically (verified symbolically in Suite 4).

**Step 4 (Closed-form global bijection onto degenerate 5D Kerr–dS$`_5`$).**  
In the HHT metric (Hawking, Hunter & Taylor-Robinson 1999) with $`L = \Lambda/4 > 0`$, $`u = r^2`$, horizon function $`f(u) = (u + a^2)(u + b^2)(1 - Lu)/u`$, and $`\rho^2(\theta) = r_0^2 + a^2\cos^2\theta + b^2\sin^2\theta`$ ($`0 \le b^2 \le a^2`$), define the exact inverse map from $`(x_0, x_1, x_2)`$ with $`0 < x_0 < x_1`$ and $`x_2 \le -x_1`$ to $`(r_0^2, a^2, b^2)`$:

$$
r_0^2 = \frac{-4 x_0 x_1}{\Lambda x_2(x_0 + x_1)}, \qquad a^2 = \frac{-4 x_1^2(x_0 + x_2)}{\Lambda x_2^2(x_0 + x_1)}, \qquad b^2 = \frac{-4 x_0^2(x_1 + x_2)}{\Lambda x_2^2(x_0 + x_1)},
$$

with scaling parameter $`\lambda = \frac{-\Lambda x_2^2(x_0 + x_1)}{4(x_0 x_1 + x_0 x_2 + x_1 x_2)} > 0`$. Suite 4 verifies symbolically that:
1. $`r_0^2 + b^2 = x_0/\lambda`$, $`r_0^2 + a^2 = x_1/\lambda`$, and $`r_0^2 - 4/\Lambda = x_2/\lambda`$;
2. $`r_0^2 > 0`$, $`a^2 > 0`$, $`b^2 \ge 0`$, with $`b^2 = 0 \iff x_2 = -x_1`$ (the Case B singly-spinning rotating Nariai limit);
3. the extremality condition $`f'(r_0^2) = 0`$ holds identically;
4. the horizon curvature satisfies the exact identity

   ```math
   \frac{f''(r_0^2)}{A} = \frac{x_0 x_1 + x_0 x_2 + x_1 x_2}{2 x_0 x_1 x_2} > 0,
   ```

   since for $`0 < x_0 < x_1`$ and $`x_2 \le -x_1`$, the numerator satisfies $`x_0 x_1 + x_2(x_0 + x_1) \le -x_1^2 < 0`$ and the denominator is strictly negative. Thus:
   - $`x_2 < -(x_0 + x_1)`$ ($`A > 0`$, $`\mathrm{AdS}_2`$): doubly-spinning extremal Kerr–dS$`_5`$ black hole;
   - $`x_2 = -(x_0 + x_1)`$ ($`A = 0`$, $`\mathbb{R}^{1,1}`$): doubly-spinning ultracold Kerr–dS$`_5`$ horizon;
   - $`-(x_0 + x_1) < x_2 < -x_1`$ ($`A < 0`$, $`\mathrm{dS}_2`$): doubly-spinning rotating Nariai Kerr–dS$`_5`$ horizon;
   - $`x_2 = -x_1`$ ($`A = -\Lambda x_0 < 0`$, $`k = 0`$): singly-spinning rotating Nariai Kerr–dS$`_5`$ horizon;
5. the fixed-$`\Lambda`$ scale isometry (5) maps $`(x_0, x_1, x_2) \mapsto (\mu x_0, \mu x_1, \mu x_2)`$, leaves $`(r_0^2, a^2, b^2)`$ strictly invariant, and sends $`\lambda \mapsto \mu\lambda`$.

Suite 4 also verifies all 15 components of $`\mathrm{Ric}(g_5) = \Lambda g_5`$ explicitly on concrete representatives of every branch: extremal BH ($`\Lambda=1, (x_0,x_1,x_2)=(1,2,-4), A=1, k^2=576`$), ultracold ($`(1,2,-3), A=0, k^2=144`$), rotating Nariai ($`(1,2,-5/2), A=-1/2, k^2=45`$), and unequal-spin Kerr–AdS$`_5`$ ($`\Lambda=-1, (1,2,3), A=6, k^2=1440`$). This completes the proof of Theorem 1. $`\square`$

---

## 3. Theorem 2: Coordinate-Free Local Kerr–(A)dS$`_5`$ Obstruction Invariant

**Theorem 2.** *On every smooth solution of the reduced system (1)–(4), define $`U \equiv \Gamma^2(h^2 + \Lambda)`$, where $`h^2 \equiv \gamma^{ab} h_a h_b = Q(\Gamma')^2/\Gamma^3 + P/\Gamma^2`$. Then:*
1. $`\displaystyle \frac{dU}{dx} = \frac{1}{Q}\frac{d}{dx}\bigl(Q^2 \Gamma''\bigr)`$.
2. *Wherever $`h^2 + \Lambda > 0`$, the coordinate-free intrinsic scalar*

   ```math
   \mathcal{J} \;\equiv\; \operatorname{div}_\gamma\!\left(h - \frac{d(h^2)}{2(h^2+\Lambda)}\right) \;=\; -\frac{1}{2}\,\Delta_\gamma\log\!\bigl[\Gamma^2(h^2+\Lambda)\bigr]
   ```

   *depends exclusively on the intrinsic Riemannian horizon data $`(\gamma, h)`$ and $`\Lambda`$, and vanishes **identically** on every affine-$`\Gamma`$ solution — hence on the entire 5D Kerr–(A)dS$`_5`$ family (equal-spin and unequal-spin, arbitrary $`\Lambda`$).*

### Proof

Both identities are verified identically in Suite 4 of `verify_all.py`. Directly, using (1)–(2):

$$
U = \Gamma^2(h^2 + \Lambda) = \frac{Q(\Gamma')^2}{\Gamma} + P + \Lambda\Gamma^2 = Q\Gamma'' + Q'\Gamma' + 2A\Gamma + 3\Lambda\Gamma^2.
$$

Differentiating and substituting $`Q'' = -2A - 6\Lambda\Gamma`$ cancels all $`A`$- and $`\Lambda`$-terms identically:

$$
\frac{dU}{dx} = Q\Gamma''' + 2Q'\Gamma'' + (Q'' + 2A + 6\Lambda\Gamma)\Gamma' = Q\Gamma''' + 2Q'\Gamma'' = \frac{1}{Q}\frac{d}{dx}\bigl(Q^2\Gamma''\bigr).
$$

Next, using $`\det\gamma = 1`$, $`\gamma^{xx} = Q/\Gamma`$, and $`\operatorname{div}_\gamma(\Gamma\beta) = 0`$ (so $`\operatorname{div}_\gamma(\beta) = \beta^x \cdot 0 = 0`$ since $`\beta^x = 0`$), we compute

$$
h_x - \frac{\partial_x(h^2)}{2(h^2+\Lambda)} = -\frac{\Gamma'}{\Gamma} - \frac{\partial_x(h^2)}{2(h^2+\Lambda)} = -\frac{1}{2}\frac{\partial_x\bigl[\Gamma^2(h^2+\Lambda)\bigr]}{\Gamma^2(h^2+\Lambda)} = -\frac{1}{2}\,\partial_x\log U,
$$

and taking $`\operatorname{div}_\gamma`$ gives

$$
\mathcal{J} = \frac{d}{dx}\!\left[\frac{Q}{\Gamma}\left(-\frac{1}{2}\frac{U'}{U}\right)\right] = -\frac{1}{2}\,\Delta_\gamma\log U.
$$

Whenever $`\Gamma'' \equiv 0`$, $`U`$ is constant ($`\frac{dU}{dx} = 0`$), so $`\mathcal{J} \equiv 0`$ identically everywhere. Because $`\mathcal{J}`$ is built purely from $`(\gamma, h, \Lambda)`$ via covariant divergence and metric contractions, any two locally isometric near-horizon geometries must have identical value sets of $`\mathcal{J}`$; in particular, $`\mathcal{J} \not\equiv 0`$ is an unconditional coordinate-free proof that a solution is **not locally isometric** to any member of the 5D Kerr–(A)dS$`_5`$ family. $`\square`$

---

## 4. Theorem 3: Refutation of Uniqueness and Affine-$`\Gamma`$ Rigidity for $`\Lambda < 0`$

**Theorem 3.** *Let $`\Lambda < 0`$. There exist **countably infinitely many** distinct real-analytic one-parameter families of smooth compact nonstatic $`U(1)^2`$-invariant vacuum near-horizon geometries ($`\mathrm{Ric}(g) = \Lambda g`$) on $`H \cong S^3`$ (and on every lens space $`H \cong L(p,q)`$ with $`\gcd(p,q)=1`$) that bifurcate off the equal-spin extremal Kerr–AdS$`_5`$ family at the thresholds*

$$
C_n^2 = \left(3 + \frac{10}{n(n+5)}\right)|\Lambda|\Gamma_0 \qquad (n = 1, 2, 3, \dots)
$$

*and are **not locally isometric** to any 5D Kerr–AdS$`_5`$ near-horizon geometry (nor to any affine-$`\Gamma`$ solution). In particular, the answer to PC-003461 is **NO** for $`\Lambda < 0`$, refuting the conjecture in Lucietti (2018).*

### Proof

By constant rescaling of $`\Lambda < 0`$ and the exact scale isometry (5), set without loss of generality $`\Lambda = -1`$ and fix the background normalization $`\Gamma_0 = 1`$, writing $`C^2 \equiv A`$.

**Step 1 (Linearization around equal-spin extremal Kerr–AdS$`_5`$ and $`S^6`$ zonal Laplacian).**  
The equal-spin extremal Kerr–AdS$`_5`$ near-horizon family has $`\Gamma_0(x) \equiv 1`$, $`Q_0(x) = \alpha(1 - x^2)`$ with $`\alpha \equiv C^2 - 3 > 0`$, $`P_0(x) = 2(C^2 - 1) = 2(\alpha + 2) > 0`$, $`U_0 = P_0 - 1 = 2\alpha + 3 > 0`$, and $`k_0^2 = 8 P_0^2(C^2 - 2) = 8 P_0^2(\alpha + 1) > 0`$. Setting $`g^2 = |\Lambda|/4 = 1/4`$ in the HHT Kerr–AdS$`_5`$ parameterization, the equal-spin extremal horizon satisfies

$$
s_1 \equiv \frac{10 + \lambda_n}{20 + 3\lambda_n} \in \left(\frac{1}{3}, \frac{1}{2}\right), \qquad g^2 r_+^2 = \frac{1 - 2s_1}{2s_1} \in \left(0, \frac{1}{2}\right), \qquad g^2 a^2 = g^2 r_+^2\frac{1-s_1}{s_1} \in (0, 1),
$$

so every bifurcation threshold lies strictly inside the regular subluminal Kerr–AdS$`_5`$ parameter space, accumulating at $`C^2 \to 3^+`$ ($`g^2 a^2 \to 1^-`$) as $`n \to \infty`$.

Introduce the gauge-fixed variable $`y(x) \equiv \Gamma''(x)`$ via

$$
\Gamma(x) = 1 + (\mathcal{G}_2 y)(x), \qquad (\mathcal{G}_2 y)(x) \equiv \int_0^x (x - t)\,y(t)\,dt,
$$

and solve (1) with Dirichlet boundary conditions $`Q(\pm 1) = 0`$ uniquely using the Dirichlet Green's operator $`\mathcal{G}_D`$ of $`-d^2/dx^2`$ on $`[-1, 1]`$:

$$
(\mathcal{G}_D f)(x) \equiv \frac{1-x}{2}\int_{-1}^x (1+t)f(t)\,dt + \frac{1+x}{2}\int_x^1 (1-t)f(t)\,dt,
$$

$$
Q(x) = \alpha(1 - x^2) - 6\,\bigl(\mathcal{G}_D(\mathcal{G}_2 y)\bigr)(x) \equiv (1 - x^2)\bigl[\alpha - 6\tilde{q}(x)\bigr],
$$

where $`\tilde{q}(x) \equiv \bigl(\mathcal{G}_D(\mathcal{G}_2 y)\bigr)(x)/(1 - x^2)`$. Indeed $`Q''=-2\alpha+6(\Gamma-1)=-2A+6\Gamma`$. Dividing the master ODE (4) by $`Q^2`$ (with $`\Lambda = -1`$) gives the exact nonlinear operator equation

$$
F(\alpha, y) \;\equiv\; Q y'' + \left(3 Q' - \frac{Q\Gamma'}{\Gamma}\right)y' + 10\Gamma y = 0. \tag{6}
$$

Identify $`x = \cos\theta \in [-1, 1]`$ with the polar coordinate on the compact smooth unit 6-sphere $`S^6`$, whose Laplace–Beltrami operator acting on $`SO(6)`$-invariant (zonal) functions $`f(\cos\theta)`$ is

$$
\Delta_{S^6} f = \frac{1}{\sin^5\theta}\frac{d}{d\theta}\!\left(\sin^5\theta\,\frac{df}{d\theta}\right) = \frac{1}{(1-x^2)^2}\frac{d}{dx}\!\left[(1-x^2)^3\frac{df}{dx}\right] = (1-x^2)f''(x) - 6x f'(x).
$$

(Suite 5 verifies this identity on $`x^k`$ for $`k = 0, \dots, 6`$.) Using $`Q(x) = (1-x^2)(\alpha - 6\tilde{q})`$ and $`Q'(x) = -2x(\alpha - 6\tilde{q}) - 6(1-x^2)\tilde{q}'`$, equation (6) rewrites globally on $`S^6`$ with **zero coordinate singularities** as

$$
F(\alpha, y) = (\alpha - 6\tilde{q})\!\left[\Delta_{S^6} y - \langle\nabla_{S^6}\log\Gamma, \nabla_{S^6} y\rangle_{S^6}\right] - 18\,\langle\nabla_{S^6}\tilde{q}, \nabla_{S^6} y\rangle_{S^6} + 10\Gamma y = 0. \tag{7}
$$

**Step 2 (Crandall–Rabinowitz bifurcation on $`C^{2,\alpha}_{\mathrm{zonal}}(S^6) \to C^{0,\alpha}_{\mathrm{zonal}}(S^6)`$).**  
Fix any Hölder exponent $`\beta \in (0, 1)`$, and let $`X = C^{2,\beta}_{\mathrm{zonal}}(S^6)`$ and $`Y = C^{0,\beta}_{\mathrm{zonal}}(S^6)`$ be the Banach spaces of $`SO(6)`$-invariant Hölder functions on $`S^6`$. We need estimates in spherical charts. For an integer $`m\ge0`$ write $`Z_m=C^{m,\beta}_{\rm zonal}(S^6)`$. The primitive $`If(x)=\int_0^x f(t)\,dt`$ maps $`Z_m`$ boundedly to $`Z_{m+1}`$. Its sup norm is controlled by that of $`f`$ and $`d(If)=f\,dx`$ as a one-form on the sphere, including at a pole by the ordinary chain rule for a continuous integrand. This gains one spherical derivative per primitive. Thus $`\Gamma-1=I^2y\in Z_{m+2}`$ and $`u=\mathcal G_D I^2 y`$ is $`-I^4y`$ plus an affine function fixed by the endpoints. In particular $`u\in Z_{m+4}`$, with the two coefficients bounded by the sup norm of $`y`$.

Near either pole use the smooth chart $`z`$ given by the first six Euclidean coordinates, $`x=\pm\sqrt{1-|z|^2}`$. Since $`u(0)=0`$ in this chart and its first derivatives vanish there by rotational invariance, division by $`|z|^2`$ is bounded into $`C^{m+2,\beta}`$ for these radial functions. Indeed writing $`U(z)=u(x(z))`$, the radial Laplacian gives

$$
\frac{U(z)}{|z|^2}=\int_0^1 t\,dt\int_0^1 s^5(\Delta_{\mathbb R^6}U)(stz)\,ds.
$$

This follows by integrating $`(r^5 U_r)'=r^5\Delta U`$ twice, and dilations on the chart ball have bounded Hölder norms uniformly down to zero. Away from the poles division is smooth. Consequently $`\tilde q=u/(1-x^2)\in Z_{m+2}`$ boundedly. No sixth derivative with respect to $`x`$ is invoked.

For $`m=2`$, shrink the neighborhood around $`(\alpha_n,0)`$ so that both $`\Gamma`$ and $`\alpha-6\tilde q`$ are bounded below by positive constants. Equation (7) uses bounded linear operators, products in Hölder spaces and inversion on this open positive set (locally a convergent geometric series). Hence for each integer $`n \ge 1`$, the map $`F : (\alpha_n - \delta, \alpha_n + \delta) \times B_\delta(0) \subset \mathbb{R} \times X \to Y`$ is **real-analytic**, with trivial branch $`F(\alpha, 0) \equiv 0`$. Its Fréchet derivative at $`(\alpha, 0)`$ is

$$
L(\alpha) \equiv D_y F(\alpha, 0) = \alpha\,\Delta_{S^6} + 10 : X \to Y.
$$

The $`SO(6)`$-invariant spectrum of $`-\Delta_{S^6}`$ on $`S^6`$ is **purely discrete and simple**, consisting of the eigenvalues $`\lambda_n = n(n+5)`$ ($`n = 0, 1, 2, \dots`$) with unique (up to scaling) eigenfunctions given by the Jacobi polynomials $`\phi_n(x) = P_n^{(2,2)}(x)`$, which satisfy

$$
-\frac{d}{dx}\!\left[(1-x^2)^3\frac{d}{dx}P_n^{(2,2)}(x)\right] = n(n+5)(1-x^2)^2 P_n^{(2,2)}(x).
$$

(Suite 5 verifies this for $`n = 0, \dots, 8`$.) At the critical parameter $`\alpha_n \equiv 10/\lambda_n = \frac{10}{n(n+5)}`$ ($`n \ge 1`$):
1. **Simple kernel:** $`\ker L(\alpha_n) = \operatorname{span}_{\mathbb{R}}\{\phi_n\}`$, so $`\dim\ker L(\alpha_n) = 1`$.
2. **Fredholm index 0 / codimension-1 range:** Since $`\alpha_n\Delta_{S^6} + 10`$ is a uniformly elliptic self-adjoint operator on compact $`S^6`$, $`\operatorname{Ran} L(\alpha_n) = \bigl\{f \in Y : \langle f, \phi_n\rangle_{L^2(S^6)} = 0\bigr\}`$, which is closed with $`\operatorname{codim}\operatorname{Ran} L(\alpha_n) = 1`$.
3. **Unconditional transversality:**

   ```math
   D_\alpha D_y F(\alpha_n, 0)[\phi_n] = \Delta_{S^6}\phi_n = -\lambda_n\phi_n,
   ```

   ```math
   \bigl\langle \phi_n,\, D_\alpha D_y F(\alpha_n, 0)[\phi_n]\bigr\rangle_{L^2(S^6)} = -\lambda_n\|\phi_n\|_{L^2(S^6)}^2 < 0,
   ```

   so $`D_\alpha D_y F(\alpha_n, 0)[\phi_n] \notin \operatorname{Ran} L(\alpha_n)`$ for **every integer $`n \ge 1`$**. (Verified symbolically in Suite 5 for $`n = 1, \dots, 8`$.)

By the **Crandall–Rabinowitz (1971)** theorem on bifurcation from simple eigenvalues (Theorem 1.7; analytic version via the implicit function theorem), for every integer $`n \ge 1`$ there exists $`\varepsilon_0 > 0`$ and a real-analytic curve

$$
(-\varepsilon_0, \varepsilon_0) \ni \varepsilon \;\longmapsto\; \bigl(\alpha^{(n)}(\varepsilon),\, y^{(n)}(\varepsilon)\bigr) \in \mathbb{R} \times X
$$

with $`\alpha^{(n)}(0) = \alpha_n`$, $`y^{(n)}(\varepsilon) = \varepsilon\,\phi_n + O(\varepsilon^2)`$, and $`F\bigl(\alpha^{(n)}(\varepsilon), y^{(n)}(\varepsilon)\bigr) \equiv 0`$. For $`y\in Z_m`$, $`m\ge2`$, divide (7) by its strictly positive leading coefficient. The right side for $`\Delta y`$ lies in $`C^{m-1,\beta}`$ by the estimates just proved. Compact interior Schauder regularity in sphere charts therefore gives $`y\in Z_{m+1}`$ and iteration gives smoothness. In either pole chart the restriction to a diameter is smooth and even, hence smooth in $`r^2=1-x^2`$ up to zero. Indeed each application of $`(2r)^{-1}\partial_r`$ preserves smooth even germs by integrating the next derivative along the radius. Since $`d(1-x^2)/dx`$ is nonzero at the poles this gives smoothness as a function of $`x`$ up to both endpoints.

**Step 3 (Global smoothness on $`S^3`$ and all $`L(p,q)`$ quotients).**  
At $`\varepsilon = 0`$, the background satisfies $`\Gamma_0 \equiv 1 > 0`$, $`P_0 = 2(\alpha_n + 2) > 4 > 0`$, $`Q_0/(1-x^2) = \alpha_n > 0`$, $`k_0^2 = 8 P_0^2(\alpha_n + 1) > 0`$, and $`U_0 = P_0 - 1 = 2\alpha_n + 3 > 3 > 0`$. By uniform continuity on the compact interval $`[-1, 1]`$, for all sufficiently small $`|\varepsilon| < \varepsilon_1 \le \varepsilon_0`$, the perturbed solution strictly preserves:
- $`\Gamma > 0`$, $`P > 0`$, and $`Q/(1-x^2) > 0`$ on $`[-1, 1]`$ (in particular $`Q'(\pm 1) \neq 0`$ with $`Q'(-1) > 0 > Q'(1)`$);
- $`h^2 + \Lambda = U/\Gamma^2 > 0`$ everywhere on $`[-1, 1]`$;
- $`k^2 > 0`$, so $`w'(x) = k/(\Gamma P^2)`$ is strictly nonvanishing and smooth on $`[-1, 1]`$, hence $`\Delta w = w(1) - w(-1) \neq 0`$.

Therefore Case A of Section 1.4 applies unconditionally: the two shrinking Killing vectors $`e_0, e_1`$ are linearly independent and close smoothly to a compact 3-manifold $`H \cong S^3`$, as well as to every smooth lens space $`H \cong L(p,q)`$ ($`\gcd(p,q)=1`$). Reconstructing $`g_5`$ from (1)–(4) yields a smooth 5D vacuum near-horizon geometry with $`\mathrm{Ric}(g_5) = \Lambda g_5`$ everywhere (verified symbolically across all 15 components in Suite 3).

**Step 4 (Unconditional local non-isometry to Kerr–AdS$`_5`$ for all $`n \ge 1`$).**  
Applying Theorem 2 to the $`n`$-th bifurcating branch, since $`U_0^{(n)} = 2\alpha_n + 3`$ is constant and $`Q_0(x)^2\Gamma_1''(x) = \varepsilon\alpha_n^2(1-x^2)^2 P_n^{(2,2)}(x)`$, we obtain

$$
\frac{dU}{dx} = \frac{1}{Q_0}\frac{d}{dx}\bigl(Q_0^2\Gamma_1''\bigr) + O(\varepsilon^2) = \frac{\varepsilon\alpha_n^2}{1-x^2}\frac{d}{dx}\!\left[(1-x^2)^2 P_n^{(2,2)}(x)\right] + O(\varepsilon^2),
$$

so the intrinsic Kerr–(A)dS$`_5`$ obstruction invariant is

$$
\mathcal{J}(x) = \varepsilon\,\mathcal{J}_1^{(n)}(x) + O(\varepsilon^2), \qquad \mathcal{J}_1^{(n)}(x) = -\frac{\alpha_n^2}{2 U_0^{(n)}}\frac{d^2}{dx^2}\!\left[(1-x^2)^2 P_n^{(2,2)}(x)\right].
$$

For every integer $`n \ge 1`$, $`(1 - x^2)^2 P_n^{(2,2)}(x)`$ is a nonzero polynomial of degree $`n + 4 \ge 5`$, so its second derivative $`\frac{d^2}{dx^2}\bigl[(1-x^2)^2 P_n^{(2,2)}(x)\bigr]`$ is a **nonzero polynomial of degree $`n + 2 \ge 3`$**! (Verified symbolically in Suite 5 for $`n = 1, \dots, 8`$.) Hence for all sufficiently small $`\varepsilon \neq 0`$, $`\mathcal{J} \not\equiv 0`$ on $`H`$, proving by Theorem 2 that no solution on any bifurcating branch is locally isometric to 5D Kerr–AdS$`_5`$ (or to any affine-$`\Gamma`$ solution). Furthermore, distinct $`n`$ yield distinct values of the branch-limit invariant $`\alpha_n`$ (and distinct numbers of zeros of $`\mathcal{J}_1^{(n)}`$), giving countably infinitely many distinct families. This completes the proof of Theorem 3. $`\square`$

---

## 5. Exact Perturbative Data and High-Precision Finite-Amplitude Verification

All numbers below are reproduced verbatim from [verification_output.txt](verification_output.txt) (generated by `verify_all.py` with `-W error -B`, exit code `0`, all 8 suites passing).

### 5.1 Bifurcation Thresholds on Equal-Spin Extremal Kerr–AdS$`_5`$ ($`\Lambda = -1, \Gamma_0 = 1`$)

| Mode $`n`$ | $`\lambda_n = n(n+5)`$ | $`s_1`$ | $`g^2 r_+^2`$ | $`g^2 a^2`$ | $`C_n^2`$ | $`P_0`$ | $`U_0`$ | $`\deg(\mathcal{J}_1^{(n)})`$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 6 | $`8/19`$ | $`3/16`$ | $`33/128`$ | $`14/3`$ | $`22/3`$ | $`19/3`$ | 3 |
| 2 | 14 | $`12/31`$ | $`7/24`$ | $`133/288`$ | $`26/7`$ | $`38/7`$ | $`31/7`$ | 4 |
| 3 | 24 | $`17/46`$ | $`6/17`$ | $`174/289`$ | $`41/12`$ | $`29/6`$ | $`23/6`$ | 5 |
| 4 | 36 | $`23/64`$ | $`9/23`$ | $`369/529`$ | $`59/18`$ | $`41/9`$ | $`32/9`$ | 6 |
| 5 | 50 | $`6/17`$ | $`5/12`$ | $`55/72`$ | $`16/5`$ | $`22/5`$ | $`17/5`$ | 7 |

### 5.2 Exact Rational Perturbative Expansions (Suite 6)

- **$`n = 1`$ (supercritical pitchfork, odd mode $`\phi_1(x) = x`$):**

  ```math
  C^2(\varepsilon) = \frac{14}{3} + \frac{4417}{4633200}\,\varepsilon^2 + O(\varepsilon^3) \qquad (\text{coeff} = 0.00095334),
  ```

  ```math
  k^2(\varepsilon) = \frac{7744}{27} - \frac{127762}{26325}\,\varepsilon^2 + O(\varepsilon^3) \qquad \left(\frac{dk^2}{dx} = 0\right),
  ```

  ```math
  \mathcal{J}(x) = -\frac{50}{57}\,\varepsilon\,x(5x^2 - 3) + O(\varepsilon^2).
  ```

- **$`n = 2`$ (transcritical, even mode $`\phi_2(x) \propto 7x^2 - 1`$):**

  ```math
  C^2(\varepsilon) = \frac{26}{7} - \frac{415}{12012}\,\varepsilon + O(\varepsilon^2) \qquad (\text{coeff} = -0.03454878),
  ```

  ```math
  \mathcal{J}(x) = -\frac{25}{434}\,\varepsilon\,(35x^4 - 30x^2 + 3) + O(\varepsilon^2).
  ```

### 5.3 High-Precision Chebyshev Spectral Continuation ($`M = 48`$ and $`M = 64`$, Suite 7)

The branch is parameterized by the mesh-independent endpoint amplitude $`y(1) = \mathrm{amp}`$. At every point, we evaluate all 15 components of the full 5D Ricci residual $`\max_{\mu,\nu}|R_{\mu\nu} - \Lambda g_{\mu\nu}|`$ directly on the metric $`g_5`$ at four interior sample points $`x \in \{-0.6, -0.1, 0.35, 0.75\}`$ and $`r = 0.7`$:

| Mode | `amp` | $`C^2`$ | $`\Gamma`$ range | $`P_{\min}`$ | $`k^2`$ (rel. var.) | 5D Ric err | $`\Delta w`$ | $`\max\vert \mathcal{J}\vert`$ | Cheb tail |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $`n=1`$ | $`+0.10`$ | 4.6666760 | [0.9836, 1.0166] | 7.2562 | 286.76727 ($`3.3\times 10^{-13}`$) | $`5.8\times 10^{-13}`$ | 0.6299 | 0.1738 | $`1.1\times 10^{-20}`$ |
| $`n=1`$ | $`+0.50`$ | 4.6668822 | [0.9223, 1.0808] | 6.9611 | 285.71834 ($`5.1\times 10^{-13}`$) | $`5.4\times 10^{-13}`$ | 0.6309 | 0.8424 | $`7.4\times 10^{-20}`$ |
| $`n=1`$ | $`+1.00`$ | 4.6674500 | [0.8543, 1.1568] | 6.6196 | 282.83534 ($`3.8\times 10^{-13}`$) | $`1.1\times 10^{-12}`$ | 0.6339 | 1.6365 | $`7.6\times 10^{-20}`$ |
| $`n=1`$ | $`+2.00`$ | 4.6692878 | [0.7414, 1.2960] | 6.0153 | 273.56408 ($`2.3\times 10^{-13}`$) | $`8.2\times 10^{-13}`$ | 0.6436 | 3.1659 | $`4.1\times 10^{-19}`$ |
| $`n=1`$ | $`+3.00`$ | 4.6716741 | [0.6514, 1.4206] | 5.4980 | 261.66316 ($`4.9\times 10^{-13}`$) | $`9.9\times 10^{-13}`$ | 0.6569 | 4.8859 | $`1.1\times 10^{-19}`$ |
| $`n=2`$ | $`+0.05`$ | 3.7125565 | [0.9991, 1.0007] | 5.4116 | 100.76112 ($`1.9\times 10^{-13}`$) | $`2.4\times 10^{-13}`$ | 0.6828 | 0.0231 | $`1.3\times 10^{-20}`$ |
| $`n=2`$ | $`+0.20`$ | 3.7073476 | [0.9964, 1.0028] | 5.3608 | 99.92838 ($`3.1\times 10^{-13}`$) | $`2.2\times 10^{-13}`$ | 0.6845 | 0.0930 | $`8.5\times 10^{-20}`$ |
| $`n=2`$ | $`+0.50`$ | 3.6968300 | [0.9910, 1.0068] | 5.2593 | 98.25190 ($`1.3\times 10^{-13}`$) | $`1.9\times 10^{-13}`$ | 0.6882 | 0.2356 | $`2.1\times 10^{-19}`$ |
| $`n=2`$ | $`+1.00`$ | 3.6789849 | [0.9818, 1.0133] | 5.0903 | 95.42405 ($`1.8\times 10^{-13}`$) | $`2.5\times 10^{-13}`$ | 0.6946 | 0.4826 | $`1.6\times 10^{-19}`$ |
| $`n=2`$ | $`+1.50`$ | 3.6607051 | [0.9723, 1.0195] | 4.9213 | 92.55169 ($`2.0\times 10^{-13}`$) | $`1.4\times 10^{-13}`$ | 0.7014 | 0.7432 | $`8.7\times 10^{-19}`$ |
| $`n=2`$ | $`-0.05`$ | 3.7160114 | [0.9993, 1.0009] | 5.4283 | 101.31428 ($`1.8\times 10^{-13}`$) | $`1.5\times 10^{-13}`$ | 0.6816 | 0.0230 | $`6.2\times 10^{-21}`$ |
| $`n=2`$ | $`-0.20`$ | 3.7211678 | [0.9972, 1.0036] | 5.4273 | 102.14106 ($`1.9\times 10^{-13}`$) | $`4.9\times 10^{-13}`$ | 0.6799 | 0.0914 | $`1.0\times 10^{-19}`$ |
| $`n=2`$ | $`-0.50`$ | 3.7313909 | [0.9929, 1.0088] | 5.4251 | 103.78412 ($`3.1\times 10^{-13}`$) | $`3.1\times 10^{-13}`$ | 0.6766 | 0.2258 | $`3.8\times 10^{-19}`$ |
| $`n=2`$ | $`-1.00`$ | 3.7481792 | [0.9856, 1.0175] | 5.4204 | 106.49215 ($`3.2\times 10^{-13}`$) | $`4.5\times 10^{-13}`$ | 0.6714 | 0.4434 | $`1.2\times 10^{-18}`$ |

Mesh-refinement comparison between $`M = 48`$ and $`M = 64`$:
- $`n = 1`$, `amp = +3.00`: max relative difference $`= 1.18\times 10^{-12}`$ ($`C^2`$: $`0.0\times 10^0`$, $`k^2`$: $`5.4\times 10^{-15}`$, $`\Delta w`$: $`1.6\times 10^{-15}`$, $`\max|\mathcal{J}|`$: $`1.2\times 10^{-12}`$).
- $`n = 2`$, `amp = +1.50`: max relative difference $`= 2.27\times 10^{-13}`$ ($`C^2`$: $`0.0\times 10^0`$, $`k^2`$: $`3.1\times 10^{-16}`$, $`\Delta w`$: $`3.3\times 10^{-16}`$, $`\max|\mathcal{J}|`$: $`2.3\times 10^{-13}`$).

### 5.4 Unequal-Spin Extension of the $`n = 1`$ Bifurcation Curve (Suite 8)

Linearizing around the unequal-spin extremal Kerr–AdS$`_5`$ background $`\Gamma_0(x) = 1 + a_1 x`$, $`Q_0(x) = (1 - x^2)\bigl((C^2 - 3) - a_1 x\bigr)`$ shows the $`n = 1`$ bifurcation point continues smoothly across unequal spins:

| $`a_1`$ | $`C_{\mathrm{crit}}^2`$ | $`P_{0,\min}`$ | $`(w' P)^2_{\min}`$ | $`k^2`$ (rel. var.) |
| :---: | :---: | :---: | :---: | :---: |
| 0.0 | 4.666667 | 7.3333 | 5.3333 | 286.8148 ($`2.0\times 10^{-13}`$) |
| 0.2 | 4.672888 | 6.9458 | 3.1958 | 276.1009 ($`2.0\times 10^{-13}`$) |
| 0.4 | 4.691549 | 6.5137 | 1.8560 | 243.5900 ($`1.4\times 10^{-13}`$) |
| 0.6 | 4.722632 | 5.7377 | 0.9834 | 188.1602 ($`3.0\times 10^{-13}`$) |
| 0.8 | 4.766111 | 4.3628 | 0.3993 | 107.8936 ($`1.4\times 10^{-9}`$) |

---

## 6. References

1. J. Lucietti, *On the nonexistence of extreme anti-de Sitter black rings*, Class. Quantum Grav. **35** (2018) 21LT01, [arXiv:1808.02727v2](https://arxiv.org/abs/1808.02727v2).
2. H. K. Kunduri and J. Lucietti, *Classification of near-horizon geometries of extremal black holes*, Living Rev. Relativity **16** (2013) 8, [arXiv:1306.2517v2](https://arxiv.org/abs/1306.2517v2).
3. H. K. Kunduri and J. Lucietti, *A classification of near-horizon geometries of extremal vacuum black holes*, J. Math. Phys. **50** (2009) 082502, [arXiv:0806.2051v3](https://arxiv.org/abs/0806.2051v3).
4. S. W. Hawking, C. J. Hunter, and M. M. Taylor-Robinson, *Rotation and the AdS/CFT correspondence*, Phys. Rev. D **59** (1999) 064005, [hep-th/9811056v2](https://arxiv.org/abs/hep-th/9811056v2).
5. P. Figueras and S. Tunyasuvunakool, *Black rings in global anti-de Sitter space*, JHEP **1503** (2015) 149, [arXiv:1412.5680v1](https://arxiv.org/abs/1412.5680v1).
6. M. G. Crandall and P. H. Rabinowitz, *Bifurcation from simple eigenvalues*, J. Funct. Anal. **8** (1971) 321–340, [DOI:10.1016/0022-1236(71)90015-2](https://doi.org/10.1016/0022-1236(71)90015-2).
