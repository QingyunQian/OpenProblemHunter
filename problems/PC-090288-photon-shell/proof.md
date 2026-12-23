# PC-90288: Self-Gravitating Photon Shells Approaching the Schwarzschild Photon Sphere and Two-Thirds Compactness

**Problem:** Physics Commons `PC-90288` ([OpenRSI-Foundation/physics-commons#2741](https://github.com/OpenRSI-Foundation/physics-commons/issues/2741))  
**Answer:** **Yes.**  
**Contributors:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou)), Huai-Ming Yu (Independent researcher)

---

## 1. Exact Problem Statement Alignment and Main Theorems

We work in four spacetime dimensions with $G = c = 1$, zero cosmological constant, and uncharged massless collisionless particles (photons) obeying the static, spherically symmetric massless Einstein–Vlasov system outside a central Schwarzschild black hole of fixed mass $`M_0 > 0`$. Following proposal `#2741` verbatim, for any static spherically symmetric solution with radial energy density $`\rho_n(r) \ge 0`$ supported on a compact shell $`[R_{0,n}, R_{1,n}]`$ ($`2M_0 < R_{0,n} < R_{1,n} < \infty`$), define the Hawking mass and shell-region compactness supremum by

$$
m_n(r) := M_0 + 4\pi \int_{2M_0}^{r} s^2 \rho_n(s)\, ds, \qquad \Gamma_{\mathrm{shell},n} := \sup_{r \ge R_{0,n}} \frac{2 m_n(r)}{r}. \tag{1.1}
$$

Notice that taking the supremum over $`r \ge R_{0,n}`$ matches proposal `#2741` verbatim and deliberately excludes the inner Schwarzschild vacuum region $`2M_0 < r < R_{0,n}`$ (where $`2M_0/r \to 1`$ at the event horizon; cf. Andréasson [2021, Eq. (2.10) and Remark 2.1]). Each member must have:
1. an open vacuum gap $`(2M_0, R_{0,n})`$ between the horizon and the inner shell radius with $`R_{0,n} > 3M_0`$,
2. a single nonempty matter shell $`(R_{0,n}, R_{1,n})`$ of finite outer radius $`R_{1,n} < \infty`$,
3. a globally regular exterior metric on $`(2M_0, \infty)`$ with continuous, finite kinetic moments $`\rho_n, p_n, p_{T,n}`$ solving the full coupled massless Einstein–Vlasov equations (with zero artificial reflecting walls and genuine gravitational backreaction on occupied bound null characteristics),
4. an asymptotically flat Schwarzschild vacuum exterior on $`[R_{1,n}, \infty)`$ with $`2 m_n(R_{1,n}) / R_{1,n} < 1`$, and
5. simultaneous approach to the Schwarzschild photon sphere and two-thirds compactness:

   ```math
   R_{0,n} > 3M_0, \qquad \frac{R_{0,n}}{M_0} \longrightarrow 3^+, \qquad \Gamma_{\mathrm{shell},n} \longrightarrow \frac{2}{3}. \tag{1.2}
   ```

We establish **two complementary complete theorems** proving an affirmative answer—one for $C^\infty$ smooth shells at every fixed inner radius $`a > 3M_0`$ (hardening and completing earlier submission `#2829` with full self-contained proofs of stress conservation, the angular Einstein equation, double-photon-sphere barrier confinement, and verbatim `#2741` alignment), and a stronger **constructive quantitative open-wedge theorem** for Andréasson's standard polytropic ansatz $`\Phi(E, L) \propto (E_0 - E)_+^k (L - L_0)_+^l`$ ($`k = l = 2`$) that eliminates any non-constructive diagonal choice and certifies explicit finite-thickness shells in outward-rounded interval arithmetic (`mpmath.iv`).

### Theorem 1 ($`C^\infty`$ Self-Gravitating Photon Shells for Every $`a > 3M_0`$)
Fix $`M_0 > 0`$. For **every** inner radius $`a > 3M_0`$, there exists $`\epsilon_*(a) > 0`$ such that for all $`\epsilon \in (0, \epsilon_*(a))`$ there is a globally $C^\infty$, static, spherically symmetric, asymptotically flat solution of the coupled massless Einstein–Vlasov system outside the Schwarzschild black hole of mass $`M_0`$ having:
- inner vacuum gap $`(2M_0, a)`$ ($`R_0 = a > 3M_0`$),
- a single nonempty matter annulus $`(a, R_\epsilon)`$ with $`R_\epsilon \downarrow a^+`$ as $\epsilon \downarrow 0$,
- an exact asymptotically flat Schwarzschild vacuum exterior on $`[R_\epsilon, \infty)`$ of ADM mass $`M_\epsilon = m_\epsilon(R_\epsilon)`$ satisfying $`\frac{2M_\epsilon}{R_\epsilon} > \frac{2}{3}`$ (hence $`R_\epsilon < 3M_\epsilon`$),
- global self-confinement of all occupied null geodesics strictly inside $`(a, R_\epsilon)`$ by the two open forbidden vacuum barriers $`(3M_0, a)`$ and $`(R_\epsilon, r_{\mathrm{out},\epsilon})`$ ($`r_{\mathrm{out},\epsilon} > 3M_\epsilon`$), and
- exact thin-shell compactness limit

  ```math
  \Gamma_{\mathrm{shell}}(a, \epsilon) = \sup_{r \ge a} \frac{2m_\epsilon(r)}{r} \;\xrightarrow{\;\epsilon \downarrow 0\;}\; \Gamma_*(a) := 1 - \frac{1}{9(1 - 2M_0/a)} = \frac{2}{3} + \frac{2(a - 3M_0)}{9(a - 2M_0)}. \tag{1.3}
  ```

The universal curve $`\Gamma_*(a)`$ is strictly increasing on $`(3M_0, \infty)`$ with $`\lim_{a \downarrow 3M_0} \Gamma_*(a) = \frac{2}{3}^+`$ and $`\lim_{a \to \infty} \Gamma_*(a) = \frac{8}{9}^-`$ (unifying the near-photon-sphere $2/3$ limit with Andréasson's distant-shell $8/9$ limit). Moreover, for every fixed $`a > 3M_0`$ and sufficiently small $`\epsilon > 0`$, $`\Gamma_{\mathrm{shell}}(a, \epsilon)`$ is attained at a strictly interior radius $`r_{\max} \in (a, R_\epsilon)`$. Choosing any sequence $`a_n \downarrow 3M_0^+`$ with $`\epsilon_n \in (0, \epsilon_*(a_n))`$ sufficiently small yields a $C^\infty$ sequence satisfying (1.1)–(1.2).

### Theorem 2 (Constructive Quantitative Open-Wedge Existence for Andréasson Polytropic Shells, $`k = l = 2`$)
Fix $`M_0 > 0`$, and consider Andréasson's polytropic ansatz [2021, Eq. (2.9)] with $k = l = 2$:

$$
f_{a,\epsilon}(E, L) = \frac{\epsilon^{-5/2}}{8\pi^2 a^2} \left(\frac{1 - E}{\epsilon}\right)_+^2 \left(\frac{L - a^2}{\epsilon a^2}\right)_+^2 \tag{1.4}
$$

restricted to the confined shell phase-space component (so $`f_{a,\epsilon} \in C^1`$ globally, the kinetic moments $`\rho, p, p_T \in C^{4,1/2}`$, and the metric $`u, m, \mu \in C^{5,1/2}`$). Define

$$
U(a) := \sqrt{1 - \frac{2M_0}{a}}, \qquad V(a) := \frac{1}{3 U(a)}, \qquad \delta(a) := U(a) - V(a) > 0, \qquad \lambda := \epsilon \, \delta(a)^{-22/13}. \tag{1.5}
$$

Then for **every** pair $`(a, \epsilon)`$ in the explicit, computer-certified two-parameter open wedge

$$
0 < \delta(a) \le \frac{1}{100} \quad \big(3 M_0 < a \le a_{\max},\;\; a_{\max}/M_0 \in [3.02643768, 3.02643769]\big), \qquad 0 < \epsilon \le \frac{1}{100}\, \delta(a)^{22/13}, \tag{1.6}
$$

there exists a genuine globally regular ($`C^5`$ metric, $C^4$ stress), asymptotically flat, double-barrier-confined massless Einstein–Vlasov photon shell with inner radius $`R_0 = a`$, finite outer radius

$$
R_1(a, \epsilon) = a \exp\!\big(\lambda\, \delta(a)\, \tau_\epsilon\big), \qquad \tau_\epsilon \in [1.41244,\; 1.45294], \tag{1.7}
$$

and certified uniform two-sided compactness and exterior photon-sphere bounds

$$
\frac{2}{3} \;<\; 1 - \big(V(\delta) + 0.012\,\delta\big)^2 \;\le\; \frac{2 M_\infty}{R_1} \;\le\; \Gamma_{\mathrm{shell}}(a, \epsilon) \;\le\; 1 - \big(V(\delta) - 0.012\,\delta\big)^2, \qquad R_1 < 3 M_\infty < r_{\mathrm{out}}. \tag{1.8}
$$

In particular, along the **explicit one-parameter curve** $`\epsilon(a) := \frac{1}{100}\, \delta(a)^2`$ (for which $`\lambda(a) = \frac{1}{100}\,\delta(a)^{4/13} < 0.00243 < \frac{1}{100}`$ throughout $`3M_0 < a \le a_{\max}`$), **no diagonal selection is required**: the continuous one-parameter family $`(a, \epsilon(a))`$ satisfies $`R_0(a)/M_0 = a/M_0 \downarrow 3^+`$, $`R_1(a)/R_0(a) = 1 + O(\delta^{17/13}) \downarrow 1^+`$, and $`\Gamma_{\mathrm{shell}}(a, \epsilon(a)) = \frac{2}{3} + \frac{2(a - 3M_0)}{9(a - 2M_0)} + O(\delta^{17/13}) \downarrow \frac{2}{3}^+`$ explicitly.

---

## 2. Static Spherically Symmetric Massless Einstein–Vlasov Equations and Stress Conservation

Write the static spherically symmetric metric on the exterior region $`r > 2M_0`$ in Schwarzschild coordinates as

$$
ds^2 = -e^{2\mu(r)}\, dt^2 + u(r)^{-2}\, dr^2 + r^2\big(d\theta^2 + \sin^2\theta\, d\varphi^2\big), \qquad u(r)^2 := 1 - \frac{2m(r)}{r} > 0. \tag{2.1}
$$

We initially fix the time normalization by $`\mu(a) = 0`$ and perform the constant asymptotic-flatness shift $`\tilde{\mu}(r) = \mu(r) - \mu_\infty`$ at the end (Section 6; cf. Andréasson [2021, Remark 3.6]). On the inner vacuum gap $`2M_0 < r \le a`$, set $`m(r) \equiv M_0`$ and

$$
u(r)^2 = 1 - \frac{2M_0}{r}, \qquad e^{2\mu(r)} = \frac{1 - 2M_0/r}{1 - 2M_0/a}, \tag{2.2}
$$

which satisfies the vacuum Einstein equations with $`u(a) = U := \sqrt{1 - 2M_0/a} > 1/\sqrt{3}`$ (since $`a > 3M_0`$) and $`\mu(a) = 0`$.

In the orthonormal tetrad $`(e_0 = e^{-\mu}\partial_t, e_1 = u\partial_r, e_2 = r^{-1}\partial_\theta, e_3 = (r\sin\theta)^{-1}\partial_\varphi)`$, a future-directed null 4-momentum has components $`(p^0, w, v_2, v_3)`$ with

$$
p^0 = \sqrt{w^2 + \frac{L}{r^2}}, \qquad L := r^2(v_2^2 + v_3^2) \ge 0.
$$

Along every null geodesic, the Killing energy $`E := e^{\mu(r)} \sqrt{w^2 + L/r^2}`$ and squared angular momentum $L$ are exact invariants. Any distribution $`f(r, w, L) = \Phi(E, L)`$ that is locally $C^1$ (or piecewise $C^1$ on isolated phase-space components) automatically solves the massless Vlasov equation $`p^\alpha \partial_{x^\alpha} f - \Gamma^\alpha_{\beta\gamma} p^\beta p^\gamma \partial_{p^\alpha} f = 0`$.

The Lorentz-invariant momentum measure on the future light cone in spherical symmetry is $`\frac{dw\, dv_2\, dv_3}{p^0} = \frac{\pi\, dw\, dL}{r^2 p^0}`$. Thus the stress-energy components $`T_{\alpha\beta} = \int p_\alpha p_\beta f\, \frac{dw\, dv_2\, dv_3}{p^0}`$ are even in $w$ (zero radial flux $`T_{01} = 0`$) and given by

$$
\rho(r) = \frac{\pi}{r^2} \int_{-\infty}^{\infty}\!\int_0^\infty \sqrt{w^2 + \frac{L}{r^2}}\, f\, dL\, dw, \qquad p(r) = \frac{\pi}{r^2} \int_{-\infty}^{\infty}\!\int_0^\infty \frac{w^2}{\sqrt{w^2 + L/r^2}}\, f\, dL\, dw, \tag{2.3}
$$

$$
p_T(r) = \frac{\pi}{2 r^2} \int_{-\infty}^{\infty}\!\int_0^\infty \frac{L/r^2}{\sqrt{w^2 + L/r^2}}\, f\, dL\, dw, \tag{2.4}
$$

which immediately satisfy the massless tracelessness identity $`\rho(r) - p(r) - 2 p_T(r) \equiv 0`$.

### Lemma 2.1 (Exact Radial Stress Conservation and Full Einstein Field Equations)
Suppose $u, \mu \in C^1$ with $`u > 0`$, and $`f = \Phi(E, L)`$ is nonnegative, $C^1$ (or $C^0$ and piecewise $C^1$ vanishing on $`\partial\operatorname{supp}\Phi`$), and compactly supported in $`(w, L)`$ at each $r$ with $`L \ge L_{\min} > 0`$. Then $`\rho, p, p_T \in C^1`$ and the Tolman–Oppenheimer–Volkoff radial stress-conservation identity holds identically:

$$
\partial_r p + \mu_r(\rho + p) + \frac{2}{r}(p - p_T) = 0. \tag{2.5}
$$

Consequently, whenever $`(m, \mu)`$ solves the two radial Einstein equations

$$
m_r = 4\pi r^2 \rho, \qquad r \mu_r = \frac{m/r + 4\pi r^2 p}{1 - 2m/r} = \frac{1 - u^2 + 8\pi r^2 p}{2 u^2}, \tag{2.6}
$$

the angular $`(\theta, \theta)`$ and $`(\varphi, \varphi)`$ Einstein equations are automatically satisfied by the contracted Bianchi identity $`\nabla^\alpha G_{\alpha\beta} = 0`$.

*Proof.* Set $`S := \sqrt{w^2 + L/r^2} \ge \sqrt{L_{\min}}/r > 0`$, so $E = e^\mu S$ and $`\partial_w E = e^\mu w / S`$. Differentiating $`p(r)`$ in (2.3) under the integral sign (valid since $f$ vanishes on the support boundary and $S$ is bounded below by $`\sqrt{L_{\min}}/r > 0`$) gives

$$
\partial_r p = -\frac{2}{r} p + \frac{\pi}{r^2}\iint \left[\frac{w^2 L}{r^3 S^3} \Phi + \frac{w^2}{S} (\partial_E \Phi)\, e^\mu \!\left(\mu_r S - \frac{L}{r^3 S}\right)\right] dL\, dw.
$$

Using $`(\partial_E \Phi)\, e^\mu (w/S) = \partial_w \Phi`$ and integrating by parts in $w$ (boundary terms vanish by compact support):
1. The $`\mu_r`$ term is $`\mu_r \frac{\pi}{r^2} \iint w S\, \partial_w \Phi\, dL\, dw = -\mu_r \frac{\pi}{r^2} \iint \partial_w(w S)\, \Phi\, dL\, dw = -\mu_r \frac{\pi}{r^2}\iint \left(S + \frac{w^2}{S}\right)\Phi\, dL\, dw = -\mu_r(\rho + p)`$.
2. The $-L/r^3$ term combines with $\frac{w^2 L}{r^3 S^3}\Phi$: since $`-\int \frac{w}{S}\partial_w \Phi\, dw = \int \partial_w\!\left(\frac{w}{S}\right)\Phi\, dw = \int \left(\frac{1}{S} - \frac{w^2}{S^3}\right)\Phi\, dw`$, the $\pm w^2/S^3$ terms cancel identically, leaving $`+\frac{\pi}{r^2}\iint \frac{L/r^2}{r S}\Phi\, dL\, dw = +\frac{2}{r} p_T`$.

Summing gives (2.5). In static spherical symmetry, $`\nabla^\alpha G_{\alpha r} = 0`$ expresses $`G_{\theta\theta} - 8\pi T_{\theta\theta}`$ as a smooth multiple of $`\partial_r p + \mu_r(\rho + p) + \frac{2}{r}(p - p_T)`$ once (2.6) holds (since $`G_{tt} = 8\pi T_{tt}`$ and $`G_{rr} = 8\pi T_{rr}`$ identically from (2.6)), so all Einstein equations hold. $\square$

---

## 3. Exact Thin-Shell Rescaling and Proof of Theorem 1 ($`C^\infty`$ Shells)

Fix $`a > 3M_0`$ and let $`\phi : \mathbb{R} \to [0, \infty)`$ be any $C^1$ (or $`C^\infty`$) cutoff function with $`\phi(t) = 0`$ for $t \le 0$ and $`\phi(t) > 0`$ for $`t > 0`$. For Theorem 1, choose the $C^\infty$ bump $`\phi(t) = e^{-1/t}`$ ($`t > 0`$), $`\phi(t) = 0`$ ($`t \le 0`$); for Theorem 2, choose $`\phi(t) = t_+^2`$. For $`\epsilon > 0`$, define near the shell

$$
f_{a,\epsilon}(E, L) := \frac{\epsilon^{-5/2}}{8\pi^2 a^2}\, \phi\!\left(\frac{1 - E}{\epsilon}\right) \phi\!\left(\frac{L - a^2}{\epsilon a^2}\right). \tag{3.1}
$$

Introduce the exact radial and metric variables

$$
r = a e^{\epsilon s}, \qquad T := e^{-2\epsilon s} = \frac{a^2}{r^2}, \qquad G := \frac{e^{-2\mu} - T}{\epsilon}, \qquad h := e^{-\mu} = \sqrt{T + \epsilon G}, \tag{3.2}
$$

and momentum variables $w = \sqrt{\epsilon}\,\xi$, $`L = a^2(1 + \epsilon l)`$ ($`dw\, dL = a^2 \epsilon^{3/2} d\xi\, dl`$). Then

$$
S := \sqrt{w^2 + \frac{L}{r^2}} = \sqrt{T + \epsilon(\xi^2 + T l)}, \qquad E = \frac{S}{h}, \qquad \frac{1 - E}{\epsilon} = \frac{h^2 - S^2}{\epsilon h(h + S)} = \frac{G - \xi^2 - T l}{h(h + S)}. \tag{3.3}
$$

Writing $`K := \phi\!\left(\frac{G - \xi^2 - T l}{h(h + S)}\right)\phi(l)`$, the integrals (2.3) give exact algebraic identities (verified symbolically in Stage 0):

$$
8\pi r^2 \rho = \frac{D_\epsilon(s, G)}{\epsilon}, \qquad 8\pi r^2 p = Y_\epsilon(s, G), \tag{3.4}
$$

where

$$
D_\epsilon(s, G) := \iint_{\xi \in \mathbb{R},\; l \ge 0} K\, S\, d\xi\, dl, \qquad Y_\epsilon(s, G) := \iint_{\xi \in \mathbb{R},\; l \ge 0} K\, \frac{\xi^2}{S}\, d\xi\, dl. \tag{3.5}
$$

Using $\frac{d}{ds} = \epsilon r \frac{d}{dr}$ and $`2u \frac{du}{dr} = (1 - u^2 - 8\pi r^2 \rho)/r`$, the radial Einstein equations (2.6) become the **exact initial value problem** (primes denote $`d/ds`$):

$$
u' = \frac{\epsilon(1 - u^2) - D_\epsilon(s, G)}{2u}, \qquad G' = 2T - (T + \epsilon G)\frac{1 - u^2 + Y_\epsilon(s, G)}{u^2}, \qquad (u(0), G(0)) = (U, 0). \tag{3.6}
$$

### Lemma 3.1 (Smooth Regularity Across $G = 0$ and $`\epsilon = 0`$)
Fix any $`S_{\max} > 0`$, $`G_{\max} > 0`$, and $`0 < u_{\min} < u_{\max}`$. Choose $`\epsilon_0 > 0`$ small enough that $`T_{\min} := e^{-2\epsilon_0 S_{\max}} > 2\epsilon_0`$. Then on the compact domain $`K_0 := [0, S_{\max}] \times [u_{\min}, u_{\max}] \times [-1, G_{\max}] \times [0, \epsilon_0]`$, we have $`T \ge T_{\min} > 0`$, $`h = \sqrt{T + \epsilon G} \ge \sqrt{T_{\min} - \epsilon_0} > 0`$, and $`S \ge \sqrt{T_{\min}} > 0`$. Moreover, $K \equiv 0$ unless $l \ge 0$ and $`\xi^2 + T l \le G \le G_{\max}`$, so the integration domain in (3.5) reduces to the fixed compact rectangle $`[-\sqrt{G_{\max}}, \sqrt{G_{\max}}] \times [0, G_{\max}/T_{\min}]`$. For $`\phi(t) = e^{-1/t} \mathbf{1}_{t>0} \in C^\infty(\mathbb{R})`$, differentiation under the integral sign shows that $`D_\epsilon(s, G)`$, $`Y_\epsilon(s, G)`$, and the entire right-hand side of (3.6) are $C^\infty$ on $`K_0`$ (including across $G = 0$ and $`\epsilon = 0`$). $\square$

### Lemma 3.2 (Exact Limiting First Integral and Finite Transverse Return at $`\epsilon = 0`$)
At $\epsilon = 0$, we have $T = h = S = 1$, $`K = \phi\!\left(\frac{G - \xi^2 - l}{2}\right)\phi(l)`$, and $`D_0(G), Y_0(G)`$ satisfy:
1. $`D_0(G) = Y_0(G) = 0`$ for $G \le 0$, while $`D_0(G) > 0`$, $`Y_0(G) > 0`$ for $`G > 0`$;
2. $`Y_0'(G) = \frac{1}{2} D_0(G)`$ for all $G \in \mathbb{R}$, and $`Y_0(G) \to +\infty`$ strictly monotonically as $G \to +\infty$;
3. the quantity $`I(u, G) := 3u + \frac{1 + Y_0(G)}{u}`$ is an exact first integral of (3.6) at $\epsilon = 0$, giving

   ```math
   Y_0(G) = 3(U - u)(u - V), \qquad G' = 6 - \frac{3(U + V)}{u}, \qquad V := \frac{1}{3U} \in \left(0, \frac{1}{\sqrt{3}}\right); \tag{3.7}
   ```

4. the unique solution $`(u_0(s), G_0(s))`$ starting from $`(U, 0)`$ satisfies $`G_0'(0) = 3(U - V)/U > 0`$, stays strictly positive on a finite interval $`(0, s_*)`$ with $`u_0(s)`$ strictly decreasing from $U$ to $V$, and returns transversally to $`G_0(s_*) = 0`$ at a finite $`s_* \in (0, \infty)`$ with $`u_0(s_*) = V`$ and $`G_0'(s_*) = -3(U - V)/V < 0`$.

*Proof.* Since $`\partial_\xi K = -\xi \phi'(\frac{G-\xi^2-l}{2})\phi(l) = -2\xi \partial_G K`$, integration by parts in $\xi$ gives $`Y_0'(G) = \iint \xi^2 \partial_G K\, d\xi\, dl = -\frac{1}{2}\iint \xi \partial_\xi K\, d\xi\, dl = \frac{1}{2}\iint K\, d\xi\, dl = \frac{1}{2} D_0(G)`$ (independently verified numerically to $10^{-15}$ in Stage 1). For $G \ge 4$, integrating over $`l \in [1, 2]`$ and $`\xi \in [\sqrt{G}/4, \sqrt{G}/2]`$ gives $G - \xi^2 - l \ge \frac{3}{4}G - 2 \ge 1$, so $`Y_0(G) \ge \frac{1}{4}\phi(1/2)\phi(1) \cdot \frac{1}{16} G^{3/2} \to +\infty`$. Differentiating $`I = 3u + (1+Y_0)/u`$ along $`u' = -D_0/(2u)`$ and $`G' = 3 - (1+Y_0)/u^2`$ yields $`I' = (3 - (1+Y_0)/u^2)(-D_0/(2u)) + (D_0/(2u)) G' = 0`$. Since $`I(U, 0) = 3U + 1/U = 3(U+V)`$, solving for $`Y_0`$ gives (3.7).

Because $`G_0'(0) = 3(U-V)/U > 0`$, $`G_0 > 0`$ on $`(0, s_1]`$ for some $`s_1 > 0`$. While $`G_0 > 0`$, $`Y_0(G_0) = 3(U-u_0)(u_0-V) > 0`$ forces $`V < u_0(s) < U`$, $`u_0'(s) = -D_0(G_0)/(2u_0) < 0`$, and $`G_0(s) \le Y_0^{-1}(\frac{3}{4}(U-V)^2) < \infty`$, so the orbit cannot blow up. Suppose for contradiction that $`G_0(s) > 0`$ for all $`s > 0`$. Then $`u_0(s)`$ decreases to a limit $`u_\infty \in [V, U)`$. If $`u_\infty \in (V, U)`$, then $`G_0(s) \to Y_0^{-1}(3(U-u_\infty)(u_\infty-V)) =: G_\infty > 0`$, so $`u_0'(s) \to -D_0(G_\infty)/(2u_\infty) < 0`$, contradicting $`u_0 > V`$. If $`u_\infty = V`$, then $`G_0'(s) = 6 - 3(U+V)/u_0(s) \to -3(U-V)/V < 0`$, forcing $`G_0(s) \to -\infty`$, contradicting $`G_0 > 0`$. Thus $`G_0`$ has a first positive zero $`s_* < \infty`$, where $`Y_0(0) = 0`$ and $`u_0(s_*) < U`$ force $`u_0(s_*) = V`$ and $`G_0'(s_*) = -3(U-V)/V < 0`$. $\square$

### Proof of Theorem 1 (Persistence, Interior Peak, Double-Barrier Confinement, and Limit)
Continue $`(u_0, G_0)`$ slightly past $`s_*`$ to $`S_{\max} := s_* + \eta`$ ($`\eta > 0`$) so that $`G_0 < 0`$ on $`(s_*, S_{\max}]`$, $`u_0 \equiv V`$ on $`[s_*, S_{\max}]`$, and $`G_0' < 0`$ on $`[s_* - \sigma, S_{\max}]`$ while $`G_0' > 0`$ on $`[0, \sigma]`$ and $`\min_{[\sigma, s_* - \sigma]} G_0 > 0`$. By Lemma 3.1 and smooth dependence on $\epsilon \ge 0$, for all sufficiently small $`\epsilon > 0`$, $`(u_\epsilon, G_\epsilon)`$ exists on $`[0, S_{\max}]`$ with $`u_\epsilon > V/2 > 0`$, converges uniformly in $`C^1([0, S_{\max}])`$ to $`(u_0, G_0)`$, and satisfies:
- $`G_\epsilon' > 0`$ on $`[0, \sigma]`$ (hence $`G_\epsilon > 0`$ on $`(0, \sigma]`$),
- $`G_\epsilon > 0`$ on $`[\sigma, s_* - \sigma]`$,
- $`G_\epsilon' < 0`$ on $`[s_* - \sigma, S_{\max}]`$ with $`G_\epsilon(S_{\max}) < 0`$.

Hence $`G_\epsilon`$ has a **unique** zero $`s_\epsilon \in (0, S_{\max}]`$ with $`s_\epsilon \to s_*`$, $`G_\epsilon > 0`$ on $`(0, s_\epsilon)`$, and $`G_\epsilon < 0`$ on $`(s_\epsilon, S_{\max}]`$. Set $`R_\epsilon := a e^{\epsilon s_\epsilon} \downarrow a^+`$ and $`M_\epsilon := m_\epsilon(R_\epsilon)`$. Because $`G_\epsilon < 0`$ on $`(s_\epsilon, S_{\max}]`$, $`f_{a,\epsilon} \equiv 0`$ identically on an open radial interval immediately past $`R_\epsilon`$, and we attach the exact vacuum Schwarzschild exterior $`m(r) \equiv M_\epsilon`$, $`e^{2\mu(r)} = e^{2\mu(R_\epsilon)} \frac{1 - 2M_\epsilon/r}{1 - 2M_\epsilon/R_\epsilon}`$ for $`r \ge R_\epsilon`$. Because $`\phi \in C^\infty(\mathbb{R})`$ vanishes to all orders at $0$, the stress tensor and metric are globally $C^\infty$ on $`(2M_0, \infty)`$.

On the exterior vacuum $`[R_\epsilon, \infty)`$, $`2m_\epsilon(r)/r = 2M_\epsilon/r`$ attains its maximum at $`r = R_\epsilon`$. Inside $`[a, R_\epsilon]`$, uniform convergence $`u_\epsilon \to u_0`$ on $`[0, S_{\max}]`$ and $`s_\epsilon \to s_*`$ imply

$$
\min_{0 \le s \le s_\epsilon} u_\epsilon(s) \longrightarrow \min_{0 \le s \le s_*} u_0(s) = V = \frac{1}{3U} \implies \Gamma_{\mathrm{shell}}(a, \epsilon) = \sup_{r \ge a} \frac{2m_\epsilon(r)}{r} = 1 - \min_{0 \le s \le s_\epsilon} u_\epsilon(s)^2 \longrightarrow 1 - V^2 = \Gamma_*(a).
$$

Notice that just before $`s_\epsilon`$, $`G_\epsilon(s) \to 0^+`$ implies $`D_\epsilon(s) = o((s_\epsilon - s)^N)`$ for every $N$, whereas $`\epsilon(1 - u_\epsilon(s)^2) > 0`$, so $`u_\epsilon'(s) > 0`$ on a nonempty left neighborhood of $`s_\epsilon`$; thus $`\Gamma_{\mathrm{shell}}(a, \epsilon)`$ is attained strictly inside $`(a, R_\epsilon)`$!

Finally, we verify **global double-photon-sphere self-confinement** (Section 6 proves this identically for both Theorems 1 and 2): since $`u_\epsilon(s_\epsilon) \to V < 1/\sqrt{3}`$, for small $`\epsilon > 0`$ we have $`2M_\epsilon/R_\epsilon = 1 - u_\epsilon(s_\epsilon)^2 > 2/3`$, i.e. $`R_\epsilon < 3M_\epsilon`$. Thus BOTH open intervals $`(3M_0, a)`$ and $`(R_\epsilon, r_{\mathrm{out},\epsilon})`$ ($`r_{\mathrm{out},\epsilon} > 3M_\epsilon`$) are strict forbidden barriers where $`a e^{\mu(r)}/r > 1`$. Gluing $f \equiv 0$ outside the isolated shell component yields a global $C^\infty$ Vlasov solution whose occupied null geodesics remain permanently bound inside $`(a, R_\epsilon)`$. Taking a diagonal sequence $`a_n = (3 + 1/n) M_0`$ with $`\epsilon_n`$ small enough completes Theorem 1. $\square$

---

## 4. Universal Photon-Sphere Rescaling and Proof of Theorem 2 (Polytrope $`k = l = 2`$)

We now specialize (3.1) to Andréasson's polytropic ansatz $`\phi(t) = t_+^2`$ ($`k = l = 2`$), giving (1.4). Unlike the $C^\infty$ bump, homogeneity of $`t_+^2`$ yields **exact closed-form limiting moments** and collapses the double limit $`(a \downarrow 3M_0, \epsilon \downarrow 0)`$ onto a **single regular parameter-free Hamiltonian ODE**, enabling explicit quantitative certification of an entire 2D open wedge of finite-thickness shells with **zero diagonal argument**.

### 4.1 Exact Polytropic Constants and Rescaling
Fix $`a > 3M_0`$ and let $`U = \sqrt{1 - 2M_0/a}`$, $V = \frac{1}{3U}$, $`\delta := U - V > 0`$. Notice $UV = \frac{1}{3}$, so $`V(\delta) = \frac{\sqrt{\delta^2 + 4/3} - \delta}{2}`$ and $`a/M_0 = \frac{2}{1 - U(\delta)^2}`$. Introduce the dimensionless variables and control parameter

$$
u = V(\delta) + \delta\, \hat{u}, \qquad G = \delta^{4/13}\, \hat{G}, \qquad \tau = \delta^{9/13}\, s, \qquad \lambda := \epsilon\, \delta^{-22/13}. \tag{4.1}
$$

Then $\epsilon s = \lambda \delta \tau$ and $\epsilon G = \lambda \delta^2 \hat{G}$, so

$$
T(\tau) = e^{-2\lambda \delta \tau}, \qquad h(\tau, \hat{G}) = \sqrt{T + \lambda \delta^2 \hat{G}}. \tag{4.2}
$$

For $`\hat{G} > 0`$, substitute $\xi = \delta^{2/13} \sqrt{\hat{G}}\, x$ and $`l = \delta^{4/13} (\hat{G}/T)\, y`$ over the fixed compact domain $`\Omega := \{(x, y) : x \in [-1, 1],\; 0 \le y \le 1 - x^2\}`$ in (3.5). Then $`G - \xi^2 - T l = \delta^{4/13} \hat{G}(1 - x^2 - y)`$, $`d\xi\, dl = \delta^{6/13} (\hat{G}^{3/2}/T)\, dx\, dy`$, and $`S(x, y) = \sqrt{T + \lambda \delta^2 \hat{G}(x^2 + y)}`$. Every fractional power of $\delta$ factors out cleanly:

$$
D_\epsilon = \delta^{22/13}\, \widehat{D}(\tau, \hat{G}; \delta, \lambda), \qquad Y_\epsilon = \delta^2\, \widehat{Y}(\tau, \hat{G}; \delta, \lambda), \tag{4.3}
$$

where

$$
\widehat{D}(\tau, \hat{G}; \delta, \lambda) = \frac{\hat{G}_+^{11/2}}{T^3} \iint_\Omega (1 - x^2 - y)^2 y^2 \, \frac{S(x, y)}{\big[h(h + S(x, y))\big]^2}\, dx\, dy, \tag{4.4}
$$

$$
\widehat{Y}(\tau, \hat{G}; \delta, \lambda) = \frac{\hat{G}_+^{13/2}}{T^3} \iint_\Omega x^2 (1 - x^2 - y)^2 y^2 \, \frac{1}{S(x, y)\big[h(h + S(x, y))\big]^2}\, dx\, dy. \tag{4.5}
$$

The exact rational Beta integrals over $\Omega$ (verified in SymPy, Stage 0) are

$$
c_D := \iint_\Omega (1 - x^2 - y)^2 y^2\, dx\, dy = \frac{256}{10395}, \qquad c_Y := \iint_\Omega x^2 (1 - x^2 - y)^2 y^2\, dx\, dy = \frac{256}{135135} = \frac{c_D}{13}. \tag{4.6}
$$

Because $`3u^2 - 1 = 3(V + \delta\hat{u})^2 - 3UV = 3\delta\big(V(2\hat{u} - 1) + \delta\hat{u}^2\big)`$, **all singular powers of $\delta$ cancel identically** in (3.6) (verified symbolically in Stage 0), yielding the exact rescaled system:

$$
\frac{d\hat{u}}{d\tau} = \frac{\lambda(1 - u^2) - \widehat{D}(\tau, \hat{G}; \delta, \lambda)}{2u}, \qquad \frac{d\hat{G}}{d\tau} = \frac{T\big(3V(2\hat{u} - 1) + 3\delta\hat{u}^2 - \delta\widehat{Y}\big) - \lambda\delta\hat{G}\big(1 - u^2 + \delta^2\widehat{Y}\big)}{u^2}, \tag{4.7}
$$

with initial data $`(\hat{u}(0), \hat{G}(0)) = (1, 0)`$.

### 4.2 Exact Universal Photon-Sphere Limit at $`(\delta, \lambda) = (0, 0)`$
At $`(\delta, \lambda) = (0, 0)`$, we have $V = 1/\sqrt{3}$, $T = h = S = 1$, $`h(h+S) = 2`$, $`\widehat{D} = c_{D,0} \hat{G}_+^{11/2}`$ with $`c_{D,0} = c_D/4 = \frac{64}{10395}`$, and $`\widehat{Y} = c_{Y,0} \hat{G}_+^{13/2}`$ with $`c_{Y,0} = c_Y/4 = \frac{64}{135135}`$. System (4.7) reduces to the symmetric universal Hamiltonian ODE

$$
\frac{d\hat{u}}{d\tau} = -\frac{\sqrt{3}}{2}\, c_{D,0}\, \hat{G}_+^{11/2}, \qquad \frac{d\hat{G}}{d\tau} = 3\sqrt{3}\,(2\hat{u} - 1), \qquad (\hat{u}(0), \hat{G}(0)) = (1, 0), \tag{4.8}
$$

with exact conserved Hamiltonian $`H(\hat{u}, \hat{G}) = c_{Y,0} \hat{G}_+^{13/2} - 3\hat{u}(1 - \hat{u}) \equiv 0`$, peak $`\hat{G}_{\max} = \left(\frac{3}{4 c_{Y,0}}\right)^{2/13} \approx 3.10637378955597`$, and closed-form transverse return time

$$
\tau_* = \frac{2/\sqrt{3}}{c_{D,0}} \left(\frac{c_{Y,0}}{3}\right)^{11/13} B\!\left(\frac{2}{13}, \frac{2}{13}\right) \approx 1.43345202947227, \qquad \left.\frac{d\hat{G}}{d\tau}\right|_{\tau = \tau_*} = -3\sqrt{3} < 0. \tag{4.9}
$$

### 4.3 Zero-Quadrature Interval Enclosures of $\widehat{D}$, $\widehat{Y}$, and Their Jacobians
On $\Omega$, the quantity $`\theta(x, y) := x^2 + y`$ satisfies $`\theta(x, y) \in [0, 1]`$ everywhere, and the weights $`(1 - x^2 - y)^2 y^2 \ge 0`$ and $`x^2 (1 - x^2 - y)^2 y^2 \ge 0`$ are nonnegative! By the Integral Mean Value Theorem and differentiation under the integral sign on the fixed compact domain $\Omega$ (valid because $`\hat{G}_+^{11/2} \in C^5(\mathbb{R})`$ and $`\hat{G}_+^{13/2} \in C^6(\mathbb{R})`$ across $`\hat{G} = 0`$), replacing $`\theta(x, y)`$ by the interval $`[0, 1]`$ inside $`S = \sqrt{T + \lambda\delta^2 \hat{G}_+ \theta}`$ yields **100% rigorous, zero-quadrature-error enclosures** of $\widehat{D}$, $\widehat{Y}$, and all five first partial derivatives $`\partial_{(\hat{u}, \hat{G}, \delta, \lambda, \tau)}`$ simultaneously (implemented via 5-variable forward-mode interval automatic differentiation over 25-digit `mpmath.iv` in `verify_all.py`). Across $\hat{G} = 0$, $`\hat{G}_+`$ is enclosed with value in $`[0, \max(0, \overline{\hat{G}})]`$ and $`\partial_{\hat{G}}`$-derivative in $`[0, 1]`$, which contains both the zero value/derivatives for $\hat{G} \le 0$ and the exact positive-branch values/derivatives for $`\hat{G} > 0`$.

### 4.4 Rigorous Interval-ODE Certification of the Continuous Open Wedge (Stage 2)
On each parameter box $`\boldsymbol{\theta} = [\underline{\delta}, \overline{\delta}] \times [\underline{\lambda}, \overline{\lambda}]`$, we integrate (4.7) over $`\tau \in [0, 1.62]`$ ($`N = 320`$ uniform steps, $`\Delta\tau = 1.62/320`$) maintaining a first-order parameter Taylor model plus column-normalized parallelepiped representation

$$
y(\tau_i; \theta) \in y_c^{(i)} + P^{(i)}(\theta - \theta_c) + B^{(i)} \mathbf{r}^{(i)}, \qquad y = (\hat{u}, \hat{G})^\top, \quad \theta = (\delta, \lambda)^\top. \tag{4.10}
$$

At every step $`[\tau_i, \tau_{i+1}]`$:
1. **Picard–Lindelöf a priori enclosure:** We explicitly verify $`\mathbf{y}_i + [0, \Delta\tau]\cdot F([\tau_i, \tau_{i+1}], \mathbf{y}_{\mathrm{enc}}, \boldsymbol{\theta}) \subseteq \mathbf{y}_{\mathrm{enc}}`$ (with $`u > 0`$, $`T > 0`$, $`h^2 > 0`$ strictly verified everywhere on $`\mathbf{y}_{\mathrm{enc}}`$), guaranteeing existence, uniqueness, and confinement of the exact solution inside $`\mathbf{y}_{\mathrm{enc}}`$ throughout $`[\tau_i, \tau_{i+1}]`$.
2. **Exact 2nd-order Lagrange remainder + Mean-Value step:** By Taylor's theorem ($`F \in C^1`$), $`y(\tau_{i+1}; \theta) = y(\tau_i; \theta) + \Delta\tau\, F(\tau_i, y(\tau_i; \theta), \theta) + \frac{\Delta\tau^2}{2} (\partial_\tau F + J_y F \cdot F)(\xi, y(\xi; \theta), \theta)`$. Expanding $`F(\tau_i, \cdot, \cdot)`$ around $`(y_c^{(i)}, \theta_c) \in \mathbf{y}_i \times \boldsymbol{\theta}`$ via the exact interval Jacobians $`(\mathbf{J}_y, \mathbf{J}_\theta)`$ propagates $`y_c`$, $P$, and $B \mathbf{r}$ using rigorously inverted $`\mathbf{B}_{\mathrm{new}}^{-1}`$ (checking $`0 \notin \det(\mathbf{B}_{\mathrm{new}})`$ at every step).
3. **Three-phase barrier & unique transverse return check:** We certify three contiguous phases covering $`[0, 1.62]`$ with zero gaps:
   - **Phase 1 ($`[0, \tau_1]`$, $`\tau_1 > 0`$):** $`\frac{d\hat{G}}{d\tau} > 0`$ strictly on every step $`\implies \hat{G}(\tau) > 0`$ on $`(0, \tau_1]`$;
   - **Phase 2 ($`[\tau_1, \tau_2]`$):** $`\hat{G}(\tau) \ge G_{\mathrm{mid,min}} > 3.09 > 0`$ strictly;
   - **Phase 3 ($`[\tau_2, 1.62]`$):** $`\hat{G}(\tau_2) > 0`$, $`\frac{d\hat{G}}{d\tau} < 0`$ strictly on every step, and $`\hat{G}(1.62) < -0.86 < 0`$ strictly $\implies$ a **unique** transverse zero $`\tau_\epsilon \in (\tau_2, 1.62)`$ with $`\hat{G}(\tau) > 0`$ on all of $`(0, \tau_\epsilon)`$ and $`\hat{G}(\tau) < 0`$ on $`(\tau_\epsilon, 1.62]`$.

Partitioning $`[0, \frac{1}{100}] \times [0, \frac{1}{100}]`$ into an exact rational $2 \times 2$ grid of four $\frac{1}{200} \times \frac{1}{200}$ sub-boxes (exact `Fraction` coverage verified in Stage 2), `verify_all.py` certifies all four boxes in $11.59\,\text{s}$:

| Sub-box $`[\underline{\delta}, \overline{\delta}] \times [\underline{\lambda}, \overline{\lambda}]`$ | Phase 1 ($`\hat{G}' > 0`$) | $`\min_{\text{Phase 2}} \hat{G}`$ | Phase 3 ($`\hat{G}' < 0`$) | Certified $`\tau_\epsilon`$ | Certified $`\hat{u}_{\min}`$ | Certified $`\hat{u}(\tau_\epsilon)`$ | $`\hat{G}(1.62)`$ upper |
|---|---|---|---|---|---|---|---|
| $`[0, 0.005] \times [0, 0.005]`$ | $`[0, 0.7087]`$ | $\ge 3.1000$ | $`[0.7239, 1.62]`$ | $`[1.41244, 1.45294]`$ | $\ge -0.01075$ | $`[-0.01055, +0.01071]`$ | $\le -0.8629$ |
| $`[0.005, 0.01] \times [0, 0.005]`$ | $`[0, 0.7138]`$ | $\ge 3.1004$ | $`[0.7290, 1.62]`$ | $`[1.41244, 1.45294]`$ | $\ge -0.01106$ | $`[-0.01087, +0.01109]`$ | $\le -0.8625$ |
| $`[0, 0.005] \times [0.005, 0.01]`$ | $`[0, 0.7087]`$ | $\ge 3.1032$ | $`[0.7239, 1.62]`$ | $`[1.41244, 1.45294]`$ | $\ge -0.01142$ | $`[-0.01074, +0.01095]`$ | $\le -0.8664$ |
| $`[0.005, 0.01] \times [0.005, 0.01]`$ | $`[0, 0.7138]`$ | $\ge 3.1032$ | $`[0.7290, 1.62]`$ | $`[1.41244, 1.45294]`$ | $\ge -0.01170$ | $`[-0.01104, +0.01137]`$ | $\le -0.8655$ |

Across the entire continuous wedge $`[0, 0.01] \times [0, 0.01]`$, we obtain uniformly $`\tau_\epsilon \in [1.41244, 1.45294]`$, $`\hat{u}_{\min} \ge -0.01170 > -0.012`$, and $`\hat{u}(\tau_\epsilon) \in [-0.01104, +0.01137] \subset [-0.012, +0.012]`$. Since $`u(r) = V(\delta) + \delta \hat{u}`$, this yields (1.8) immediately. Moreover, $`u(R_1) < 1/\sqrt{3} \iff \hat{u}(\tau_\epsilon) < \frac{V(\delta)}{1/\sqrt{3} + V(\delta)}`$ (since $`\frac{1}{3} - V^2 = UV - V^2 = \delta V`$), which holds with huge margin ($`+0.01137 \ll 0.49783`$), proving $`\frac{2M_\infty}{R_1} > \frac{2}{3}`$ and $`R_1 < 3M_\infty`$ everywhere in the wedge!

---

## 5. Concrete Certified Finite-Thickness Photon Shells & Independent Cross-Check (Stage 3)

Applying the same 25-digit `mpmath.iv` interval-ODE certifier to five concrete explicit polytropic shells ($`k = l = 2`$, $`M_0 = 1`$, $\lambda = 0.01$, $`a/M_0 \in \{3.5, 3.1, 3.01, 3.001, 3.0001\}`$) yields certified finite-thickness solutions all the way to $`R_0/M_0 = 3.0001`$ and $`\Gamma_{\mathrm{shell}} \in [0.666688, 0.666690]`$. Every certified shell is independently cross-checked by a completely separate float64 RK4 solver of the **unrescaled physical ODE** $`(m_r, \mu_r)`$ directly in $`(r, m, \mu)`$ with direct 2D $`(w, L)`$ Gauss–Legendre integration of $`\rho, p, p_T`$ (zero shared rescaling code), confirming agreement inside every interval enclosure together with exact massless tracelessness $`|\rho - p - 2p_T|/\rho < 10^{-15}`$ and radial stress-conservation (TOV) error $`< 10^{-4}`$:

| $`a/M_0`$ | $`\delta(a)`$ | $\epsilon = 0.01\,\delta^{22/13}$ | Certified $`R_1/M_0`$ | Phys. RK4 $`R_1/M_0`$ | Certified $`\Gamma_{\mathrm{shell}}`$ | Phys. RK4 $`\Gamma_{\mathrm{shell}}`$ | Certified $`r_{\mathrm{out}}/M_0`$ ($`>3M_\infty/M_0`$) | Certified $`E_{0,\epsilon}`$ |
|---|---|---|---|---|---|---|---|---|
| $3.5$ | $1.4548\times 10^{-1}$ | $3.8300\times 10^{-4}$ | $`[3.5073283,\; 3.5074058]`$ | $3.5073642$ | $`[0.7400553,\; 0.7410916]`$ | $0.7406594$ | $`[4.41837,\; 4.43197]`$ ($`> 3.8958`$) | $`[0.50791,\; 0.50878]`$ |
| $3.1$ | $3.6102\times 10^{-2}$ | $3.6216\times 10^{-5}$ | $`[3.1015982,\; 3.1016095]`$ | $3.1016037$ | $`[0.6867892,\; 0.6869510]`$ | $0.6868906$ | $`[3.29674,\; 3.29805]`$ ($`> 3.1955`$) | $`[0.55925,\; 0.55936]`$ |
| $3.01$ | $3.8235\times 10^{-3}$ | $8.1056\times 10^{-7}$ | $`[3.0101643,\; 3.0101655]`$ | $3.0101647$ | $`[0.6688609,\; 0.6688765]`$ | $0.6688709$ | $`[3.03006,\; 3.03017]`$ ($`> 3.0201`$) | $`[0.57541,\; 0.57542]`$ |
| $3.001$ | $3.8464\times 10^{-4}$ | $1.6629\times 10^{-8}$ | $`[3.00101648,\; 3.00101660]`$ | $3.00101652$ | $`[0.6668881,\; 0.6668896]`$ | $0.6668891$ | $`[3.003011,\; 3.003021]`$ ($`> 3.0020`$) | $`[0.577154,\; 0.577155]`$ |
| $3.0001$ | $3.8487\times 10^{-5}$ | $3.3807\times 10^{-10}$ | $`[3.000101648,\; 3.000101660]`$ | $3.000101653$ | $`[0.66668883,\; 0.66668898]`$ | $0.66668893$ | $`[3.0003011,\; 3.0003022]`$ ($`> 3.0002`$) | $`[0.5773307,\; 0.5773308]`$ |

Across all five shells, the independent unrescaled physical-coordinate RK4 + 2D Gauss–Legendre solver lands strictly inside every certified interval for $`R_1`$, $`M_\infty`$, and $`\Gamma_{\mathrm{shell}}`$, with massless trace residual $\le 7.30\times 10^{-16}$ and radial stress-conservation (TOV) relative residual $\le 2.97\times 10^{-5}$.

---

## 6. Global Double-Photon-Sphere Barrier Confinement & Asymptotic Flatness

Let $`(u, \mu, m)`$ be any shell constructed in Theorem 1 or Theorem 2 on $`[a, R_1]`$ with $`a > 3M_0`$, $`G(0) = G(s_\epsilon) = 0`$, $`G > 0`$ on $`(0, s_\epsilon)`$, and $`\frac{2M_\infty}{R_1} = 1 - u(R_1)^2 \in (\frac{2}{3}, 1)`$ (so $`R_1 < 3M_\infty`$).

1. **Inner Forbidden Vacuum Barrier $`(3M_0, a)`$:** On $`(2M_0, a]`$, the vacuum metric (2.2) gives the optical potential $`\frac{e^{2\mu(r)}}{r^2} = \frac{1}{1 - 2M_0/a}\frac{1 - 2M_0/r}{r^2}`$. Since $`\frac{d}{dr}\!\left(\frac{1 - 2M_0/r}{r^2}\right) = \frac{2(3M_0 - r)}{r^4} < 0`$ for all $`r > 3M_0`$, we have $`\frac{e^{2\mu(r)}}{r^2} > \frac{e^{2\mu(a)}}{a^2} = \frac{1}{a^2}`$ for every $`r \in [3M_0, a)`$. Hence every null geodesic with $L \ge a^2$ has $`E^2 = e^{2\mu}(w^2 + L/r^2) \ge a^2 e^{2\mu}/r^2 > 1`$ throughout $`[3M_0, a)`$. Thus no particle in the occupied support $`\{E < 1, L > a^2\}`$ can enter $`[3M_0, a)`$.
2. **Outer Forbidden Vacuum Barrier $`(R_1, r_{\mathrm{out}})`$:** On $`[R_1, \infty)`$, attach the exact Schwarzschild vacuum of mass $`M_\infty = m(R_1)`$ with $`e^{2\mu(r)} = e^{2\mu(R_1)}\frac{1 - 2M_\infty/r}{1 - 2M_\infty/R_1}`$ (note $`e^{2\mu(R_1)} = R_1^2/a^2`$ since $`G(s_\epsilon) = 0`$). Because $`R_1 < 3M_\infty`$, the optical potential $`h_{\mathrm{ext}}(r) := \frac{1 - 2M_\infty/r}{r^2}`$ satisfies $`h_{\mathrm{ext}}'(r) = \frac{2(3M_\infty - r)}{r^4} > 0`$ on $`[R_1, 3M_\infty)`$ and $`h_{\mathrm{ext}}'(r) < 0`$ on $`(3M_\infty, \infty)`$ with $`\lim_{r\to\infty} h_{\mathrm{ext}}(r) = 0`$. Therefore $`h_{\mathrm{ext}}(r) > h_{\mathrm{ext}}(R_1)`$ on the entire open interval $`(R_1, r_{\mathrm{out}})`$, where $`r_{\mathrm{out}} > 3M_\infty > R_1`$ is the exact closed-form second positive root of $`h_{\mathrm{ext}}(r) = h_{\mathrm{ext}}(R_1)`$:

   ```math
   r_{\mathrm{out}} = \frac{R_1}{2}\!\left(-1 + \sqrt{1 + \frac{8 M_\infty}{R_1 - 2 M_\infty}}\right) > 3 M_\infty > R_1. \tag{6.1}
   ```

   Thus $`a^2 e^{2\mu(r)}/r^2 = h_{\mathrm{ext}}(r)/h_{\mathrm{ext}}(R_1) > 1`$ on the entire open exterior barrier $`(R_1, r_{\mathrm{out}})`$, which strictly encloses the exterior Schwarzschild photon sphere $`3M_\infty`$.
3. **Global Vlasov Solution & Bound Geodesic Completeness:** Because the two open forbidden barriers $`[3M_0, a)`$ and $`(R_1, r_{\mathrm{out}})`$ strictly disconnect the shell phase-space component $`\{(r, w, L) : r \in (a, R_1),\; E < 1,\; L > a^2\}`$ from both the near-horizon region $`r < 3M_0`$ and the far-field region $`r \ge r_{\mathrm{out}}`$, setting $`f = f_{a,\epsilon}`$ on the shell component and $f \equiv 0$ on all other components defines a globally regular ($`C^\infty`$ in Theorem 1; $C^1$ in Theorem 2) solution of the massless Vlasov equation on the entire exterior spacetime $`r > 2M_0`$ with zero reflecting walls (matching Andréasson [2021, p. 5]). On the compact annulus $`[a, R_1]`$, $`u > 0`$, $`e^\mu > 0`$, $`w^2 < \epsilon G(s)`$ stays bounded, and $`p^0 = \sqrt{w^2 + L/r^2} \ge a/R_1 > 0`$ stays bounded away from zero, so every occupied null geodesic is complete and permanently confined inside $`(a, R_1)`$.
4. **Asymptotic Flatness Normalization:** Set $`\mu_\infty := \lim_{r \to \infty} \mu(r) = \mu(R_1) - \frac{1}{2}\log\!\left(1 - \frac{2M_\infty}{R_1}\right) = \log\!\left(\frac{R_1}{a\, u(R_1)}\right)`$. Rescaling the time coordinate $`\tilde{t} := e^{\mu_\infty} t`$ and metric exponent $`\tilde{\mu}(r) := \mu(r) - \mu_\infty`$ yields $`e^{2\tilde{\mu}(r)} = 1 - 2M_\infty/r \to 1`$ as $r \to \infty$ (exact asymptotic flatness). In asymptotically flat Killing energy $`\tilde{E} = e^{-\mu_\infty} E`$, the distribution retains the identical form (3.1) / (1.4) with finite positive energy cutoff

   ```math
   E_{0,\epsilon} := e^{-\mu_\infty} = \frac{a}{R_1}\, u(R_1) = \frac{a}{R_1}\sqrt{1 - \frac{2M_\infty}{R_1}} \;\longrightarrow\; \frac{1}{\sqrt{3}} \quad (a \downarrow 3M_0,\; \epsilon \downarrow 0), \tag{6.2}
   ```

   matching the exact Schwarzschild photon-sphere circular-orbit energy $`E_{\mathrm{circ}} = \frac{1}{\sqrt{3}}`$ at $`L_0 = 9M_0^2`$. $\square$

---

## 7. Verification Summary

Running `python3 -B -u verify_all.py` independently executes all five stages (Stages 0–4) offline with exit code `0`:
- **Stage 0 (SymPy + Fraction):** Exact symbolic verification of the rationalizing identity, Einstein–Vlasov radial ODEs, limiting first integral, compactness curve $`\Gamma_*(a)`$, vacuum optical barrier derivatives, polytrope rational constants $`c_D = 256/10395`$ and $`c_Y = 256/135135`$, and complete cancellation of all singular powers of $\delta$ in the universal rescaling.
- **Stage 1 (`mpmath.iv`, 30-digit):** Independent verification of the $C^\infty$ bump moment identity $`Y_0'(G) = D_0(G)/2`$ (to $`< 10^{-14}`$), return transversality $`G_0'(s_*) < 0`$, and $`\Gamma_*(a) > 2/3`$.
- **Stage 2 (`mpmath.iv`, 25-digit):** Full continuous two-parameter open-wedge certification over $`(\delta, \lambda) \in [0, 0.01] \times [0, 0.01]`$ via exact rational $2 \times 2$ sub-box coverage, proving (1.6)–(1.8) and the explicit one-parameter curve $`\epsilon(a) = 0.01\,\delta(a)^2`$.
- **Stage 3 (`mpmath.iv`, 25-digit + independent physical RK4):** Rigorous certification of five concrete explicit finite-thickness photon shells ($`a/M_0 = 3.5, 3.1, 3.01, 3.001, 3.0001`$), every one cross-checked inside its interval enclosures by an independent unrescaled physical-coordinate $`(r, m, \mu)`$ ODE + 2D $`(w, L)`$ quadrature solver.
- **Stage 4 (Negative Controls):** Confirms rejection below the photon sphere ($`a = 2.9 M_0`$), rejection of an unrefined wide parameter box, and rejection of a sub-$`2/3`$ exterior edge ($`R_1 > 3M_\infty`$).
