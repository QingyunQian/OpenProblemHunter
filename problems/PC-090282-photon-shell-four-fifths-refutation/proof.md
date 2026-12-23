# Refutation of Conjecture 1.1 of Andréasson–Fajman–Thaller (2017) (Physics Commons PC-90282)

## Abstract & Verdict

**Verdict: Refuted (Complete Unconditional Solution).**

We refute Conjecture 1.1 of Andréasson, Fajman, and Thaller (*Ann. Henri Poincaré* **18** (2017), 681–705) for the static, spherically symmetric, asymptotically flat massless Einstein–Vlasov system ($`G = c = 1`$, $`\Lambda = 0`$) with the exact polytropic ansatz (2.12)–(2.13) of that paper,

$$
f(x, v) = A \left(1 - \frac{E}{E_0}\right)_+^k (L - L_0)_+^\ell, \qquad A > 0,\; E_0 > 0,\; L_0 > 0,\; k \ge 0,\; \ell \ge -\frac{1}{2},
$$

supported on a single isolated bound-characteristic photon shell $`[R_0, R_1]`$ with regular Minkowski center ($`0 \le r \le R_0`$) and regular asymptotically flat Schwarzschild vacuum exterior ($`r \ge R_1`$, setting $f \equiv 0$ on unoccupied outer characteristic components past the exterior vacuum gap).

By reducing the field equations via an exact scaling symmetry to a two-dimensional dimensionless ODE with a single coupling parameter $`\kappa > 0`$ and proving validated interval-arithmetic enclosures (Picard–Lindelöf rough enclosures combined with Lohner-QR mean-value Taylor integration in outward-rounded `mpmath.iv` arithmetic), we construct and rigorously certify **five explicit counterexamples** achieving $`\Gamma := \sup_{r > 0} \frac{2m(r)}{r} < \frac{4}{5}`$, covering every regularity tier:

1. **Theorem 1 (Elementary Cubic-Polynomial Counterexample, Largest Margin):** At $k = 0$, $\ell = -\frac{1}{2}$, $\kappa = 9$ (realized with $A = 1$, $`L_0 = 1`$, $`y_0 = \frac{1}{2}\ln\frac{9}{8\pi^3}`$), the kinetic moment integrals reduce to exact cubic polynomials, yielding a regular photon shell with finite continuous stress moments ($`\rho, p_T \in C^{0,1}([0,\infty))`$, $`p \in C^1([0,\infty))`$, $`\lambda \in C^1([0,\infty))`$, $`\mu \in C^2([0,\infty))`$, $`f \in L^1(\mathbb{R}^6)`$), an exterior vacuum gap $`R_{\mathrm{re}}/R_1 \in [1.080012112336, 1.080012112340]`$, and

   ```math
   \Gamma \in [0.78584543980751,\; 0.78584610474004] < \frac{4}{5} \qquad \left(\frac{4}{5} - \Gamma \ge 0.014153895\right).
   ```

2. **Theorem 2 ($`C^1`$-Matter / $`C^2`$-Metric Closed-Form Counterexamples):** At $`(k, \ell, \kappa) = (\frac{1}{4}, -\frac{1}{2}, \frac{37}{2})`$ (regularity exponent $`q := k + \ell + \frac{3}{2} = \frac{5}{4} > 1`$) and $`(k, \ell, \kappa) = (\frac{1}{2}, -\frac{1}{2}, \frac{71}{2})`$ ($`q = \frac{3}{2} > 1`$), the stress moments $`\rho, p_T \in C^{1, q-1}([0,\infty))`$ and $`p \in C^{2, q-1}([0,\infty))`$ are continuously differentiable everywhere across both vacuum boundaries (matching Definition 3.1 and Proposition 3.6 of Andréasson–Fajman–Thaller literally), $`\lambda \in C^{2, q-1}([0,\infty))`$, $`\mu \in C^{3, q-1}([0,\infty))`$, and $\Gamma$ is certified strictly below $\frac{4}{5}$ ($`\Gamma \le 0.793585605`$ and $\Gamma \le 0.799311313$, respectively).
3. **Theorem 3 (Strictly Interior Parameter Counterexample with $`C^1`$-Matter / $`C^2`$-Metric):** At $`k = \frac{1}{5} > 0`$, $`\ell = -\frac{2}{5} > -\frac{1}{2}`$, $\kappa = \frac{39}{2}$ ($`q = \frac{13}{10} > 1`$, strictly interior to both exponent inequalities $`k > 0`$ and $`\ell > -\frac{1}{2}`$), we certify an isolated photon shell with $`\rho, p_T \in C^{1,3/10}([0,\infty))`$, $`p \in C^{2,3/10}([0,\infty))`$, $`\lambda \in C^{2,3/10}([0,\infty))`$, $`\mu \in C^{3,3/10}([0,\infty))`$, exterior vacuum gap $`R_{\mathrm{re}}/R_1 \ge 1.09179`$, and

   ```math
   \Gamma \in [0.79533275077,\; 0.795452804417] < \frac{4}{5} \qquad \left(\frac{4}{5} - \Gamma \ge 0.0045472\right).
   ```

4. **Theorem 4 (Refutation by Andréasson–Fajman–Thaller's Own Starred Figure 3 Configuration):** The exact parameters of the starred cell marked `0.80*` in Figure 3 of Andréasson–Fajman–Thaller (2017) — namely $k = 0$, $\ell = -\frac{1}{10}$, $`L_0 = \frac{1}{20}`$, $`y_0 = \frac{11}{50}`$, $A = 1$ ($`q = \frac{7}{5} > 1`$) — already yield an isolated $`C^{1,2/5}`$-matter photon shell with certified compactness

   ```math
   \Gamma \in [0.799265090831,\; 0.799390887056] < \frac{4}{5} \qquad \left(\frac{4}{5} - \Gamma \ge 0.000609113\right),
   ```

   showing that the conjecture was obscured in the 2017 numerical table both by two-decimal rounding (`0.7993` rounded to `0.80`) and by holding $`L_0 = 0.05`$ fixed with $`y_0 \ge 0.11`$, which pushed $`\ell \in [-0.4, -0.2]`$ deep into the high-$`\kappa`$ thin-shell regime.

Every symbolic identity, interval-arithmetic ODE enclosure, independent direct integration in the original $`(r, m, y)`$ coordinates, and literature/negative control is checked programmatically by the standalone zero-network script `verify_all.py` (`python3 -I verify_all.py`, exit code 0).

---

## 1. Exact System Formulation and Scaling Reduction

### 1.1 The Static Spherically Symmetric Massless Einstein–Vlasov System

Following Section 2 of Andréasson–Fajman–Thaller (2017) (hereafter AFT 2017), set $G = c = 1$ and $\Lambda = 0$, and write the static spherically symmetric metric in area-radius (Schwarzschild) coordinates as

$$
g = -e^{2\mu(r)}\,dt^2 + e^{2\lambda(r)}\,dr^2 + r^2\bigl(d\vartheta^2 + \sin^2\vartheta\,d\varphi^2\bigr), \qquad r \in [0, \infty),
$$

with regular center $`\lambda(0) = 0`$ and asymptotically flat boundary conditions $`\lim_{r\to\infty}\mu(r) = \lim_{r\to\infty}\lambda(r) = 0`$. The Einstein equations (AFT (2.3)–(2.4)) are

$$
e^{-2\lambda}(2r\lambda' - 1) + 1 = 8\pi r^2 \rho(r), \qquad e^{-2\lambda}(2r\mu' + 1) - 1 = 8\pi r^2 p(r),
$$

equivalently

$$
e^{-2\lambda(r)} = 1 - \frac{2m(r)}{r}, \qquad m(r) = 4\pi \int_0^r s^2 \rho(s)\,ds, \qquad \mu'(r) = \frac{1}{1 - \frac{2m(r)}{r}}\left(4\pi r p(r) + \frac{m(r)}{r^2}\right).
$$

In orthonormal frame momentum coordinates $v \in \mathbb{R}^3 \setminus \{0\}$ on the null mass shell $`\mathcal{P} = \{(x, p) \in TM : g(p, p) = 0,\; p \text{ future-directed}\}`$, the conserved particle energy and squared angular momentum along null geodesics are

$$
E = e^{\mu(r)} |v|, \qquad L = |x|^2 |v|^2 - (x \cdot v)^2.
$$

The energy density $\rho$, radial pressure $p$, and tangential pressure $`p_T`$ (AFT (2.8)–(2.10)) are

$$
\rho(r) = \int_{\mathbb{R}^3\setminus\{0\}} f(x, v)\,|v|\,d^3v, \qquad
p(r) = \int_{\mathbb{R}^3\setminus\{0\}} \frac{f(x, v)}{|v|}\left(\frac{x \cdot v}{r}\right)^2 d^3v, \qquad
p_T(r) = \frac{1}{2}\int_{\mathbb{R}^3\setminus\{0\}} \left|\frac{x \times v}{r}\right|^2 \frac{f(x, v)}{|v|}\,d^3v.
$$

Since $`\left(\frac{x \cdot v}{r}\right)^2 + \left|\frac{x \times v}{r}\right|^2 = |v|^2`$, the stress-energy tensor is identically trace-free:

$$
\rho(r) = p(r) + 2 p_T(r).
$$

### 1.2 Polytropic Distribution Function and Exact Reduction to Dimensionless Integrals

On the occupied bound-characteristic component we take the AFT (2.12)–(2.13) polytropic ansatz

$$
f(x, v) = A\left(1 - \frac{E}{E_0}\right)_+^k (L - L_0)_+^\ell, \qquad A > 0,\; E_0 > 0,\; L_0 > 0,\; k \ge 0,\; \ell \ge -\frac{1}{2},
$$

where $`[x]_+ := \max(x, 0)`$ (with the convention $`[x]_+^0 = \mathbf{1}_{(0, \infty)}(x)`$ when $`k = 0`$). Introducing the AFT shifted-lapse variable

$$
y(r) := \ln E_0 - \mu(r) \iff e^{\mu(r)} = E_0 e^{-y(r)},
$$

the Einstein field equations become the initial value problem (AFT (2.15)–(2.16))

$$
m'(r) = 4\pi r^2 \rho(r), \qquad y'(r) = -\frac{1}{1 - \frac{2m(r)}{r}}\left(4\pi r p(r) + \frac{m(r)}{r^2}\right), \qquad m(0) = 0,\; y(0) = y_0.
$$

To evaluate $`\rho(r)`$ and $`p(r)`$, write $v$ in cylindrical coordinates around $\hat{x} = x/r$ with radial component $w = x \cdot v / r \in \mathbb{R}$, tangential speed $`v_\perp = |x \times v|/r = \sqrt{L}/r \ge 0`$, and azimuth $`\phi \in [0, 2\pi)`$, so $`d^3 v = dw\, v_\perp\,dv_\perp\,d\phi = \frac{1}{2r^2}\,dw\,dL\,d\phi`$. Integrating over $\phi$ gives $2\pi$, and changing from $w = \pm\sqrt{\varepsilon^2 - L/r^2}$ to $`\varepsilon := |v| \ge \sqrt{L}/r`$ (factor of $2$ for the two signs of $`w`$) gives

$$
\int_{\mathbb{R}^3\setminus\{0\}} g(\varepsilon, L, w^2)\,d^3v = \frac{2\pi}{r^2} \int_0^\infty dL \int_{\sqrt{L}/r}^\infty g\!\left(\varepsilon, L, \varepsilon^2 - \frac{L}{r^2}\right) \frac{\varepsilon\,d\varepsilon}{\sqrt{\varepsilon^2 - L/r^2}}.
$$

Since $`E/E_0 = \varepsilon e^{-y}`$, the integrand is supported on $`L > L_0`$ and $`\sqrt{L_0}/r < \varepsilon < e^y`$, which is nonempty if and only if the AFT characteristic function (AFT (2.20)) satisfies

$$
\gamma(r) := y(r) - \frac{1}{2}\ln\!\left(\frac{L_0}{r^2}\right) > 0 \iff \xi(r) := e^{\gamma(r)} = \frac{r e^{y(r)}}{\sqrt{L_0}} > 1.
$$

Performing the inner $`L`$-integration over $`L \in [L_0, r^2 \varepsilon^2]`$ via $`L = L_0 + (r^2\varepsilon^2 - L_0) s`$, $`s \in [0, 1]`$, recovers AFT (2.17)–(2.19) with amplitude $A$:

$$
\rho(r) = A c_\ell r^{2\ell} \int_{\sqrt{L_0}/r}^{e^y} \bigl(1 - \varepsilon e^{-y}\bigr)^k \varepsilon^2 \left(\varepsilon^2 - \frac{L_0}{r^2}\right)^{\ell + 1/2} d\varepsilon,
$$

$$
p(r) = \frac{A c_\ell}{2\ell + 3} r^{2\ell} \int_{\sqrt{L_0}/r}^{e^y} \bigl(1 - \varepsilon e^{-y}\bigr)^k \left(\varepsilon^2 - \frac{L_0}{r^2}\right)^{\ell + 3/2} d\varepsilon,
$$

where

$$
c_\ell := 2\pi \int_0^1 \frac{s^\ell}{\sqrt{1 - s}}\,ds = 2\pi B\!\left(\ell + 1, \tfrac{1}{2}\right) = \frac{2\pi^{3/2}\Gamma(\ell + 1)}{\Gamma(\ell + \frac{3}{2})} > 0.
$$

(For $\ell = -\frac{1}{2}$, $`c_{-1/2} = 2\pi B(\frac{1}{2}, \frac{1}{2}) = 2\pi^2`$.)

**Exact Dimensionless Factorization.** For $`\xi(r) = \frac{r e^{y(r)}}{\sqrt{L_0}} > 1`$, substitute $`\varepsilon = \frac{\sqrt{L_0}}{r}\eta`$ with $`\eta \in [1, \xi]`$ (so $`\varepsilon e^{-y} = \eta / \xi`$). Every power of $r$ factors out cleanly:

$$
\rho(r) = \frac{A c_\ell L_0^{\ell + 2}}{r^4}\, F_{k,\ell}\bigl(\xi(r)\bigr), \qquad
p(r) = \frac{A c_\ell L_0^{\ell + 2}}{(2\ell + 3)\, r^4}\, G_{k,\ell}\bigl(\xi(r)\bigr),
$$

where for $\xi \ge 1$ we define the dimensionless kinetic moment functions

$$
F_{k,\ell}(\xi) := \int_1^\xi \left(1 - \frac{\eta}{\xi}\right)^k \eta^2 (\eta^2 - 1)^{\ell + 1/2}\,d\eta, \qquad
G_{k,\ell}(\xi) := \int_1^\xi \left(1 - \frac{\eta}{\xi}\right)^k (\eta^2 - 1)^{\ell + 3/2}\,d\eta,
$$

and $`F_{k,\ell}(\xi) = G_{k,\ell}(\xi) = 0`$ for $\xi \le 1$.

**Lemma 1.1 (Monotonicity, Regularity, and Exact Trace-Free Identity).** Let $k \ge 0$, $\ell \ge -\frac{1}{2}$, and set $q := k + \ell + \frac{3}{2} \ge 1$.
1. Both $`F_{k,\ell}`$ and $`G_{k,\ell}`$ vanish identically on $`(-\infty, 1]`$, are strictly increasing and real-analytic on $`(1, \infty)`$, and satisfy near $\xi \to 1^+$:

   ```math
   F_{k,\ell}(\xi) = C_F (\xi - 1)^q\bigl(1 + O(\xi - 1)\bigr), \qquad G_{k,\ell}(\xi) = C_G (\xi - 1)^{q+1}\bigl(1 + O(\xi - 1)\bigr)
   ```

   with $`C_F = 2^{\ell + 1/2} B(k+1, \ell+\frac{3}{2}) > 0`$ and $`C_G = 2^{\ell + 3/2} B(k+1, \ell+\frac{5}{2}) > 0`$. Consequently, $`F_{k,\ell} \in C^{0,1}_{\mathrm{loc}}(\mathbb{R})`$ and $`G_{k,\ell} \in C^{1,1}_{\mathrm{loc}}(\mathbb{R})`$ for $q = 1$, whereas whenever $`q > 1`$, $`F_{k,\ell} \in C^{1, \min(q-1, 1)}_{\mathrm{loc}}(\mathbb{R})`$ and $`G_{k,\ell} \in C^{2, \min(q-1, 1)}_{\mathrm{loc}}(\mathbb{R})`$ with $`F'_{k,\ell}(1) = G'_{k,\ell}(1) = G''_{k,\ell}(1) = 0`$.
2. For all $`\xi > 1`$,

   ```math
   \frac{d}{d\xi}\!\left(\frac{G_{k,\ell}(\xi)}{\xi}\right) = \frac{2\ell + 3}{\xi^2}\, F_{k,\ell}(\xi), \qquad \text{equivalently} \qquad G'_{k,\ell}(\xi) = \frac{G_{k,\ell}(\xi) + (2\ell + 3) F_{k,\ell}(\xi)}{\xi}.
   ```

3. For $\ell = -\frac{1}{2}$ and any $k \ge 0$, writing $`a := 1 - \frac{1}{\xi} \in [0, 1)`$, both integrals evaluate in elementary closed form:

   ```math
   F_{k, -1/2}(\xi) = \xi^3 a^{k+1}\!\left(\frac{1}{k+1} - \frac{2a}{k+2} + \frac{a^2}{k+3}\right), \qquad
   G_{k, -1/2}(\xi) = \frac{2\xi^3 a^{k+2}}{k+1}\!\left(\frac{1}{k+2} - \frac{a}{k+3}\right).
   ```

   In particular, for $k = 0$ and $\ell = -\frac{1}{2}$, they are exact cubic polynomials:

   ```math
   F_{0, -1/2}(\xi) = \frac{\xi^3 - 1}{3}, \qquad G_{0, -1/2}(\xi) = \frac{\xi^3 - 3\xi + 2}{3} = \frac{(\xi - 1)^2(\xi + 2)}{3}.
   ```

*Proof.* (1) Substituting $`\eta = 1 + (\xi - 1)t`$, $`t \in [0, 1]`$, gives

$$
F_{k,\ell}(\xi) = (\xi - 1)^q \xi^{-k} \int_0^1 (1 - t)^k t^{\ell+1/2}\bigl(1 + (\xi - 1)t\bigr)^2 \bigl(2 + (\xi - 1)t\bigr)^{\ell+1/2}\,dt,
$$

$$
G_{k,\ell}(\xi) = (\xi - 1)^{q+1} \xi^{-k} \int_0^1 (1 - t)^k t^{\ell+3/2}\bigl(2 + (\xi - 1)t\bigr)^{\ell+3/2}\,dt,
$$

from which strict positivity, strict monotonicity, real-analyticity on $`(1, \infty)`$, and exact leading behavior as $\xi \to 1^+$ follow immediately.
(2) For $`k > 0`$, differentiating under the integral sign yields

$$
\frac{d}{d\xi}\!\left(\frac{G_{k,\ell}(\xi)}{\xi}\right) = \frac{1}{\xi^2} \int_1^\xi \left[-\left(1 - \frac{\eta}{\xi}\right)^k + \frac{k\eta}{\xi}\left(1 - \frac{\eta}{\xi}\right)^{k-1}\right](\eta^2 - 1)^{\ell+3/2}\,d\eta.
$$

Noting that the bracketed factor is $`\frac{d}{d\eta}\!\left[-\eta\left(1 - \frac{\eta}{\xi}\right)^k\right]`$ and integrating by parts (boundary terms vanish at $\eta = 1$ and $`\eta = \xi`$) gives $`\frac{2\ell + 3}{\xi^2}\int_1^\xi (1 - \eta/\xi)^k \eta^2 (\eta^2 - 1)^{\ell+1/2}\,d\eta = \frac{2\ell + 3}{\xi^2} F_{k,\ell}(\xi)`$. For $k = 0$, direct differentiation plus integration by parts on $`\int_1^\xi (\eta^2 - 1)^{\ell+3/2}\,d\eta`$ yields the same identity.
(3) For $\ell = -\frac{1}{2}$, substitute $`u = 1 - \eta/\xi \in [0, a]`$ ($`\eta = \xi(1 - u)`$, $`d\eta = -\xi\,du`$) to obtain $`F_{k,-1/2}(\xi) = \xi^3 \int_0^a u^k (1 - u)^2\,du`$ and $`G_{k,-1/2}(\xi) = F_{k,-1/2}(\xi) - \xi \int_0^a u^k\,du`$; using $1 - \xi^{-2} = 2a - a^2$ simplifies $`G_{k,-1/2}(\xi)`$ to the stated form. $\square$

### 1.3 Reduction to a Single-Parameter 2D ODE System

On $`[0, R_0]`$ where $`R_0 := \sqrt{L_0} e^{-y_0} > 0`$, the spacetime is flat Minkowski vacuum with $`m(r) = 0`$, $`\lambda(r) = 0`$, $`y(r) = y_0`$, and $`\xi(r) = r/R_0 \le 1`$ (strictly $`< 1`$ on $`[0, R_0)`$). For $`r \ge R_0`$, introduce the dimensionless logarithmic radius, local compactness, and dimensionless coupling parameter:

$$
t := \ln\!\left(\frac{r}{R_0}\right) \ge 0, \qquad w(t) := \frac{2m(R_0 e^t)}{R_0 e^t}, \qquad \kappa := \frac{4\pi A c_\ell L_0^{\ell + 2}}{R_0^2} = 4\pi A c_\ell L_0^{\ell + 1} e^{2 y_0} > 0.
$$

Writing $`s(t) := \kappa e^{-2t}`$, we have $`4\pi r^2 \rho(r) = s(t) F_{k,\ell}(\xi)`$ and $`4\pi r^2 p(r) = \frac{s(t)}{2\ell + 3} G_{k,\ell}(\xi)`$. Using $\frac{d}{dt} = r \frac{d}{dr}$, we obtain:
- $`\frac{dw}{dt} = r \frac{d}{dr}\!\left(\frac{2m}{r}\right) = 2m'(r) - \frac{2m(r)}{r} = 8\pi r^2 \rho(r) - w = 2 s(t) F_{k,\ell}(\xi) - w`$,
- $`\frac{1}{\xi}\frac{d\xi}{dt} = r\gamma'(r) = 1 + r y'(r) = 1 - \frac{4\pi r^2 p(r) + \frac{1}{2}w}{1 - w} = \frac{2 - 3w - \frac{2}{2\ell + 3} s(t) G_{k,\ell}(\xi)}{2(1 - w)}`$.

Thus the entire four-parameter $`(A, E_0, L_0, y_0)`$ space at fixed $`(k, \ell)`$ collapses by exact scaling invariance to the **single-parameter two-dimensional IVP** on $t \ge 0$:

$$
\begin{cases}
\displaystyle \frac{dw}{dt} = 2\kappa e^{-2t}\, F_{k,\ell}(\xi) - w, \\[8pt]
\displaystyle \frac{d\xi}{dt} = \xi\,\frac{2 - 3w - \frac{2}{2\ell + 3}\kappa e^{-2t}\, G_{k,\ell}(\xi)}{2(1 - w)},
\end{cases}
\qquad w(0) = 0, \quad \xi(0) = 1.
\tag{1.1}
$$

Conversely, for **any** $`(k, \ell)`$ and **any** $`\kappa > 0`$, one recovers an exact AFT (2.12) configuration with $A = 1$ and $`L_0 = 1`$ simply by setting

$$
y_0 = \frac{1}{2}\ln\!\left(\frac{\kappa}{4\pi c_\ell}\right), \qquad R_0 = e^{-y_0} = \sqrt{\frac{4\pi c_\ell}{\kappa}}.
$$

---

## 2. Regular Vacuum Matching, Exterior Gap, and Global Compactness Criterion

**Proposition 2.1 (Sufficient Condition for an Isolated Asymptotically Flat Photon Shell with $`\Gamma < \frac{4}{5}`$).**
Fix $k \ge 0$, $\ell \ge -\frac{1}{2}$, and $`\kappa > 0`$. Suppose $`(w(t), \xi(t))`$ solves (1.1) on $`[0, t_1]`$ for some $`t_1 \in (0, \infty)`$ such that:
1. $`0 \le w(t) < \Gamma_{\max} < \frac{4}{5}`$ for all $`t \in [0, t_1]`$;
2. $`\xi(t) > 1`$ for all $`t \in (0, t_1)`$, and $`\xi(t_1) = 1`$;
3. $`w_1 := w(t_1) > \frac{2}{3}`$.

Choose any $`A > 0, L_0 > 0`$ and set $`R_0 := \sqrt{\frac{4\pi A c_\ell L_0^{\ell+2}}{\kappa}}`$, $`y_0 := \ln(\sqrt{L_0}/R_0)`$, $`R_1 := R_0 e^{t_1}`$, and $`M := \frac{1}{2} w_1 R_1`$. Define

$$
E_0 := \frac{\sqrt{L_0(1 - w_1)}}{R_1} > 0, \qquad \mu_0 := \ln\!\left(\frac{R_0}{R_1}\sqrt{1 - w_1}\right) < 0,
$$

and construct the global static spherically symmetric spacetime $`(g, f)`$ on $`[0, \infty)`$ by:
- **Interior vacuum** ($`0 \le r \le R_0`$): $`m(r) = 0`$, $`\lambda(r) = 0`$, $`\mu(r) = \mu_0`$, $f \equiv 0$;
- **Occupied photon shell** ($`R_0 \le r \le R_1`$): $`m(r) = \frac{1}{2} r w(\ln(r/R_0))`$, $`e^{-2\lambda(r)} = 1 - \frac{2m(r)}{r}`$, $`\mu(r) = \ln E_0 - y(r)`$ where $`y(r) = \ln\!\bigl(\frac{\sqrt{L_0}}{r}\xi(\ln(r/R_0))\bigr)`$, and $`f(x, v) = A(1 - E/E_0)_+^k (L - L_0)_+^\ell`$;
- **Exterior Schwarzschild vacuum** ($`r \ge R_1`$): $`m(r) = M`$, $`e^{-2\lambda(r)} = e^{2\mu(r)} = 1 - \frac{2M}{r}`$, $f \equiv 0$.

Then $`(g, f)`$ is a nontrivial static, spherically symmetric, asymptotically flat solution of the massless Einstein–Vlasov system with regular center, finite $`L^1(\mathbb{R}^6)`$ phase-space density, and single occupied bound-characteristic photon shell supported on $`[R_0, R_1]`$, satisfying:
1. **Isolated bound characteristic component & open exterior vacuum gap:** In the Schwarzschild exterior $`r > R_1`$, the characteristic function $`\xi_S(r) := \frac{E_0 r e^{-\mu(r)}}{\sqrt{L_0}} = \frac{r}{R_1}\sqrt{\frac{1 - w_1}{1 - w_1 R_1/r}}`$ satisfies $`\xi_S(r) < 1`$ for all $`r \in (R_1, R_{\mathrm{re}})`$, where

   ```math
   \frac{R_{\mathrm{re}}}{R_1} = \frac{-1 + \sqrt{\frac{1 + 3 w_1}{1 - w_1}}}{2} > 1.
   ```

   Consequently, no null geodesic with $`E < E_0`$ and $`L > L_0`$ can enter $`(0, R_0)`$ or $`(R_1, R_{\mathrm{re}})`$, so $`\mathcal{B} := \{(x, v) \in \mathcal{P} : R_0 \le |x| \le R_1,\; E < E_0,\; L > L_0\}`$ is an invariant bound-characteristic component disconnected from the unoccupied exterior component $`|x| \ge R_{\mathrm{re}}`$, and $f$ solves the massless Vlasov equation globally on $\mathcal{P}$.
2. **Regularity:** Setting $q := k + \ell + \frac{3}{2} \ge 1$, the stress-energy moments satisfy $`\rho, p_T \in C^{0,1}([0,\infty))`$, $`p \in C^1([0,\infty))`$ and metric $`\lambda \in C^1([0,\infty))`$, $`\mu \in C^2([0,\infty))`$ when $q = 1$; and whenever $`q > 1`$,

   ```math
   \rho, p_T \in C^{1, \min(q-1, 1)}([0, \infty)), \quad p \in C^{2, \min(q-1, 1)}([0, \infty)), \quad \lambda \in C^{2, \min(q-1, 1)}([0, \infty)), \quad \mu \in C^{3, \min(q-1, 1)}([0, \infty)),
   ```

   with $`\rho, p, p_T`$ and all existing derivatives vanishing at both vacuum boundaries $`R_0`$ and $`R_1`$.
3. **Global compactness bound:**

   ```math
   \Gamma := \sup_{r > 0} \frac{2m(r)}{r} = \max_{t \in [0, t_1]} w(t) \le \Gamma_{\max} < \frac{4}{5}.
   ```

*Proof.*
- *Metric continuity and asymptotic flatness:* At $`r = R_0`$, $`\xi(0) = 1`$ gives $`y(R_0) = \ln(\sqrt{L_0}/R_0) = y_0`$, so $`\mu(R_0^+) = \ln E_0 - y_0 = \ln(\frac{R_0}{R_1}\sqrt{1-w_1}) = \mu_0 = \mu(R_0^-)`$, and $`m(R_0^+) = 0 = m(R_0^-)`$, $`\lambda(R_0^+) = 0 = \lambda(R_0^-)`$. At $`r = R_1`$, $`\xi(t_1) = 1`$ gives $`y(R_1^-) = \ln(\sqrt{L_0}/R_1)`$, hence $`\mu(R_1^-) = \ln E_0 - \ln(\sqrt{L_0}/R_1) = \frac{1}{2}\ln(1 - w_1) = \frac{1}{2}\ln(1 - 2M/R_1) = \mu(R_1^+)`$, and $`m(R_1^-) = \frac{1}{2} w_1 R_1 = M = m(R_1^+)`$, matching $`\lambda(R_1^-) = \lambda(R_1^+)`$. For $`r \ge R_1`$, $`e^{2\mu(r)} = e^{-2\lambda(r)} = 1 - 2M/r \to 1`$ as $r \to \infty$, giving asymptotic flatness.
- *Regularity across $`R_0`$ and $`R_1`$:* Because $`\dot\xi(0) = 1 > 0`$ and $`\dot\xi(t_1) = \frac{2 - 3 w_1}{2(1 - w_1)} < 0`$ (since $`w_1 > \frac{2}{3}`$ and $`G_{k,\ell}(1) = 0`$), $`\xi(r) - 1`$ vanishes linearly as $`r \to R_0^+`$ and as $`r \to R_1^-`$. By Lemma 1.1(1), $`\rho(r)`$ and $`p_T(r)`$ vanish like $`|r - R_i|^q`$ and $`p(r)`$ like $`|r - R_i|^{q+1}`$ at $`R_i \in \{R_0, R_1\}`$. From $m' = 4\pi r^2 \rho$, $`\lambda' = e^{2\lambda}(4\pi r \rho - m/r^2)`$, and $`\mu' = e^{2\lambda}(4\pi r p + m/r^2)`$, each metric derivative matches continuously across $`R_0`$ and $`R_1`$ to the stated order ($`C^1`$ for $\lambda$, $C^2$ for $\mu$ when $q = 1$; $`C^{2,\min(q-1,1)}`$ for $\lambda$, $`C^{3,\min(q-1,1)}`$ for $\mu$ when $`q > 1`$). Furthermore, on $`[R_0, R_1]`$ the particle number density $`\int_{\mathbb{R}^3} f\,d^3v`$ has the convergent inner $`L`$-integral $`B(\ell+1, \frac{1}{2}) < \infty`$ (since $`\ell \ge -\frac{1}{2} > -1`$) and bounded $`\varepsilon`$-integral, so $`f \in L^1(\mathbb{R}^6)`$.
- *Exterior vacuum gap & Vlasov invariance:* Writing $`z := r / R_1 > 1`$, we have the exact algebraic factorization

  ```math
  \xi_S(z R_1)^2 - 1 = \frac{z^2(1 - w_1) - (1 - w_1 / z)}{1 - w_1 / z} = \frac{(z - 1)\bigl[(1 - w_1) z^2 + (1 - w_1) z - w_1\bigr]}{z(1 - w_1 / z)}.
  ```

  At $z = 1$, the quadratic factor $`P(z) := (1 - w_1) z^2 + (1 - w_1) z - w_1`$ equals $`2 - 3 w_1 < 0`$ precisely because $`w_1 > \frac{2}{3}`$. Since $`1 - w_1 > 0`$, $`P(z)`$ has a unique root $`z_{\mathrm{re}} > 1`$, namely $`z_{\mathrm{re}} = \frac{-1 + \sqrt{(1 + 3w_1)/(1 - w_1)}}{2} > 1`$, and $`P(z) < 0`$ on $`[1, z_{\mathrm{re}})`$. Thus $`\xi_S(r) < 1`$ throughout $`(R_1, R_{\mathrm{re}})`$. Along any null geodesic with conserved $`(E, L)`$ satisfying $`E < E_0`$ and $`L > L_0`$, the radial momentum satisfies

  ```math
  w_{\mathrm{rad}}^2 = e^{-2\mu(r)} E^2 - \frac{L}{r^2} \ge 0 \implies \xi(r) = \frac{E_0 r e^{-\mu(r)}}{\sqrt{L_0}} \ge \frac{E_0}{E}\sqrt{\frac{L}{L_0}} > 1,
  ```

  so the characteristic cannot leave $`[R_0, R_1]`$. Hence $`f = A(1 - E/E_0)_+^k (L - L_0)_+^\ell \cdot \mathbf{1}_{[R_0, R_1]}(|x|)`$ is constant along every null geodesic and solves the static massless Vlasov equation everywhere.
- *Global supremum:* On $`[0, R_0]`$, $`\frac{2m(r)}{r} = 0`$. On $`[R_0, R_1]`$, $`\frac{2m(r)}{r} = w(\ln(r/R_0)) \le \Gamma_{\max}`$. On $`[R_1, \infty)`$, $`m(r) = M`$ is constant, so $`\frac{2m(r)}{r} = \frac{2M}{r} \le \frac{2M}{R_1} = w_1 \le \max_{t \in [0, t_1]} w(t) \le \Gamma_{\max}`$. Hence $`\Gamma = \sup_{r > 0} \frac{2m(r)}{r} = \max_{t \in [0, t_1]} w(t) \le \Gamma_{\max} < \frac{4}{5}`$. $\square$

---

## 3. Rigorous Interval-Arithmetic Validation Methodology

To verify hypotheses (1)–(3) of Proposition 2.1 with mathematical rigor (no floating-point trust), we use outward-rounded interval arithmetic (`mpmath.iv`) together with three elementary, self-contained analytical theorems.

### 3.1 Picard–Lindelöf A Priori Rough Enclosure

Consider an ODE $`\dot{Y}(t) = \Phi(t, Y(t))`$ on $`[t_j, t_j + h]`$ with $\Phi$ continuous and locally Lipschitz in $Y$ on an open set $\Omega \subset \mathbb{R}^2$, and suppose $`Y(t_j) \in Y^{(j)} \subset \Omega`$.

**Lemma 3.1 (Rough Enclosure).** Let $B \subset \Omega$ be a compact rectangle and $`\mathbf{\Phi}([t_j, t_j + h], B)`$ an inclusion-isotone interval extension of $\Phi$. If

$$
Y^{(j)} + [0, h] \cdot \mathbf{\Phi}\bigl([t_j, t_j + h], B\bigr) \subset \operatorname{int}(B),
$$

then the unique solution $`Y(t)`$ exists on $`[t_j, t_j + h]`$ and satisfies $`Y(t) \in B`$ for all $`t \in [t_j, t_j + h]`$.

*Proof.* Since $`Y(t_j) \in Y^{(j)} \subset \operatorname{int}(B)`$, by continuity $`Y(t) \in \operatorname{int}(B)`$ on $`[t_j, t_j + \varepsilon)`$ for small $`\varepsilon > 0`$. Suppose for contradiction that $`t^* := \inf\{t \in [t_j, t_j + h] : Y(t) \notin \operatorname{int}(B)\} \le t_j + h`$. Then $`Y(\tau) \in B`$ for all $`\tau \in [t_j, t^*]`$, so by the Fundamental Theorem of Calculus and the Mean Value Theorem for integrals,

$$
Y(t^*) = Y(t_j) + \int_{t_j}^{t^*} \Phi(\tau, Y(\tau))\,d\tau \in Y^{(j)} + (t^* - t_j)\,\mathbf{\Phi}\bigl([t_j, t_j + h], B\bigr) \subset \operatorname{int}(B),
$$

contradicting $`Y(t^*) \in \partial B`$. $\square$

### 3.2 Lohner-QR Mean-Value Order-$`N`$ Taylor Propagation

Suppose $`Y(t_j)`$ is enclosed in the affine QR representation $`Y(t_j) \in \hat{y}_j + Q_j r_j \subseteq Y^{(j)}`$, where $`\hat{y}_j \in \mathbb{R}^2`$ is a point vector, $`Q_j \in \mathbb{R}^{2\times 2}`$ is an invertible point matrix, and $`r_j \subset \mathbb{R}^2`$ is a small interval box. Let $`B_j`$ be a rough enclosure on $`[t_j, t_j + h]`$ certified by Lemma 3.1.

**Lemma 3.2 (Lohner-QR Order-$`N`$ Taylor Step).** Assume $\Phi$ is $C^{N-1}$ on $`[t_j, t_j + h] \times B_j`$ ($`N \ge 2`$), and define the exact Taylor coefficient maps $`T_0(t, Y) := Y`$, $`T_1(t, Y) := \Phi(t, Y)`$, and $`T_m(t, Y) := \frac{1}{m!}\frac{d^m Y}{dt^m}\big|_{(t, Y)}`$ for $m = 1, \dots, N$. Set $`P_h(Y) := \sum_{m=0}^{N-1} T_m(t_j, Y)\,h^m`$. Then for every point $`Y_0 = \hat{y}_j + Q_j u_0`$ ($`u_0 \in r_j`$), the solution at $`t_{j+1} = t_j + h`$ satisfies

$$
Y(t_{j+1}) \in \hat{y}_{j+1} + Q_{j+1} r_{j+1},
$$

where:
1. $`y_c := P_h(\hat{y}_j) + \mathbf{T}_N([t_j, t_j + h], B_j)\,h^N`$ is split as $`y_c = \hat{y}_{j+1} + z`$ with $`\hat{y}_{j+1} \in \mathbb{R}^2`$ a point midpoint and $`z := y_c - \hat{y}_{j+1}`$;
2. $`\mathbf{J} := D_Y \mathbf{P}_h(Y^{(j)})`$ is an interval enclosure of the $2 \times 2$ Jacobian of $`P_h`$ over the convex box $`Y^{(j)}`$;
3. $`Q_{j+1} \in \mathbb{R}^{2\times 2}`$ is any invertible point matrix (chosen near-orthogonal to the columns of $`\mathbf{J} Q_j`$), $`\mathbf{Q}_{j+1}^{-1}`$ is a rigorous interval enclosure of $`Q_{j+1}^{-1}`$, and

   ```math
   r_{j+1} := \bigl(\mathbf{Q}_{j+1}^{-1}(\mathbf{J} Q_j)\bigr) r_j + \mathbf{Q}_{j+1}^{-1} z.
   ```

*Proof.* By Taylor's theorem with Lagrange remainder applied componentwise to $`Y(\cdot)`$ on $`[t_j, t_j + h]`$, there exist $`\tau_1, \tau_2 \in [t_j, t_j + h]`$ with $`Y(\tau_i) \in B_j`$ such that $`Y_i(t_{j+1}) = P_{h, i}(Y_0) + T_{N, i}(\tau_i, Y(\tau_i))\,h^N`$. Applying the Mean Value Theorem to each $C^1$ component $`P_{h, i}`$ along the line segment from $`\hat{y}_j`$ to $`Y_0 \in Y^{(j)}`$ gives $`\zeta_i \in Y^{(j)}`$ with $`P_{h, i}(Y_0) = P_{h, i}(\hat{y}_j) + \nabla_Y P_{h, i}(\zeta_i)\cdot (Q_j u_0)`$. Letting $A$ be the $2\times 2$ real matrix with rows $`\nabla_Y P_{h, i}(\zeta_i)`$, we have $A \in \mathbf{J}$, and writing $`Y(t_{j+1}) = \hat{y}_{j+1} + Q_{j+1}\bigl[Q_{j+1}^{-1}(A Q_j) u_0 + Q_{j+1}^{-1}(y_{\mathrm{rem}} - \hat{y}_{j+1})\bigr]`$ yields the exact inclusion $`Y(t_{j+1}) \in \hat{y}_{j+1} + Q_{j+1} r_{j+1}`$ by inclusion isotonicity of interval arithmetic. $\square$

For $N = 8$ on the cubic-polynomial system ($`k = 0, \ell = -\frac{1}{2}`$), exact Taylor coefficients $`T_0, \dots, T_8`$ and exact Jacobians $`D_Y T_m`$ are computed via Cauchy products and forward-mode automatic differentiation. For $`q > 1`$ ($`C^1`$ physical vector field across $`\xi = 1`$), we use **Order-2** ($`N = 2`$, requiring only $`\Phi, \Phi_t, D_Y \Phi`$, which are continuous across $`\xi = 1`$) near the boundaries $\xi \le 1.008$, and **Order-6** ($`N = 6`$, using J.C.P. Miller's exact power-series recurrence $`(a^\alpha)_m = \frac{1}{m a_0}\sum_{j=1}^m ((\alpha+1)j - m) a_j (a^\alpha)_{m-j}`$) on the strictly analytic interior $`\xi > 1.008`$. All grid step sizes are exact dyadic rationals ($`h = 2^{-9}`$ for Theorem 1; $`h_{\mathrm{bdry}} = 2^{-12}`$, $`h_{\mathrm{int}} = 2^{-8}`$ for Theorems 2–4).

### 3.3 Exact Alternating-Series Enclosure for Fractional $`\ell \in (-\frac{1}{2}, 0)`$

When $`-\frac{1}{2} < \ell < 0`$, set $`\alpha := \ell + \frac{1}{2} \in (0, \frac{1}{2})`$ and $d := \xi - 1 \ge 0$. From the representation in Lemma 1.1(1),

$$
F_{k,\ell}(\xi) = d^q \xi^{-k} S_F(d), \qquad G_{k,\ell}(\xi) = d^{q+1} \xi^{-k} S_G(d),
$$

where expanding $`(2 + dt)^\alpha = 2^\alpha \sum_{n=0}^\infty \binom{\alpha}{n} 2^{-n} d^n t^n`$ and $`(2 + dt)^{\alpha+1} = 2^{\alpha+1}\sum_{n=0}^\infty \binom{\alpha+1}{n} 2^{-n} d^n t^n`$ and integrating term-by-term against $`(1-t)^k t^\alpha`$ gives

$$
S_F(d) = 2^\alpha \sum_{n=0}^\infty c_{F, n}\, d^n \Bigl(B_{k,\alpha}(n) + 2d\,B_{k,\alpha}(n+1) + d^2 B_{k,\alpha}(n+2)\Bigr), \qquad
S_G(d) = 2^{\alpha+1} \sum_{n=0}^\infty c_{G, n}\, d^n B_{k,\alpha}(n+1),
$$

with $`c_{F, n} := \binom{\alpha}{n} 2^{-n}`$, $`c_{G, n} := \binom{\alpha+1}{n} 2^{-n}`$, and $`B_{k,\alpha}(m) := B(k+1, \alpha + 1 + m) > 0`$.

**Lemma 3.3 (Leibniz Alternating-Series Enclosures for All Derivatives).** Let $`0 < \alpha < \frac{1}{2}`$, let $M \ge 8$ be an even integer, and let $0 \le r \le 6$. For all $d \ge 0$ satisfying $`M d < 2(M - r - 1)`$:
1. For each shift $s \in \{0, 1, 2\}$, the $`r`$-th normalized derivative series $`\sum_{n=r}^\infty \binom{n}{r} c_{F, n} B_{k,\alpha}(n+s) d^{n-r}`$ has $`c_{F, M} < 0`$, strictly alternates in sign for $n \ge M$, and has strictly decreasing term magnitudes; hence its tail for $n \ge M$ lies strictly inside $`\bigl[\binom{M}{r} c_{F, M} B_{k,\alpha}(M+s) d^{M-r},\; 0\bigr]`$ (and likewise for its derivative with respect to $`d`$).
2. The $`r`$-th normalized derivative series $`\sum_{n=r}^\infty \binom{n}{r} c_{G, n} B_{k,\alpha}(n+1) d^{n-r}`$ has $`c_{G, M} > 0`$, strictly alternates in sign for $n \ge M$, and has strictly decreasing term magnitudes; hence its tail for $n \ge M$ lies strictly inside $`\bigl[0,\; \binom{M}{r} c_{G, M} B_{k,\alpha}(M+1) d^{M-r}\bigr]`$ (and likewise for its derivative with respect to $`d`$).

*Proof.* For $`\alpha \in (0, \frac{1}{2})`$, $`c_{F, n+1}/c_{F, n} = -(n - \alpha)/(2(n+1)) < 0`$ for all $n \ge 1$ (with $`c_{F, 2} < 0`$, so $`c_{F, M} < 0`$ for even $`M \ge 2`$), and $`c_{G, n+1}/c_{G, n} = -(n - \alpha - 1)/(2(n+1)) < 0`$ for all $n \ge 2$ (with $`c_{G, 2} > 0`$, so $`c_{G, M} > 0`$ for even $`M \ge 4`$). Since $`B_{k,\alpha}(n+s)`$ is strictly decreasing in $n$, the ratio of consecutive term magnitudes in the $`r`$-th normalized derivative series (and its $`d`$-derivative, corresponding to $`r+1`$) satisfies for all $n \ge M$:

$$
\frac{\binom{n+1}{r}|c_{n+1}| B_{k,\alpha}(n+1+s) d}{\binom{n}{r}|c_n| B_{k,\alpha}(n+s)} < \frac{n + 1}{n + 1 - r}\cdot \frac{n}{2(n + 1)}\,d = \frac{n}{2(n + 1 - r)}\,d < \frac{M}{2(M - r - 1)}\,d < 1.
$$

By Leibniz's alternating series theorem, each remainder lies strictly between $0$ and its first omitted term ($`n = M`$). $\square$

With $`M = 22`$–$`24`$ and $`d \le 0.3 < 0.8`$ throughout our solutions, $`M d / (2(M - r - 1)) < 0.25 \ll 1`$ and the truncation error is below $10^{-24}$.

---

## 4. Main Refutation Theorems & Certified Counterexamples

### Theorem 1 (Elementary Cubic-Polynomial Counterexample, $k = 0$, $\ell = -\frac{1}{2}$, $`\kappa = 9`$)

For $k = 0$, $\ell = -\frac{1}{2}$, and $\kappa = 9$ (realized with $A = 1$, $`L_0 = 1`$, $`y_0 = \frac{1}{2}\ln\!\frac{9}{8\pi^3} \approx -1.658203311`$, $`R_0 = \sqrt{\frac{8\pi^3}{9}} \approx 5.249869982`$), the dimensionless ODE (1.1) on the occupied shell ($`\xi \ge 1`$) is the pure rational cubic-polynomial system

$$
\frac{dw}{dt} = 6 e^{-2t}(\xi^3 - 1) - w, \qquad
\frac{d\xi}{dt} = \xi\,\frac{2 - 3w - 3 e^{-2t}(\xi^3 - 3\xi + 2)}{2(1 - w)}, \qquad w(0) = 0,\; \xi(0) = 1.
\tag{4.1}
$$

Integrating the real-analytic system (4.1) via Lemmas 3.1–3.2 in 50-digit `mpmath.iv` interval arithmetic with Order $N = 8$ and step $h = 2^{-9}$ (347 steps, verified in `verify_all.py` Section 2) certifies:
1. **Immediate shell entry:** On $`[0, 2^{-9}]`$, the rough enclosure $`B_0`$ satisfies $`\dot\xi(B_0) > 0`$, proving $`\xi(t) > 1`$ for all $`t \in (0, 2^{-9}]`$.
2. **Positivity on $`(0, t_1)`$ and unique termination:** For every intermediate step $1 \le j \le 346$, $`B_j`$ satisfies $`\xi > 1`$ and $`w < 0.7859 < 1`$. On the crossing step $`[t_{347}, t_{347} + 2^{-9}]`$, $`\xi(t_{347}) > 1`$, $`\xi(t_{347} + 2^{-9}) < 1`$, and $`\dot\xi(B_{347}) < 0`$. By the Intermediate Value Theorem and interval bisection of the Order-8 Taylor map, there is a unique $`t_1 \in [0.6781612450477,\; 0.67816124504861]`$ with $`\xi(t_1) = 1`$ and $`\xi(t) > 1`$ on $`(0, t_1)`$. Because $`\xi(t) \ge 1`$ on $`[0, t_1]`$, the analytic solution of (4.1) coincides identically with the exact massless Einstein–Vlasov solution on $`[0, t_1]`$.
3. **Exterior vacuum gap & global compactness:** At $`t_1`$,

   ```math
   w_1 = w(t_1) \in [0.69197011763313,\; 0.69197011763378] > \frac{2}{3}, \qquad
   \frac{R_{\mathrm{re}}}{R_1} \in [1.0800121123369,\; 1.0800121123391] > 1,
   ```

   and subdividing the rough-enclosure peak steps into 32 subintervals certifies

   ```math
   \Gamma = \sup_{r > 0} \frac{2m(r)}{r} \in [0.78584543980751,\; 0.78584610474004] < \frac{4}{5},
   ```

   with certified margin $\frac{4}{5} - \Gamma \ge 0.014153895$.

By Proposition 2.1, this yields a regular, asymptotically flat static photon shell with $`E_0 \in [0.0536569756, 0.0536569758]`$ (for $`A = 1, L_0 = 1`$), $`M \in [3.578718832, 3.578718834]`$, central lapse $`e^{\mu_0} \in [0.28169214603, 0.28169214605]`$ ($`Z_c \approx 2.54997`$), $`u_1/M^2 = 4/(w_1^2(1-w_1)) \in [27.120173349, 27.1201733491] > 27`$, finite continuous stress moments $`\rho, p_T \in C^{0,1}([0,\infty))`$, $`p \in C^1([0,\infty))`$, and metric $`\lambda \in C^1([0,\infty))`$, $`\mu \in C^2([0,\infty))`$, refuting Conjecture 1.1. $\square$

---

### Theorems 2, 3, and 4 ($`C^1`$-Matter / $`C^2`$-Metric, Strictly Interior, and AFT Fig. 3 Starred Counterexamples)

Because AFT (2017) Definition 3.1 and Proposition 3.6 state continuous differentiability of the matter quantities $`\rho, p, p_T`$ across the shell boundaries (which holds whenever $`q = k + \ell + \frac{3}{2} > 1`$), we also apply the Hybrid Order-6/Order-2 Lohner-QR certifier (Lemmas 3.1–3.3, 35-digit `mpmath.iv`, exact dyadic steps $`h_{\mathrm{bdry}} = 2^{-12}`$, $`h_{\mathrm{int}} = 2^{-8}`$, verified in `verify_all.py` Section 3) to four $`q > 1`$ equilibria:

| Label | $`(k, \ell)`$ | Coupling $\kappa$ | $q = k+\ell+\frac{3}{2}$ | Regularity of $`(\rho, p, \lambda, \mu)`$ | Certified $`\Gamma = \sup_{r>0} \frac{2m(r)}{r}`$ | Margin $\frac{4}{5} - \Gamma \ge$ | Certified $`w(R_1) = \frac{2M}{R_1}`$ | Certified $`R_{\mathrm{re}} / R_1`$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CE1 (Thm 1)** | $`(0, -\frac{1}{2})`$ | $9$ | $1$ | $`(C^{0,1}, C^1, C^1, C^2)`$ | $`[0.78584544,\; 0.78584611]`$ | $0.01415389$ | $`[0.69197011,\; 0.69197012]`$ | $`[1.0800121,\; 1.0800122]`$ |
| **CE2a (Thm 2a)** | $`(\frac{1}{4}, -\frac{1}{2})`$ | $\frac{37}{2}$ | $\frac{5}{4}$ | $`(C^{1,1/4}, C^{2,1/4}, C^{2,1/4}, C^{3,1/4})`$ | $`[0.79346617,\; 0.79358561]`$ | $0.00641439$ | $`[0.69693715,\; 0.69730377]`$ | $`[1.0967609,\; 1.0980119]`$ |
| **CE2b (Thm 2b)** | $`(\frac{1}{2}, -\frac{1}{2})`$ | $\frac{71}{2}$ | $\frac{3}{2}$ | $`(C^{1,1/2}, C^{2,1/2}, C^{2,1/2}, C^{3,1/2})`$ | $`[0.79918257,\; 0.79931132]`$ | $0.00068868$ | $`[0.69177703,\; 0.69197162]`$ | $`[1.0793684,\; 1.0800172]`$ |
| **CE3 (Thm 3)** | $`(\frac{1}{5}, -\frac{2}{5})`$ | $\frac{39}{2}$ | $\frac{13}{10}$ | $`(C^{1,3/10}, C^{2,3/10}, C^{2,3/10}, C^{3,3/10})`$ | $`[0.79533275,\; 0.79545281]`$ | $0.00454719$ | $`[0.69547582,\; 0.69567180]`$ | $`[1.0917950,\; 1.0924592]`$ |
| **CE4 (Thm 4)** | $`(0, -\frac{1}{10})`$ | AFT Fig. 3\* | $\frac{7}{5}$ | $`(C^{1,2/5}, C^{2,2/5}, C^{2,2/5}, C^{3,2/5})`$ | $`[0.79926509,\; 0.79939089]`$ | $0.00060911$ | $`[0.68815155,\; 0.68834531]`$ | $`[1.0673818,\; 1.0680177]`$ |

In every row:
- On Step 0, $`\dot\xi(B_0) > 0`$ is certified, proving $`\xi(t) > 1`$ immediately after $t = 0$.
- For all steps before crossing, $`\xi > 1`$ and $`w < 0.8`$ are certified.
- Across the crossing steps where $`1 \in B[1]`$, $`\dot\xi(B) < 0`$ is certified throughout, transitioning from $`\xi > 1`$ strictly to $`\xi < 1`$ strictly, certifying a unique root $`t_1`$ with $`w(t_1) > \frac{2}{3}`$ and $`R_{\mathrm{re}}/R_1 > 1`$.
- **CE3** has strictly positive $`k = \frac{1}{5} > 0`$, strictly interior $`\ell = -\frac{2}{5} > -\frac{1}{2}`$, and $`q = 1.3 > 1`$, proving that the refutation is NOT a boundary artifact at $k = 0$ or $\ell = -\frac{1}{2}$ — it holds on an open 3-dimensional set in $`(k, \ell, \kappa)`$-space with globally $C^1$ stress-energy and $C^2$ metric!
- **CE4** uses the exact rational parameters of the starred cell `0.80*` in AFT (2017) Figure 3 ($`k = 0`$, $\ell = -\frac{1}{10}$, $`L_0 = \frac{1}{20}`$, $`y_0 = \frac{11}{50}`$, $A = 1$, giving $`\kappa = 4\pi c_{-1/10} (1/20)^{9/10} e^{11/25} \approx 17.560878`$). Its true global compactness lies in $`[0.799265, 0.799391] < \frac{4}{5}`$.

---

## 5. Independent Original-Coordinate Cross-Check & Why AFT (2017) Figure 3 Missed $`\Gamma < \frac{4}{5}`$

### 5.1 Direct Verification in AFT (2017) Equations (2.15)–(2.19)

As an independent check bypassing the dimensionless $`(t, w, \xi)`$ system entirely, `verify_all.py` Section 4 integrates AFT (2017) equations (2.15)–(2.19) directly in $`(r, m(r), y(r))`$ by evaluating the original $`\varepsilon`$-integrals for $`\rho(r)`$, $`p(r)`$, and $`p_T(r)`$ for CE1 ($`A = 1, L_0 = 1`$), CE3 ($`A = 1, L_0 = 1`$), and CE4 (exact AFT Fig. 3\* parameters):

- **CE1 ($`A = 1, L_0 = 1, y_0 = \frac{1}{2}\ln\frac{9}{8\pi^3}`$):** $`R_0 = 5.24986998`$, $`R_1 = 10.34356468`$, $M = 3.57871883$, $`E_0 = 0.05365698`$, $\Gamma = 0.7858454406$ (strictly inside certified interval), $`w(R_1) = 0.69197012`$, $`R_{\mathrm{re}} = 11.17117514`$, $`\max |\rho - p - 2p_T|/\rho = 4.34 \times 10^{-19}`$, max TOV (2.22) residual $= 4.86 \times 10^{-14}$.
- **CE3 ($`A = 1, L_0 = 1`$):** $`R_0 = 3.35173809`$, $`R_1 = 6.41757488`$, $M = 2.23189243$, $`E_0 = 0.08597705`$, $\Gamma = 0.7953370648$ (strictly inside certified interval), $`w(R_1) = 0.69555634`$, $`R_{\mathrm{re}} = 7.00842700`$, $`\max |\rho - p - 2p_T|/\rho = 8.67 \times 10^{-19}`$, max TOV residual $= 2.26 \times 10^{-12}$.
- **CE4 (AFT Fig. 3\*):** $`R_0 = 0.17944866`$, $`R_1 = 0.34453255`$, $M = 0.11855278$, $`E_0 = 0.36240680`$, $\Gamma = 0.7992828624$ (strictly inside certified interval), $`w(R_1) = 0.68819493`$, $`R_{\mathrm{re}} = 0.36779681`$, $`\max |\rho - p - 2p_T|/\rho = 3.54 \times 10^{-16}`$, max TOV residual $= 3.89 \times 10^{-10}$.

### 5.2 Structural Explanation of the Parameter Space and AFT Figure 3

Our dimensionless reduction $`\kappa = 4\pi A c_\ell L_0^{\ell + 1} e^{2 y_0}`$ immediately explains why the numerical table in Section 5 (Figure 3) of AFT (2017) suggested $\Gamma \ge 0.8$:

1. **Fixed-$`L_0`$ coupling inflation at negative $\ell$:** AFT fixed $k = 0$, $`L_0 = 0.05 < 1`$, and scanned $`y_0 \in [0.11, 0.43]`$ across $`\ell \in [-0.4, 0.2]`$. Because $`L_0 = 0.05 < 1`$, decreasing $\ell$ from $-0.1$ to $-0.4$ multiplied $`L_0^{\ell + 1}`$ by $0.05^{-0.3} \approx 2.46$ and increased $`c_\ell`$, pushing $\kappa$ far above the shell-formation threshold $`\kappa_{\min}(0, \ell)`$ (e.g., at $`\ell = -0.4, y_0 = 0.11`$, $`\kappa \approx 24.4 \gg \kappa_{\min}(0, -0.4) \approx 10.656`$, giving $`\Gamma \approx 0.847`$). Reaching $`\Gamma < 0.8`$ at $\ell = -0.4$ with $`L_0 = 0.05`$ simply requires $`y_0 < -0.25`$, outside their table range.
2. **Two-decimal rounding at the starred cell:** At the one entry in their table that did lie near the shell-formation threshold — $`\ell = -0.1, y_0 = 0.22`$, where $\kappa \approx 17.561$ is just above $`\kappa_{\min}(0, -0.1) \approx 17.417`$ — the true global compactness is $`\Gamma \approx 0.79928 < 0.8`$, which rounded to `0.80*` at two decimal places.
3. **True threshold landscape in the $`(k, \ell)`$-plane:** For each $`(k, \ell)`$, as $`\kappa \downarrow \kappa_{\min}(k, \ell)`$ (equivalently $`u_1/M^2 \downarrow 27`$, the fully filled potential well in Gundlach 2016's classification), $`\Gamma(k, \ell, \kappa)`$ decreases monotonically to a threshold value $`\Gamma_{\min}(k, \ell)`$, while as $\kappa \to \infty$ it increases to the universal thin-shell Buchdahl limit $\frac{8}{9}$. Our numerical exploration indicates that $`\Gamma_{\min}(k, \ell)`$ is minimized at the corner $`(k, \ell) = (0, -\frac{1}{2})`$ with $`\Gamma_{\min}(0, -\frac{1}{2}) \approx 0.7846`$, remains strictly below $\frac{4}{5}$ on a nonempty corner region near $`(0, -\frac{1}{2})`$ (roughly $`\ell \in [-\frac{1}{2}, -0.043]`$ at $k = 0$ and $`k \in [0, 0.59]`$ at $`\ell = -\frac{1}{2}`$), and rises above $\frac{4}{5}$ for all $k \ge 0, \ell \ge 0$ (e.g., $`\Gamma_{\min}(0, 0) \approx 0.80155 > \frac{4}{5}`$). Thus Conjecture 1.1 is unconditionally false on the stated domain $k \ge 0, \ell \ge -\frac{1}{2}$, even though a restricted conjecture requiring $\ell \ge 0$ (continuous $f$ in $`L`$) appears numerically compatible with $\Gamma \ge \frac{4}{5}$ and remains an interesting open question.

---

## References

1. H. Andréasson, D. Fajman, and M. Thaller, *Models for Self-Gravitating Photon Shells and Geons*, Annales Henri Poincaré **18** (2017), 681–705. DOI: `10.1007/s00023-016-0531-4`.
2. C. Gundlach, *The Einstein–Vlasov system in spherical symmetry: reduction of the equations of motion and classification of single-shell static solutions, in the limit of massless particles*, Physical Review D **94** (2016), 124046. arXiv: `1610.08908`.
