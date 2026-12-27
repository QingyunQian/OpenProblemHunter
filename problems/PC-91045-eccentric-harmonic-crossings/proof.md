# Complete Proof of the Joint Neighboring-Harmonic Crossing Law for Eccentric Binary Gravitational Waves (PC-91045)

## Main Result

**Theorem (Resolution: YES).**
For every integer $n \ge 1$ and eccentricity $e \in (0, 1)$, let $J_k = J_k(ne)$ be the ordinary Bessel function of the first kind and let the Peters–Mathews harmonic power be
$$
A_n(e) = J_{n-2} - 2e J_{n-1} + \frac{2}{n} J_n + 2e J_{n+1} - J_{n+2}, \qquad
B_n(e) = J_{n-2} - 2 J_n + J_{n+2},
$$
$$
g_n(e) = \frac{n^4}{32}\left[A_n(e)^2 + (1 - e^2) B_n(e)^2 + \frac{4}{3n^2} J_n(ne)^2\right], \qquad
F_n(e) = g_{n+1}(e) - g_n(e).
$$
For each $n \ge 2$, let $e_n$ be the smallest zero of $F_n$ in $(0, 1)$, and set $a_n = \big(n + \frac{1}{2}\big)(1 - e_n)^{3/2}$. Then both assertions of the joint crossing law hold unconditionally:

1. **Unique simple crossing for every $n \ge 5$:** For every integer $n \ge 5$, $F_n$ has **exactly one** zero $e_n \in (0, 1)$, and it is simple ($F_n'(e_n) > 0$).
2. **Strict monotonicity for every $n \ge 2$:** For every integer $n \ge 2$, both $e_{n+1} > e_n$ and $a_{n+1} > a_n$, equivalently
$$
1 < \frac{a_{n+1}}{a_n} < \frac{n + 3/2}{n + 1/2}.
$$

### Overview of the Proof Strategy

Prior work by Zhang and Cui (pinned commit `f393d7c2e0d88e448c7861947a9e04dc75acf1b7` of `eccentric-harmonic-crossings`) certified $1 \le n \le 256$ by exact rational Bernstein methods and proved both assertions asymptotically for sufficiently large $n$ via two separate contour-shift arguments without an explicit starting threshold.

We close the entire all-index problem with **zero gaps** at the sharp, explicit effective threshold **$n_0 = 100$**:

- **Part I (All real $m \ge 100.5$, covering all integers $n \ge 100$):** Instead of two separate contour integrals, we pass to **Olver's exact uniform Airy Liouville–Green representation** on the purely exponential half-line $\zeta \in [0, \infty)$ corresponding to $e \in (0, 1]$. We prove from first principles:
  1. Positivity of the Liouville potential $\psi(\zeta) > 0$ everywhere on $[0, \infty)$ (yielding the exact integral $V_1 = \int_0^\infty |\psi(\xi)|\xi^{-1/2}\,d\xi = \frac{1}{6}$), and certified total variation $V_2 = \int_0^\infty |A_1''(\xi) - \psi(\xi)A_1(\xi)|\xi^{-1/2}\,d\xi \le 0.0115$.
  2. Completely elementary analytical upper bounds on all four universal Airy integral kernels $M, M_{\mathrm{der}}, N, N_{\mathrm{der}}$ on $0 \le x \le y < \infty$, yielding self-contained Volterra Banach-contraction bounds on the 2-term Olver remainders $\varepsilon_2, \widetilde{\varepsilon}_2$ **and their exact $\nu$-derivatives** $\partial_\nu \varepsilon_2, \partial_\nu \widetilde{\varepsilon}_2$ uniformly for all $e \in (0, 1)$ and $\nu \ge 99.5$ ($|\Delta|, |\widetilde{\Delta}| \le 0.0155/\nu^3$, $|\partial_\nu \Delta| \le 0.055/\nu^4$, $|\partial_\nu \widetilde{\Delta}| \le 0.065/\nu^4$).
  3. **Region I** ($x = \nu^{2/3}\zeta \ge 3.0$, all the way to $e \to 0^+$): a 10-line elementary algebraic proof that $\nu\partial_\nu \ln g(\nu, e) \le -2.5 < 0$.
  4. **Regions II, Ib, III, IV** ($x \in [0, 3.10]$, $v \in [0, 99.5^{-2/3}]$): certified pure-interval arithmetic (`mpmath.iv`, using self-contained power-series Airy functions, exact rational power series in $d = 1-e^2$ with Cauchy circle bounds on $|d| = 0.50$, and 3rd-order Taylor/BiJet automatic differentiation) proving:
     - $\nu \partial_\nu \ln g(\nu, e) > 0$ on $x \in [0, 1.55]$ and $< 0$ on $x \in [2.00, 3.10]$ (forcing every zero of $\mathcal{F}(m, e) = g(m+\frac{1}{2}, e) - g(m-\frac{1}{2}, e)$ into $X = m^{2/3}\zeta \in (1.54, 2.02)$),
     - $m^{-1}\partial_e \mathcal{F}(m, e) > 0$ on $X \in [1.54, 2.02]$ (establishing a unique simple zero $e(m)$ for all $m \ge 100.5$),
     - $a(m) \in (1.60, 1.66)$ for all $m \ge 100.5$,
     - $\partial_v \widehat{\mathcal{F}}(v, a) < 0$ on $[1.60, 1.66] \times [0, 100.5^{-2/3}]$ where $\widehat{\mathcal{F}}(v, a) = m^{-1/3}\mathcal{F}(m, 1 - v a^{2/3})$ and $v = m^{-2/3}$ (proving $a'(m) > 0$ for all $m \ge 100.5$, hence $a_{n+1} > a_n$ for all $n \ge 100$),
     - $0 < a'(m) < a(m)/m$ for all $m \ge 100.5$ (proving $e'(m) > 0$ for all $m \ge 100.5$, hence $e_{n+1} > e_n$ for all $n \ge 100$).
- **Part II (All finite integers $1 \le n \le 100$):** Completely self-contained exact Python arbitrary-precision integer Bernstein polynomial and rational endpoint/curvature certification (plus independent 50-digit direct 5-order Bessel endpoint checks and 8 adverse-input tests), proving the exact crossing counts ($2, 3, 3, 3$ for $n = 1, 2, 3, 4$; $1$ for $5 \le n \le 100$), simplicity of all $107$ zeros, and strict inequalities $e_2 < e_3 < \dots < e_{100}$ and $a_2 < a_3 < \dots < a_{100}$.

Since $m = n + \frac{1}{2} \ge 100.5$ starts at $n = 100$, the continuous strict monotonicities $e'(m) > 0$ and $a'(m) > 0$ on $[100.5, \infty)$ immediately bridge $n = 100$ to $n = 101, 102, \dots$ with **zero gap**. All computational checks execute single-threaded in `verify_all.py` in under 25 seconds.

---

## Section 1. Exact Bessel Reduction and Continuous-Order Extension

Let $d = 1 - e^2 \in (0, 1)$ and $\lambda = \sqrt{d} \in (0, 1)$. For any integer $n \ge 1$ and $e \in (0, 1)$, set $J = J_n(ne)$ and $H = e J_n'(ne)$. Using the standard Bessel recurrences
$$
J_{n-1}(x) + J_{n+1}(x) = \frac{2n}{x} J_n(x), \qquad J_{n-1}(x) - J_{n+1}(x) = 2 J_n'(x)
$$
at $x = ne$, together with the shifted identities for $J_{n\pm 2}(ne)$, one obtains directly (and verifies to 40+ digits in Step 0 of `verify_all.py`):
$$
A_n(e) = \frac{4\lambda^2 H - 2(1 + \lambda^2) J / n}{e^2}, \qquad
B_n(e) = \frac{4\lambda^2 J - 4 H / n}{e^2}.
\tag{1.1}
$$
This extends $g_n(e)$ smoothly to all real $\nu \ge 1$ and $e \in (0, 1)$ via $J = J_\nu(\nu e)$, $H = e J_\nu'(\nu e)$:
$$
g(\nu, e) := \frac{\nu^4}{32 e^4}\left[\Big(4\lambda^2 H - \frac{2(1+\lambda^2)}{\nu} J\Big)^2 + \lambda^2 \Big(4\lambda^2 J - \frac{4}{\nu} H\Big)^2 + \frac{4 e^4}{3\nu^2} J^2\right].
\tag{1.2}
$$
For real $m \ge \frac{3}{2}$, define the centered comparison function
$$
\mathcal{F}(m, e) := g\!\left(m + \tfrac{1}{2}, e\right) - g\!\left(m - \tfrac{1}{2}, e\right),
\tag{1.3}
$$
so that $\mathcal{F}(n + \frac{1}{2}, e) = F_n(e)$ for every integer $n \ge 1$.

With $t = \ln e \in (-\infty, 0]$, Bessel's differential equation takes the first-derivative-free form
$$
\frac{d^2}{dt^2} J_\nu(\nu e^t) = \nu^2 (1 - e^{2t}) J_\nu(\nu e^t) = \nu^2 \lambda^2 J_\nu(\nu e^t),
\tag{1.4}
$$
and the first-order system is $e \partial_e J = \nu H$, $e \partial_e H = \nu \lambda^2 J$. Consequently, $\partial_e g(\nu, e)$ is an **exact** algebraic function of $(\nu, e, J, H)$ requiring no second derivatives of $J$.

---

## Section 2. Self-Contained Olver Uniform Airy Representation with Differentiated Error Bounds

For $e \in (0, 1)$ ($\lambda = \sqrt{1-e^2} \in (0, 1)$), define the strictly decreasing bijection $e \mapsto \zeta \in (0, \infty)$ by
$$
\eta(\lambda) := \operatorname{arctanh}\lambda - \lambda = \sum_{k=0}^\infty \frac{\lambda^{2k+3}}{2k+3} > 0, \qquad
\zeta := \left(\frac{3}{2}\eta(\lambda)\right)^{2/3} \in (0, \infty), \qquad
s := \sqrt{\zeta} = \left(\frac{3}{2}\eta(\lambda)\right)^{1/3}.
\tag{2.1}
$$
Then $\frac{d\zeta}{dt} = -\frac{\lambda}{s} < 0$, $\frac{d\lambda}{d\zeta} = \frac{(1-\lambda^2)s}{\lambda^2}$, and we define the positive amplitude factor
$$
\phi(\zeta) := \left(\frac{4\zeta}{\lambda^2}\right)^{1/4} = \sqrt{2}\,\frac{s^{1/2}}{\lambda^{1/2}}, \qquad
W(\nu, \zeta) := \nu^{1/3}\phi(\zeta)^{-1} J_\nu(\nu e).
\tag{2.2}
$$
Since $\frac{\lambda}{s} = \frac{2}{\phi(\zeta)^2}$ and $H = \frac{1}{\nu}\frac{d}{dt} J_\nu(\nu e^t)$, we have the exact formulas
$$
J_\nu(\nu e) = \nu^{-1/3}\phi(\zeta) W(\nu, \zeta), \qquad
H_\nu(\nu e) = -\frac{2\nu^{-4/3}}{\phi(\zeta)}\left(W_\zeta(\nu, \zeta) + \frac{\phi'(\zeta)}{\phi(\zeta)} W(\nu, \zeta)\right).
\tag{2.3}
$$

### Lemma 2.1 (Exact Liouville ODE, Potential Positivity, and Exact $V_1 = 1/6$)
For every $\nu > 0$, $W(\nu, \zeta)$ satisfies the exact differential equation
$$
W_{\zeta\zeta}(\nu, \zeta) = \big(\nu^2 \zeta + \psi(\zeta)\big) W(\nu, \zeta), \qquad \zeta \in (0, \infty),
\tag{2.4}
$$
with explicit potential
$$
\psi(\zeta) = \frac{5}{16\zeta^2} - \frac{\zeta(1 - \lambda^2)(5 - \lambda^2)}{4\lambda^6},
\tag{2.5}
$$
and boundary normalization as $\zeta \to \infty$ ($e \to 0^+$):
$$
\lim_{\zeta \to \infty} \frac{W(\nu, \zeta)}{\operatorname{Ai}(\nu^{2/3}\zeta)} = \frac{1}{\Gamma^*(\nu)}, \qquad
\Gamma^*(\nu) := \frac{\Gamma(\nu+1)}{\sqrt{2\pi}\,\nu^{\nu+1/2} e^{-\nu}}.
\tag{2.6}
$$
Moreover, $\psi(\zeta) > 0$ for all $\zeta \in [0, \infty)$ (with $\psi(0) = 2^{1/3}/70$), and
$$
V_1 := \int_0^\infty \frac{|\psi(\xi)|}{\sqrt{\xi}}\,d\xi = \int_0^\infty \frac{\psi(\xi)}{\sqrt{\xi}}\,d\xi = \frac{1}{6}.
\tag{2.7}
$$

**Proof.**
Write $g(\zeta) := (\lambda / s)^{1/2} = \sqrt{2}\,\phi(\zeta)^{-1}$, so $W = \frac{\nu^{1/3}}{\sqrt{2}} g J$ and $\frac{d}{dt} = -g^2 \frac{d}{d\zeta}$. Then $\frac{d^2 J}{dt^2} = g^2 \frac{d}{d\zeta}(g^2 \frac{d}{d\zeta}(W/g)) = g^3(W_{\zeta\zeta} - (g''/g)W)$ (using $(g^2(W/g)')' = (gW' - g'W)' = gW'' - g''W$). Equating to $\nu^2 \lambda^2 W/g = \nu^2 \zeta g^3 W$ gives (2.4) with $\psi = g''/g$, and direct differentiation via $\frac{d\lambda}{d\zeta} = \frac{(1-\lambda^2)s}{\lambda^2}$ yields (2.5). Matching $J_\nu(\nu e) \sim (\nu e/2)^\nu / \Gamma(\nu+1)$ against $\operatorname{Ai}(\nu^{2/3}\zeta) \sim \frac{1}{2\sqrt{\pi}\,\nu^{1/6}\zeta^{1/4}} e^{-\nu\eta}$ as $e \to 0^+$ (where $\eta = \ln(2/e) - 1 + O(e^2)$) gives (2.6).

To prove $\psi(\zeta) > 0$ on $(0, \infty)$, substitute $\zeta^3 = \frac{9}{4}\eta^2$ into (2.5): $\psi(\zeta) > 0$ is equivalent to
$$
\frac{\eta(\lambda)}{\lambda^3} = \sum_{k=0}^\infty \frac{u^k}{2k+3} < \frac{1}{3}(1 - u)^{-1/2}\!\left(1 - \frac{u}{5}\right)^{-1/2}, \qquad u = \lambda^2 \in (0, 1).
$$
Both series have strictly positive Taylor coefficients in $u$. Comparing $[u^k]$ termwise:
- $k = 0$: $\frac{1}{3} = \frac{1}{3}$;
- $k = 1$: $\frac{1}{5} = \frac{1}{3}(\frac{1}{2} + \frac{1}{10})$;
- $k = 2$: $\frac{1}{7} < \frac{11}{75}$ (since $75 < 77$);
- $k = 3$: $\frac{1}{9} < \frac{3}{25}$ (since $25 < 27$);
- $k \ge 4$: since $(1 - u/5)^{-1/2} = 1 + \sum_{j \ge 1} c_j u^j$ with $c_j > 0$, we have $[u^k]\text{RHS} > [u^k]\frac{1}{3}(1-u)^{-1/2} = \frac{1}{3}\binom{2k}{k} 4^{-k} =: a_k$. At $k = 4$, $a_4 = \frac{35}{384} > \frac{1}{11}$ ($385 > 384$), and for all $k \ge 4$,
$$
\frac{a_{k+1}}{a_k} = \frac{2k+1}{2k+2} > \frac{2k+3}{2k+5} \iff (2k+1)(2k+5) - (2k+2)(2k+3) = 2k - 1 > 0.
$$
Hence every term $k \ge 2$ satisfies strict inequality, proving $\psi(\zeta) > 0$ on $(0, \infty)$.

Finally, with $p = 1/\lambda$ and $u_1(p) = (3p - 5p^3)/24$, define
$$
F_0(\zeta) := -u_1(\lambda^{-1}) - \frac{5}{48\zeta^{3/2}} = \frac{5\lambda^{-3} - 3\lambda^{-1}}{24} - \frac{5}{48 s^3}.
$$
Direct differentiation gives $F_0'(\zeta) = \frac{\psi(\zeta)}{2\sqrt{\zeta}}$. As $\lambda \to 0^+$, $F_0(\zeta) = \frac{\lambda}{70} + O(\lambda^3) \to 0$; as $\lambda \to 1^-$ ($\zeta \to \infty$), $F_0(\zeta) \to \frac{5-3}{24} = \frac{1}{12}$. Since $\psi > 0$, $F_0$ is strictly increasing from $0$ to $\frac{1}{12}$, proving (2.7). $\square$

### Lemma 2.2 (Closed-Form Olver Coefficients and Certified $V_2 \le 0.0115$)
With $p = 1/\lambda$, $u_1(p) = (3p - 5p^3)/24$, $u_2(p) = (81p^2 - 462p^4 + 385p^6)/1152$, and $u_3(p) = (30375p^3 - 369603p^5 + 765765p^7 - 425425p^9)/414720$, define
$$
B_0(\zeta) = \frac{1}{s}\left(-u_1 - \frac{5}{48 s^3}\right), \qquad
A_1(\zeta) = u_2 - \frac{7}{48 s^3} u_1 - \frac{455}{4608 s^6},
\tag{2.8}
$$
$$
F_1(\zeta) := s B_1(\zeta) = -u_3 - \frac{5}{48 s^3} u_2 - \frac{385}{4608 s^6} u_1 - \frac{85085}{663552 s^9}.
\tag{2.9}
$$
Then $B_0, A_1, B_1$ are real-analytic in $d = \lambda^2$ on $|d| < 1$ (with $B_0(0) = 2^{1/3}/70$, $A_1(0) = -1/225$, $A_1(\infty) = 1/288$, $F_1(0) = 0$, $F_1(\infty) = -139/51840$), and satisfy the exact Olver recurrences:
$$
2\zeta B_0' + B_0 = \psi, \qquad
2 A_1' = \psi B_0 - B_0'', \qquad
E_2(\zeta) := A_1''(\zeta) - \psi(\zeta) A_1(\zeta) = -2\sqrt{\zeta}\,F_1'(\zeta).
\tag{2.10}
$$
Consequently,
$$
V_2 := \int_0^\infty \frac{|E_2(\xi)|}{\sqrt{\xi}}\,d\xi = 2 \int_0^\infty |F_1'(\xi)|\,d\xi = 2\operatorname{TV}_{[0,\infty)}(F_1) \le 0.0115.
\tag{2.11}
$$

**Proof.**
The differential identities (2.10) are exact rational identities in $(s, \lambda)$ via $\frac{d}{d\zeta} = \frac{1}{2s}\partial_s + \frac{(1-\lambda^2)s}{\lambda^2}\partial_\lambda$. Writing $S(d) := 3\eta(\lambda)/\lambda^3 = \sum_{k=0}^\infty \frac{3}{2k+3} d^k$, we have $s^3 = \frac{1}{2}\lambda^3 S(d)$, so $B_0(\zeta)/2^{1/3}$, $A_1(\zeta)$, and $F_1(\zeta)/\lambda$ are quotients of holomorphic functions in $d$ whose poles at $d = 0$ cancel identically (verified algebraically in exact `Fraction` arithmetic in Step 1 of `verify_all.py`). On $|d| = 0.50$, interval evaluation on 96 circular arcs certifies $\operatorname{Re} S(z) > 0$ and the Cauchy maxima $M_{F_1} \le 36.43$, $M_{A_1} \le 1.64$, $M_{B_0} \le 0.16$.

In the coordinate $t = \operatorname{arctanh}\lambda \in [0, \infty)$ ($\lambda = \tanh t$, $p = \coth t$, $S_t = \frac{3}{2}(t - \tanh t) = s^3$), Step 2 of `verify_all.py` certifies:
- $F_1'(\lambda) < 0$ on $t \in [0, 0.55]$ (via 24-term exact rational power series + Cauchy tail),
- $F_1'(t) < 0$ on $[0.55, 2.55]$ and $F_1'(t) > 0$ on $[2.75, 10.0]$ (via 2nd-order `Jet` Taylor enclosures),
- $\int_{2.55}^{2.75} |F_1'(t)|\,dt$ by 10-subinterval `Jet` integration,
- On $t \ge 10.0$ ($p \in (1, \coth 10]$, $S_t \ge S_{10} = \frac{3}{2}(10 - \tanh 10) > 13.5$): since $\frac{dp}{dt} = -(p^2-1) < 0$ and $\frac{dS_t}{dt} = \frac{3}{2p^2} > 0$,
$$
\int_{10}^\infty |F_1'(t)|\,dt \le \Big(\sup_{t \ge 10} |\partial_p F_1|\Big)(p(10) - 1) + \frac{5}{48}\frac{\sup |u_2|}{S_{10}} + \frac{385}{4608}\frac{\sup |u_1|}{S_{10}^2} + \frac{85085}{663552 S_{10}^3} < 0.00013.
$$
Combining all four pieces yields $V_2 = 2\big(-F_1(2.55) + \operatorname{TV}_{[2.55,2.75]}(F_1) + F_1(10) - F_1(2.75) + \operatorname{TV}_{[10,\infty)}(F_1)\big) \le 0.01083 < 0.0115$. $\square$

### Lemma 2.3 (Completely Elementary Bounds on the Four Universal Airy Kernels)
For $t \ge 0$, let $\rho(t) := -\operatorname{Ai}'(t)/\operatorname{Ai}(t) > 0$. For $0 \le x \le y < \infty$, define the normalized Airy Green's-function kernels
$$
M(x, y) := \pi\left[\operatorname{Ai}(y)\operatorname{Bi}(y) - \frac{\operatorname{Bi}(x)}{\operatorname{Ai}(x)}\operatorname{Ai}(y)^2\right], \qquad
M_{\mathrm{der}}(x, y) := \pi\left[\operatorname{Ai}(y)\operatorname{Bi}(y) + \frac{\operatorname{Bi}'(x)}{-\operatorname{Ai}'(x)}\operatorname{Ai}(y)^2\right],
$$
and their scaling derivatives $N := -\frac{2}{3}M + \frac{2}{3}(x M_x + y M_y)$, $N_{\mathrm{der}} := -\frac{2}{3}M_{\mathrm{der}} + \frac{2}{3}(x M_{\mathrm{der},x} + y M_{\mathrm{der},y})$. Then for all $0 \le x \le y < \infty$:
$$
0 \le \sqrt{y}\,M(x, y) \le 1, \qquad
0 \le \sqrt{y}\,M_{\mathrm{der}}(x, y) \le 1, \qquad
\sqrt{y}\,|N(x, y)| \le 1.65, \qquad
\sqrt{y}\,|N_{\mathrm{der}}(x, y)| \le 2.36.
\tag{2.12}
$$

**Proof (purely analytical).**
Since $\operatorname{Ai}''(t) = t \operatorname{Ai}(t)$, $\rho$ satisfies $\rho'(t) = \rho(t)^2 - t$ and $\rho''(t) = 2\rho(t)\rho'(t) - 1$.

*Step A (Riccati inequalities).* We claim $\rho'(t) > 0$ and $\rho''(t) < 0$ for all $t \ge 0$.
- If $\rho'(t_0) \le 0$ at some $t_0 \ge 0$, then at any $t \ge t_0$ with $\rho'(t) \le 0$ we have $(\rho')'(t) = 2\rho\rho' - 1 \le -1$, so $\rho'(t) \le -(t - t_0)$ for all $t \ge t_0$. Integrating yields $\rho(t) \to -\infty$, contradicting $\rho(t) > 0$. Thus $\rho'(t) = \rho(t)^2 - t > 0$, i.e., $\rho(t) > \sqrt{t}$ for all $t \ge 0$.
- Let $k(t) := \rho''(t) = 2\rho\rho' - 1$. Whenever $k(t_0) = 0$, $k'(t_0) = 2(\rho'(t_0))^2 + 2\rho(t_0)k(t_0) = 2(\rho'(t_0))^2 > 0$, so $k$ can only cross $0$ upwards. Since $\rho(t) = \sqrt{t} + \frac{1}{4t} - \frac{5}{32 t^{5/2}} + O(t^{-4})$ gives $k(t) = -\frac{1}{4t^{3/2}} + O(t^{-3}) < 0$ for large $t$, we conclude $k(t) < 0$ for all $t \ge 0$. Equivalently,
$$
0 < \rho'(t) < \frac{1}{2\rho(t)} < \frac{1}{2\sqrt{t}} \qquad \forall\, t > 0.
\tag{2.13}
$$

*Step B ($M$ and $M_{\mathrm{der}}$).* By the Airy Wronskian $\operatorname{Ai}\operatorname{Bi}' - \operatorname{Ai}'\operatorname{Bi} = \frac{1}{\pi}$, we have $\frac{d}{dt}(\operatorname{Bi}/\operatorname{Ai}) = \frac{1}{\pi\operatorname{Ai}(t)^2}$ and $\frac{\operatorname{Bi}(x)}{\operatorname{Ai}(x)} + \frac{\operatorname{Bi}'(x)}{-\operatorname{Ai}'(x)} = \frac{1}{\pi\rho(x)\operatorname{Ai}(x)^2}$, yielding the exact identities
$$
M(x, y) = \operatorname{Ai}(y)^2 \int_x^y \frac{dt}{\operatorname{Ai}(t)^2}, \qquad
M_{\mathrm{der}}(x, y) = M(x, y) + \frac{1}{\rho(x)}\left(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)}\right)^2.
\tag{2.14}
$$
Since $\frac{d}{dt}\big(\frac{1}{2\rho(t)\operatorname{Ai}(t)^2}\big) = \frac{2\rho^2 - \rho'}{2\rho^2 \operatorname{Ai}^2} = \frac{1}{\operatorname{Ai}^2} - \frac{\rho'}{2\rho^2 \operatorname{Ai}^2}$, integrating from $x$ to $y$ and multiplying by $\operatorname{Ai}(y)^2$ gives
$$
M(x, y) = \frac{1}{2\rho(y)} - \frac{1}{2\rho(x)}\left(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)}\right)^2 + \frac{1}{2} I_2(x, y), \qquad
I_2(x, y) := \operatorname{Ai}(y)^2 \int_x^y \frac{\rho'(t)}{\rho(t)^2 \operatorname{Ai}(t)^2}\,dt.
\tag{2.15}
$$
Because $0 < \frac{\rho'(t)}{\rho(t)^2} = 1 - \frac{t}{\rho(t)^2} < 1$, we have $0 \le I_2(x, y) \le M(x, y)$. Substituting $I_2 \le M$ into (2.15) yields $\frac{1}{2}M(x, y) \le \frac{1}{2\rho(y)} - \frac{1}{2\rho(x)}(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)})^2$, i.e.
$$
0 \le M(x, y) \le M_{\mathrm{der}}(x, y) = M(x, y) + \frac{1}{\rho(x)}\left(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)}\right)^2 \le \frac{1}{\rho(y)} \le \frac{1}{\sqrt{y}}.
$$

*Step C ($N$ and $N_{\mathrm{der}}$).* Differentiating $M(\lambda x, \lambda y) = \lambda \operatorname{Ai}(\lambda y)^2 \int_x^y \operatorname{Ai}(\lambda t)^{-2}\,dt$ at $\lambda = 1$, integrating $2\int_x^y t\rho(t)\operatorname{Ai}(t)^{-2}\,dt = [t\operatorname{Ai}(t)^{-2}]_x^y - \int_x^y \operatorname{Ai}(t)^{-2}\,dt$ by parts, and substituting $2y\rho(y)M(x, y)$ from (2.15) yields the exact identities
$$
x M_x + y M_y = T_1(x, y) - y\rho(y) I_2(x, y),
$$
$$
N_{\mathrm{der}}(x, y) = -\frac{2}{3}\Big[M_{\mathrm{der}}(x, y) + T_1(x, y) + T_2(x, y) + y\rho(y) I_2(x, y)\Big],
$$
where $T_1(x, y) := \frac{y\rho(y) - x\rho(x)}{\rho(x)}\left(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)}\right)^2 \ge 0$ and $T_2(x, y) := \frac{x\rho'(x)}{\rho(x)^2}\left(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)}\right)^2 \ge 0$.
We bound each nonnegative term:
1. Set $U := \int_x^y \rho(t)\,dt \ge 0$. By (2.13), $\frac{d}{dt}(t\rho(t)) = \rho + t\rho' < \rho + \frac{t}{2\rho} < \frac{3}{2}\rho$, so $0 \le y\rho(y) - x\rho(x) \le \frac{3}{2} U$. Also $\frac{d}{dt}\ln(\rho(t)\operatorname{Ai}(t)^2) = \frac{\rho'}{\rho} - 2\rho = -\rho - \frac{t}{\rho} \le -\rho$, hence $\frac{\rho(y)\operatorname{Ai}(y)^2}{\rho(x)\operatorname{Ai}(x)^2} \le e^{-U}$. Therefore
$$
0 \le T_1(x, y) = \frac{y\rho(y) - x\rho(x)}{\rho(y)} \cdot \frac{\rho(y)\operatorname{Ai}(y)^2}{\rho(x)\operatorname{Ai}(x)^2} \le \frac{3}{2\rho(y)} U e^{-U} \le \frac{3}{2e\,\rho(y)} < \frac{0.56}{\sqrt{y}}.
$$
2. By (2.13), $\frac{x\rho'(x)}{\rho(x)^2} < \frac{x}{2\rho(x)^3} < \frac{1}{2\rho(x)}$, and $\rho(y)\operatorname{Ai}(y)^2 \le \rho(x)\operatorname{Ai}(x)^2$, so
$$
0 \le T_2(x, y) \le \frac{1}{2\rho(x)}\left(\frac{\operatorname{Ai}(y)}{\operatorname{Ai}(x)}\right)^2 \le \frac{1}{2\rho(y)} \le \frac{0.50}{\sqrt{y}}.
$$
3. For $y\rho(y)I_2(x, y)$, split $[x, y]$ at $y/2$ (when $x < y/2$). On $[\max(x, y/2), y]$, note the exact derivative $\frac{d}{dt}\big(\frac{1}{\rho(t)^2\operatorname{Ai}(t)^2}\big) = \frac{2\rho^2 - 2\rho'}{\rho^3 \operatorname{Ai}^2} = \frac{2t}{\rho^3 \operatorname{Ai}^2}$ and $\frac{\rho'(t)}{\rho(t)^2} < \frac{1}{2\rho(t)^3} \le \frac{1}{2y}\cdot\frac{2t}{\rho(t)^3}$, giving contribution $\le y\rho(y) \cdot \frac{1}{2y\rho(y)^2} = \frac{1}{2\rho(y)} \le \frac{0.50}{\sqrt{y}}$. On $[x, y/2]$, $\int_x^{y/2} \frac{\rho'}{\rho^2 \operatorname{Ai}^2}\,dt \le \frac{M(x, y/2)}{\operatorname{Ai}(y/2)^2} \le \frac{1}{\rho(y/2)\operatorname{Ai}(y/2)^2}$, and $\int_{y/2}^y \rho(s)\,ds \ge \frac{2}{3}(1 - 2^{-3/2})y^{3/2} > 0.43 y^{3/2}$, so the contribution is at most
$$
\frac{y}{\rho(y/2)} \cdot \frac{\rho(y)\operatorname{Ai}(y)^2}{\rho(y/2)\operatorname{Ai}(y/2)^2} \le \sqrt{2y}\,e^{-0.43 y^{3/2}} = \frac{\sqrt{2}}{\sqrt{y}}\big(y e^{-0.43 y^{3/2}}\big) \le \frac{\sqrt{2}}{\sqrt{y}}\left(\frac{2}{3 \cdot 0.43 e}\right)^{2/3} < \frac{0.97}{\sqrt{y}}.
$$
Hence $0 \le y\rho(y)I_2(x, y) \le \frac{1.47}{\sqrt{y}}$.

Combining these bounds gives:
- $|N(x, y)| = \frac{2}{3}\big|T_1 - (M + y\rho(y)I_2)\big| \le \frac{2}{3}\max(0.56,\ 1 + 1.47)/\sqrt{y} < 1.65/\sqrt{y}$,
- $|N_{\mathrm{der}}(x, y)| \le \frac{2}{3}(1 + 0.56 + 0.50 + 1.47)/\sqrt{y} < 2.36/\sqrt{y}$. $\square$

### Theorem 2.4 (Uniform 2-Term Olver Representation with Differentiated Error Bounds)
Define the 2-term Olver approximation
$$
W_2(\nu, \zeta) := \operatorname{Ai}(\nu^{2/3}\zeta)\left(1 + \frac{A_1(\zeta)}{\nu^2}\right) + \frac{\operatorname{Ai}'(\nu^{2/3}\zeta)}{\nu^{4/3}} B_0(\zeta),
\tag{2.16}
$$
and write $W(\nu, \zeta) = W_2(\nu, \zeta) + \operatorname{Ai}(\nu^{2/3}\zeta)\,\Delta(\nu, \zeta)$ and $-W_\zeta(\nu, \zeta) = -W_{2,\zeta}(\nu, \zeta) + \nu^{2/3}(-\operatorname{Ai}'(\nu^{2/3}\zeta))\,\widetilde{\Delta}(\nu, \zeta)$. Then for **every** real $\nu \ge 99.5$ and **every** $\zeta \in [0, \infty)$ (i.e., every $e \in (0, 1]$):
$$
|\Delta(\nu, \zeta)| \le \frac{0.0155}{\nu^3}, \qquad
|\widetilde{\Delta}(\nu, \zeta)| \le \frac{0.0155}{\nu^3}, \qquad
|\partial_\nu \Delta(\nu, \zeta)| \le \frac{0.0550}{\nu^4}, \qquad
|\partial_\nu \widetilde{\Delta}(\nu, \zeta)| \le \frac{0.0650}{\nu^4}.
\tag{2.17}
$$

**Proof.**
Let $\gamma_2(\nu) := \frac{1/\Gamma^*(\nu)}{1 - \frac{1}{12\nu} + \frac{1}{288\nu^2}}$. Since $\lim_{\zeta\to\infty} W_2(\nu,\zeta)/\operatorname{Ai}(\nu^{2/3}\zeta) = 1 - \frac{1}{12\nu} + \frac{1}{288\nu^2}$, the normalized remainder $R_2(\nu, \zeta) := \gamma_2(\nu)^{-1} W(\nu, \zeta) - W_2(\nu, \zeta)$ satisfies $R_2 / \operatorname{Ai} \to 0$ as $\zeta \to \infty$ and the exact ODE
$$
R_{2,\zeta\zeta} - \big(\nu^2 \zeta + \psi(\zeta)\big) R_2 = -\frac{\operatorname{Ai}(\nu^{2/3}\zeta)}{\nu^2} E_2(\zeta),
$$
where every lower-order term cancelled identically by (2.10). Variation of parameters with the decaying Airy Green's function $K_\nu(\zeta, \xi) = \pi\nu^{-2/3}[\operatorname{Ai}(\nu^{2/3}\zeta)\operatorname{Bi}(\nu^{2/3}\xi) - \operatorname{Bi}(\nu^{2/3}\zeta)\operatorname{Ai}(\nu^{2/3}\xi)]$ ($\xi \ge \zeta$) and dividing by $\operatorname{Ai}(\nu^{2/3}\zeta)$ yields the exact Volterra integral equations for $\varepsilon_2 := R_2/\operatorname{Ai}(\nu^{2/3}\zeta)$ and $\widetilde{\varepsilon}_2 := -R_{2,\zeta}/(\nu^{2/3}(-\operatorname{Ai}'(\nu^{2/3}\zeta)))$:
$$
\varepsilon_2(\nu, \zeta) = \int_\zeta^\infty \nu^{-2/3} M(\nu^{2/3}\zeta, \nu^{2/3}\xi)\left[\psi(\xi)\varepsilon_2(\nu, \xi) - \frac{E_2(\xi)}{\nu^2}\right]d\xi,
$$
$$
\widetilde{\varepsilon}_2(\nu, \zeta) = \int_\zeta^\infty \nu^{-2/3} M_{\mathrm{der}}(\nu^{2/3}\zeta, \nu^{2/3}\xi)\left[\psi(\xi)\varepsilon_2(\nu, \xi) - \frac{E_2(\xi)}{\nu^2}\right]d\xi.
$$
By Lemma 2.3, $\nu^{-2/3} M(\nu^{2/3}\zeta, \nu^{2/3}\xi) \le \frac{C_M}{\nu\sqrt{\xi}}$ with $C_M = C_{Md} = 1$, so the Volterra operator has $L^\infty([0, \infty))$-norm at most $\frac{C_M V_1}{\nu} = \frac{1}{6\nu} < 0.0017$ for $\nu \ge 99.5$. Banach contraction gives immediately
$$
\sup_{\zeta \ge 0} |\varepsilon_2(\nu, \zeta)| \le \frac{C_M V_2 / \nu^3}{1 - C_M V_1/\nu} \le \frac{0.01152}{\nu^3}, \qquad
\sup_{\zeta \ge 0} |\widetilde{\varepsilon}_2(\nu, \zeta)| \le \frac{C_{Md} V_1}{\nu}\sup|\varepsilon_2| + \frac{C_{Md} V_2}{\nu^3} \le \frac{0.01152}{\nu^3}.
$$
Differentiating the Volterra equations with respect to $\nu$ (valid by dominated convergence since $\partial_\nu[\nu^{-2/3} M(\nu^{2/3}\zeta, \nu^{2/3}\xi)] = \nu^{-5/3} N(\nu^{2/3}\zeta, \nu^{2/3}\xi)$ satisfies $|\nu^{-5/3} N| \le \frac{C_N}{\nu^2\sqrt{\xi}}$ and $|\nu^{-5/3} N_{\mathrm{der}}| \le \frac{C_{Nd}}{\nu^2\sqrt{\xi}}$ uniformly by Lemma 2.3!) yields:
$$
\sup_{\zeta \ge 0} |\partial_\nu \varepsilon_2| \le \frac{(C_N V_1/\nu)\sup|\varepsilon_2|/\nu + (C_N + 2C_M) V_2/\nu^4}{1 - C_M V_1/\nu} \le \frac{0.0422}{\nu^4},
$$
$$
\sup_{\zeta \ge 0} |\partial_\nu \widetilde{\varepsilon}_2| \le \frac{C_{Nd} V_1}{\nu^2}\sup|\varepsilon_2| + \frac{C_{Md} V_1}{\nu}\sup|\partial_\nu \varepsilon_2| + \frac{(C_{Nd} + 2C_{Md}) V_2}{\nu^4} \le \frac{0.0504}{\nu^4}.
$$

Finally, by Binet's alternating Stirling formula, $\ln\Gamma^*(\nu) = \frac{1}{12\nu} - r_3 \nu^{-3}$ with $r_3 \in (0, \frac{1}{360})$ and $(\ln\Gamma^*)'(\nu) = -\frac{1}{12\nu^2} + r_4 \nu^{-4}$ with $r_4 \in (0, \frac{1}{120})$. Writing $D(s) = 1 - \frac{s}{12} + \frac{s^2}{288}$ ($s = 1/\nu$), we obtain for $\nu \ge 99.5$:
- $|\gamma_2(\nu) - 1| \le \frac{139/51840 + 10^{-4}}{D(1/99.5)\nu^3} < \frac{0.0028}{\nu^3}$,
- $\gamma_2'(\nu) = \frac{1}{\Gamma^*(\nu) D(s)^2}\big(\frac{1}{3456} - r_4 D(s)\big)\nu^{-4}$, hence $|\gamma_2'(\nu)| \le \frac{1/120}{D(1/99.5)^2 \nu^4} < \frac{0.0086}{\nu^4}$.

Step 2 of `verify_all.py` certifies global bounds on $[0, \infty)$ for $|A_1|, |B_0|, |B_0'|, |A_1'|$ implying $|W_2/\operatorname{Ai} - 1| \le 0.002$ and $|-W_{2,\zeta}/(\nu^{2/3}(-\operatorname{Ai}')) - 1| \le 0.002$ uniformly for all $\zeta \ge 0$ and $\nu \ge 99.5$. Folding $(\gamma_2 - 1)W_2$ into $\Delta$ and $\widetilde{\Delta}$ gives (2.17). $\square$

---

## Section 3. Region I ($x = \nu^{2/3}\zeta \ge 3.0$, $\nu \ge 99.5$): Elementary Subcritical Sign Proof

### Proposition 3.1 (All Large $x$, Including $e \to 0^+$)
For every real $\nu \ge 99.5$ and every $e \in (0, 1)$ with $x := \nu^{2/3}\zeta(e) \ge 3.0$,
$$
\nu \frac{\partial}{\partial\nu}\ln g(\nu, e) \le -2.50 < 0.
\tag{3.1}
$$

**Proof (elementary, 10 lines).**
Factor $J = \nu^{-1/3}\phi(\zeta)\operatorname{Ai}(x) w$ and $r := H/J = \lambda q$ out of (1.2):
$$
g(\nu, e) = \frac{\nu^4 \lambda^6}{2 e^4} J_\nu(\nu e)^2 \widehat{\mathcal{P}}(\nu, \lambda, q), \qquad
\widehat{\mathcal{P}} := (q - \alpha)^2 + (1 - \beta q)^2 + \frac{e^4}{12\nu^2\lambda^6},
$$
where $\alpha := \frac{1+\lambda^2}{2\nu\lambda^3} > 0$, $\beta := \frac{1}{\nu\lambda} > 0$, and by (2.3),
$$
q = \frac{\rho(x)}{\sqrt{x}}\frac{\widetilde{w}}{w} - \frac{\phi'(\zeta)/\phi(\zeta)}{\nu\sqrt{\zeta}}, \qquad
\nu\frac{\partial}{\partial\nu}\ln g(\nu, e) = \frac{10}{3} - \frac{4}{3} x\rho(x) + 2\nu\frac{\partial_\nu w}{w} + \nu\frac{\partial_\nu \widehat{\mathcal{P}}}{\widehat{\mathcal{P}}}.
$$
Every quantity is bounded uniformly across all $\lambda \in (0, 1)$ with $x = (\frac{3}{2}\nu\eta(\lambda))^{2/3} \ge 3.0$ and $\nu \ge 99.5$:
1. *Upper bounds on $\alpha, \beta$:* For $\lambda \in (0, 0.8]$, $\eta(\lambda) = \sum_{k \ge 0} \frac{\lambda^{2k+3}}{2k+3} \le \frac{\lambda^3}{3(1 - \lambda^2)} \le \frac{25}{27}\lambda^3$, so $\nu\lambda^3 \ge \frac{27}{25}\nu\eta = \frac{18}{25} x^{3/2} \ge \frac{18}{25}\cdot 3^{3/2} > 3.741$. For $\lambda \in [0.8, 1)$, $\nu\lambda^3 \ge 99.5 \cdot 0.8^3 > 50.94$. Thus in all cases $\alpha \le \frac{1.64}{2 \cdot 3.741} < 0.22$ and $\beta = \nu^{-2/3}(\nu\lambda^3)^{-1/3} < 0.031$.
2. *Bounds on $\frac{\phi'/\phi}{\nu\sqrt{\zeta}}$:* Direct differentiation gives $\frac{\phi'(\zeta)}{\phi(\zeta)}\frac{\eta(\lambda)}{\sqrt{\zeta}} = \frac{1}{6} - \frac{(1-\lambda^2)\eta(\lambda)}{2\lambda^3}$. Since $0 < \frac{(1-\lambda^2)\eta(\lambda)}{\lambda^3} < \frac{1}{3}$ for all $\lambda \in (0, 1)$, this product lies in $(0, \frac{1}{6})$, whence $0 < \frac{\phi'/\phi}{\nu\sqrt{\zeta}} = \frac{3}{2 x^{3/2}}\big(\frac{\phi'}{\phi}\frac{\eta}{\sqrt{\zeta}}\big) < \frac{1}{4 x^{3/2}} < 0.0482$.
3. *Bounds on $q$ and $\nu\partial_\nu q$:* By (2.13), $\rho(x)/\sqrt{x} = \sqrt{1 + \rho'(x)/x} \in (1, 1 + \frac{1}{4 x^{3/2}}) \subset (1, 1.0482)$ and $\nu\partial_\nu(\rho(x)/\sqrt{x}) = \frac{2}{3}(\sqrt{x}\rho'(x) - \frac{\rho(x)}{2\sqrt{x}})$ has magnitude $\le \frac{2}{3}(\frac{1}{2} + \frac{1}{8\cdot 3^{3/2}}) < 0.36$. By Theorem 2.4, $w, \widetilde{w} \in [0.998, 1.002]$ and $|\nu\partial_\nu w|, |\nu\partial_\nu \widetilde{w}| \le 0.005$. Therefore $q \in [0.94, 1.06]$ and $|\nu\partial_\nu q| \le 0.45$.
4. *Log-derivative of $\widehat{\mathcal{P}}$:* We have $\widehat{\mathcal{P}} \ge (0.94 - 0.22)^2 + (1 - 0.031\cdot 1.06)^2 > 1.45$, and using $\nu\partial_\nu \alpha = -\alpha$, $\nu\partial_\nu \beta = -\beta$, and $\nu\partial_\nu(\frac{e^4}{12\nu^2\lambda^6}) < 0$:
$$
\nu\partial_\nu\widehat{\mathcal{P}} \le 2(q - \alpha)(|\nu\partial_\nu q| + \alpha) + 2(1 - \beta q)(\beta q + \beta|\nu\partial_\nu q|) \le 2(1.06)(0.67) + 2(1)(0.048) < 1.52.
$$
Hence $\nu\frac{\partial_\nu\widehat{\mathcal{P}}}{\widehat{\mathcal{P}}} < \frac{1.52}{1.45} < 1.05$. Finally, since $\rho(x) > \sqrt{x} \ge \sqrt{3}$ and $|2\nu\partial_\nu w / w| < 0.02$,
$$
\nu\frac{\partial}{\partial\nu}\ln g(\nu, e) \le \frac{10}{3} - \frac{4}{3} \cdot 3^{3/2} + 0.02 + 1.05 < -2.52 < -2.50. \quad \square
$$

---

## Section 4. Regions II, Ib, III, and IV (All Real $m \ge 100.5$, i.e. All Integers $n \ge 100$)

For $m \ge 100.5$, set $v := m^{-2/3} \in (0, v_0]$ with $v_0 = 100.5^{-2/3} \approx 0.04632$, $h := \frac{1}{2m} = \frac{1}{2} v^{3/2}$, and $X := m^{2/3}\zeta(e)$. For $\nu \in [m - \frac{1}{2}, m + \frac{1}{2}] \subset [100, \infty) \subset [99.5, \infty)$, let $v_\nu := \nu^{-2/3} \in (0, 99.5^{-2/3}]$ and $x := \nu^{2/3}\zeta(e)$. All interval evaluations in `verify_all.py` use pure `mpmath.iv` with self-contained Binet-Stirling $\Gamma(1/3), \Gamma(2/3)$ and 32-term Airy power series on $[0, 4.5]$, plus exact rational power series in $d = \lambda^2$ with the Cauchy bounds of Step 1 on $|d| = 0.50$.

### Proposition 4.1 (Exclusion Outside $X \in (1.54, 2.02)$)
- **Region II ($x \in [0, 1.55]$, $\nu \ge 99.5$):** Step 3 of `verify_all.py` certifies $\nu \partial_\nu \ln g(\nu, e) > 0$ (including the full Theorem 2.4 remainders $\Delta, \widetilde{\Delta}, \nu\partial_\nu\Delta, \nu\partial_\nu\widetilde{\Delta}$) across 187 adaptive boxes covering $[0, 1.55] \times [0, 99.5^{-2/3}]$. Since $X \le 1.54 \implies x \le 1.54(101/100.5)^{2/3} < 1.55$ for all $\nu \in [m-\frac{1}{2}, m+\frac{1}{2}]$, we have $\mathcal{F}(m, e) = \int_{m-1/2}^{m+1/2} \partial_\nu g(\nu, e)\,d\nu > 0$ whenever $X \le 1.54$.
- **Region Ib ($x \in [2.00, 3.10]$, $\nu \ge 99.5$):** Step 4 certifies $\nu\partial_\nu\ln g(\nu, e) < 0$ across 59 adaptive boxes covering $[2.00, 3.10] \times [0, 99.5^{-2/3}]$, overlapping Proposition 3.1 ($x \ge 3.0$). Since $X \ge 2.02 \implies x \ge 2.02(100/100.5)^{2/3} > 2.00$ for all $\nu \in [m-\frac{1}{2}, m+\frac{1}{2}]$, we have $\mathcal{F}(m, e) < 0$ whenever $X \ge 2.02$.

### Proposition 4.2 (Unique Simple Zero in $X \in (1.54, 2.02)$ for All $m \ge 100.5$)
Decompose the exact algebraic derivative $\nu^{-2}\partial_e g(\nu, e) = \mathcal{G}_{\mathrm{de},2}(\nu, e) + \delta\mathcal{G}_{\mathrm{de}}(\nu, e)$, where $\mathcal{G}_{\mathrm{de},2}$ evaluates the exact Bessel-ODE formula for $\nu^{-2}\partial_e g$ at $(J_2, H_2)$. Then
$$
m^{-1}\partial_e \mathcal{F}(m, e) = \frac{1}{2h}\int_{-h}^{h} \frac{d}{dt}\Big[(1+t)^2 \mathcal{G}_{\mathrm{de},2}\big(m(1+t), e\big)\Big]\,dt + m^{-1}\Big[\big(m+\tfrac{1}{2}\big)^2 \delta\mathcal{G}_{\mathrm{de}}\big(m+\tfrac{1}{2}, e\big) - \big(m-\tfrac{1}{2}\big)^2 \delta\mathcal{G}_{\mathrm{de}}\big(m-\tfrac{1}{2}, e\big)\Big].
$$
Step 5 certifies via 417 adaptive boxes of 3rd-order `Jet` arithmetic that the first term is $\ge +0.0500$ everywhere on $X \in [1.54, 2.02]$, $v \in [0, v_0]$, while Step 8 certifies (using the Mean Value Theorem over the interval box $x \in [1.50, 2.05]$ containing $(m\pm\frac{1}{2})^{2/3}\zeta$) that the remainder term has magnitude $\le 0.000030$. Hence $m^{-1}\partial_e \mathcal{F}(m, e) > 0.0499 > 0$ on $X \in [1.54, 2.02]$. Combined with Proposition 4.1, for every real $m \ge 100.5$ (in particular every integer $n \ge 100$), $\mathcal{F}(m, e)$ has **exactly one** zero $e(m) \in (0, 1)$, and it is simple ($\partial_e \mathcal{F}(m, e(m)) > 0$). $\square$

### Proposition 4.3 (Strict Monotonicity $a'(m) > 0$ and $e'(m) > 0$ for All $m \ge 100.5$)
Set $a = m(1 - e)^{3/2}$ so $e(v, a) = 1 - v a^{2/3}$, $d(v, a) = 2 v a^{2/3} - v^2 a^{4/3}$, and define the rescaled comparison function
$$
\widehat{\mathcal{F}}(v, a) := m^{-1/3}\mathcal{F}\big(m, e(v, a)\big) = \widehat{\mathcal{F}}_2(v, a) + \delta\widehat{\mathcal{F}}_2(v, a),
$$
where the 2-term Olver main part satisfies the exact smooth representation
$$
\widehat{\mathcal{F}}_2(v, a) = \frac{H_2(v, a, h) - H_2(v, a, -h)}{2h}, \qquad
H_2(v, a, t) := (1+t)^{4/3} G_2\big(X(v, a)(1+t)^{2/3}, v(1+t)^{-2/3}\big),
$$
with $X(v, a) = (2 a^{2/3} - v a^{4/3}) 2^{-2/3} S(d(v, a))^{2/3}$ analytic at $v = 0$.

1. **Root localization:** By Taylor's theorem, $\widehat{\mathcal{F}}_2(v, a) = H_{2,t}(v, a, 0) + \frac{h^2}{6} H_{2,ttt}(v, a, \theta h)$. Step 6 certifies $\widehat{\mathcal{F}}_2(v, 1.60) \ge +0.00283$ and $\widehat{\mathcal{F}}_2(v, 1.66) \le -0.00280$ for all $v \in [0, v_0]$, while Step 8 certifies $|\delta\widehat{\mathcal{F}}_2| \le 0.000007$. Hence the unique root satisfies $a(m) \in (1.60, 1.66)$ for all $m \ge 100.5$ (which maps strictly inside $X \in [1.54, 2.02]$).
2. **Exact $v$-derivative of $\widehat{\mathcal{F}}_2$:** Differentiating $q(v, h) = \frac{H_2(v, a, h) - H_2(v, a, -h)}{2h}$ along $h = \frac{1}{2}v^{3/2}$ gives
$$
\partial_v \widehat{\mathcal{F}}_2(v, a) = q_v(v, h) + q_h(v, h) h'(v),
$$
where $q_v(v, h) = H_{2,vt}(v, a, 0) + \frac{h^2}{6} H_{2,vttt}(v, a, \theta_1 h)$ and $|q_h(v, h) h'(v)| \le \frac{1}{3} h \sup_{|t|\le h} |H_{2,ttt}| \cdot \frac{3}{4} v^{1/2} = \frac{v^2}{8}\sup_{|t|\le h}|H_{2,ttt}|$. Step 7 certifies via 127 adaptive 2D mean-value-form boxes (`TDual` + `BiJet`) on $[1.60, 1.66] \times [0, v_0]$ that
$$
-0.10781 \le \partial_v \widehat{\mathcal{F}}_2(v, a) \le -0.01963.
$$
3. **Exact $v$-derivative of the remainder $\delta\widehat{\mathcal{F}}_2$:** Writing $\delta g_2(\nu, e) = g(\nu, e) - g_2(\nu, e)$ and applying the chain rule along $e = 1 - (a/m)^{2/3}$ (with $\partial_m|_a e = \frac{2}{3} a^{2/3} m^{-5/3}$ and including the exact $O(\nu^{-10/3})$ ODE defect $e\partial_e H_2 - \nu d J_2 = (d/\zeta)\nu^{-10/3}\phi \operatorname{Ai}(x) E_2(\zeta)$ with $|E_2| \le 0.02$ certified on $d \in [0, 0.28]$), Step 8 certifies for all $m \ge 100.5$:
$$
|\partial_v \delta\widehat{\mathcal{F}}_2(v, a)| = \frac{3}{2} m^{5/3} |\partial_m|_a \delta\widehat{\mathcal{F}}_2| \le 0.00491.
$$
Therefore $\partial_v \widehat{\mathcal{F}}(v, a) \le -0.01963 + 0.00491 = -0.01472 < 0$ everywhere on $[1.60, 1.66] \times [0, v_0]$.
4. **Implicit function theorem ($a'(m) > 0$ and $e'(m) > 0$):** Along $\widehat{\mathcal{F}}(v, a(m)) = 0$, we have $\partial_a \widehat{\mathcal{F}} = -\frac{2}{3} a^{-1/3} (m^{-1}\partial_e \mathcal{F}) \le -\frac{2}{3}(1.66)^{-1/3}(0.0500 - 0.00003) < -0.0281 < 0$ and $\partial_m \widehat{\mathcal{F}} = -\frac{2}{3} m^{-5/3}\partial_v \widehat{\mathcal{F}} > 0$. Thus
$$
a'(m) = -\frac{\partial_m \widehat{\mathcal{F}}}{\partial_a \widehat{\mathcal{F}}} = \frac{2}{3} m^{-5/3}\frac{|\partial_v \widehat{\mathcal{F}}|}{|\partial_a \widehat{\mathcal{F}}|} > 0 \qquad \forall\, m \ge 100.5.
$$
Moreover, using $|\partial_v \widehat{\mathcal{F}}| \le 0.10781 + 0.00491 = 0.11272$ and $|\partial_a \widehat{\mathcal{F}}| \ge 0.0281$, Step 8 verifies
$$
m\,a'(m) = \frac{2}{3} m^{-2/3} \frac{|\partial_v \widehat{\mathcal{F}}|}{|\partial_a \widehat{\mathcal{F}}|} \le 0.1236 < 1.60 < a(m) \qquad \forall\, m \ge 100.5.
$$
Since $1 - e(m) = (a(m)/m)^{2/3}$, we have $\frac{d}{dm}(a(m)/m) = \frac{m a'(m) - a(m)}{m^2} < 0$, hence $e'(m) > 0$ for all $m \ge 100.5$. Integrating over $[n+\frac{1}{2}, n+\frac{3}{2}]$ yields both $a_{n+1} > a_n$ and $e_{n+1} > e_n$ for every integer $n \ge 100$. $\square$

---

## Section 5. Exact Finite Certification ($1 \le n \le 100$) and Assembly of the Full Theorem

For every integer $1 \le n \le 100$, Step 9 of `verify_all.py` executes a completely self-contained, 100% exact pure-Python arbitrary-precision integer certification following the power-series / Bernstein / Descartes-rule method:

1. **Exact series and uniform tail:** Setting $q = e^2$ and $T_n(q) = q^{-n} J_n(ne)^2 = \sum_{j \ge 0} (-1)^j b_{nj} q^j$ with $b_{nj} = \frac{n^{2k}}{4^k (k!)^2}\binom{2k}{j}$ ($k = n+j$), the exact identity
$$
6 q^{2-n} g_n(e) = \sum_{j \ge 0} (-1)^j b_{nj} q^j P_{nk}(q), \qquad
P_{nk}(q) = n^2(3q - 2q^2) - 3n^2 k(1-q)(4 - 3q) + 6k^2\big(n^2(1-q)^2 + (1-q)\big)
$$
truncated at $M = 3n + 48$ has uniform tail error on $q \in [0, 1]$ bounded by $58 n^2 K^2 b_{n, M+1}$ ($K = n + M + 1$), because $|P_{nk}(q)| \le 29 n^2 k^2$ on $[0, 1]$ and $\frac{b_{n, j+1}(k+1)^2}{b_{nj} k^2} < \frac{1}{2}$ for all $j \ge 3n + 1$.
2. **Exact integer Bernstein exclusion:** Clearing denominators by $D = 6 \cdot 4^{n+M+2}((n+M+2)!)^2$ gives an exact integer polynomial $p(q)$ and integer tail $E$ with $|D q^{-j_n} F_n(e) - p(q)| \le E$ ($j_n = \max(0, n-2)$). Transforming to Bernstein basis of degree $b = \deg(p) \cdot (6 \text{ for } n < 8,\ 2 \text{ for } 8 \le n < 60,\ 1 \text{ for } n \ge 60)$ using exact Pascal additions yields integers $c_i = \binom{b}{i}\beta_i$. For every $1 \le n \le 100$, all $|c_i| > E \binom{b}{i}$ and the number of sign changes equals exactly $2, 3, 3, 3$ for $n = 1, 2, 3, 4$ and $1$ for $5 \le n \le 100$. By Descartes' rule applied to $q = t/(1+t)$, both $p - E$ and $p + E$ have at most that many zeros in $(0, 1)$.
3. **Exact rational isolation, simplicity, and ordering:** Each root bracket $[l, h] = [j-1, j+2]/10^{20}$ (107 brackets total, embedded directly in `verify_all.py`) satisfies the exact rational inequality $(\sigma p(e^2) - E) e^{2 j_n} > D \cdot 50(n+1)^6 (h - l)^2$ with opposite signs $\sigma = \pm 1$ at $l, h$. Since $|F_n''(e)| \le 50(n+1)^6$ (from $|\partial_e^i J_k(ne)| \le n^i$), the secant slope exceeds $\max|F_n''|\cdot(h-l)$, proving strict monotonicity of $F_n$ inside each bracket and hence simplicity of every zero. Exact rational comparisons certify $e_2 < e_3 < \dots < e_{100}$ and $4a_2^2 < 4a_3^2 < \dots < 4a_{100}^2$.
4. **Independent checks:** Step 9 also independently verifies all 214 bracket endpoint signs directly from the raw 5-order Bessel definition of $g_n(e)$ at 50-digit precision, confirms rejection of 8 adverse inputs, and checks that the certified $n = 100$ root satisfies $a_{100} \in (1.6214, 1.6215) \subset (1.60, 1.66)$.

### Complete Assembly
- **Assertion 1 (unique simple zero for all $n \ge 5$):** Section 5 certifies $5 \le n \le 100$; Propositions 4.1–4.2 certify all integers $n \ge 100$.
- **Assertion 2 ($e_{n+1} > e_n$ and $a_{n+1} > a_n$ for all $n \ge 2$):** Section 5 certifies $e_2 < \dots < e_{100}$ and $a_2 < \dots < a_{100}$; Proposition 4.3 certifies $e'(m) > 0$ and $a'(m) > 0$ for all real $m \ge 100.5$, hence $e_{100} < e_{101} < e_{102} < \dots$ and $a_{100} < a_{101} < a_{102} < \dots$.

Every integer $n \ge 5$ (for Assertion 1) and every integer $n \ge 2$ (for Assertion 2) is covered with zero gaps. **Q.E.D.**

---

## References

1. P. C. Peters and J. Mathews, *Gravitational Radiation from Point Masses in a Keplerian Orbit*, Phys. Rev. 131, 435–440 (1963), DOI: 10.1103/PhysRev.131.435.
2. C. P. L. Berry and J. R. Gair, *Gravitational wave energy spectrum of a parabolic encounter*, Phys. Rev. D 82, 107501 (2010), arXiv:1010.3865v2.
3. A. S. Hamers, *An improved numerical fit to the peak harmonic gravitational wave frequency emitted by an eccentric binary*, Res. Notes AAS 5, 275 (2021), arXiv:2111.08033v2.
4. X. Zhang and Z. Cui, *Which gravitational wave harmonic wins?*, pinned repository `https://github.com/DelicateNorman/eccentric-harmonic-crossings/tree/f393d7c2e0d88e448c7861947a9e04dc75acf1b7`.
5. F. W. J. Olver, *Asymptotics and Special Functions*, Academic Press (1974), Ch. 11 §10 (uniform Airy expansion for Bessel functions; see also NIST DLMF 10.20).
