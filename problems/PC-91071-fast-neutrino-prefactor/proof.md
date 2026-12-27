# PC-91071: Disproof of a Constant Exponential Prefactor for Minimum Peak Fast-Neutrino Growth at Small Flux

**Answer:** **NO.** There do **not** exist constants $\kappa > 0$ and $0 < C < \infty$ such that
$$Y_m - y \sim C \exp(-\kappa / m) \qquad (m \downarrow 0).$$

Instead, the exponentially rescaled excess growth $\exp(\kappa / m)(Y_m - y)$ exhibits persistent periodic oscillations in the inverse-flux budget $B = 1/m$ with period $\Delta B = y f(h)$ (the budget cost of adding one discrete beam to the limiting logarithmic lattice). Specifically, we prove that for the unique exponential rate $\kappa = \frac{2h}{y f(h)}$ established by Zhang and Cui (2026), any sequence of budgets shifted relative to a common lattice anchor separates strictly:
$$\liminf_{m \downarrow 0} e^{\kappa/m}(Y_m - y) \in (0, \infty) \implies \frac{\limsup_{m \downarrow 0} e^{\kappa/m}(Y_m - y)}{\liminf_{m \downarrow 0} e^{\kappa/m}(Y_m - y)} \ge 1.059487 > 1,$$
while direct high-precision continuation of the exact finite-flux KKT system shows that $e^{\kappa/m}(Y_m - y)$ oscillates periodically between $\approx 7.28$ and $\approx 22.17$ (a factor of $\approx 3.05$ per lattice period $\Delta B \approx 1.537734$).

---

## 1. Formulation and Notation

We follow the exact reduction established in Zhang and Cui (2026) (`proof.tex`, Sections 2–12). For $0 < m < 1/2$, set $B := 1/m > 2$ and $Y(B) := Y_{1/B}$. Under the flux-weighted probability measure $\nu = v h / m$ on $(0, 1]$, we have $\int v\,d\nu = 1/2$ and $\int v^{-1}\,d\nu \le B$, and $Y(B)$ is the minimum $Y > 0$ such that
$$\int_0^1 K_Y(r, v)\,d\nu(v) \le Y^2 \qquad \forall r \ge 0, \qquad K_Y(r, v) := \frac{4 + 2 r Y (1 - v^2)}{1 + r^2 v^2} = \frac{L_Y(r)}{1 + r^2 v^2} - \frac{2Y}{r},$$
where $L_Y(r) := 4 + 2Y(r + 1/r)$. Dropping the inverse-moment constraint $\int v^{-1}\,d\nu \le B$ gives the relaxed minimum $y = \inf_{B > 2} Y(B) \in (2.459, 2.465)$.

In logarithmic coordinates $x = -\log v \in [0, \infty)$ and $t = \log r \in \mathbb{R}$, push $d\nu / v$ forward to a nonnegative Radon measure $p$ on $[0, \infty)$. Because any feasible $\nu$ has no atom at $v = 0$, the constraints become:
$$\int_0^\infty e^{-x}\,dp(x) = 1, \qquad \int_0^\infty e^{-2x}\,dp(x) = \frac{1}{2}, \qquad \int_0^\infty dp(x) \le B,$$
and the growth-rate inequality for all $r = e^t \ge 0$ is equivalent to
$$(K * p)(t) \le F_Y(t) := \frac{Y^2 e^t + 2 Y}{2 + 2 Y \cosh t} \qquad \forall t \in \mathbb{R}, \qquad K(u) := \operatorname{sech}(u) = \frac{2}{e^u + e^{-u}}.$$
For any mean $b \in (0, 1)$, let $y(b)$ denote the relaxed minimum when the second constraint is replaced by $\int_0^\infty e^{-2x}\,dp(x) = b$ (so $y = y(1/2)$).

For any relaxed optimal pair $(\nu^*, \tau^*)$ with dual slope $c > 0$ satisfying
$$D(v) := \int K_y(r, v)\,d\tau^*(r) - y^2 + c\left(v - \frac{1}{2}\right) \ge 0 \qquad (0 < v \le 1),$$
push $\frac{r L_y(r)}{2 c}\,d\tau^*(r)$ forward under $t = \log r$ to a Radon measure $q^*$ on $\mathbb{R}$ (supported on $[\log r_0, \infty)$ for some $r_0 > 0$). Then $(K * q^*)(x) \le 1$ on $[0, \infty)$ with equality on $\operatorname{supp}(p^*)$, $(K * p^*)(t) \le F_y(t)$ on $\mathbb{R}$ with equality on $\operatorname{supp}(q^*)$, and both $p^*$ and $q^*$ have uniformly bounded mass on every unit interval. Moreover, by Zhang and Cui (Sections 8–12):
- Every vague limit of translates $(p^*(T_n + \cdot)/y, q^*(T_n + \cdot))$ as $T_n \to +\infty$ is a common translate of the canonical lattice
  $$L := f(h) \sum_{k \in \mathbb{Z}} \delta_{k h}, \qquad f(h) := \frac{1}{C(h)}, \qquad C(h) := \sum_{n \in \mathbb{Z}} \operatorname{sech}(n h),$$
  with unique spacing $h > 0$ determined by $f'(h) = j \in (0, 1/\pi)$, where $f''(h) < 0$ everywhere on $(0, \infty)$ and
  $$j \le \frac{1}{y} \int_{\mathbb{R}} F'_y(t)\,dq^*(t) = \frac{2 y}{c} \int \frac{y r + 1}{2 + y(r + 1/r)}\,d\tau^*(r).$$
- The exponential decay rate is $\kappa := \lim_{B \to \infty} -\frac{1}{B}\log(Y(B) - y) = \frac{2 h}{y f(h)}$.

Set $U_L(x) := (K * L)(x) = f(h)\sum_{k \in \mathbb{Z}} \operatorname{sech}(x - k h) \le 1$, which satisfies $U_L(x) = 1$ if and only if $x \in h\mathbb{Z}$.

---

## 2. Exact Concavity, Dual Sensitivity, and the Diamond Identity

### Lemma 1 (Strict concavity of $F_Y$ and convexity of $y(b)$ and $Y(B)$)
*For every $t \in \mathbb{R}$ and $Y > 0$,*
$$\frac{\partial^2 F_Y(t)}{\partial Y^2} = -\frac{8 e^{-t}}{(2 + 2 Y \cosh t)^3} < 0.$$
*Consequently, $Y \mapsto F_Y(t)$ is strictly concave and strictly increasing on $(0, \infty)$, the relaxed value $b \mapsto y(b)$ is convex on $(0, 1)$, and the finite-budget value $B \mapsto Y(B)$ is convex and decreasing on $(2, \infty)$.*

**Proof.** Put $\gamma := 2\cosh t = e^t + e^{-t} \ge 2$. Polynomial division in $Y$ yields
$$F_Y(t) = \frac{Y^2 e^t + 2Y}{2 + \gamma Y} = \frac{e^t}{\gamma} Y + \frac{2 e^{-t}}{\gamma^2} - \frac{4 e^{-t}}{\gamma^2(2 + \gamma Y)}.$$
Differentiating twice with respect to $Y$ gives
$$\frac{\partial F_Y(t)}{\partial Y} = \frac{e^t}{\gamma} + \frac{4 e^{-t}}{\gamma (2 + \gamma Y)^2} > 0, \qquad \frac{\partial^2 F_Y(t)}{\partial Y^2} = -\frac{8 e^{-t}}{(2 + \gamma Y)^3} < 0.$$
If $p_1$ is feasible for $(b_1, B_1, Y_1)$ and $p_2$ is feasible for $(b_2, B_2, Y_2)$, then for any $\alpha \in [0, 1]$, the convex combination $p_\alpha := (1 - \alpha)p_1 + \alpha p_2$ satisfies $\int e^{-x}\,dp_\alpha = 1$, $\int e^{-2x}\,dp_\alpha = (1-\alpha)b_1 + \alpha b_2$, $\int dp_\alpha \le (1-\alpha)B_1 + \alpha B_2$, and
$$(K * p_\alpha)(t) \le (1 - \alpha) F_{Y_1}(t) + \alpha F_{Y_2}(t) \le F_{(1-\alpha)Y_1 + \alpha Y_2}(t) \qquad \forall t \in \mathbb{R}.$$
Taking infima yields convexity of $y(b)$ on $(0, 1)$ and convexity of $Y(B)$ on $(2, \infty)$. $\square$

---

### Lemma 2 (Left-derivative relaxed dual $q_-^*$ and sensitivity constant $I^*$)
*The convex function $y(b)$ is finite on $(0, 1)$ and admits a finite positive left derivative $D_- := -y'_-(1/2) \in (0, \infty)$. Moreover, there exists a relaxed optimal dual $(c_-, \tau_-)$ at $b = 1/2$, with logarithmic pushforward $q_-^*$, such that*
$$I^* := \int_{\mathbb{R}} e^{-2t} \frac{\partial F_y(t)}{\partial Y}\,dq_-^*(t) \in (0, \infty), \qquad D_- = -y'_-(1/2) \le \frac{1}{I^*}.$$

**Proof.** For any $b \in (0, 1)$, the $k=0$ mode gives $y(b) \ge 2$, and the single atom $\delta_b$ satisfies $\int K_Y(r, v)\,d\delta_b \le Y^2$ for $Y = (1+b^2)/b$, so $y(b)$ is finite and convex on $(0, 1)$, hence continuous with a finite left derivative $y'_-(1/2) = \lim_{b \uparrow 1/2} \frac{y(1/2) - y(b)}{1/2 - b}$.

Choose $b_k \uparrow 1/2$ in $[0.45, 0.5)$. By continuity of $y(b)$, $y(b_k) \to y > 2.459$. Applying the separation argument of Zhang–Cui (Section 3) at each mean $b_k$ produces a dual probability $\tau_k$ supported on $[r_0, \infty)$ (with a uniform $r_0 > 0$, since $K_Y(r, v) \le 4 + 2 r Y < Y^2$ for small $r$) and slope $c_k > 0$ such that
$$D_k(v) := \int K_{y(b_k)}(r, v)\,d\tau_k(r) - y(b_k)^2 + c_k(v - b_k) \ge 0 \qquad \forall v \in (0, 1].$$
Evaluating at $v = 1/4$ and $v = 3/4$ bounds $c_k$ uniformly from above, while integrating against the fixed tilt measure $\lambda$ of mean $0.54$ from Zhang–Cui Section 4 (which satisfies $\int K_{y(b_k)}\,d\lambda \le y(b_k)^2 - 0.4$ for $y(b_k) \ge 2.459$) yields $c_k(0.54 - b_k) \ge 0.4$, hence $c_k \ge 4$.

Passing to a subsequence, $c_k \to c_- \ge 4$ and $\tau_k \to \tau_-$ weakly on the compactification $[r_0, \infty]$ (extending $K_Y(\infty, v) = 0$ continuously for each $v > 0$). For every $v \in (0, 1]$, $K_{y(b_k)}(\cdot, v) \to K_y(\cdot, v)$ uniformly on $[r_0, \infty]$, so
$$D_-(v) := \int K_y(r, v)\,d\tau_-(r) - y^2 + c_-(v - 1/2) \ge 0 \qquad \forall v \in (0, 1].$$
Fix a relaxed minimizer $\nu^*$ at $b = 1/2$. Integrating $D_-(v) \ge 0$ against $\nu^*$ and applying Fubini yields $\int (\int K_y(r, v)\,d\nu^*(v))\,d\tau_-(r) \ge y^2$, which forces $\tau_-(\{\infty\}) = 0$, $\int K_y(r, v)\,d\nu^*(v) = y^2$ on $\operatorname{supp}(\tau_-)$, and $D_-(v) = 0$ on $\operatorname{supp}(\nu^*)$. Thus $(c_-, \tau_-)$ is a valid relaxed optimal dual at $b = 1/2$. Moreover, integrating $D_-(v) \ge 0$ against any minimizer $\nu_k$ at $b_k < 1/2$ gives $\int K_y\,d\nu_k\,d\tau_- \ge y^2 + c_-(1/2 - b_k) > y^2$, so $y(b_k) > y$ for all $k$.

Now integrate $D_k(v) \ge 0$ against $\nu^*$. Using $\int K_y(r, v)\,d\nu^*(v) \le y^2$ and $K_{y(b_k)}(r, v) - K_y(r, v) = (y(b_k) - y)\frac{2r(1-v^2)}{1 + r^2 v^2}$, we obtain
$$c_k\left(\frac{1}{2} - b_k\right) \ge (y(b_k) - y)\left[y(b_k) + y - \int \left(\int \frac{2 r (1 - v^2)}{1 + r^2 v^2}\,d\nu^*(v)\right) d\tau_k(r)\right].$$
Set $\psi(r) := \int \frac{d\nu^*(v)}{1 + r^2 v^2}$. Because $\int K_y(r, v)\,d\nu^*(v) = 4\psi(r) + y\int \frac{2r(1-v^2)}{1+r^2 v^2}\,d\nu^*(v) \le y^2$, we have $\int \frac{2r(1-v^2)}{1+r^2 v^2}\,d\nu^*(v) \le y - \frac{4}{y}\psi(r)$ for every $r \ge 0$. Since $y(b_k) > y$, substituting this bound gives
$$c_k\left(\frac{1}{2} - b_k\right) \ge (y(b_k) - y)\left(y(b_k) + \frac{4}{y}\int \psi(r)\,d\tau_k(r)\right).$$
Since $\nu^*(\{0\}) = 0$, $\psi$ is continuous on $[r_0, \infty]$ with $\psi(\infty) = 0$. Because $\tau_k \to \tau_-$ weakly on $[r_0, \infty]$ and $\tau_-(\{\infty\}) = 0$, we have $\int \psi\,d\tau_k \to \int \psi\,d\tau_-$. Dividing by $1/2 - b_k > 0$ and letting $k \to \infty$ gives
$$-y'_-(1/2) = \lim_{k \to \infty} \frac{y(b_k) - y}{1/2 - b_k} \le \frac{c_-}{y + \frac{4}{y}\int \psi(r)\,d\tau_-(r)}.$$
Finally, we identify the denominator with $c_- I^*$. Recall $F_Y(t) = \frac{2r(Y^2 + 2Y/r)}{L_Y(r)}$ with $r = e^t$ and $L_Y(r) = 4 + 2Y(r + 1/r)$. Differentiating with respect to $Y$ at $Y = y$:
$$e^{-2t}\frac{\partial F_y(t)}{\partial Y} \cdot \frac{r L_y(r)}{2 c_-} = \frac{1}{c_-}\left[2 y + \frac{2}{r} - \frac{F_y(t)}{r}\left(r + \frac{1}{r}\right)\right].$$
On $\operatorname{supp}(\tau_-)$, $\int K_y(r, v)\,d\nu^*(v) = y^2$ gives both $F_y(t) = (K * p^*)(t) = 2 r \psi(r)$ and $L_y(r)\psi(r) = y^2 + 2y/r$, whence $2(r + 1/r)\psi(r) = y + 2/r - (4/y)\psi(r)$. Substituting into the bracket yields
$$e^{-2t}\frac{\partial F_y(t)}{\partial Y} \, dq_-^*(t) = \frac{1}{c_-}\left(y + \frac{4}{y}\psi(r)\right) d\tau_-(r) \qquad \text{on } \operatorname{supp}(q_-^*).$$
Integrating over $\mathbb{R}$ gives $I^* = \frac{1}{c_-}(y + \frac{4}{y}\int \psi\,d\tau_-) \in (0, \infty)$, proving $-y'_-(1/2) \le 1/I^*$. $\square$

---

### Lemma 3 (Golden Identity and Exact Diamond Identity)
*Fix the relaxed optimal pair $(p^*, q_-^*)$ from Lemma 2.*
1. *(Golden Identity)* For all $x, t \in \mathbb{R}$,
   $$\left(e^{-2x} + e^{-2t}\right)\operatorname{sech}(x - t) = 2 e^{-x} e^{-t}.$$
2. *(Primal-slack identity)* For any finite-mass nonnegative measure $p$ on $[0, \infty)$ with $\int e^{-x}\,dp = 1$ and $\int e^{-2x}\,dp = \frac{1}{2} + \delta a$,
   $$\int_0^\infty e^{-2x}\left(1 - (K * q_-^*)(x)\right) dp(x) + \int_{\mathbb{R}} e^{-2t}\left(F_y(t) - (K * p)(t)\right) dq_-^*(t) = \delta a.$$
3. *(Exact Diamond Inequality)* For every finite budget $B > 2$ and its optimal measure $p_B$ (achieving $Y(B) = y + \Delta(B)$ with $\Delta(B) > 0$),
   $$\int_0^\infty e^{-2x}\left(1 - (K * q_-^*)(x)\right) dp_B(x) + \int_{\mathbb{R}} e^{-2t}\left(F_{Y(B)}(t) - (K * p_B)(t)\right) dq_-^*(t) \le I^* \Delta(B).$$

**Proof.**
1. Direct algebra: $(e^{-2x} + e^{-2t})\frac{2}{e^{x-t} + e^{t-x}} = \frac{2 e^{-x-t}(e^{t-x} + e^{x-t})}{e^{x-t} + e^{t-x}} = 2 e^{-x} e^{-t}$.
2. Because $p^*$ and $q_-^*$ have uniformly bounded mass on every unit interval and $q_-^*$ is supported on $[\log r_0, \infty)$, all integrals weighted by $e^{-x}, e^{-2x}, e^{-t}, e^{-2t}$ are absolutely convergent. Integrating the Golden Identity against $dp(x)\,dq_-^*(t)$ gives
   $$\int_0^\infty e^{-2x}(K * q_-^*)(x)\,dp(x) + \int_{\mathbb{R}} e^{-2t}(K * p)(t)\,dq_-^*(t) = 2\left(\int_0^\infty e^{-x}\,dp\right)\left(\int_{\mathbb{R}} e^{-t}\,dq_-^*\right) = 2 \int_{\mathbb{R}} e^{-t}\,dq_-^*.$$
   For $p = p^*$, where $K * q_-^* = 1$ on $\operatorname{supp}(p^*)$, $K * p^* = F_y$ on $\operatorname{supp}(q_-^*)$, and $\int e^{-2x}\,dp^* = 1/2$, this yields $\frac{1}{2} + \int e^{-2t} F_y(t)\,dq_-^*(t) = 2\int e^{-t}\,dq_-^*$. Subtracting the two identities gives
   $$\int_0^\infty e^{-2x}(1 - K * q_-^*)\,dp + \int_{\mathbb{R}} e^{-2t}(F_y - K * p)\,dq_-^* = \int_0^\infty e^{-2x}\,dp - \frac{1}{2} = \delta a.$$
3. Apply part (2) to $p = p_B$ (which has $\delta a = 0$) and add $\int_{\mathbb{R}} e^{-2t}(F_{Y(B)}(t) - F_y(t))\,dq_-^*(t)$ to both sides:
   $$\int_0^\infty e^{-2x}(1 - K * q_-^*)\,dp_B + \int_{\mathbb{R}} e^{-2t}(F_{Y(B)} - K * p_B)\,dq_-^* = \int_{\mathbb{R}} e^{-2t}\left(F_{Y(B)}(t) - F_y(t)\right) dq_-^*(t).$$
   By Lemma 1, $Y \mapsto F_Y(t)$ is concave, so $F_{Y(B)}(t) - F_y(t) \le \Delta(B)\,\partial_Y F_y(t)$ for all $t \in \mathbb{R}$. Integrating against $e^{-2t}\,dq_-^*(t)$ yields the bound $\le I^* \Delta(B)$. $\square$

---

### Lemma 4 (Convexity Mixing Upper Bound)
*Suppose $\{p_n\}$ is a sequence of finite-mass nonnegative measures on $[0, \infty)$ satisfying:*
1. $\int_0^\infty e^{-x}\,dp_n = 1$,
2. $(K * p_n)(t) \le F_y(t)$ *for all* $t \in \mathbb{R}$,
3. $\delta a_n := \int_0^\infty e^{-2x}\,dp_n - \frac{1}{2} > 0$, *with* $\delta a_n \to 0$ *and* $\sqrt{\delta a_n}\,\int_0^\infty dp_n \to 0$.

*Then there exists a sequence $\varepsilon_n \to 0$ such that, setting $B_n := \int_0^\infty dp_n + \varepsilon_n$,*
$$I^* \Delta(B_n) \le (1 + o(1)) \, \delta a_n \qquad (n \to \infty).$$

**Proof.** Set $\eta_n := \sqrt{\delta a_n} \to 0$ and $b_n := \frac{1}{2} - \eta_n$ (for $n$ large enough that $b_n > 1/3$). Let $\nu_n^*$ be a relaxed minimizer at mean $b_n$ with value $y(b_n)$, and let $p_n^*$ be its logarithmic pushforward. Since $(K * p_n^*)(t) \le F_{y(b_n)}(t) \le y(b_n) \le 3$, $p_n^*$ has uniformly bounded mass per unit interval ($p_n^*([k, k+1]) \le 3\cosh(1/2) < 4$).

Put $d_n := \eta_n^2$ and $S_n := \log(1/d_n) = 2\log(1/\eta_n)$. Push all mass of $\nu_n^*$ on $(0, d_n)$ up to $d_n$: since $v \mapsto K_Y(r, v)$ is decreasing, every kernel integral decreases or stays unchanged, while $\nu_n^*((0, d_n)) = O(d_n)$ causes the mean to rise by some $\gamma_n \in [0, C_1 d_n^2] = O(\eta_n^4)$. Mix this truncated measure with $\delta_{1/4}$ in proportion $\rho_n = \frac{\gamma_n}{b_n - 1/4 + \gamma_n} = O(\eta_n^4)$ to restore the mean to $b_n$. Because $K_Y(r, 1/4)$ is uniformly bounded over $r \ge 0$ and $Y \in [2, 3]$, the resulting finite-budget measure $\nu^{(\eta_n)}$ (logarithmic measure $p^{(\eta_n)}$) satisfies:
- $\int e^{-x}\,dp^{(\eta_n)} = 1$, $\int e^{-2x}\,dp^{(\eta_n)} = b_n = \frac{1}{2} - \eta_n$,
- $(K * p^{(\eta_n)})(t) \le F_{Y^{(\eta_n)}}(t)$ for all $t \in \mathbb{R}$, with $Y^{(\eta_n)} \le y(b_n) + O(\eta_n^4)$,
- $\int dp^{(\eta_n)} \le p_n^*([0, S_n]) + d_n^{-1}\nu_n^*((0, d_n)) + 4 = O(\log(1/\eta_n)) = O(\log(1/\delta a_n))$.

Now form the convex combination $\tilde p_n := (1 - \alpha_n) p_n + \alpha_n p^{(\eta_n)}$ with $\alpha_n := \frac{\delta a_n}{\delta a_n + \eta_n} \in (0, 1)$. Then:
- $\int e^{-x}\,d\tilde p_n = 1$ and $\int e^{-2x}\,d\tilde p_n = (1 - \alpha_n)(\frac{1}{2} + \delta a_n) + \alpha_n(\frac{1}{2} - \eta_n) = \frac{1}{2}$.
- Its total budget is $B_n := \int d\tilde p_n = \int dp_n + \varepsilon_n$, where
  $$|\varepsilon_n| = \left|\alpha_n \int dp^{(\eta_n)} - \alpha_n \int dp_n\right| \le \sqrt{\delta a_n}\,O(\log(1/\delta a_n)) + \sqrt{\delta a_n}\int dp_n \longrightarrow 0.$$
- By Lemma 1 (concavity of $F_Y$ in $Y$), $\tilde p_n$ is feasible at level $\tilde Y_n := (1 - \alpha_n) y + \alpha_n Y^{(\eta_n)}$, so
  $$\Delta(B_n) \le \tilde Y_n - y = \alpha_n \left(y(1/2 - \eta_n) - y + O(\eta_n^4)\right) = \frac{\delta a_n}{\eta_n + \delta a_n}\left((-y'_-(1/2) + o(1))\eta_n\right) = \left(-y'_-(1/2) + o(1)\right)\delta a_n.$$
Multiplying by $I^*$ and applying $-y'_-(1/2) \le 1/I^*$ from Lemma 2 completes the proof. $\square$

---

## 3. Exact Rational Certificates for $y$, $j = f'(h)$, and $h > 1.97$

### Lemma 5 (Certified bounds $y \in (2.45994, 2.46005)$ and $h > 1.97$)
*The relaxed minimum $y$ and the unique limiting lattice spacing $h > 0$ satisfy*
$$\frac{122997}{50000} = 2.45994 < y < 2.46005 = \frac{49201}{20000}, \qquad j = f'(h) < \frac{268977980121}{10^{12}} < 0.268978, \qquad h > 1.97.$$

**Proof.** We establish three univariate rational polynomial positivity inequalities, each verified in exact rational arithmetic (`fractions.Fraction`) by Bernstein-basis de Casteljau subdivision in `verify_all.py`:

1. **Lower bound $y > l := 122997/50000$.** Take the 4-point rational dual probability $\tau_{\text{cert}}$ and slope $c_{\text{cert}} = 141161/12500$:
   $$(r_j, p_j) \in \left\{ \left(\frac{13194}{10000}, \frac{12235967}{12500000}\right),\; \left(\frac{1135}{100}, \frac{41479}{2000000}\right),\; \left(86, \frac{3747}{10000000}\right),\; \left(650, \frac{211}{25000000}\right) \right\}.$$
   Clearing the positive denominator $\prod_j(1 + r_j^2 v^2)$, the numerator of $\sum_j p_j K_l(r_j, v) - l^2 + c_{\text{cert}}(v - 1/2)$ is strictly positive on $v \in [0, 1]$ (certified in 19 Bernstein intervals). Since $K_Y/Y^2$ is strictly decreasing in $Y$, integrating against any relaxed feasible $\nu$ gives $y > l$.

2. **Upper bound $y < h_* := 49201/20000$.** Take the 4-point rational probability $\nu_{\text{cert}}$ of exact mean $1/2$:
   $$(v_i, w_i) \in \left\{ \left(\frac{5786}{10000}, \frac{413501989}{490500000}\right),\; \left(\frac{881}{10000}, \frac{33450289}{245250000}\right),\; \left(\frac{116}{10000}, \frac{1787}{100000}\right),\; \left(\frac{16}{10000}, \frac{679}{250000}\right) \right\}.$$
   Under $r = t/(1-t)$, the cleared numerator of $h_*^2 - \sum_i w_i K_{h_*}(r, v_i)$ is strictly positive on $t \in [0, 1]$ (certified in 17 Bernstein intervals), proving $y < h_*$.

3. **Slope-independent upper bound on $j = f'(h)$.** Consider the 3 velocities and positive weights
   $$(v_i, d_i) \in \left\{ \left(\frac{5786}{10000}, \frac{389713}{10000}\right),\; \left(\frac{881}{10000}, \frac{60743}{10000}\right),\; \left(\frac{116}{10000}, \frac{1037}{1000}\right) \right\}.$$
   Clearing the positive denominator $(l r^2 + 2r + l)\prod_{i=1}^3(1 + v_i^2 r^2)$, exact rational Bernstein subdivision under $r = t/(1-t)$ certifies (in 22 intervals) that
   $$\frac{l r + 1}{2 + l(r + 1/r)} < \sum_{i=1}^3 d_i \left(l^2 - K_l(r, v_i)\right) \qquad \forall r > 0.$$
   Divide by $l^2$. For every fixed $r > 0$, $Y \mapsto \frac{Y r + 1}{Y^2(2 + Y(r+1/r))} = \frac{r + 1/Y}{Y(2 + Y(r+1/r))}$ is strictly decreasing in $Y > 0$, whereas $Y \mapsto 1 - K_Y(r, v_i)/Y^2$ is strictly increasing in $Y > 0$. Since $y > l$, it follows that
   $$\frac{y r + 1}{2 + y(r + 1/r)} < \sum_{i=1}^3 d_i \left(y^2 - K_y(r, v_i)\right) \qquad \forall r > 0.$$
   Integrating against any relaxed optimal dual $\tau^*$ (with slope $c > 0$) and applying $\int (y^2 - K_y(r, v_i))\,d\tau^*(r) \le c(v_i - 1/2)$ cancels $c$ identically:
   $$j \le \frac{2 y}{c} \int \frac{y r + 1}{2 + y(r + 1/r)}\,d\tau^*(r) < 2 y \sum_{i=1}^3 d_i\left(v_i - \frac{1}{2}\right) < 2 h_* \sum_{i=1}^3 d_i\left(v_i - \frac{1}{2}\right) = \frac{268977980121}{10^{12}} =: j_{\text{ub}}.$$

4. **Strict lower bound $h > 1.97$.** Recall $f'(h) = -C'(h)/C(h)^2$ with $C(h) = 1 + 2\sum_{n=1}^\infty \operatorname{sech}(n h)$ and $-C'(h) = 2\sum_{n=1}^\infty n \operatorname{sech}(n h)\tanh(n h)$. Using $\operatorname{sech}(u) < 2 e^{-u}$ and $\tanh(u) < 1$ for $u > 0$, rigorous outward-rounded interval arithmetic (`mpmath.iv`, 30 terms plus exact geometric tail bounds) yields
   $$f'(1.97) \in [0.2690868062,\, 0.2690868063] > 0.2689779802 > j_{\text{ub}} > f'(h).$$
   Since $f'' < 0$ everywhere on $(0, \infty)$ (Zhang–Cui Section 11), $f'$ is strictly decreasing, so $h > 1.97$. $\square$

---

## 4. Universal Analytical Dual Lower Bound on $\Lambda_n(\theta)$

Fix the relaxed optimal pair $(p^*, q_-^*)$ of Lemma 2. By Zhang–Cui (Sections 8–11), there exists a sequence $T_n \to +\infty$ such that
$$\frac{1}{y} p^*(T_n + \cdot) \to L, \qquad q_-^*(T_n + \cdot) \to L \qquad \text{vaguely on } \mathbb{R}.$$
Because $K * q_-^*(T_n + \cdot) \to U_L$ uniformly on compact sets and $U_L < 1$ strictly on $\mathbb{R} \setminus h\mathbb{Z}$, for every compact $J \subset \mathbb{R} \setminus h\mathbb{Z}$ we have $p^*(T_n + J) = 0$ for all sufficiently large $n$. In particular, $T_n \pm h/2$ lie in empty gaps of $\operatorname{supp}(p^*)$. Define the anchor budget
$$B_n^* := p^*\!\left([0, T_n + h/2]\right),$$
and for every $\theta \in \mathbb{R}$ define the dimensionless rescaled excess
$$\Lambda_n(\theta) := \frac{I^*}{y} e^{2 T_n} e^{2 h \theta} \Delta\!\left(B_n^* + \theta y f(h)\right).$$

### Lemma 6 (Universal Chebyshev Dual Lower Bound for Every $h > 0$)
*Define $\lambda(h) := \frac{1 - e^{-h}}{1 - e^{-3h}} \in (0, 1)$. For every $\theta \in \mathbb{R}$ and every $\lambda \in [\lambda(h), 1]$,*
$$\liminf_{n \to \infty} \frac{I^*}{y} e^{2 T_n} \Delta\!\left(B_n^* + \theta y f(h)\right) \ge f(h)\left(\frac{1}{1 - e^{-2 h}} - \lambda(\theta + 1)\right).$$
*In particular, setting $\theta_2(\lambda) := \frac{1}{\lambda(1 - e^{-2 h})} - 1 - \frac{1}{2 h}$ gives*
$$\liminf_{n \to \infty} \Lambda_n(\theta_2(\lambda)) \ge L_{\text{dual}}(h; \lambda) := \frac{\lambda f(h)}{2 h} \exp\!\left(\frac{2 h}{\lambda(1 - e^{-2 h})} - 2 h - 1\right).$$

**Proof.** Fix $\theta \in \mathbb{R}$ and $\lambda \in [\lambda(h), 1]$, and write $B_n := B_n^* + \theta y f(h)$. Pass to a subsequence attaining $A := \liminf_{n\to\infty} \frac{I^*}{y} e^{2 T_n} \Delta(B_n)$. We may assume $A < \infty$ (otherwise the bound is trivial).

**Step 1 (Vague limit and limiting variational energy).** Define $P_n(\tilde x) := \frac{1}{y} p_{B_n}(T_n + \tilde x)$ on $[-T_n, \infty)$. Since $(K * P_n)(\tilde t) \le \frac{1}{y} F_{Y(B_n)}(T_n + \tilde t) \le \frac{Y(B_n)}{y} \to 1$, the measures $P_n$ have uniformly bounded mass on every unit interval. Passing to a further subsequence, $P_n \to P$ vaguely on $\mathbb{R}$ with $(K * P)(\tilde t) \le 1$ everywhere on $\mathbb{R}$.

By the Exact Diamond Inequality (Lemma 3(3)),
$$\int_{-T_n}^\infty e^{-2 \tilde x}\left(1 - (K * q_-^*)(T_n + \tilde x)\right) dP_n(\tilde x) + \int_{\mathbb{R}} e^{-2 \tilde t}\,\frac{F_{Y(B_n)}(T_n + \tilde t) - y(K * P_n)(\tilde t)}{y}\,dq_-^*(T_n + d\tilde t) \le \frac{I^*}{y} e^{2 T_n} \Delta(B_n).$$
On every compact $[-R, R]$, $e^{-2\tilde x}(1 - (K*q_-^*)(T_n + \tilde x)) \to e^{-2\tilde x}(1 - U_L(\tilde x))$ uniformly and $\frac{1}{y}(F_{Y(B_n)}(T_n + \tilde t) - y(K*P_n)(\tilde t)) \to 1 - (K*P)(\tilde t)$ uniformly, while $P_n \to P$ and $q_-^*(T_n + \cdot) \to L$ vaguely. Restricting to $[-R, R]$ and letting $n \to \infty$, then $R \to \infty$, yields
$$\mathcal{J}(P) := \int_{\mathbb{R}} e^{-2 \tilde x}\left(1 - U_L(\tilde x)\right) dP(\tilde x) + f(h) \sum_{k \in \mathbb{Z}} e^{-2 k h}\left(1 - (K * P)(k h)\right) \le A < \infty.$$

**Step 2 (Left asymptotics of $P$).** For any sequence of integers $m_j \to -\infty$, let $P_{-\infty}$ be any vague subsequential limit of $P(\cdot + m_j h)$. From $\mathcal{J}(P) < \infty$, on every $[-R, R]$ we have $\int_{-R}^R (1 - U_L)\,dP(\cdot + m_j h) \le e^{2(m_j h + R)} A \to 0$, so $\operatorname{supp}(P_{-\infty}) \subset h\mathbb{Z}$; and for every $k \in \mathbb{Z}$, $1 - (K * P)((m_j + k)h) \le \frac{1}{f(h)} e^{2(m_j + k)h} A \to 0$, so $(K * P_{-\infty})(k h) = 1$ on $h\mathbb{Z}$. Since $K$ is strictly positive definite (Zhang–Cui Sections 9 and 11), $P_{-\infty} = L$. Thus $P(\cdot - K h) \to L$ vaguely as $K \to +\infty$.

**Step 3 (Renormalized mass upper bound).** Fix an integer $K \ge 1$ and put $R_K := (K + 1/2) h$ and $X_n := T_n - R_K$. Write $q_{\le}^* := q_-^*|_{(-\infty, X_n]}$ and $q_{>}^* := q_-^*|_{(X_n, \infty)}$. Since $(K * q_{\le}^*)(x) = (K * q_-^*)(x) - (K * q_{>}^*)(x) \le 1 - (K * q_{>}^*)(x)$ on $[0, \infty)$, Fubini gives
$$\int_{-\infty}^{X_n} (K * p_{B_n})(t)\,dq_-^*(t) = \int_0^\infty (K * q_{\le}^*)(x)\,dp_{B_n}(x) \le p_{B_n}([0, X_n]) - \iint_{x \le X_n < t} K(x - t)\,dp_{B_n}\,dq_-^* + \iint_{t \le X_n < x} K(x - t)\,dp_{B_n}\,dq_-^*.$$
For $p^*$, equality holds in $(K * q_-^*)(x) = 1$ on $\operatorname{supp}(p^*)$ and $(K * p^*)(t) = F_y(t)$ on $\operatorname{supp}(q_-^*)$, so
$$p^*([0, X_n]) = \int_{-\infty}^{X_n} F_y(t)\,dq_-^*(t) + \iint_{x \le X_n < t} K(x - t)\,dp^*\,dq_-^* - \iint_{t \le X_n < x} K(x - t)\,dp^*\,dq_-^*.$$
Subtracting the two relations:
1. Using $F_{Y(B_n)}(t) \ge F_y(t)$ and Lemma 3(3),
   $$\int_{-\infty}^{X_n} \left(F_y(t) - (K * p_{B_n})(t)\right) dq_-^*(t) \le \int_{-\infty}^{X_n} \left(F_{Y(B_n)}(t) - (K * p_{B_n})(t)\right) dq_-^*(t) \le e^{-2 R_K} I^* e^{2 T_n} \Delta(B_n) \longrightarrow y A e^{-2 R_K}.$$
2. Since $(p^*(T_n + \cdot)/y, q_-^*(T_n + \cdot)) \to (L, L)$ and $L$ is symmetric about $-R_K = -(K + 1/2)h$, both boundary double integrals for $p^*$ converge as $n \to \infty$ to $y C_{\text{cut}}(h)$, where $C_{\text{cut}}(h) := f(h)^2 \sum_{r=1}^\infty r \operatorname{sech}(r h)$, so their difference vanishes in the limit.
3. Similarly, for $p_{B_n}$, as $n \to \infty$ the boundary difference divided by $y$ converges to
   $$E_K := \iint_{\tilde t \le -R_K < \tilde x} K(\tilde x - \tilde t)\,dP(\tilde x)\,dL(\tilde t) - \iint_{\tilde x \le -R_K < \tilde t} K(\tilde x - \tilde t)\,dP(\tilde x)\,dL(\tilde t).$$
   By uniform unit-interval bounds and Step 2 ($P(\cdot - K h) \to L$), both integrals converge to $C_{\text{cut}}(h)$ as $K \to \infty$, hence $E_K \to 0$.

Meanwhile, $B_n - p^*([0, X_n]) = p^*((T_n - R_K, T_n + h/2]) + \theta y f(h) \to (K + 1 + \theta) y f(h)$ (as $L$ has $K+1$ sites $k \in \{-K, \dots, 0\}$ in $(-R_K, h/2]$). By Fatou's lemma for vague convergence,
$$P([-R_K, \infty)) \le \liminf_{n \to \infty} P_n([-R_K, \infty)) = \liminf_{n \to \infty} \frac{B_n - p_{B_n}([0, X_n])}{y} \le (K + 1 + \theta) f(h) + A e^{-2 R_K} + E_K.$$
In particular, $P([-R_K, \infty)) < \infty$ for every $K \ge 1$, and
$$\limsup_{K \to \infty} \left(P([-R_K, \infty)) - (K + 1) f(h)\right) \le \theta f(h).$$

**Step 4 (Chebyshev positivity and dual integration).** Split $L = L_{< 0} + L_{\ge 0}$, where $L_{< 0} := f(h)\sum_{k \le -1} \delta_{k h}$ and $L_{\ge 0} := f(h)\sum_{k \ge 0} \delta_{k h}$. Define for $x \in \mathbb{R}$:
$$g(x) := e^{-2x}\left(1 - U_L(x)\right) + \lambda\left(1 - (K * L_{< 0})(x)\right) - \int_{0^-}^\infty e^{-2t} K(x - t)\,dL_{\ge 0}(t).$$
Using $1 - (K * L_{< 0})(x) = (1 - U_L(x)) + (K * L_{\ge 0})(x)$, rewrite $g$ as
$$g(x) = \left(e^{-2x} + \lambda\right)\left(1 - U_L(x)\right) + f(h) \sum_{k=0}^\infty \left(\lambda - e^{-2 k h}\right) \operatorname{sech}(x - k h).$$
We prove $g(x) \ge 0$ for all $x \in \mathbb{R}$. Since $1 - U_L \ge 0$, it suffices to show $\sum_{k=0}^\infty e^{-2 k h}\operatorname{sech}(x - k h) \le \lambda \sum_{k=0}^\infty \operatorname{sech}(x - k h)$. Write $\operatorname{sech}(x - k h) = 2 e^x w_k u_k(x)$ with $w_k := e^{-k h} > 0$ and $u_k(x) := (1 + e^{2x - 2 k h})^{-1}$. As $k \ge 0$ increases, $u_k(x)$ is strictly increasing while $a_k := e^{-2 k h}$ is strictly decreasing. By Chebyshev's sum inequality,
$$\left(\sum_{k=0}^\infty w_k a_k u_k(x)\right)\left(\sum_{j=0}^\infty w_j\right) - \left(\sum_{k=0}^\infty w_k a_k\right)\left(\sum_{j=0}^\infty w_j u_j(x)\right) = \frac{1}{2}\sum_{j, k \ge 0} w_j w_k (a_k - a_j)(u_k(x) - u_j(x)) \le 0,$$
whence
$$\frac{\sum_{k=0}^\infty e^{-2 k h}\operatorname{sech}(x - k h)}{\sum_{k=0}^\infty \operatorname{sech}(x - k h)} \le \frac{\sum_{k=0}^\infty e^{-3 k h}}{\sum_{k=0}^\infty e^{-k h}} = \frac{1 - e^{-h}}{1 - e^{-3 h}} = \lambda(h) \le \lambda.$$
Thus $g(x) \ge 0$ everywhere on $\mathbb{R}$.

Now integrate $g(x) \ge 0$ against the finite measure $P|_{[-R_K, \infty)}$:
$$0 \le \int_{-R_K}^\infty e^{-2x}(1 - U_L(x))\,dP(x) + \lambda \int_{-R_K}^\infty \left(1 - (K * L_{< 0})(x)\right) dP(x) - \int_{0^-}^\infty e^{-2t} (K * P_{[-R_K, \infty)})(t)\,dL_{\ge 0}(t).$$
1. By monotone convergence as $K \to \infty$, the third integral converges to $\int_{0^-}^\infty e^{-2t} (K * P)(t)\,dL_{\ge 0}(t) = \frac{f(h)}{1 - e^{-2h}} - \int_{0^-}^\infty e^{-2t}(1 - (K*P)(t))\,dL_{\ge 0}(t)$.
2. For the middle integral, Fubini and splitting $t < 0$ at $-R_K$ (using $L([-R_K, 0)) = K f(h)$) yield
   $$\int_{-R_K}^\infty \left(1 - (K * L_{< 0})(x)\right) dP(x) = \left(P([-R_K, \infty)) - K f(h)\right) + \int_{-R_K}^{0^-} \left(1 - (K * P)(t)\right) dL(t) + \tilde E_K,$$
   where $\tilde E_K := \iint_{x < -R_K \le t < 0} K(x-t)\,dP\,dL - \iint_{t < -R_K \le x} K(x-t)\,dP\,dL \to C_{\text{cut}}(h) - C_{\text{cut}}(h) = 0$ as $K \to \infty$ (since the strip $x < -R_K, t \ge 0$ contributes $O(e^{-R_K}) \to 0$).

Letting $K \to \infty$ and applying Step 3 (with $P([-R_K, \infty)) - K f(h) = (P([-R_K, \infty)) - (K+1) f(h)) + f(h)$), we obtain
$$\frac{f(h)}{1 - e^{-2 h}} - \lambda(\theta + 1) f(h) \le \int_{\mathbb{R}} e^{-2x}(1 - U_L(x))\,dP(x) + \lambda \int_{-\infty}^{0^-} (1 - K * P)\,dL + \int_{0^-}^\infty e^{-2t}(1 - K * P)\,dL.$$
Because $\lambda \le 1 < e^{-2 k h} = e^{-2 t}$ for every $t = k h < 0$, the right-hand side is bounded above by $\mathcal{J}(P) \le A$. Multiplying by $e^{2 h \theta}$ and evaluating at $\theta = \theta_2(\lambda)$ gives $\liminf_{n\to\infty}\Lambda_n(\theta_2(\lambda)) \ge L_{\text{dual}}(h; \lambda)$. $\square$

---

## 5. Explicit Primal Upper Bounds Across All $h > 1.97$

We construct two explicit finite-support tail modifications of $p^*$ around the same anchor sequence $T_n$, producing rigorous upper bounds on $\limsup_{n\to\infty}\Lambda_n(\theta_1)$ that strictly beat $L_{\text{dual}}(h; \lambda)$ across the entire half-line $h > 1.97$.

### Lemma 7 (1-Atom Tail Lumping Upper Bound — All $h > 0$)
*For every $h > 0$, define $\theta_1^{\text{lump}}(h) := \frac{e^{h/2}}{e^h - 1}$. There exists a sequence $\varepsilon_n \to 0$ such that*
$$\limsup_{n \to \infty} \frac{I^*}{y} e^{2 T_n} e^{2 h \theta_1^{\text{lump}}(h)} \Delta\!\left(B_n^* + \theta_1^{\text{lump}}(h) y f(h) + \varepsilon_n\right) \le U_{\text{lump}}(h) := f(h)\exp\!\left(\frac{2 h e^{h/2}}{e^h - 1}\right)\frac{e^{h/2} + e^{-h/2} - 1}{e^{2 h} - 1}.$$

**Proof.** Keep $p^*$ unchanged on $[0, T_n + h/2]$ and replace $p^*|_{(T_n + h/2, \infty)}$ by a single atom at $x_{\text{new}} = T_n + h/2$ of mass $w_{\text{lump}, n} := e^{T_n + h/2} M_{1, n}^+$, where $M_{k, n}^+ := \int_{T_n + h/2}^\infty e^{-k x}\,dp^*(x)$.
- **Exact mass and feasibility:** $\int_0^\infty e^{-x}\,dp_n = 1$ by construction. Every replaced piece of $\nu^*$-mass moves from $v < e^{-(T_n + h/2)}$ to $v_{\text{new}} = e^{-(T_n + h/2)} > v$. Because $v \mapsto K_y(r, v)$ is strictly decreasing, $\int K_y(r, v)\,d\nu_n(v) \le \int K_y(r, v)\,d\nu^*(v) \le y^2$ for every $r \ge 0$, i.e. $(K * p_n)(t) \le F_y(t)$ for all $t \in \mathbb{R}$.
- **Asymptotic budget and mean excess:** Since $\frac{1}{y} p^*(T_n + \cdot) \to L$ vaguely with uniform unit-interval bounds and $p^*$ has no mass near $T_n + h/2$,
  $$e^{T_n} M_{1, n}^+ \to \frac{y f(h)}{e^h - 1}, \qquad e^{2 T_n} M_{2, n}^+ \to \frac{y f(h)}{e^{2 h} - 1}.$$
  Hence $\int dp_n = B_n^* + w_{\text{lump}, n} = B_n^* + \theta_1^{\text{lump}}(h) y f(h) + o(1)$, and
  $$e^{2 T_n} \delta a_n = e^{2 T_n}\left(M_{1, n}^+ e^{-(T_n + h/2)} - M_{2, n}^+\right) \longrightarrow y f(h)\left(\frac{e^{-h/2}}{e^h - 1} - \frac{1}{e^{2 h} - 1}\right) = y f(h)\frac{e^{h/2} + e^{-h/2} - 1}{e^{2 h} - 1} > 0.$$
Because $B_n^* = O(T_n)$ and $\sqrt{\delta a_n} = O(e^{-T_n})$, we have $\sqrt{\delta a_n} \int dp_n = O(T_n e^{-T_n}) \to 0$. Applying Lemma 4 completes the proof. $\square$

---

### Lemma 8 (2-Atom Analytic Splice Upper Bound — Region $h \in [1.97, 2.45]$)
*Fix $\alpha := \frac{17}{20} = 0.85$. For $h \in [1.97, 2.45]$, put $q := e^{-h}$, $s(h) := \log(1 + q)$ (so $e^{-s} = \frac{1}{1+q}$), $M_{k,f} := \frac{1}{1 - q^k}$, and*
$$\delta_{1, f}(h) := \frac{101}{100}\,\frac{M_{3, f} - M_{1, f} e^{-2 s} / \left(1 + e^{-2(\alpha h + s)}\right)}{\frac{1}{2} e^{3 \alpha h} - e^{\alpha h} e^{-2 s} / \left(1 + e^{-2(\alpha h + s)}\right)}, \qquad w_{2, f}(h) := e^s\left(M_{1, f} - \delta_{1, f}(h) e^{\alpha h}\right).$$
*Set $\theta_1^{\text{sp}}(h) := \delta_{1, f}(h) + w_{2, f}(h) - 1$. Then $\delta_{1, f}(h) > 0$, $w_{2, f}(h) > 0$, and there exists a sequence $\varepsilon_n \to 0$ such that*
$$\limsup_{n \to \infty} \frac{I^*}{y} e^{2 T_n} e^{2 h \theta_1^{\text{sp}}(h)} \Delta\!\left(B_n^* + \theta_1^{\text{sp}}(h) y f(h) + \varepsilon_n\right) \le U_{\text{splice}}(h) := f(h)\exp\!\left(2 h \theta_1^{\text{sp}}(h)\right) \delta_{1, f}(h) e^{\alpha h}\left(e^{\alpha h} - \frac{1}{1 + q}\right).$$

**Proof.** For all sufficiently large $n$, delete $p^*|_{[T_n - h/2, \infty)}$ and replace it by two atoms: mass $y f(h)\delta_{1, f}(h)$ at $x_{1, n} := T_n - \alpha h$, and mass $w_{2, n}$ at $x_{2, n} := T_n + s(h)$ chosen so that $\int_0^\infty e^{-x}\,dp_n = 1$ identically:
$$w_{2, n} := e^{T_n + s(h)}\left(M_{1, n} - y f(h)\delta_{1, f}(h) e^{-(T_n - \alpha h)}\right), \qquad M_{k, n} := \int_{T_n - h/2}^\infty e^{-k x}\,dp^*(x).$$
By vague convergence $\frac{1}{y} p^*(T_n + \cdot) \to L$ and empty-gap separation at $T_n - h/2$, $e^{k T_n} M_{k, n} \to y f(h) M_{k, f}$ for $k = 1, 2, 3$, so $w_{2, n} \to y f(h) w_{2, f}(h) > 0$.

1. **Exact pointwise feasibility $(K * p_n)(t) \le F_y(t)$ on $(-\infty, T_n - \alpha h]$.** Let $\Delta p_n := p_n - p^*$. Because $\alpha = 0.85 > 0.5$, every point $x \in \operatorname{supp}(\Delta p_n)$ satisfies $x \ge T_n - \alpha h$. Thus for every $t \le T_n - \alpha h$ and every $x \in \operatorname{supp}(\Delta p_n)$, we have $x - t \ge 0$, so the exact identity
   $$\operatorname{sech}(x - t) = 2 e^{t - x} - \frac{2 e^{3t - 3x}}{1 + e^{2(t - x)}}$$
   holds without remainder. Since $\int e^{-x}\,d(\Delta p_n) = 0$, the $2 e^t$ terms cancel identically, yielding for every $t \le T_n - \alpha h$:
   $$(K * \Delta p_n)(t) = -2 e^{3(t - T_n)}\left[\frac{y f(h) \delta_{1, f} e^{3\alpha h}}{1 + e^{2(t - T_n + \alpha h)}} + \frac{w_{2, n} e^{-3 s}}{1 + e^{2(t - T_n - s)}} - e^{3 T_n}\int_{T_n - h/2}^\infty \frac{e^{-3 x}}{1 + e^{2(t - x)}}\,dp^*(x)\right].$$
   For all $t \le T_n - \alpha h$, we have $1 + e^{2(t - T_n + \alpha h)} \le 2$, $1 + e^{2(t - T_n - s)} \le 1 + e^{-2(\alpha h + s)}$, and $1 + e^{2(t - x)} \ge 1$. Hence the bracket is uniformly bounded below by
   $$y f(h)\left[\frac{1}{2}\delta_{1, f}(h) e^{3 \alpha h} + \frac{w_{2, f}(h) e^{-3 s}}{1 + e^{-2(\alpha h + s)}} - M_{3, f}\right] + o(1) = y f(h) \cdot \frac{1}{100}\left(M_{3, f} - \frac{M_{1, f} e^{-2 s}}{1 + e^{-2(\alpha h + s)}}\right) + o(1).$$
   Rigorous interval arithmetic (`verify_all.py`, Part B2) certifies that the numerator and denominator of $\delta_{1, f}(h)$ are strictly positive throughout $[1.97, 2.45]$, with Condition-1 bracket margin $\ge 8.5 \times 10^{-4} > 0$. Thus for all sufficiently large $n$, $(K * \Delta p_n)(t) < 0$ and hence $(K * p_n)(t) < (K * p^*)(t) \le F_y(t)$ for all $t \le T_n - \alpha h$.

2. **Exact pointwise feasibility $(K * p_n)(t) \le F_y(t)$ on $[T_n - \alpha h, \infty)$.** On the compact interval $\tilde t = t - T_n \in [-\alpha h, s(h)]$, $\frac{1}{y}(K * p_n)(T_n + \tilde t)$ converges uniformly to
   $$(K * P)(\tilde t) = \underbrace{f(h)\left(\sum_{m=1}^\infty \operatorname{sech}(\tilde t + m h) + \delta_{1, f}(h)\operatorname{sech}(\tilde t + \alpha h)\right)}_{A(\tilde t)} + \underbrace{f(h) w_{2, f}(h)\operatorname{sech}(\tilde t - s(h))}_{B(\tilde t)},$$
   while $F_y(T_n + \tilde t)/y \to 1$ uniformly. On $[-\alpha h, s(h)]$, every argument $\tilde t + m h$ ($m \ge 1$) and $\tilde t + \alpha h$ is nonnegative, so $A(\tilde t)$ is strictly decreasing, while $\tilde t - s(h) \le 0$, so $B(\tilde t)$ is strictly increasing. Hence on every subinterval $[t_0, t_1] \subset [-\alpha h, s(h)]$, $\max_{\tilde t \in [t_0, t_1]}(K * P)(\tilde t) \le A(t_0) + B(t_1)$. Adaptive outward-rounded interval arithmetic (`verify_all.py`, Part B2, 200 $h$-intervals and $10{,}895$ $(h, t)$-boxes) certifies $\max_{\tilde t \in [-\alpha h, s(h)]}(K * P)(\tilde t) < 1$ strictly for every $h \in [1.97, 2.45]$. Therefore, for all sufficiently large $n$, $(K * p_n)(t) < F_y(t)$ on $[T_n - \alpha h, T_n + s(h)]$. Finally, for $t \ge T_n + s(h)$, every point of $\operatorname{supp}(p_n)$ lies at $x \le T_n + s(h) \le t$, so $t \mapsto (K * p_n)(t)$ is strictly decreasing while $t \mapsto F_y(t)$ is strictly increasing; thus $(K * p_n)(t) < F_y(t)$ holds on all of $[T_n + s(h), \infty)$ as well.

3. **Budget and exact factored mean excess.** Since deleting $[T_n - h/2, T_n + h/2]$ removes mass $p^*([T_n - h/2, T_n + h/2]) \to y f(h)$ from $B_n^*$, we have $\int dp_n = B_n^* + (\delta_{1, f} + w_{2, f} - 1) y f(h) + o(1) = B_n^* + \theta_1^{\text{sp}}(h) y f(h) + o(1)$. For the mean excess, using $e^{-s} = (1 + q)^{-1}$ gives the exact cancellation $M_{1, f} e^{-s} = \frac{1}{(1-q)(1+q)} = \frac{1}{1 - q^2} = M_{2, f}$, whence
   $$\frac{e^{2 T_n} \delta a_n}{y f(h)} \longrightarrow \delta_{1, f}(h) e^{2\alpha h} + w_{2, f}(h) e^{-2 s} - M_{2, f} = \delta_{1, f}(h) e^{\alpha h}\left(e^{\alpha h} - \frac{1}{1 + q}\right) > 0.$$
   Applying Lemma 4 yields the stated upper bound. $\square$

---

## 6. Proof of the Main Theorem

### Theorem (Disproof of Constant Exponential Prefactor)
*There do not exist constants $\kappa' > 0$ and $0 < C < \infty$ such that $Y_m - y \sim C \exp(-\kappa'/m)$ as $m \downarrow 0$. More quantitatively, for $\kappa = \frac{2 h}{y f(h)}$, if $\liminf_{m \downarrow 0} e^{\kappa/m}(Y_m - y) \in (0, \infty)$, then*
$$\frac{\limsup_{m \downarrow 0} e^{\kappa/m}(Y_m - y)}{\liminf_{m \downarrow 0} e^{\kappa/m}(Y_m - y)} \ge 1.059487 > 1.$$

**Proof.** By Lemma 5, $h > 1.97$. We verify that for every $h > 1.97$, the ratio of the dual lower bound $L(h)$ of Lemma 6 to the primal upper bound $U(h)$ of Lemma 7 or Lemma 8 strictly exceeds $1.059487$ (note that the factor $f(h)$ cancels identically from every ratio $L(h)/U(h)$):

1. **Region I ($h \in [1.97, 2.45]$).** Outward-rounded interval arithmetic (`verify_all.py`, Part B2, 200 $h$-intervals) certifies
   $$\frac{L_{\text{dual}}(h; \lambda(h))}{U_{\text{splice}}(h)} \ge 1.059487 > 1 \qquad \forall h \in [1.97, 2.45].$$

2. **Region II ($h \in [2.45, 3.00]$).** Outward-rounded interval arithmetic (`verify_all.py`, Part B3, 30 subintervals) certifies
   $$\frac{L_{\text{dual}}(h; \lambda(h))}{U_{\text{lump}}(h)} \ge 1.069491 > 1 \qquad \forall h \in [2.45, 3.00].$$

3. **Region III ($h \in [3.00, \infty)$).** Taking $\lambda = 1$ in Lemma 6 gives
   $$2 e h\,\frac{L_{\text{dual}}(h; 1)}{f(h)} = \exp\!\left(\frac{2 h e^{-2 h}}{1 - e^{-2 h}}\right) > 1 \qquad \forall h > 0.$$
   Meanwhile, from Lemma 7,
   $$2 e h\,\frac{U_{\text{lump}}(h)}{f(h)} = 2 e h \exp\!\left(\frac{h}{\sinh(h/2)}\right)\left(\frac{e^{-h/2}}{e^h - 1} - \frac{1}{e^{2 h} - 1}\right) < 2 e \exp\!\left(\frac{h}{\sinh(h/2)}\right)\frac{h}{e^{3h/2} - e^{h/2}}.$$
   For $u > 0$, $\frac{d}{du}(u/\sinh u) = (\sinh u - u\cosh u)/\sinh^2 u < 0$, so $h/\sinh(h/2)$ is strictly decreasing on $(0, \infty)$. Moreover, for $h \ge 3$, $\frac{d}{dh}\log\frac{h}{e^{3h/2} - e^{h/2}} = \frac{1}{h} - \frac{3}{2} - \frac{1}{e^h - 1} < \frac{1}{3} - \frac{3}{2} < 0$, so $\frac{h}{e^{3h/2} - e^{h/2}}$ is strictly decreasing on $[3, \infty)$. Evaluating at $h = 3$ (certified in `verify_all.py`, Part B4):
   $$2 e h\,\frac{U_{\text{lump}}(h)}{f(h)} < 2 e \exp\!\left(\frac{3}{\sinh(3/2)}\right)\frac{3}{e^{9/2} - e^{3/2}} < 0.780170 < 1 < 2 e h\,\frac{L_{\text{dual}}(h; 1)}{f(h)} \qquad \forall h \ge 3,$$
   whence $L_{\text{dual}}(h; 1)/U_{\text{lump}}(h) > 1.281773 > 1$ for all $h \ge 3$.

Therefore, in all three cases (covering every $h > 1.97$), there exist $\theta_1, \theta_2 \in \mathbb{R}$, a sequence $\varepsilon_n \to 0$, and positive numbers $U(h) < L(h)$ with $L(h)/U(h) \ge 1.059487$ such that, setting $B_n^{(1)} := B_n^* + \theta_1 y f(h) + \varepsilon_n$ and $B_n^{(2)} := B_n^* + \theta_2 y f(h)$,
$$\limsup_{n \to \infty} \frac{I^*}{y} e^{2 T_n} e^{2 h \theta_1} \Delta\!\left(B_n^{(1)}\right) \le U(h) < L(h) \le \liminf_{n \to \infty} \frac{I^*}{y} e^{2 T_n} e^{2 h \theta_2} \Delta\!\left(B_n^{(2)}\right).$$

Now suppose for contradiction that $Y_m - y \sim C e^{-\kappa'/m}$ as $m \downarrow 0$ for some $\kappa' > 0$ and $C \in (0, \infty)$. By Zhang–Cui (Section 12), $\kappa' = \kappa = \frac{2 h}{y f(h)}$. Then as $n \to \infty$,
$$\frac{e^{2 h \theta_2}\Delta(B_n^{(2)})}{e^{2 h \theta_1}\Delta(B_n^{(1)})} = e^{2 h(\theta_2 - \theta_1)}\cdot \frac{C e^{-\kappa(B_n^* + \theta_2 y f(h))}(1 + o(1))}{C e^{-\kappa(B_n^* + \theta_1 y f(h) + \varepsilon_n)}(1 + o(1))} = e^{\kappa \varepsilon_n}(1 + o(1)) \longrightarrow 1.$$
On the other hand, multiplying numerator and denominator by $\frac{I^*}{y} e^{2 T_n} > 0$ gives
$$\liminf_{n \to \infty} \frac{e^{2 h \theta_2}\Delta(B_n^{(2)})}{e^{2 h \theta_1}\Delta(B_n^{(1)})} \ge \frac{L(h)}{U(h)} \ge 1.059487 > 1,$$
a contradiction. More generally, setting $m_- := \liminf_{B \to \infty} e^{\kappa B}\Delta(B)$ and $m_+ := \limsup_{B \to \infty} e^{\kappa B}\Delta(B)$, whenever $0 < m_- \le m_+ < \infty$ we have
$$\frac{m_+}{m_-} \ge \liminf_{n \to \infty} \frac{e^{\kappa B_n^{(2)}}\Delta(B_n^{(2)})}{e^{\kappa B_n^{(1)}}\Delta(B_n^{(1)})} = \liminf_{n \to \infty} e^{-\kappa \varepsilon_n} \frac{e^{2 h \theta_2}\Delta(B_n^{(2)})}{e^{2 h \theta_1}\Delta(B_n^{(1)})} \ge \frac{L(h)}{U(h)} \ge 1.059487. \qquad \square$$

---

## 7. Independent Numerical Cross-Check of the Full Finite-Flux Oscillation

In addition to the exact rational Bernstein certificates (Part A), rigorous outward-rounded interval arithmetic (Part B), and 40-digit algebraic identity checks (Part C), `verify_all.py` (Part D) independently continues the exact finite-flux KKT system from $B = 2.90$ to $B = 15.00$ ($606$ budgets, maximum KKT residual $1.22 \times 10^{-13}$):

- Relaxed optimum parameters (at $B = 15.0$):
  $$y \approx 2.459961149330336, \qquad h \approx 2.0242120026, \qquad f(h) \approx 0.6251050155,$$
  $$\Delta B = y f(h) \approx 1.5377340523, \qquad \kappa = \frac{2 h}{y f(h)} \approx 2.6327205274, \qquad I^* \approx 0.3151879061.$$
  Both $y \in (2.45994, 2.46005)$ and $h > 1.97$ lie cleanly inside our certified bounds.
- Across three consecutive lattice periods, $P(B) := e^{\kappa B}(Y(B) - y)$ repeats identically with a factor-of-$3$ oscillation:
  - Period 1 ($B \in [6.4, 8.0]$): $\min P \approx 7.277$, $\max P \approx 22.173$, ratio $\approx 3.047$.
  - Period 2 ($B \in [8.0, 9.6]$): $\min P \approx 7.284$, $\max P \approx 22.175$, ratio $\approx 3.044$.
  - Period 3 ($B \in [9.6, 11.2]$): $\min P \approx 7.298$, $\max P \approx 22.174$, ratio $\approx 3.039$.

The oscillation originates directly from discrete beam addition on the pinned logarithmic lattice: as $B$ increases by one period $\Delta B = y f(h)$, the optimal finite-flux measure transitions smoothly through an $(N, N-1)$ primal-dual regime (where adding fractional mass to the rightmost beam reduces the primal deficit nearly linearly rather than exponentially) before spawning a new dual contact in a narrow $(N, N)$ transition where $P(B)$ hits its periodic minimum.

---

## References

1. X. Zhang and Z. Cui, *Minimum peak growth of fast neutrino modes*, GitHub repository `DelicateNorman/weakest-fast-flavor-growth` at commit `32b910d971fcc61ec4d5823de90366e094a1d007` (26 December 2026), `proof.tex`, `certify.py`, `bench.json`, and `output.txt`.
2. D. F. G. Fiorillo and G. G. Raffelt, *Theory of neutrino fast flavor evolution. Part I. Linear response theory and stability conditions*, arXiv:2406.06708v3 (2024), Sections 2–3.
3. J. Tsuzurugi, *Which Fast Neutrino Flavor Instabilities Are Compatible with Angular Transport Moments?*, Zenodo doi:10.5281/zenodo.24767429, version 16, Sections II–V.
4. M. Sujan Islam et al., *Closure-Free Bounds on Fast Neutrino Flavor Growth over Three-Dimensional Wavevectors*, arXiv:2612.22528v2, Eqs. (2.3)–(2.5) and Theorem 1.
