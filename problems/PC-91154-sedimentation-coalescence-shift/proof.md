# Complete Proof for PC-91154: Extreme Arrival-Time Shift in Differential-Sedimentation Coalescence at Threshold $b = \lceil \sqrt{N} \rceil$

## Theorem

Let $q = 4/3$, $L = \log N$, and fix $\lambda > 0$ and $x \in \mathbb{R}$. Consider the continuous-time Markov chain initialized with $N$ monomers of mass $1$ and $M = \lfloor \lambda N / L^q \rfloor$ seeds of mass $2$, in which every unordered pair of distinct drops of masses $i, j$ merges into a single drop of mass $i + j$ at rate $K(i, j)/N$, where
$$
K(i, j) = (i^{1/3} + j^{1/3})^2 |i^{2/3} - j^{2/3}|, \qquad k_i = K(i, 1).
$$
Set $b = \lceil \sqrt{N} \rceil$, and let $\tau_b$ be the first physical time at which any drop has mass at least $b$ (or $\infty$ if none). For independent $\mathrm{Exp}(1)$ random variables $(E_j)_{j \ge 2}$, define
$$
T_m = \sum_{j=2}^{m-1} \frac{E_j}{k_j}, \qquad F_m(t) = \Pr(T_m \le t),
$$
and let $t = t_{N, b}(x)$ be the unique positive solution of $M F_b(t) = e^x$ for sufficiently large $N$. For $w > 0$, let $B_2(v) = w$, and for $j \ge 3$ let $B_j(0) = 0$ and
$$
B_j'(v) = k_{j-1} B_{j-1}(v) + \sum_{\substack{i + l = j \\ i > l \ge 2}} K(i, l) B_i(v) B_l(v).
$$
Set $W_j = \prod_{i=2}^{j-1} k_i$ (empty product $= 1$), $D_j(w) = \frac{\int_0^\infty e^{-v} B_j(v)\,dv}{w W_j}$, and $D(w) = \lim_{j \to \infty} D_j(w)$.

**Main Theorem (Affirmative resolution of PC-91154).** *For every fixed $\lambda > 0$ and $x \in \mathbb{R}$, we have $1 < D(\lambda a_\infty) < \infty$ and*
$$
\lim_{N \to \infty} \Pr\!\left(\tau_b > t_{N, b}(x)\right) = \exp\!\left\{-D(\lambda a_\infty) e^x\right\}, \qquad a_\infty = \left(\frac{\sqrt{8}}{\pi}\right)^{4/3}.
$$

---

## Proof Strategy and Overview

The difficulty in passing from the logarithmic threshold $b_c = \lceil c \log N \rceil$ ($c \le 1/5$) established in the proposer's note [Zhang–Cui] to the mesoscopic threshold $b = \lceil \sqrt{N} \rceil$ is threefold: (i) on the way from $2$ to $\sqrt{N}$, a winning collector actually absorbs $\Theta(\sqrt{N}/L^{4/3}) \gg 1$ nonmonomers, so free-history measures that ignore nonmonomer survival blow up exponentially; (ii) the worst-case deterministic monomer-depletion and Gronwall bounds fail; and (iii) mergers at intermediate masses $j \in [L/5, L^5]$ interact across the entire saddle-point scale.

We resolve all three obstacles via a three-zone mass decomposition
$$
2 \;\longrightarrow\; b_* := \lceil C_* L \rceil \;\longrightarrow\; b_1 := \lceil L^5 \rceil \;\longrightarrow\; b = \lceil \sqrt{N} \rceil,
$$
where $C_* \ge 500$ is a large constant sent to $\infty$ after $J \to \infty$ and $N \to \infty$:

1. **Threshold reduction ($b$ vs $b_1 = \lceil L^5 \rceil$).** Because $\sum_{m = b_1}^\infty k_m^{-1} = O(L^{-5/3}) = o(1/s)$ where $s \sim a_\infty L^{4/3}$ is the quantile-scale tilt, the reference collector satisfies $F_{b_1}(t + h/s) \sim F_b(t + h/s)$, and in the interacting system any drop reaching $b_1$ hits $b$ within an additional time $o_{\mathbb{P}}(1/s)$ once monomer depletion is controlled.
2. **Truncated-time free histories up to $2 b_*$ (Lemma 1).** Working in monomer time $u(t') = \int_0^{t'} (m_1(v)/N)\,dv$ and replacing the infinite-horizon Laplace transform by the truncated-time envelope $P_j(\sigma) = \inf_{\gamma \in [\sigma, s]} e^{(\gamma - \sigma) T} p_j(\gamma)$, we close a two-stage bound on $M_j = \sup_{\sigma \in [0, s]} \widehat{Q}_j^{[T]}(\sigma)/P_j(\sigma)$ for all $2 \le j \le 2 C_* L$. Stage 1 ($j \le c_0 L$) uses the gamma-moment bound at every $\gamma \in [\gamma_0(j), s]$; Stage 2 ($c_0 L < j \le 2 C_* L$) uses an exact Laplace-splitting inequality $e^{-\gamma v} = e^{-\sigma_1 v} e^{-\sigma_2 v}$ with $(\sigma_1, \sigma_2) = (\frac{i}{j}\gamma, \frac{l}{j}\gamma)$, whose continuum exponent is strictly negative by change of variables $y = \theta x$. Setting $\sigma = 0$ immediately yields the exact large-deviation bulk bounds $Q_j([0, T]) \le C e^{-I_j(T)}$ for all $j \le 2 b_*$.
3. **Zone-2 backward comparison and Dynkin Master Inequality.** On $[b_*, b_1)$, we keep the exact nonmonomer loss terms via Dynkin's formula applied to $\overline{S}(v) = \sum_{j = b_*}^{b_1 - 1} \overline{h}(j, v) N_j(v) + X_{\mathrm{entry}}^{(b_1)}(v)$, where $\overline{h}(j, v) = \Pr_j(\overline{\tau}_{b_1} \le T - v)$ is the hitting probability of a monotone static-bath dominating chain $\overline{M}$ on $\{b_*, \dots, b_1\}$. Because $\beta \mapsto I_\beta(t)$ is strictly concave and $C_* \ge 500$, the backward Laplace ratio satisfies $\overline{p}_{j, b_1}(s)/p_{j, b_1}(s) \le \exp(\sum_{m=j}^{b_1-1} \delta_m) \to 1$ uniformly for $j \in [b_*, b_1]$, cancelling the spurious $\eta$ factor that blew up free histories. Using $\|f_{A+B}\|_\infty \le \|f_A\|_\infty$ and a 4-case spine decomposition of Zone-1 arrivals avoids any $\sqrt{L}$ Markov loss and yields the sharp first-moment bound $\limsup_{N\to\infty} \mathbb{E}[X_{\mathrm{hit}}^{(b_1)}(T) \mathbf{1}_{\{\sigma_{\mathrm{bulk}} > T\}}] \le D(\lambda a_\infty) e^{x+h}$. Together with deterministic potential bounds $\Phi_{\mathrm{mid}}, \Phi_{\mathrm{high}}$, this also proves $\Pr(\sigma_{\mathrm{bulk}} \le T) \to 0$ (including $1 - f = O_{\mathbb{P}}(L^{-5/3})$) without circularity for both the $b_1$-removed and $b$-removed systems.
4. **Canonical-spine token lower bound and first-moment sandwich.** On the $b_1$-removed system, every drop hitting exact mass $J$ spawns a canonical-spine token that survives mergers whenever its host drop is the strictly larger parent (so every drop carries at most one living token). Driving each living token's auxiliary pure-birth counter $\underline{M}_\alpha$ by an exact superposition-thinning of its host's monomer clock yields a deterministic domination $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}}) \le X_{\mathrm{hit}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})$. All factorial moments of $\underline{X}_J^{\mathrm{spine}}$ converge to those of $\mathrm{Poisson}(D_J(\lambda a_\infty) e^{x+h})$, and combining with the first-moment upper bound forces $X_{\mathrm{hit}}^{(b_1)}(T) \xrightarrow{d} \mathrm{Poisson}(D(\lambda a_\infty) e^{x+h})$ directly—without needing higher factorial moments on the upper-bound side.

---

## Section 1. Kernel Bounds and Convergence of $D(w)$

**Lemma 1.1 (Kernel properties).**
1. $k_2 = 3$, and $m \mapsto k_m$ is strictly increasing on $[1, \infty)$.
2. For every integer $m \ge 2$,
   $$
   m^q \le k_m \le m^q e^{2 m^{-1/3}}.
   $$
3. For all integers $i > l \ge 1$, $K(i, l) \le \frac{27}{16} i^q < 4 i^q \le 4 k_i$.

*Proof.* Set $u = m^{1/3} \ge 1$; then $k_m = (u + 1)^2 (u^2 - 1) = (u + 1)^3 (u - 1) = u^4 + 2 u^3 - 2 u - 1$. At $m = 2$, $u^3 = 2$ and $u^4 = 2u$, so $k_2 = 2u + 4 - 2u - 1 = 3$. For $u \ge 1$, $\frac{d}{du}[(u+1)^3(u-1)] = (u+1)^2 (4u - 2) > 0$, proving strict monotonicity. For $m \ge 2$, set $y = m^{-1/3} \in (0, 2^{-1/3}]$; then $k_m / m^q = (1 + y)^3 (1 - y)$. Its derivative $(1+y)^2(2 - 4y)$ is positive on $(0, 1/2)$ and negative on $(1/2, 2^{-1/3}]$, so its minimum on $[0, 2^{-1/3}]$ is achieved at an endpoint: $1$ at $y = 0$, and $k_2 / 2^q = 3 / 2^{4/3} > 1.19 > 1$ at $y = 2^{-1/3}$. Also $(1+y)^2(1-y^2) \le (1+y)^2 \le e^{2y} = e^{2 m^{-1/3}}$. Finally, for $i > l \ge 1$, putting $r = (l/i)^{1/3} \in (0, 1)$ gives $K(i, l)/i^q = (1+r)^3(1-r)$, maximized at $r = 1/2$ with value $27/16 < 4$. $\square$

**Lemma 1.2 (Existence and finiteness of $D(w)$).** *For every $w > 0$, $D_j(w)$ is nondecreasing in $j$ and converges to a limit $D(w) \in (1, \infty)$, uniformly on bounded subsets of $[0, \infty)$.*

*Proof.* Expanding $B_j(v) = \sum_{1 \le r \le j/2} d_{j, r} W_j w^r \frac{v^{j - r - 1}}{(j - r - 1)!}$ gives $D_j(w) = \sum_r d_{j, r} w^{r - 1}$ with $d_{2, 1} = 1$, $d_{j, r} \ge 0$, and for $j \ge 3$,
$$
d_{j, r} = d_{j - 1, r} + \sum_{\substack{i + l = j,\ i > l \ge 2 \\ a + b' = r}} \frac{K(i, l) W_i W_l}{W_j} \binom{j - r - 2}{l - b' - 1} d_{i, a} d_{l, b'}. \tag{1.1}
$$
Thus $D_j$ is nondecreasing, $D_4(w) = 1$, and $D_5(w) = 1 + w \frac{K(3, 2)}{k_3 k_4} > 1$. Increasing $i - a - 1$ to $i - 2$ and $l - b' - 1$ to $l - 2$ bounds $\binom{j - r - 2}{l - b' - 1} \le \binom{j - 4}{l - 2} \le \binom{j - 2}{l - 2} = \frac{l - 1}{j - 1} \binom{j - 1}{l - 1}$. Let $A_{i, l} := \frac{K(i, l) W_i W_l}{W_j} \binom{j - 4}{l - 2}$. By Lemma 1.1, $K(i, l)/k_i \le 4$ and $W_i W_l / (W_j / k_i) \le e^{C_0 l^{2/3}} \left(\frac{(l-1)!\,i!}{(j-1)!}\right)^q$ with an absolute constant $C_0$ (using $\sum_{m=2}^{l-1} m^{-1/3} \le 2 l^{2/3}$). Setting $\mathcal{B} = \binom{j-1}{l-1} = \frac{(j-1)!}{(l-1)!\,i!}$, since $i > l$ the product formula gives $\mathcal{B} = \frac{j-1}{l-1} \prod_{r=1}^{l-2} \frac{i+r}{r} \ge \frac{j-1}{l-1} 2^{l-2}$. Hence
$$
A_{i, l} \le 4 e^{C_0 l^{2/3}} \frac{l - 1}{j - 1} \mathcal{B}^{1 - q} \le C i^{-q} l^q e^{C_0 l^{2/3}} 2^{-(q - 1)(l - 2)}. \tag{1.2}
$$
Therefore, for every $\rho \in (1, 2^{q - 1}) = (1, 2^{1/3})$, there is $C_\rho < \infty$ such that $A_{i, l} \le C_\rho i^{-q} \rho^{-l}$ for all $i > l \ge 2$.

From (1.1), $0 \le D_j - D_{j-1} \le w \sum_{i+l=j,\ i>l\ge 2} A_{i, l} D_i D_l$. Since $A_{i, l}$ is uniformly bounded, $D_j$ is majorized by the Taylor coefficients of the unique analytic solution $Y(z) = z^2 + z Y(z) + C_1 w Y(z)^2$ near $z = 0$, so $D_j \le C B^j$ for some $B > 1$. Given any $B > 1$, choose $B' \in (1, B]$ with $B / B' < \rho$ (taking $B' < \rho$ once $B < \rho^2$). Setting $\widetilde{D}_j = D_j / (B')^j$ and $\overline{D}_{j-1} = \max_{m < j} \widetilde{D}_m$, using $i > j/2$ gives
$$
\widetilde{D}_j \le \left(\frac{1}{B'} + C_\rho' w j^{-q} \sum_{l=2}^\infty \left(\frac{B}{B' \rho}\right)^l\right) \overline{D}_{j-1},
$$
where the multiplier is strictly less than $1$ for all large $j$; thus $D_j \le C' (B')^j$. Repeating finitely many times yields $D_j \le C'' B_0^j$ for some $B_0 \in (1, \rho)$. Plugging $D_l \le C'' B_0^l$ and $D_i \le D_{j-1}$ back into (1.1) yields $D_j \le (1 + C_w j^{-q}) D_{j-1}$ for all $j \ge 3$, whence $D(w) = \lim_{j \to \infty} D_j(w) \in (1, \infty)$ since $\sum j^{-q} < \infty$. Uniform convergence on bounded $[0, w_{\max}]$ follows from monotonicity in $w$ of the nonnegative increments $D_j(w) - D_{j-1}(w)$. $\square$

---

## Section 2. Reference Clock, Local Limit Theorem, and Threshold Equivalence

For $2 \le j \le m$ and $s > 0$, define
$$
p_m(s) = \mathbb{E}[e^{-s T_m}] = \prod_{r=2}^{m-1} \frac{k_r}{s + k_r}, \qquad p_{j, m}(s) = \prod_{r=j}^{m-1} \frac{k_r}{s + k_r},
$$
$$
t_{s, m} = \sum_{r=2}^{m-1} \frac{1}{s + k_r}, \qquad V_{s, m} = \sum_{r=2}^{m-1} \left(\frac{s}{s + k_r}\right)^2, \qquad V_s^{(j, m)} = \sum_{r=j}^{m-1} \left(\frac{s}{s + k_r}\right)^2.
$$
Abbreviate $t_s = t_{s, b}$ and $V_s = V_{s, b}$. For $c \in (0, \infty]$ and $a > 0$, set
$$
J_c(a) = \int_0^c \left[\log\!\left(1 + \frac{a}{y^q}\right) - \frac{a}{a + y^q}\right] dy.
$$
Integrating $\log(1 + a/y^q)$ by parts on $(0, \infty)$ gives $\int_0^\infty \log(1 + a/y^q)\,dy = q \int_0^\infty \frac{a}{a + y^q}\,dy$, so
$$
J_\infty(a) = (q - 1) \int_0^\infty \frac{a}{a + y^q}\,dy = (q - 1) a^{1/q} \int_0^\infty \frac{dz}{1 + z^q} = \frac{(q - 1)\pi}{q \sin(\pi / q)} a^{1/q} = \frac{\pi}{\sqrt{8}} a^{3/4}.
$$
Hence $J_\infty(a_\infty) = 1$ uniquely at $a_\infty = (\sqrt{8}/\pi)^{4/3}$, and
$$
\int_0^\infty \frac{a_\infty}{a_\infty + y^q}\,dy = \frac{1}{q - 1} = 3, \qquad c_V := \int_0^\infty \left(\frac{a_\infty}{a_\infty + y^q}\right)^2 dy \in (0, \infty).
$$

**Lemma 2.1 (Saddle-point asymptotics and local limit theorem at $b = \lceil \sqrt{N} \rceil$ and $b_1 = \lceil L^5 \rceil$).** *Fix $\lambda > 0$ and $x \in \mathbb{R}$, and set $t = t_{N, b}(x)$. For all sufficiently large $N$, there is a unique $s = s_N > 0$ with $t_s = t$. As $N \to \infty$:*
1. $s / L^q \to a_\infty$, $s t / L \to 3$ (so $t \sim 3 a_\infty^{-1} L^{-1/3}$), and $V_s / L \to c_V$.
2. *For every fixed $h \in \mathbb{R}$,*
   $$
   F_b(t + h/s) \sim \frac{p_b(s) e^{s t + h}}{\sqrt{2 \pi V_s}}, \qquad M F_b(t + h/s) \to e^{x + h}. \tag{2.1}
   $$
3. *With $b_1 = \lceil L^5 \rceil$, we have $s \mathbb{E}[T_{b_1, b}] = O(L^{-1/3}) \to 0$, $p_b(s) / p_{b_1}(s) \to 1$, $V_{s, b_1} / V_s \to 1$, and for every fixed $h \in \mathbb{R}$,*
   $$
   F_{b_1}(t + h/s) \sim F_b(t + h/s), \qquad M F_{b_1}(t + h/s) \to e^{x + h}. \tag{2.2}
   $$
4. *For any fixed $J \ge 2$ and $C_* \ge 500$ with $b_* = \lceil C_* L \rceil$, write $T_{j, m} = \sum_{r=j}^{m-1} E_r / k_r$ and let $f_{s T_{j, m}}^{\mathrm{tilt}}$ denote the density of $s T_{j, m}$ under the $s$-tilted law (where $E_r / k_r$ has rate $s + k_r$). Then:*
   - *$\|f_{s T_{J, b_*}}^{\mathrm{tilt}}\|_\infty \le (1 + o(1)) / \sqrt{2 \pi V_s^{(J, b_*)}}$, with $\lim_{N \to \infty} \sqrt{V_s / V_s^{(J, b_*)}} = \sqrt{c_V / c_V(C_*)}$, where $c_V(C_*) = \int_0^{C_*} \left(\frac{a_\infty}{a_\infty + y^q}\right)^2 dy = c_V - O(C_*^{-5/3})$.*
   - *Uniformly over all $2 \le j_1 < j_2 \le 2 b_*$ satisfying $j_2 - j_1 \ge b_* / 5$, we have $\|f_{s T_{j_1, j_2}}^{\mathrm{tilt}}\|_\infty \le C(C_*) / \sqrt{L}$ for a constant $C(C_*) < \infty$ depending only on $C_*$.*

*Proof.* For any sequence $s / L^q \to a \in (0, \infty)$ and $m / L \to \infty$ (in particular $m = b$ or $m = b_1$), Lemma 1.1 yields $k_r / r^q = 1 + O(r^{-1/3})$, and splitting the sums at $r = \lfloor L \rfloor$ gives the Riemann-sum limits
$$
\frac{-\log p_m(s) - s t_{s, m}}{L} \to J_\infty(a), \qquad \frac{s t_{s, m}}{L} \to \int_0^\infty \frac{a\,dy}{a + y^q}, \qquad \frac{V_{s, m}}{L} \to \int_0^\infty \left(\frac{a}{a + y^q}\right)^2 dy.
$$
Under the $s$-tilted law on $T_m$, the waits are independent exponentials of rates $s + k_r$, so $s T_m$ has mean $s t_{s, m}$, variance $V_{s, m}$, and characteristic function $\prod_{r=2}^{m-1} (1 - i u h_r)^{-1}$ where $h_r = s / (s + k_r) \in (0, 1)$. For the normalized variable $(s T_m - s t_{s, m}) / \sqrt{V_{s, m}}$, its characteristic function $\varphi_N(u)$ converges pointwise to $e^{-u^2/2}$ because $\sum_{r=2}^{m-1} h_r^3 \le V_{s, m} \asymp L$ implies $\sum_{r=2}^{m-1} (h_r / \sqrt{V_{s, m}})^3 = O(L^{-1/2}) \to 0$. Moreover, for at least $\lfloor L \rfloor$ indices $r \in [2, L + 1]$ we have $h_r \ge c_1 > 0$, so $|\varphi_N(u)| \le (1 + c_2 u^2 / L)^{-L / 2}$, which is dominated by an integrable function of $u$ for all $L \ge 3$. By Fourier inversion and dominated convergence, the normalized density converges uniformly on $\mathbb{R}$ to $(2 \pi)^{-1/2} e^{-z^2/2}$; in particular, the density $f_{s T_m}^{\mathrm{tilt}}(y)$ of $s T_m$ is $O(V_{s, m}^{-1/2})$ everywhere and asymptotic to $(2 \pi V_{s, m})^{-1/2}$ uniformly for $y = s t_{s, m} + O(1)$.

Untilting gives, for any fixed $h \in \mathbb{R}$,
$$
F_m(t_{s, m} + h/s) = p_m(s) e^{s t_{s, m} + h} \int_0^\infty e^{-z} f_{s T_m}^{\mathrm{tilt}}(s t_{s, m} + h - z)\,dz \sim \frac{p_m(s) e^{s t_{s, m} + h}}{\sqrt{2 \pi V_{s, m}}}, \tag{2.3}
$$
by dominated convergence. Setting $s = a L^q$ gives $L^{-1} \log(M F_b(t_s)) \to 1 - J_\infty(a)$. Since $t_s$ is strictly decreasing in $s$ with range $(0, \sum_{r=2}^{b-1} k_r^{-1})$ and $F_b$ is strictly increasing, for large $N$ there is a unique $s = s_N$ with $t_s = t = t_{N, b}(x)$, and bracketing $a_\infty$ on both sides yields $s_N / L^q \to a_\infty$, proving (1) and (2).

For (3), Lemma 1.1 implies
$$
\mathbb{E}[T_{b_1, b}] = \sum_{r = b_1}^{b - 1} \frac{1}{k_r} \le \sum_{r = b_1}^\infty r^{-4/3} \le \int_{b_1 - 1}^\infty y^{-4/3}\,dy = 3 (b_1 - 1)^{-1/3} = O(L^{-5/3}),
$$
so $s \mathbb{E}[T_{b_1, b}] = O(L^{-1/3}) \to 0$. Thus $0 \le -\log(p_b(s) / p_{b_1}(s)) \le s \mathbb{E}[T_{b_1, b}] \to 0$, $0 \le s(t_s - t_{s, b_1}) \le s \mathbb{E}[T_{b_1, b}] \to 0$, and $0 \le V_s - V_{s, b_1} \le s^2 \sum_{r=b_1}^\infty r^{-8/3} = O(L^{-17/3}) \to 0$. Applying (2.3) at $m = b_1$ with the vanishing shift $s(t - t_{s, b_1}) \to 0$ gives (2.2).

For (4), the first assertion follows by the exact same Fourier inversion on $T_{J, b_*}$ (deleting $J - 2$ initial terms changes $V_s$ by $O_J(1)$, and $V_s^{(J, b_*)} / L \to c_V(C_*)$). For the second assertion, for any $2 \le j_1 < j_2 \le 2 b_*$ with $j_2 - j_1 \ge b_* / 5$, every $r \in [j_1, j_2 - 1]$ satisfies $r \le 2 C_* L$, so $h_r = s / (s + k_r) \ge \kappa(C_*) > 0$ for all large $N$. By Fourier inversion,
$$
\|f_{s T_{j_1, j_2}}^{\mathrm{tilt}}\|_\infty \le \frac{1}{2 \pi} \int_{-\infty}^\infty \prod_{r = j_1}^{j_2 - 1} (1 + h_r^2 u^2)^{-1/2}\,du \le \frac{1}{2 \pi \sqrt{L}} \int_{-\infty}^\infty \left(1 + \frac{\kappa(C_*)^2 v^2}{L}\right)^{-C_* L / 10}\,dv \le \frac{C(C_*)}{\sqrt{L}},
$$
uniformly in $(j_1, j_2)$. $\square$

---

## Section 3. Monomer Time, Truncated Free Histories, and Uniform Two-Stage Bounds (Lemma 1)

Let $m_1(t')$ denote the number of monomers remaining at physical time $t'$, and define $f(t') = m_1(t') / N$ and the monomer clock
$$
u(t') = \int_0^{t'} f(v)\,dv.
$$
In monomer time $v = u(t')$ (while $m_1 > 0$), every active drop of mass $i \ge 2$ absorbs a monomer ($i \to i + 1$) at exact rate $k_i$, and every unordered pair of distinct active nonmonomers of masses $i, l \ge 2$ merges ($i, l \to i + l$) at rate $K(i, l) / (N f)$, where $f = m_1 / N$ is viewed as a function of monomer time.

For any parameter $\eta > 0$, define the free-history arrival measures $Q_j$ and occupation functions $R_j$ on $[0, \infty)$ recursively by $Q_2 = \delta_0$, $R_j(v) = \int_{[0, v]} e^{-k_j(v - u)} Q_j(du)$, and for $j \ge 3$,
$$
Q_j(dv) = \left[k_{j-1} R_{j-1}(v) + \eta \sum_{\substack{i + l = j \\ i > l \ge 2}} K(i, l) R_i(v) R_l(v)\right] dv =: Q_j^{\mathrm{mono}}(dv) + Q_{j, \mathrm{merg}}(dv). \tag{3.1}
$$
Fix $C_* \ge 500$, $h \in \mathbb{R}$, set $b_* = \lceil C_* L \rceil$ and $T = t_{N, b}(x) + h/s$, and assume $\eta > 0$ satisfies $\eta s \to w = \lambda a_\infty$ (so $\eta s \le w_+ := 2 \lambda a_\infty$ for large $N$). Define the truncated Laplace transforms on $[0, T]$ for $\sigma \in [0, s]$:
$$
\widehat{Q}_j^{[T]}(\sigma) := \int_{[0, T]} e^{-\sigma v} Q_j(dv), \qquad \widehat{R}_j^{[T]}(\sigma) := \int_0^T e^{-\sigma v} R_j(v)\,dv, \qquad \widehat{Q}_j(\sigma) := \int_{[0, \infty)} e^{-\sigma v} Q_j(dv).
$$
By Fubini's theorem, for every $j \ge 2$ and $\sigma \ge 0$,
$$
\widehat{R}_j^{[T]}(\sigma) = \int_{[0, T]} e^{-\sigma u} \left(\int_u^T e^{-(\sigma + k_j)(v - u)}\,dv\right) Q_j(du) \le \frac{\widehat{Q}_j^{[T]}(\sigma)}{\sigma + k_j}, \tag{3.2}
$$
and for every $v \in [0, T]$,
$$
e^{-\sigma v} R_j(v) = \int_{[0, v]} e^{-(\sigma + k_j)(v - u)} e^{-\sigma u} Q_j(du) \le \widehat{Q}_j^{[T]}(\sigma). \tag{3.3}
$$

Define the Chernoff envelope for $2 \le j \le 2 b_*$ and $\sigma \in [0, s]$:
$$
P_j(\sigma) := \inf_{\gamma \in [\sigma, s]} \left[e^{(\gamma - \sigma) T} p_j(\gamma)\right].
$$
Since $\frac{d}{d\gamma}[(\gamma - \sigma) T + \log p_j(\gamma)] = T - \sum_{m=2}^{j-1} (\gamma + k_m)^{-1}$ is strictly increasing in $\gamma$, and since for all $2 \le j \le 2 b_*$ we have
$$
\sum_{m=2}^{j-1} \frac{1}{s + k_m} \le \sum_{m=2}^{2 b_* - 1} \frac{1}{s + k_m} \sim \frac{L}{s} \int_0^{2 C_*} \frac{dy}{a_\infty + y^q} < \frac{3 L}{s} \sim T,
$$
for all sufficiently large $N$ the derivative at $\gamma = s$ is strictly positive for every $j \le 2 b_*$. Hence the infimum in $P_j(\sigma)$ is uniquely achieved at $\gamma_j(\sigma) := \max(\sigma, \gamma_0(j)) \in [\sigma, s)$, where $\gamma_0(j) \in [0, s)$ is the unique solution of $\sum_{m=2}^{j-1} (\gamma + k_m)^{-1} = T$ (with $\gamma_0(2) = 0$; note $\sum_{m=2}^{j-1} k_m^{-1} \ge k_2^{-1} = 1/3 > T$ for all $j \ge 3$ and large $N$, so $\gamma_0(j) > 0$ for all $3 \le j \le 2 b_*$). In particular:
- $j \mapsto \gamma_0(j)$ is strictly increasing on $[2, 2 b_*]$;
- $P_j(\gamma) = p_j(\gamma)$ whenever $\gamma \in [\gamma_0(j), s]$ (in particular $P_j(s) = p_j(s)$);
- $P_j(\sigma) \le p_j(\sigma)$ for all $\sigma \in [0, s]$;
- $P_j(0) = e^{\gamma_0(j) T} p_j(\gamma_0(j)) = \inf_{\gamma \in [0, s]} e^{\gamma T} p_j(\gamma)$.

Set
$$
U_j(\sigma) := \frac{\widehat{Q}_j^{[T]}(\sigma)}{P_j(\sigma)}, \qquad M_j := \sup_{\sigma \in [0, s]} U_j(\sigma), \qquad \overline{M}_j := \max_{2 \le m \le j} M_m,
$$
and at $\sigma = s$, define the normalized merger increments
$$
\Delta_j^{[T]} := \frac{\widehat{Q}_{j, \mathrm{merg}}^{[T]}(s)}{p_j(s)}, \qquad \Delta_{j, l \ge 3}^{[T]} := \frac{1}{p_j(s)} \sum_{\substack{i + l = j \\ i > l \ge 3}} \eta K(i, l) \int_0^T e^{-s v} R_i(v) R_l(v)\,dv.
$$
By (3.1)–(3.2), $Z_j^{[T]}(s) := \widehat{Q}_j^{[T]}(s) / p_j(s)$ satisfies $Z_2^{[T]}(s) = 1$ and $Z_j^{[T]}(s) \le Z_{j-1}^{[T]}(s) + \Delta_j^{[T]}$.

**Lemma 3.1 (Two-stage uniform bound on truncated free histories up to $2 b_*$).** *Fix $C_* \ge 500$, $h \in \mathbb{R}$, and $w_+ = 2 \lambda a_\infty$. There exist constants $C_1 = C_1(w_+)$, $C_2 = C_2(w_+)$, and $C_3 = C_3(w_+, C_*)$ such that for all sufficiently large $N$ and all $\eta$ with $\eta s \le w_+$:*
1. $\sup_{2 \le j \le 2 b_*} M_j \le 2 C_1$, *so in particular $Q_j([0, T]) = \widehat{Q}_j^{[T]}(0) \le 2 C_1 P_j(0)$ for all $2 \le j \le 2 b_*$.*
2. *For every integer $J \in [2, b_*]$,*
   $$
   \sum_{j = J + 1}^{2 b_*} \Delta_j^{[T]} \le C_2 J^{-1/3} + C_3 L^{-1/3}. \tag{3.4}
   $$
3. *For the upper half of Zone 1,*
   $$
   \sum_{j = \lfloor b_*/4 \rfloor + 1}^{2 b_*} \Delta_j^{[T]} \le C_3 L^{-1/3}, \qquad \sum_{j = \lfloor b_*/2 \rfloor + 1}^{2 b_*} \Delta_{j, l \ge 3}^{[T]} \le C_3 L^{-2/3}. \tag{3.5}
   $$

*Proof.* Set $c_0 := 10^{-8}$ and $j_0 := \lfloor c_0 L \rfloor$. We prove the lemma in two stages.

**Stage 1: Small masses $2 \le j \le j_0$.** We first check that $\gamma_0(j) \ge 10 k_j$ for all $3 \le j \le j_0$ and large $N$. For $j = 3$, $\gamma_0(3) = T^{-1} - k_2 \sim \frac{a_\infty}{3} L^{1/3} > 10 k_3$. For $4 \le j \le j_0$, since $k_m \le k_j$ for all $m \le j$ and $j - 2 \ge j/2$,
$$
T = \sum_{m=2}^{j-1} \frac{1}{\gamma_0(j) + k_m} \ge \frac{j - 2}{\gamma_0(j) + k_j} \ge \frac{j}{2(\gamma_0(j) + k_j)}.
$$
Using $T \le \frac{4}{a_\infty} L^{-1/3}$ for large $N$ and $k_j \le 4 j^{4/3}$ (Lemma 1.1),
$$
\frac{\gamma_0(j) + k_j}{k_j} \ge \frac{j}{2 T k_j} \ge \frac{a_\infty}{32 j^{1/3} L^{-1/3}} \ge \frac{a_\infty}{32 c_0^{1/3}} > 12.6 > 11,
$$
so $\gamma_0(j) \ge 10 k_j$ for every $3 \le j \le j_0$.

Now fix any $j \in [3, j_0]$ and any $\gamma \in [\gamma_0(j), s]$. Then $\max_{2 \le m \le j} k_m / \gamma \le 1/10$ and $\eta \gamma \le \eta s \le w_+$. Set $Z_m(\gamma) = \widehat{Q}_m(\gamma) / p_m(\gamma)$ for $2 \le m \le j$. By (3.1), $Z_2(\gamma) = 1$ and
$$
Z_m(\gamma) - Z_{m-1}(\gamma) = \sum_{\substack{i + l = m \\ i > l \ge 2}} \frac{\eta K(i, l)}{p_m(\gamma)} \int_0^\infty e^{-\gamma v} R_i(v) R_l(v)\,dv. \tag{3.6}
$$
Expanding $R_l(v)$ in histories and dropping waiting exponentials $e^{-k_r u} \le 1$ gives the gain-only bound
$$
R_l(v) \le W_l \sum_{1 \le b' \le l/2} d_{l, b'} \eta^{b' - 1} \frac{v^{l - b' - 1}}{(l - b' - 1)!}. \tag{3.7}
$$
Similarly, expanding $R_i(v)$ into ordered histories with $a$ seeds (having $i - a - 1$ events before observation time $v$), scaling event times by $v$ gives a fixed simplex domain with factor $v^{i - a - 1} e^{-v A}$ ($A \ge 0$ depending on scaled times). Integrating against $v^p e^{-\gamma v}\,dv$ gives the gamma-moment ratio $\frac{(i - a)^{\overline{p}}}{(\gamma + A)^p} \le \frac{(i - 1)^{\overline{p}}}{\gamma^p}$ for every integer $p \ge 0$, whence
$$
\int_0^\infty v^p e^{-\gamma v} R_i(v)\,dv \le \widehat{R}_i(\gamma) \frac{(i - 1)^{\overline{p}}}{\gamma^p} = \frac{\widehat{Q}_i(\gamma)}{\gamma + k_i} \frac{(i - 1)^{\overline{p}}}{\gamma^p}. \tag{3.8}
$$
Applying (3.7) to $R_l$ and (3.8) with $p = l - b' - 1$ to $R_i$ in (3.6), using $\frac{(i - 1)^{\overline{p}}}{p!} = \binom{i - 2 + p}{p} \le \binom{m - 4}{l - 2}$ and
$$
\frac{p_i(\gamma)}{(\gamma + k_i) p_m(\gamma)} = \frac{W_i}{W_m} \prod_{r = i + 1}^{m - 1} (\gamma + k_r) \le \frac{W_i}{W_m} \gamma^{l - 1} (1.1)^{l - 1},
$$
each $(i, l)$ summand in (3.6) is bounded by $Z_i(\gamma) A_{i, l} (1.1)^{l - 1} (\eta \gamma) D_l(\eta \gamma)$. Since $D_l(\eta \gamma) \le D(w_+)$ (Lemma 1.2) and $A_{i, l} \le C_\rho i^{-q} \rho^{-l}$ with $\rho = 1.15 \in (1.1, 2^{1/3})$ (from (1.2)), using $i > m/2$ and $Z_i(\gamma) \le Z_{m-1}(\gamma)$ yields
$$
0 \le Z_m(\gamma) - Z_{m-1}(\gamma) \le C'(w_+) m^{-q} Z_{m-1}(\gamma) \qquad (3 \le m \le j).
$$
Hence $Z_j(\gamma) \le \prod_{m=3}^\infty (1 + C'(w_+) m^{-q}) =: C_1(w_+)$. For every $\sigma \in [0, s]$, letting $\gamma = \gamma_j(\sigma) \in [\gamma_0(j), s]$ gives
$$
U_j(\sigma) = \frac{\widehat{Q}_j^{[T]}(\sigma)}{e^{(\gamma - \sigma) T} p_j(\gamma)} \le \frac{e^{(\gamma - \sigma) T} \widehat{Q}_j(\gamma)}{e^{(\gamma - \sigma) T} p_j(\gamma)} = Z_j(\gamma) \le C_1(w_+),
$$
so $M_j \le C_1(w_+)$ for all $2 \le j \le j_0$. Moreover, at $\sigma = s$, $\Delta_m^{[T]} \le Z_m(s) - Z_{m-1}(s) \le C_1(w_+) C'(w_+) m^{-q}$, so for every $J \in [2, j_0]$,
$$
\sum_{m = J + 1}^{j_0} \Delta_m^{[T]} \le C_1(w_+) C'(w_+) \sum_{m = J + 1}^\infty m^{-4/3} \le C_2(w_+) J^{-1/3}. \tag{3.9}
$$

**Stage 2: Intermediate masses $j_0 < j \le 2 b_*$.** We first derive a general recursion for $M_j$. Fix $j \in (j_0, 2 b_*]$ and $\sigma \in [0, s]$, and put $\gamma = \gamma_j(\sigma) = \max(\sigma, \gamma_0(j)) \in [\gamma_0(j), s]$. Since $\gamma \ge \gamma_0(j) \ge \gamma_0(j-1)$, we have $P_{j-1}(\gamma) = p_{j-1}(\gamma)$. By (3.2), the monomer term of $Q_j^{[T]}$ satisfies
$$
\int_0^T e^{-\sigma v} k_{j-1} R_{j-1}(v)\,dv \le e^{(\gamma - \sigma) T} k_{j-1} \widehat{R}_{j-1}^{[T]}(\gamma) \le e^{(\gamma - \sigma) T} \frac{k_{j-1}}{\gamma + k_{j-1}} \widehat{Q}_{j-1}^{[T]}(\gamma) \le M_{j-1} P_j(\sigma).
$$
For any merger pair $(i, l)$ with $i + l = j$, $i > l \ge 2$, and any splitting $\sigma_1 + \sigma_2 = \gamma$ with $\sigma_1 \in (0, \gamma]$ and $\sigma_2 \in [0, \gamma)$, inequalities (3.2)–(3.3) give
$$
\int_0^T e^{-\sigma v} R_i(v) R_l(v)\,dv \le e^{(\gamma - \sigma) T} \int_0^T e^{-\sigma_1 v} R_i(v) \cdot e^{-\sigma_2 v} R_l(v)\,dv \le e^{(\gamma - \sigma) T} \frac{\widehat{Q}_i^{[T]}(\sigma_1)}{\sigma_1 + k_i} \widehat{Q}_l^{[T]}(\sigma_2).
$$
Dividing by $P_j(\sigma) = e^{(\gamma - \sigma) T} p_j(\gamma)$ and bounding $\widehat{Q}_m^{[T]}(\sigma_r) \le M_m P_m(\sigma_r)$ yields
$$
M_j \le M_{j-1} + \sum_{\substack{i + l = j \\ i > l \ge 2}} \beta_{i, l} M_i M_l, \qquad \Delta_j^{[T]} \le \sum_{\substack{i + l = j \\ i > l \ge 2}} \beta_{i, l} M_i M_l, \tag{3.10}
$$
where
$$
\beta_{i, l} := \sup_{\gamma \in [\gamma_0(j), s]} \inf_{\substack{\sigma_1 + \sigma_2 = \gamma \\ \sigma_1 > 0,\ \sigma_2 \ge 0}} \frac{\eta K(i, l)}{\sigma_1 + k_i} \cdot \frac{P_i(\sigma_1) P_l(\sigma_2)}{p_j(\gamma)}.
$$
(For $\Delta_{j, l \ge 3}^{[T]}$, the same inequality holds with the sum restricted to $l \ge 3$.)

We now bound $\beta_{i, l}$ for $j_0 < j \le 2 b_*$ and $\gamma \in [\gamma_0(j), s]$. Since $\gamma_0(j) \ge \gamma_0(j_0) \ge 10 k_{j_0} \ge 10 (c_0 L / 2)^q =: \kappa_0 L^q$ for large $N$, every $\gamma \in [\gamma_0(j), s]$ satisfies $\kappa_0 L^q \le \gamma \le 2 a_\infty L^q$. Moreover, $i > j/2 > \frac{c_0}{2} L$, so $k_i \ge (c_0 / 2)^q L^q$ and $\gamma / k_i \le 2 a_\infty (c_0 / 2)^{-q} =: \Lambda_0$.

- **Case 2a ($l = 2$).** Choose $\sigma_1 = \gamma$, $\sigma_2 = 0$. Since $P_2(0) = 1$ and $\gamma \ge \gamma_0(j) \ge \gamma_0(i)$, we have $P_i(\gamma) = p_i(\gamma)$, so by Lemma 1.1,
  $$
  \beta_{i, 2} \le \frac{\eta K(i, 2)}{\gamma + k_i} \cdot \frac{(\gamma + k_i)(\gamma + k_{i+1})}{k_i k_{i+1}} \le 4 \eta \left(1 + \frac{\gamma}{k_{i+1}}\right) \le 4 (1 + \Lambda_0) \eta = O_{c_0}(L^{-4/3}).
  $$

- **Case 2b ($3 \le l \le \lfloor c_1 L \rfloor$, for a constant $c_1 \in (0, c_0)$ chosen below).** Choose $\theta = i/j \in (1/2, 1)$, $\sigma_1 = \theta \gamma$, $\sigma_2 = (1 - \theta) \gamma$, and use $P_m(\cdot) \le p_m(\cdot)$. Observe that
  $$
  \frac{p_i(\theta \gamma)}{p_j(\gamma)} = \left[\prod_{m=2}^{i-1} \left(1 + \frac{(1 - \theta)\gamma}{\theta \gamma + k_m}\right)\right] \prod_{m=i}^{j-1} \left(1 + \frac{\gamma}{k_m}\right).
  $$
  Since $1 - \theta = l/j$, $\theta \ge 1/2$, and $\gamma \ge \gamma_0(j)$ implies $\sum_{m=2}^{j-1} (\gamma + k_m)^{-1} \le T \le \frac{4}{a_\infty} L^{-1/3}$, the first product is at most
  $$
  \exp\!\left(\frac{2 l}{j} \sum_{m=2}^{j-1} \frac{\gamma}{\gamma + k_m}\right) \le \exp\!\left(\frac{2 l \gamma T}{c_0 L}\right) \le \exp\!\left(\frac{16}{c_0} l\right),
  $$
  and the second product is at most $(1 + \Lambda_0)^l$. Meanwhile, $\sigma_2 = \frac{l}{j} \gamma \ge \frac{\kappa_0}{2 C_*} l L^{1/3}$, and $k_m \le 4 l^{4/3}$ for $2 \le m \le l - 1$, so
  $$
  p_l(\sigma_2) = \prod_{m=2}^{l-1} \frac{k_m}{\sigma_2 + k_m} \le \prod_{m=2}^{l-1} \frac{4 l^{4/3}}{\frac{\kappa_0}{2 C_*} l L^{1/3}} = \left(\frac{8 C_*}{\kappa_0} \left(\frac{l}{L}\right)^{1/3}\right)^{l - 2}.
  $$
  Since $\frac{\eta K(i, l)}{\theta \gamma + k_i} \le 4 \eta$, setting $K_1 := (1 + \Lambda_0) e^{16/c_0}$ and $K_2 := \frac{8 C_*}{\kappa_0} K_1$ gives
  $$
  \beta_{i, l} \le 4 \eta K_1^2 \left(K_2 \left(\frac{l}{L}\right)^{1/3}\right)^{l - 2}. \tag{3.11}
  $$
  Fix $c_1 \in (0, c_0)$ small enough that $K_2 c_1^{1/3} \le 1/2$. Splitting $3 \le l \le \lfloor c_1 L \rfloor$ into $3 \le l \le 10$ (where $(l/L)^{(l-2)/3} = O(L^{-1/3})$), $11 \le l \le L^{1/2}$ (where $(K_2 (l/L)^{1/3})^{l-2} \le (K_2 L^{-1/6})^9 \cdot 2^{-(l-11)}$), and $L^{1/2} < l \le c_1 L$ (where $(K_2 (l/L)^{1/3})^{l-2} \le 2^{-(l-2)} \le 2^{-L^{1/2}}$) yields, for all sufficiently large $N$,
  $$
  \sum_{l = 3}^{\lfloor c_1 L \rfloor} \beta_{j - l, l} \le C_4(c_0, C_*) L^{-5/3}. \tag{3.12}
  $$

- **Case 2c ($\lfloor c_1 L \rfloor < l < j/2$).** Again choose $\theta = i/j$, $\sigma_1 = \theta \gamma$, $\sigma_2 = (1 - \theta)\gamma$, and bound $P_m(\cdot) \le p_m(\cdot)$ and $\frac{\eta K(i, l)}{\theta \gamma + k_i} \le 4 \eta$. Write $\alpha = i/L$, $\beta = l/L$, and $\tilde{\gamma} = \gamma / L^q$; then $(\alpha, \beta, \tilde{\gamma})$ lies in the compact set
  $$
  \mathcal{K} := \{(\alpha, \beta, \tilde{\gamma}) : c_1 \le \beta \le \alpha,\ \alpha + \beta \le 2 C_*,\ \kappa_0 \le \tilde{\gamma} \le 2 a_\infty\}.
  $$
  By Lemma 1.1, $\left|\log(1 + \gamma/k_m) - \log(1 + \gamma/m^q)\right| \le 2 m^{-1/3}$, whose sum up to $2 b_*$ is $O_{C_*}(L^{2/3}) = o(L)$, and monotonicity of $x \mapsto \log(1 + \tilde{\gamma}/x^q)$ gives uniform Riemann-sum error $O(L^{-1} \log L)$ across all $m_0 \in [2, 2 b_*]$ and $\tilde{\gamma} \in [0, 2 a_\infty]$. Hence
  $$
  \frac{1}{L} \log \frac{p_i(\theta \gamma) p_l((1 - \theta)\gamma)}{p_j(\gamma)} = E_2(\alpha, \beta, \tilde{\gamma}) + o_{C_*}(1)
  $$
  uniformly on $\mathcal{K}$, where
  $$
  E_2(\alpha, \beta, \tilde{\gamma}) := \int_0^{\alpha+\beta} \log\!\left(1 + \frac{\tilde{\gamma}}{x^q}\right) dx - \int_0^\alpha \log\!\left(1 + \frac{\theta \tilde{\gamma}}{y^q}\right) dy - \int_0^\beta \log\!\left(1 + \frac{(1-\theta)\tilde{\gamma}}{y^q}\right) dy.
  $$
  Substituting $y = \theta x$ in the second integral and $y = (1 - \theta) x$ in the third gives
  $$
  E_2(\alpha, \beta, \tilde{\gamma}) = -\int_0^{\alpha+\beta} \left[\theta \log\!\left(1 + \frac{(\theta^{-1/3} - 1)\tilde{\gamma}}{x^q + \tilde{\gamma}}\right) + (1-\theta) \log\!\left(1 + \frac{((1-\theta)^{-1/3} - 1)\tilde{\gamma}}{x^q + \tilde{\gamma}}\right)\right] dx.
  $$
  Since $\alpha + \beta \ge 2 c_1$, $1 - \theta = \frac{\beta}{\alpha + \beta} \in [\frac{c_1}{2 C_*}, \frac{1}{2}]$, $(1 - \theta)^{-1/3} \ge 2^{1/3}$, and $\tilde{\gamma} \ge \kappa_0$, restricting the integral to $x \in [0, 2 c_1]$ yields the explicit positive lower bound
  $$
  -E_2(\alpha, \beta, \tilde{\gamma}) \ge 2 c_1 \cdot \frac{c_1}{2 C_*} \log\!\left(1 + \frac{(2^{1/3} - 1)\kappa_0}{(2 c_1)^q + \kappa_0}\right) =: 2 c_2(c_1, C_*) > 0.
  $$
  Consequently, for all large $N$ and all $\lfloor c_1 L \rfloor < l < j/2$,
  $$
  \beta_{i, l} \le 4 \eta e^{-c_2 L} \le 4 N^{-c_2}. \tag{3.13}
  $$

We now close the induction on $j = j_0 + 1, \dots, 2 b_*$ with hypothesis $\overline{M}_{j-1} \le 2 C_1$ (true at $j = j_0 + 1$ by Stage 1). Since $c_1 < c_0$, every $l \le \lfloor c_1 L \rfloor$ already satisfies $M_l \le C_1$ by Stage 1. Plugging Cases 2a, 2b, and 2c into (3.10) gives
$$
M_j \le M_{j-1} + C_1 \left(4(1+\Lambda_0)\eta + C_4 L^{-5/3}\right) \overline{M}_{j-1} + 8 b_* N^{-c_2} \overline{M}_{j-1}^2 \le \left(1 + C_5 L^{-4/3}\right) \overline{M}_{j-1},
$$
where $C_5 = C_5(w_+, C_*)$. Inducting across the at most $2 C_* L$ steps gives
$$
\overline{M}_{2 b_*} \le C_1 \left(1 + C_5 L^{-4/3}\right)^{2 C_* L} \le C_1 \exp\!\left(2 C_* C_5 L^{-1/3}\right) \le 2 C_1
$$
for all sufficiently large $N$, proving (1). Substituting $\overline{M}_{2 b_*} \le 2 C_1$ back into (3.10) gives $\Delta_j^{[T]} \le C_6(w_+, C_*) L^{-4/3}$ and $\Delta_{j, l \ge 3}^{[T]} \le C_6(w_+, C_*) L^{-5/3}$ for every $j \in (j_0, 2 b_*]$. Summing over $j$ and combining with (3.9) yields (3.4) and (3.5). $\square$

---

## Section 4. Bulk Density Control, Zone-2 Backward Comparison, and Dynkin Master Inequality

We first establish the strict concavity and quantitative margins of the continuum rate function
$$
I_\beta(t_0) := \sup_{\tilde{\gamma} \ge 0} \left[\int_0^\beta \log\!\left(1 + \frac{\tilde{\gamma}}{y^q}\right) dy - \tilde{\gamma} t_0\right], \qquad t_0 := \frac{3}{a_\infty}.
$$

**Lemma 4.1 (Concavity and Zone-2 exponent margins).**
1. *For $\beta > 0$, let $\tilde{\gamma}_0(\beta) \in (0, a_\infty)$ be the unique solution of $\int_0^\beta (\tilde{\gamma} + y^q)^{-1}\,dy = t_0$. Then $\beta \mapsto I_\beta(t_0)$ is strictly increasing and strictly concave on $(0, \infty)$, with derivative $I_\beta'(t_0) = \log(1 + \tilde{\gamma}_0(\beta) / \beta^q)$.*
2. *For every $C_* \ge 500$,*
   $$
   I_{C_*}(t_0) > 0.67, \qquad \int_{C_*}^\infty \log\!\left(1 + \frac{a_\infty}{y^q}\right) dy < 0.33, \qquad \frac{I_{C_*}(t_0)}{C_*} > \frac{2 a_\infty}{C_*^{4/3}}. \tag{4.1}
   $$
3. *For $P_j(0) = \inf_{\gamma \in [0, s]} e^{\gamma T} p_j(\gamma)$ with $T = t_{N, b}(x) + h/s$:*
   - *There is an absolute constant $C_0 > 0$ such that for all $3 \le j \le j_0 = \lfloor c_0 L \rfloor$ and large $N$, $P_j(0) \le C_0 (C_0 j^{1/3} T)^{j - 2}$, and in particular $P_j(0) \le C_0 2^{-(j - 2)}$ for all $3 \le j \le j_0$ and $\sum_{j=3}^{j_0} P_j(0) = O(L^{-1/3})$.*
   - *For every $C_* \ge 500$ and all large $N$: $P_{b_*}(0) \le N^{-0.66}$, $1/p_{b_*, b_1}(s) \le N^{0.34}$, and for every $l \in [j_0, b_*]$,*
     $$
     P_l(0) \exp\!\left(\frac{l s}{k_{b_*}}\right) \le \exp\!\left(-\frac{0.45}{C_*} l\right) \le N^{-0.45 c_0 / C_*}. \tag{4.2}
     $$

*Proof.* (1) By the envelope theorem, $I_\beta'(t_0) = \log(1 + \tilde{\gamma}_0(\beta) / \beta^q) > 0$. Substituting $y = \beta u$ into the defining equation of $\tilde{\gamma}_0(\beta)$ gives $\int_0^1 \left(\frac{\tilde{\gamma}_0(\beta)}{\beta^q} + u^q\right)^{-1} du = t_0 \beta^{1/3}$, whose right-hand side is strictly increasing in $\beta$; hence $\tilde{\gamma}_0(\beta) / \beta^q$ is strictly decreasing in $\beta$, proving strict concavity of $I_\beta(t_0)$.

(2) Since $a_\infty = (\sqrt{8}/\pi)^{4/3} < 0.87$ and $C_* \ge 500$, we have $\int_{C_*}^\infty \log(1 + a_\infty/y^q)\,dy \le \int_{C_*}^\infty \frac{a_\infty}{y^q}\,dy = 3 a_\infty C_*^{-1/3} \le 3 a_\infty \cdot 500^{-1/3} < 0.329 < 0.33$. Setting $\tilde{\gamma} = a_\infty$ in the supremum defining $I_{C_*}(t_0)$ and using $\int_0^\infty \log(1 + a_\infty/y^q)\,dy - a_\infty t_0 = 4 - 3 = 1$ gives purely analytically
$$
I_{C_*}(t_0) \ge \int_0^{C_*} \log\!\left(1 + \frac{a_\infty}{y^q}\right) dy - 3 = 1 - \int_{C_*}^\infty \log\!\left(1 + \frac{a_\infty}{y^q}\right) dy > 1 - 0.329 = 0.671 > 0.67.
$$
Finally, $2 a_\infty C_*^{-1/3} \le 2 a_\infty \cdot 500^{-1/3} < 0.219 < 0.67 < I_{C_*}(t_0)$, giving the third inequality in (4.1).

(3) For $3 \le j \le j_0$, choosing $\gamma = (j - 2)/T \in (0, s)$ in $P_j(0) \le e^{\gamma T} p_j(\gamma)$ and using $k_m \le 4 m^{4/3}$ gives
$$
P_j(0) \le e^{j-2} \prod_{m=2}^{j-1} \frac{4 m^{4/3}}{(j-2)/T} \le C_0 \left(4 e \cdot j^{1/3} T\right)^{j - 2} \le C_0 \left(20 \cdot c_0^{1/3}\right)^{j - 2} \le C_0 2^{-(j - 2)},
$$
since $c_0 = 10^{-8}$ implies $20 c_0^{1/3} < 0.044 < 1/2$; for $j = 3$, $P_3(0) = O(T) = O(L^{-1/3})$, giving $\sum_{j=3}^{j_0} P_j(0) = O(L^{-1/3})$. For $l \in [j_0, b_*]$, Riemann-sum convergence yields $L^{-1} \log P_l(0) = -I_{l/L}(t_0) + o_{C_*}(1)$ uniformly for $l/L \in [c_0, C_*]$, and $-\log p_{b_*, b_1}(s) / L \to \int_{C_*}^\infty \log(1 + a_\infty/y^q)\,dy < 0.33$. By concavity from (1), $I_{l/L}(t_0) \ge \frac{l/L}{C_*} I_{C_*}(t_0) > 0.67 \frac{l}{C_* L}$, while $\frac{l s}{k_{b_*}} \le \frac{1.05 a_\infty}{C_*^{4/3}} l < \frac{0.12}{C_*} l$ for large $N$; subtracting gives (4.2). $\square$

### Good Bulk Stopping Time and Deterministic Potential Bounds

We analyze simultaneously two removal variants of the monomer-time Markov chain on $[0, T]$ (where $T = t_{N, b}(x) + h/s$):
- **Process (I) ($b_1$-removed):** every drop reaching mass $\ge b_1 = \lceil L^5 \rceil$ is immediately removed; $X_{\mathrm{hit}}^{(b_1)}(v)$ counts removals by monomer time $v$.
- **Process (II) ($b$-removed):** every drop reaching mass $\ge b = \lceil \sqrt{N} \rceil$ is immediately removed; $X_{\mathrm{entry}}^{(b_1)}(v)$ counts transitions in which a drop enters $[b_1, \infty)$ from $[2, b_1)$ (either $b_1 - 1 \to b_1$, or a merger of two drops of masses $< b_1$ with sum $\ge b_1$). Note that in Process (I), $X_{\mathrm{entry}}^{(b_1)}(v) = X_{\mathrm{hit}}^{(b_1)}(v)$.

Set $\delta_N := L^{-3/2}$ and $\eta_+ := \frac{M}{N (1 - 2 \delta_N)}$ (so $\eta_+ s \to \lambda a_\infty \le w_+$ for large $N$). Using the constant $C_1 = C_1(w_+)$ of Lemma 3.1, define deterministic density upper bounds:
$$
\bar{\rho}_2 := \eta_+, \qquad \bar{\rho}_l := \begin{cases} L^{1/6} \cdot 2 C_1 \eta_+ P_l(0), & 3 \le l \le 15, \\ L^2 \cdot 2 C_1 \eta_+ P_l(0), & 16 \le l < b_*, \end{cases} \qquad \bar{\rho}_{\ge b_*} := L^2 \cdot 2 C_1 \eta_+ b_* P_{b_*}(0). \tag{4.3}
$$
For either Process (I) or Process (II), let $N_l(v)$ be the number of active drops of mass $l$ at monomer time $v$, and define the stopping time
$$
\sigma_{\mathrm{bulk}} := \inf\left\{v \ge 0 : N - m_1(v) \ge 2 \delta_N N, \ \text{or } \exists l \in [3, b_*) \text{ with } \frac{N_l(v)}{N f(v)} > \bar{\rho}_l, \ \text{or } \frac{\sum_{l=b_*}^{b_1 - 1} N_l(v)}{N f(v)} > \bar{\rho}_{\ge b_*}\right\}.
$$
Notice that before $\sigma_{\mathrm{bulk}}$, $f(v) \ge 1 - 2 \delta_N$, so $\frac{N_2(v)}{N f(v)} \le \frac{M}{N(1 - 2\delta_N)} = \bar{\rho}_2$ holds automatically.

**Lemma 4.2 (Zone-1 arrival expectations and deterministic potential bounds).** *In either Process (I) or Process (II), let $A_j(v)$ ($2 \le j < b_*$) count all arrivals at mass $j$ during $[0, v]$, and let $E_{\ge b_*}(v)$ count all entries into $[b_*, \infty)$ from $[2, b_*)$ during $[0, v]$. Then:*
1. *For every $2 \le j < b_*$, $\mathbb{E}[A_j(T \wedge \sigma_{\mathrm{bulk}})] \le M Q_j^+([0, T]) \le 2 C_1 M P_j(0)$, where $Q_j^+$ uses parameter $\eta_+$. Likewise, $\mathbb{E}[E_{\ge b_*}(T \wedge \sigma_{\mathrm{bulk}})] \le M \sum_{j = b_*}^{2 b_* - 1} Q_j^+([0, T]) \le 2 C_1 M b_* P_{b_*}(0)$.*
2. *Deterministically, for every $v \ge 0$, the total number of monomers absorbed during $[0, v]$ satisfies:*
   $$
   N - m_1(v) \le \sum_{j=3}^{b_* - 1} A_j(v) + (b_1 + 1) E_{\ge b_*}(v) + b \, X_{\mathrm{entry}}^{(b_1)}(v) \mathbf{1}_{\{\mathrm{Process\ (II)}\}}. \tag{4.4}
   $$

*Proof.* (1) Every arrival at $j < b_*$ and every entry into $[b_*, 2 b_*)$ from below $b_*$ has an ancestral tree whose proper subtrees all have masses $< b_*$ (since merging with any drop of mass $\ge b_*$ produces a mass $\ge b_*$). Labeling the $M$ initial seeds distinctly, for each labeled tree with $r$ leaves and prescribed event times in $[0, T]$, conditioning on all outside-only transitions between the forced events (as in the proposer's §18) expresses its occurrence density before $\sigma_{\mathrm{bulk}}$ as the product of the exact monomer holding densities, the $r - 1$ forced merger rates $\frac{K(i, l)}{N f(v)} \le \frac{K(i, l)}{N(1 - 2\delta_N)}$, a nonmonomer survival factor $\le 1$, and an outside-evolution probability $\le 1$. Summing over $(M)_r$ injective labelings uses $(M)_r [N(1 - 2\delta_N)]^{-(r-1)} \le M \eta_+^{r-1}$, giving $\mathbb{E}[A_j(T \wedge \sigma_{\mathrm{bulk}})] \le M Q_j^+([0, T])$ and $\mathbb{E}[E_{\ge b_*}(T \wedge \sigma_{\mathrm{bulk}})] \le M \sum_{j=b_*}^{2b_*-1} Q_j^+([0, T])$. Lemma 3.1(1) and monotonicity of $P_j(0)$ yield the upper bounds.

(2) Every monomer absorbed by a drop of mass $m \in [2, b_* - 1]$ contributes $+1$ to $A_{m+1}(v)$ (if $m < b_* - 1$) or to $E_{\ge b_*}(v)$ (if $m = b_* - 1$). For drops in $[b_*, b_1)$, consider the nonnegative potential $\Phi_{\mathrm{mid}}(v) := \sum_{j = b_*}^{b_1 - 1} (b_1 - j) N_j(v)$, with $\Phi_{\mathrm{mid}}(0) = 0$. Each entry from $[2, b_*)$ into $[b_*, b_1)$ increases $\Phi_{\mathrm{mid}}$ by at most $b_1$; each monomer absorbed by a drop of mass $j \in [b_*, b_1)$ decreases $\Phi_{\mathrm{mid}}$ by exactly $1$; and every nonmonomer merger involving at least one drop in $[b_*, b_1)$ strictly decreases $\Phi_{\mathrm{mid}}$ (if $i \in [b_*, b_1), l < b_*$, change is $-l$ or $-(b_1 - i)$; if $i, l \in [b_*, b_1)$, change is $-b_1$ or $-(2b_1 - i - l)$; if $i \in [b_*, b_1), l \ge b_1$, change is $-(b_1 - i)$). Since $\Phi_{\mathrm{mid}}(v) \ge 0$, the number of monomers absorbed by drops of mass in $[b_*, b_1)$ is at most $b_1 E_{\ge b_*}(v)$. In Process (II), applying the identical potential $\Phi_{\mathrm{high}}(v) := \sum_{j = b_1}^{b - 1} (b - j) N_j(v)$ shows that the number of monomers absorbed by drops of mass in $[b_1, b)$ is at most $b X_{\mathrm{entry}}^{(b_1)}(v)$. Summing the three regions yields (4.4). $\square$

### Zone-2 Dominating Chain $\overline{M}$ and Dynkin Master Inequality

Define the time-homogeneous Markov jump process $\overline{M}$ on $\{b_*, b_* + 1, \dots, b_1\}$ (absorbing at $b_1$) with transition rates from each state $i \in [b_*, b_1 - 1]$:
- $i \to i + 1$ at rate $k_i$;
- $i \to (i + l) \wedge b_1$ at rate $\bar{\beta}_{i, l} := 4 \bar{\rho}_l i^q$ for each $l \in [2, b_* - 1]$;
- $i \to b_1$ at rate $\bar{\beta}_{i, \mathrm{big}} := 4 \bar{\rho}_{\ge b_*} b_1^q$.

Because $k_i$ and $i^q$ are increasing in $i$ and $\bar{\beta}_{i, \mathrm{big}}$ is constant in $i$, $\overline{M}$ is stochastically monotone in its initial state $j$. Let $\overline{\tau}_{b_1} = \inf\{u \ge 0 : \overline{M}(u) = b_1\}$, and define for $b_* \le j \le b_1$ and $v \in [0, T]$:
$$
\overline{h}(j, v) := \Pr_j(\overline{\tau}_{b_1} \le T - v), \qquad \overline{p}_{j, b_1}(s) := \mathbb{E}_j[e^{-s \overline{\tau}_{b_1}}].
$$
Then $j \mapsto \overline{h}(j, v)$ is nondecreasing on $[b_*, b_1]$, $\overline{h}(b_1, v) = 1$, $\overline{h}(j, T) = \mathbf{1}_{\{j = b_1\}}$, and $\overline{h}$ solves the Kolmogorov backward equation on $[b_*, b_1 - 1]$:
$$
\frac{\partial}{\partial v} \overline{h}(j, v) + k_j [\overline{h}(j+1, v) - \overline{h}(j, v)] + \sum_{l=2}^{b_* - 1} \bar{\beta}_{j, l} [\overline{h}((j+l) \wedge b_1, v) - \overline{h}(j, v)] + \bar{\beta}_{j, \mathrm{big}} [1 - \overline{h}(j, v)] = 0. \tag{4.5}
$$

**Lemma 4.3 (Zone-2 backward Laplace ratio).** *For every fixed $C_* \ge 500$, uniformly over all $j \in [b_*, b_1]$,*
$$
1 \le \frac{\overline{p}_{j, b_1}(s)}{p_{j, b_1}(s)} \le \exp\!\left(\sum_{m = j}^{b_1 - 1} \delta_m\right) = 1 + O_{C_*}(L^{-1/3}) \longrightarrow 1 \qquad (N \to \infty). \tag{4.6}
$$

*Proof.* Set $g_i := \overline{p}_{i, b_1}(s) / p_{i, b_1}(s)$ and $G_i := \max_{i \le m \le b_1} g_m$ (with $g_{b_1} = G_{b_1} = 1$). The backward Laplace equation for $\overline{M}$ at state $i \in [b_*, b_1 - 1]$ reads
$$
\left(s + k_i + \sum_{l=2}^{b_* - 1} \bar{\beta}_{i, l} + \bar{\beta}_{i, \mathrm{big}}\right) \overline{p}_{i, b_1}(s) = k_i \overline{p}_{i+1, b_1}(s) + \sum_{l=2}^{b_* - 1} \bar{\beta}_{i, l} \overline{p}_{(i+l) \wedge b_1, b_1}(s) + \bar{\beta}_{i, \mathrm{big}}.
$$
Substituting $\overline{p}_{m, b_1}(s) = p_{m, b_1}(s) g_m \le p_{m, b_1}(s) G_{i+1}$ for $m \ge i + 1$, using $p_{i, b_1}(s) = \frac{k_i}{s + k_i} p_{i+1, b_1}(s)$, and dividing by $k_i p_{i+1, b_1}(s)$ yields
$$
\left(1 + \frac{\sum_{l=2}^{b_* - 1} \bar{\beta}_{i, l} + \bar{\beta}_{i, \mathrm{big}}}{s + k_i}\right) g_i \le \left(1 + \sum_{l=2}^{b_* - 1} \frac{\bar{\beta}_{i, l}}{k_i} \prod_{m = i + 1}^{(i+l-1) \wedge (b_1 - 1)} \left(1 + \frac{s}{k_m}\right) + \frac{\bar{\beta}_{i, \mathrm{big}}}{k_i p_{i+1, b_1}(s)}\right) G_{i+1}.
$$
Using $\frac{1 + A}{1 + B} \le 1 + (A - B)$ for $A \ge B \ge 0$, together with $\bar{\beta}_{i, l} / k_i \le 4 \bar{\rho}_l$, we obtain $G_i \le (1 + \delta_i) G_{i+1} \le e^{\delta_i} G_{i+1}$, where
$$
\delta_i := \sum_{l=2}^{b_* - 1} 4 \bar{\rho}_l \left[\prod_{m = i + 1}^{(i+l-1) \wedge (b_1 - 1)} \left(1 + \frac{s}{k_m}\right) - \frac{k_i}{s + k_i}\right] + \frac{4 \bar{\rho}_{\ge b_*} b_1^q}{k_i} \left[\frac{1}{p_{i+1, b_1}(s)} - \frac{k_i}{s + k_i}\right].
$$
Backward induction gives $g_j \le \exp(\sum_{i = j}^{b_1 - 1} \delta_i)$. We bound the four pieces of $\sum_{i = b_*}^{b_1 - 1} \delta_i$:
1. *$l = 2$:* $\bar{\rho}_2 = \eta_+$ and $(1 + s/k_{i+1}) - k_i/(s + k_i) \le 2 s / k_i$, so the sum is at most $8 (\eta_+ s) \sum_{i = b_*}^\infty i^{-4/3} = O(L^{-1/3})$.
2. *$3 \le l \le 15$:* For $i \ge b_* = \lceil C_* L \rceil$ ($C_* \ge 500$), $s / k_i \le 2 a_\infty / C_*^{4/3} < 0.0005$, so $(l - 1) s / k_i < 0.01 < 1$; using $e^u - 1 \le 2 u$ for $u \in [0, 1]$ gives bracket $\le 2 l s / k_i$. Since $\bar{\rho}_l \le C \eta_+ L^{-1/6}$ by Lemma 4.1(3), summing over $i \ge b_*$ gives $O(L^{-1/2})$.
3. *$16 \le l < b_*$:* For $16 \le l \le 500$, $(l - 1) s / k_i < 0.25 < 1$, so the bracket is $\le 2 l s / k_i$ and $\bar{\rho}_l = O(L^2 \eta_+ L^{-14/3})$, summing over $i \ge b_*$ to $O(L^{-3})$. For $500 < l \le L^{1/2}$, Lemma 4.1(3) gives $P_l(0) \le (C L^{-1/6})^{l - 2} \le C L^{-80}$ while $\prod (1 + s/k_m) \le e^{0.0005 l}$; multiplying by $b_1 L^2 \eta_+ = O(L^6)$ gives $O(L^{-70})$. For $L^{1/2} < l \le j_0$, $P_l(0) \le C_0 2^{-(l - 2)}$ while $e^{0.0005 l} \cdot 2^{-l} \le 1.9^{-l}$, giving $O(L^6 \cdot 1.9^{-L^{1/2}})$. For $j_0 < l < b_*$, $\prod_{m=i+1}^{i+l-1} (1 + s/k_m) \le \exp(l s / k_{b_*})$, so by (4.2) in Lemma 4.1, $\sum_{l = j_0 + 1}^{b_* - 1} 4 \bar{\rho}_l \exp(l s / k_{b_*}) \le C L^2 \eta_+ b_* N^{-0.45 c_0 / C_*}$; multiplying by $b_1 = L^5$ gives $o(L^{-10})$.
4. *Big mergers ($l \ge b_*$):* By Lemma 4.1(3), $\bar{\rho}_{\ge b_*} / p_{b_*, b_1}(s) \le C L^2 \eta_+ b_* N^{0.34 - 0.66} \le C L^2 N^{-0.32}$; multiplying by $\sum_{i = b_*}^{b_1 - 1} 4 b_1^q / k_i \le 4 b_1^{7/3} = 4 L^{35/3}$ gives $O(L^{14} N^{-0.32}) = o(L^{-10})$.

Combining all four pieces yields $\sum_{i = b_*}^{b_1 - 1} \delta_i = O_{C_*}(L^{-1/3}) \to 0$. $\square$

**Lemma 4.4 (Dynkin Master Inequality and First-Moment Upper Bound).** *For every fixed $C_* \ge 500$, $J \ge 2$, and $h \in \mathbb{R}$, in both Process (I) and Process (II),*
$$
\limsup_{N \to \infty} \mathbb{E}\!\left[X_{\mathrm{entry}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})\right] \le e^{x + h} \left[D_J(\lambda a_\infty) \sqrt{\frac{c_V}{c_V(C_*)}} + C'(C_*, w_+) J^{-1/3}\right], \tag{4.7}
$$
*where $C'(C_*, w_+) < \infty$ depends only on $C_*$ and $\lambda$. Moreover, in both Process (I) and Process (II),*
$$
\lim_{N \to \infty} \Pr(\sigma_{\mathrm{bulk}} \le T) = 0. \tag{4.8}
$$

*Proof.* Consider the process $\overline{S}(v) := \sum_{j = b_*}^{b_1 - 1} \overline{h}(j, v) N_j(v) + X_{\mathrm{entry}}^{(b_1)}(v)$ on $[0, T]$, with $\overline{S}(0) = 0$ and $\overline{S}(v) \ge X_{\mathrm{entry}}^{(b_1)}(v)$ everywhere. Compute its predictable drift $(\frac{\partial}{\partial v} + \mathcal{L}) \overline{S}(v)$ before $\sigma_{\mathrm{bulk}}$:
- *Monomer steps $j \to j + 1$ ($b_* \le j < b_1$):* contribute $k_j [\overline{h}(j+1, v) - \overline{h}(j, v)] N_j(v)$ (with $\overline{h}(b_1, v) = 1$, matching the $+1$ increment to $X_{\mathrm{entry}}^{(b_1)}$ when $j = b_1 - 1$).
- *Mergers $(i, l)$ with $i \in [b_*, b_1)$ and $l \in [2, b_*)$:* rate is $\frac{K(i, l) N_l(v)}{N f(v)} N_i(v) \le 4 \bar{\rho}_l i^q N_i(v) = \bar{\beta}_{i, l} N_i(v)$, and net change in $\overline{S}$ is $\overline{h}((i+l) \wedge b_1, v) - \overline{h}(i, v) \ge 0$ (by monotonicity of $\overline{h}$).
- *Mergers $(i, l)$ with $b_* \le l < i < b_1$:* rate is $\frac{K(i, l)}{N f(v)} N_i(v) N_l(v) \le \frac{4 b_1^q N_l(v)}{N f(v)} N_i(v)$, and net change in $\overline{S}$ is $\overline{h}((i+l) \wedge b_1, v) - \overline{h}(i, v) - \overline{h}(l, v) \le 1 - \overline{h}(i, v) \ge 0$. Summing over $l \in [b_*, i)$ gives at most $\bar{\beta}_{i, \mathrm{big}} [1 - \overline{h}(i, v)] N_i(v)$.
- *Mergers $(i, l)$ with $i \in [b_*, b_1)$ and $l \ge b_1$ (Process (II) only):* $N_i$ decreases by $1$ and $X_{\mathrm{entry}}^{(b_1)}$ does not change, so $\overline{S}$ changes by $-\overline{h}(i, v) \le 0$.

By the backward equation (4.5), the sum of $\sum_{j=b_*}^{b_1-1} (\partial_v \overline{h}(j, v)) N_j(v)$ and all terms above is $\le 0$ pointwise on $\{v < \sigma_{\mathrm{bulk}}\}$! The only remaining transitions that change $\overline{S}(v)$ are entries from $[2, b_*)$ into $[b_*, 2 b_*)$ (noting $2 b_* < b_1$ for large $N$). Applying Dynkin's formula on $[0, T \wedge \sigma_{\mathrm{bulk}}]$ and using $\overline{S}(T \wedge \sigma_{\mathrm{bulk}}) \ge X_{\mathrm{entry}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})$ gives the **Dynkin Master Inequality**:
$$
\mathbb{E}\!\left[X_{\mathrm{entry}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})\right] \le \int_0^T \overline{h}(b_*, v) \, \mathbb{E}\!\left[k_{b_*-1} N_{b_*-1}(v) \mathbf{1}_{\{v < \sigma_{\mathrm{bulk}}\}}\right] dv + \sum_{\substack{l < i < b_* \\ i + l \ge b_*}} \int_0^T \overline{h}(i + l, v) \, \mathbb{E}\!\left[\frac{K(i, l)}{N f(v)} N_i(v) N_l(v) \mathbf{1}_{\{v < \sigma_{\mathrm{bulk}}\}}\right] dv. \tag{4.9}
$$

By the same forest-counting bound as in Lemma 4.2(1), the Zone-1 entry intensity measure at $b_*$ (from $b_* - 1 \to b_*$) is dominated by $M Q_{b_*}^{\mathrm{mono}, +}(dv) \le M Q_{b_*}^+(dv)$, and the merger-entry intensity measure at $j = i + l \in [b_*, 2 b_*)$ (with $l < i < b_*$) is dominated by $M Q_{j, \mathrm{merg}}^+(dv)$. Writing $\overline{F}_{j, b_1}(u) = \Pr_j(\overline{\tau}_{b_1} \le u)$ so that $\overline{h}(j, v) = \overline{F}_{j, b_1}(T - v)$, the right-hand side of (4.9) is at most
$$
M \left(Q_{b_*}^{+, [T]} * \overline{F}_{b_*, b_1}\right)([0, T]) + M \sum_{j = b_*}^{2 b_* - 1} \left(Q_{j, \mathrm{merg}}^{+, [T]} * \overline{F}_{j, b_1}\right)([0, T]). \tag{4.10}
$$

To bound (4.10) without losing a factor of $\sqrt{L}$, classify every free history contributing to $Q_{b_*}^{+, [T]}$ or $Q_{j, \mathrm{merg}}^{+, [T]}$ ($j \in [b_*, 2 b_*)$) according to the mergers along its **canonical spine** (following the strictly larger parent at each merger):

1. **Main part (no spine merger at mass $> J$):** These histories contribute $Q_J^{+, [T]} * F_{J, b_*}$ to $Q_{b_*}^{+, [T]}$ (and zero to $Q_{j, \mathrm{merg}}^{+, [T]}$ for $j \ge b_*$). Tilting the convolution $\left(Q_J^{+, [T]} * F_{J, b_*} * \overline{F}_{b_*, b_1}\right)$ by $e^{-s u}$, the normalized tilted law is the convolution of three probability measures, one of which is the tilted law of $s T_{J, b_*}$. Because convolving any probability measure never increases the $L^\infty$-norm of a density ($\|f_{A + B}\|_\infty \le \|f_A\|_\infty$), Lemma 2.1(4) gives
   $$
   \left(Q_J^{+, [T]} * F_{J, b_*} * \overline{F}_{b_*, b_1}\right)([0, T]) \le \widehat{Q}_J^{+, [T]}(s) \, p_{J, b_*}(s) \, \overline{p}_{b_*, b_1}(s) \, e^{s T} \cdot \frac{1 + o(1)}{\sqrt{2 \pi V_s^{(J, b_*)}}}.
   $$
   Multiplying by $M$, dividing by $M F_{b_1}(T) \sim M p_{b_1}(s) e^{s T} / \sqrt{2 \pi V_s} \to e^{x+h}$ (Lemma 2.1), using $\widehat{Q}_J^{+, [T]}(s) / p_J(s) \le Z_J^+(s) \to D_J(\lambda a_\infty)$ (by dominated convergence on finite $J$, as in the proposer's §13) and Lemma 4.3 ($\overline{p}_{b_*, b_1}(s) / p_{b_*, b_1}(s) \to 1$), the $\limsup$ as $N \to \infty$ of the main part is at most $e^{x+h} D_J(\lambda a_\infty) \sqrt{c_V / c_V(C_*)}$.

2. **Case A (last spine merger at $j_1 \in (J, \lfloor b_*/2 \rfloor]$):** After $j_1$, the spine grows solely by monomers to $b_*$, giving the convolution $Q_{j_1, \mathrm{merg}}^{+, [T]} * F_{j_1, b_*} * \overline{F}_{b_*, b_1}$. Since $b_* - j_1 \ge b_*/2 > b_*/5$, Lemma 2.1(4) yields $\|f_{s T_{j_1, b_*}}^{\mathrm{tilt}}\|_\infty \le C(C_*) / \sqrt{L}$ uniformly in $j_1$. By $\|f_{A+B}\|_\infty \le \|f_A\|_\infty$, Lemma 4.3, and Lemma 3.1(2), the sum over $j_1 \in (J, \lfloor b_*/2 \rfloor]$ is at most
   $$
   M F_{b_1}(T) \cdot C_A(C_*) \sum_{j_1 = J + 1}^{\lfloor b_*/2 \rfloor} \Delta_{j_1}^{[T]} \le e^{x + h} C_A(C_*) \left(C_2 J^{-1/3} + C_3 L^{-1/3}\right) (1 + o(1)).
   $$

3. **Case B (last spine merger at $j_2 \in (\lfloor b_*/2 \rfloor, b_* + 1]$ with $l = 2$, and no other spine merger in $(\lfloor b_*/4 \rfloor, j_2 - 2]$):** For such histories, the arrival measure at $j_2$ on $[0, T]$ is $\eta_+ K(j_2 - 2, 2) R_{j_2 - 2, \le \lfloor b_*/4 \rfloor}^+(v) R_2(v)\,dv$. Since $R_2(v) = e^{-k_2 v} \le 1$, and on $[0, T]$ we have the exact identity $k_{j_2 - 2} R_{j_2 - 2, \le \lfloor b_*/4 \rfloor}^+(v)\,dv = \left(Q_{\lfloor b_*/4 \rfloor}^{+, [T]} * F_{\lfloor b_*/4 \rfloor, j_2 - 2} * \mathrm{Exp}(k_{j_2 - 2})\right)(dv)$ (because the convolution at $v \le T$ depends only on $[0, v] \subseteq [0, T]$), convolving with $F_{j_2, b_*} * \overline{F}_{b_*, b_1}$ (or $\overline{F}_{j_2, b_1}$ if $j_2 \ge b_*$) contains the untruncated factor $F_{\lfloor b_*/4 \rfloor, j_2 - 2}$ of length $(j_2 - 2) - \lfloor b_*/4 \rfloor \ge b_*/5$ (for large $N$). By Lemma 2.1(4), its tilted density is $\le C(C_*) / \sqrt{L}$. By Lemma 3.1(1) and Lemma 4.3, summing over $j_2 \in (\lfloor b_*/2 \rfloor, b_* + 1]$ contributes at most
   $$
   M F_{b_1}(T) \cdot C_B(C_*) \sum_{j_2 = \lfloor b_*/2 \rfloor + 1}^{b_* + 1} \frac{\eta_+ K(j_2 - 2, 2)}{k_{j_2 - 2}} \left(1 + \frac{s}{k_{j_2 - 1}}\right) Z_{\lfloor b_*/4 \rfloor}^{+, [T]}(s) \le M F_{b_1}(T) \cdot O_{C_*}(b_* \eta_+) = O_{C_*}(L^{-1/3}) \to 0.
   $$

4. **Case C (remaining histories with a spine merger at $j_2 \in (\lfloor b_*/2 \rfloor, 2 b_*)$):** Every remaining history either (C1) has its last spine merger at $j_2 \in (\lfloor b_*/2 \rfloor, 2 b_*)$ with $l \ge 3$, or (C2) has its last spine merger at $j_2 \in (\lfloor b_*/2 \rfloor, b_* + 1]$ with $l = 2$ AND an earlier spine merger in $(\lfloor b_*/4 \rfloor, j_2 - 2]$. For both subcases, plain exponential Markov ($\mu([0, T]) \le e^{s T} \widehat{\mu}(s)$) loses only $\sqrt{2 \pi V_s} \asymp \sqrt{L}$ relative to $F_{b_1}(T)$:
   - In (C1), using Lemma 4.3 and (3.5), the contribution divided by $M F_{b_1}(T)$ is at most
     $$
     O(\sqrt{L}) \sum_{j_2 = \lfloor b_*/2 \rfloor + 1}^{2 b_* - 1} \Delta_{j_2, l \ge 3}^{[T]} = O_{C_*}(\sqrt{L} \cdot L^{-2/3}) = O_{C_*}(L^{-1/6}) \to 0.
     $$
   - In (C2), by (3.2) and $R_2(v) \le 1$, the Laplace transform at $s$ of the arrival measure at $j_2$ divided by $p_{j_2}(s)$ is at most $\frac{\eta_+ K(j_2 - 2, 2)}{k_{j_2 - 2}}(1 + \frac{s}{k_{j_2 - 1}}) \sum_{m = \lfloor b_*/4 \rfloor + 1}^{j_2 - 2} \Delta_m^{[T]} \le O_{C_*}(L^{-4/3} \cdot L^{-1/3}) = O_{C_*}(L^{-5/3})$ by (3.5). Summing over $j_2 \in (\lfloor b_*/2 \rfloor, b_* + 1]$ and multiplying by $O(\sqrt{L})$ yields $O_{C_*}(\sqrt{L} \cdot b_* L^{-5/3}) = O_{C_*}(L^{-1/6}) \to 0$.

Summing all four parts proves (4.7).

Finally, we deduce (4.8) without circularity. Write $\{\sigma_{\mathrm{bulk}} \le T\} = E_{\mathrm{dens}} \cup E_{\mathrm{depl}}$, where $E_{\mathrm{dens}}$ is the event that one of the density thresholds $\bar{\rho}_l$ ($3 \le l < b_*$) or $\bar{\rho}_{\ge b_*}$ is violated at $\sigma_{\mathrm{bulk}} \le T$, and $E_{\mathrm{depl}}$ is the event that $N - m_1(T \wedge \sigma_{\mathrm{bulk}}) \ge 2 \delta_N N$. On $E_{\mathrm{dens}}$, either $A_l(T \wedge \sigma_{\mathrm{bulk}}) \ge N(1 - 2\delta_N) \bar{\rho}_l$ for some $l \in [3, b_*)$, or $E_{\ge b_*}(T \wedge \sigma_{\mathrm{bulk}}) \ge N(1 - 2\delta_N) \bar{\rho}_{\ge b_*}$. By Markov's inequality, Lemma 4.2(1), and the definitions (4.3),
$$
\Pr(E_{\mathrm{dens}}) \le \sum_{l = 3}^{15} L^{-1/6} + \sum_{l = 16}^{b_* - 1} L^{-2} + L^{-2} \le 13 L^{-1/6} + \frac{C_* L + 1}{L^2} \to 0.
$$
For $E_{\mathrm{depl}}$, taking expectations in (4.4) and applying Lemma 4.2(1), Lemma 4.1(3), and (4.7) (which gives $\mathbb{E}[X_{\mathrm{entry}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})] = O(1)$!) yields
$$
\mathbb{E}\!\left[N - m_1(T \wedge \sigma_{\mathrm{bulk}})\right] \le 2 C_1 M \sum_{j = 3}^{b_* - 1} P_j(0) + (b_1 + 1) \cdot 2 C_1 M b_* P_{b_*}(0) + O(b) = O(N L^{-5/3}) + O(L^6 N^{0.34}) + O(\sqrt{N}) = O(N L^{-5/3}).
$$
By Markov's inequality, $\Pr(E_{\mathrm{depl}}) \le \frac{O(N L^{-5/3})}{2 L^{-3/2} N} = O(L^{-1/6}) \to 0$. Hence $\Pr(\sigma_{\mathrm{bulk}} \le T) \to 0$. $\square$

---

## Section 5. Canonical-Spine Token Coupling and Poisson Limit at $b_1 = \lceil L^5 \rceil$

We work in Process (I) ($b_1$-removed, monomer time) stopped (frozen) at $\sigma_{\mathrm{bulk}}$, fixing $C_* \ge 500$, $J \ge 16$, and $h \in \mathbb{R}$, with $T = t_{N, b}(x) + h/s$.

**Construction of $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})$.** Augment Process (I) on the same probability space as follows:
1. Whenever a drop arrives at **exact** mass $J$ from masses strictly below $J$ (via a $Q_J$-tree with all intermediate masses $< J$), attach to it a **canonical token** $\alpha$ with auxiliary counter $\underline{M}_\alpha$ initialized to $\underline{M}_\alpha = J$.
2. When two active drops $D_1, D_2$ merge (necessarily $m(D_1) \ne m(D_2)$ since $K(m, m) = 0$), the **strictly larger** parent passes its token (if any) to the merged drop, and the **strictly smaller** parent's token (if any) is **killed**. Thus every active drop carries **at most one** living token at every instant, and whenever $D_\alpha$ carries a living token $\alpha$, we maintain the invariant $m(D_\alpha) \ge \underline{M}_\alpha$.
3. By Lemma 1.1(1), $k_{m(D_\alpha)} \ge k_{\underline{M}_\alpha}$. Drive the monomer absorption of each active drop $D_\alpha$ carrying a living token $\alpha$ as the superposition of two independent exponential clocks: (i) a **coupled** clock of rate $k_{\underline{M}_\alpha}$ advancing both $m(D_\alpha)$ and $\underline{M}_\alpha$ by $+1$ (consuming one monomer), and (ii) a **residual** clock of rate $k_{m(D_\alpha)} - k_{\underline{M}_\alpha} \ge 0$ advancing only $m(D_\alpha)$ by $+1$ (consuming one monomer). The total monomer-eating rate of $D_\alpha$ is identically $k_{m(D_\alpha)}$, so the marginal law of the cloud is unchanged.
4. If $D_\alpha$ reaches mass $\ge b_1$ and is removed while $\underline{M}_\alpha < b_1$, keep advancing the decoupled auxiliary pure-birth process $\underline{M}_\alpha$ independently at rate $k_{\underline{M}_\alpha}$ until it reaches $b_1$ (or time $T \wedge \sigma_{\mathrm{bulk}}$).
5. Let $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})$ be the number of tokens $\alpha$ that are never killed and satisfy $\underline{M}_\alpha(T \wedge \sigma_{\mathrm{bulk}}) \ge b_1$.

Because $\underline{M}_\alpha(v) \ge b_1$ implies $D_\alpha$ was removed at $\ge b_1$ at or before time $v$, and every removed drop carried at most one living token upon removal, we have the **deterministic inequality**
$$
\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}}) \le X_{\mathrm{hit}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}}). \tag{5.1}
$$

**Lemma 5.1 (Factorial moments and Poisson limit of $\underline{X}_J^{\mathrm{spine}}$).** *For every fixed $C_* \ge 500$, $J \ge 16$, $h \in \mathbb{R}$, and integer $p \ge 1$,*
$$
\lim_{N \to \infty} \mathbb{E}\!\left[\left(\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})\right)_p\right] = \left(D_J(\lambda a_\infty) e^{x + h}\right)^p. \tag{5.2}
$$
*Consequently, $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}}) \xrightarrow{d} \mathrm{Poisson}(D_J(\lambda a_\infty) e^{x + h})$.*

*Proof.* An ordered $p$-tuple of distinct tokens counted in $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})$ determines $p$ labeled $Q_J$-trees $(\mathcal{T}_1, \dots, \mathcal{T}_p)$ with **pairwise disjoint** initial seed sets (since a token is born only when a drop transitions from $< J$ to $J$; no seed can belong to two such trees), totaling $r = r_1 + \dots + r_p \le p J$ initial seeds and $(M)_r$ injective labelings, together with their birth times $u_1, \dots, u_p \le T$ and the $b_1 - J$ jump times of each auxiliary clock $\underline{M}_k$ on $[u_k, T]$.

Fix such a labeled $p$-tuple and its forced event times in $[0, T]$. Condition on all **non-forced** transitions between the forced times—namely outside-only transitions, residual monomer jumps of $D_k$, and mergers of $D_k$ with strictly smaller drops—which form a genuine time-inhomogeneous Markov probability law $\Pr_{\mathrm{out+res}}$. The density of the forced $p$-tuple occurring before $\sigma_{\mathrm{bulk}}$ is the $\Pr_{\mathrm{out+res}}$-expectation of:
- the exact monomer holding densities of $\mathcal{T}_1, \dots, \mathcal{T}_p$ (up to $u_1, \dots, u_p$) and of the independent pure-birth clocks $\underline{M}_1, \dots, \underline{M}_p$ (on $[u_k, T]$),
- the $r - p$ forced merger factors $\frac{K(i, l)}{N f(v)} \in \left[\frac{K(i, l)}{N}, \frac{K(i, l)}{N (1 - 2\delta_N)}\right]$,
- the survival factor $\exp(-H_{\mathrm{pre}} - H_{\mathrm{kill}})$ excluding (a) any non-prescribed merger of a marked line of $\mathcal{T}_k$ (mass $< J$) before $u_k$, and (b) any killing merger of $D_k$ (mass $\ge J$) with a strictly larger drop after $u_k$ (which also excludes all pairwise mergers among $D_1, \dots, D_p$!),
- the indicator $\mathbf{1}_{\{\sigma_{\mathrm{bulk}} > T_{\max}\}}$ (where $T_{\max} \le T$ is the latest finish time of $\underline{M}_1, \dots, \underline{M}_p$).

For the **upper bound**, drop $\exp(-H_{\mathrm{pre}} - H_{\mathrm{kill}}) \mathbf{1}_{\{\sigma_{\mathrm{bulk}} > T_{\max}\}} \le 1$, use $(M)_r [N(1 - 2\delta_N)]^{-(r-p)} \le M^p \eta_+^{r-p}$, and integrate over all forced event times to obtain
$$
\mathbb{E}\!\left[\left(\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})\right)_p\right] \le \left[M \left(Q_J^+ * F_{J, b_1}\right)([0, T])\right]^p.
$$

For the **lower bound**, bound the forbidden hazards on $\{v < \sigma_{\mathrm{bulk}}\}$ deterministically using (4.3):
- For each marked line of $\mathcal{T}_k$ (mass $i < J$) before $u_k$, its merger rate with all active drops is at most
  $$
  4 \sum_{l = 2}^{b_* - 1} \bar{\rho}_l (J^q + l^q) + 4 \bar{\rho}_{\ge b_*} b_1^q = O_J(L^{-4/3}),
  $$
  so $H_{\mathrm{pre}} \le p J \cdot T \cdot O_J(L^{-4/3}) = O_{p, J}(L^{-5/3})$.
- For each active $D_k$ (mass $m \ge J \ge 16$) after $u_k$, its killing rate from mergers with strictly larger drops ($l > m \ge 16$) is at most
  $$
  4 \sum_{l = 17}^{b_* - 1} \bar{\rho}_l l^q + 4 \bar{\rho}_{\ge b_*} b_1^q = O(L^2 \eta_+ L^{-15/3}) + O(L^9 N^{-0.66}) = O(L^{-4}),
  $$
  so $H_{\mathrm{kill}} \le p T \cdot O(L^{-4}) = O_p(L^{-13/3})$.

Next, we verify that $\Pr_{\mathrm{out+res}}(\sigma_{\mathrm{bulk}} \le T) \to 0$ **uniformly** over all forced realizations. Under $\Pr_{\mathrm{out+res}}$, the $p$ marked trajectories contribute at most $p J$ drops to $N_l$ ($3 \le l < b_*$), at most $p$ drops to $\sum_{l=b_*}^{b_1-1} N_l$, and at most $p b_1 = p L^5$ monomers (since each $D_k$ is removed on reaching $b_1$). Note that for every fixed finite $C_* \ge 500$, $\varepsilon(C_*) := 1 - I_{C_*}(t_0) > 0$ strictly (since $\tilde{\gamma}_0(C_*) > 0$ and $\int_{C_*}^\infty \log(1 + \tilde{\gamma}_0(C_*)/y^q)\,dy > 0$), so $N \bar{\rho}_l \ge N \bar{\rho}_{b_* - 1} \ge N^{\varepsilon(C_*)/2} \to \infty$ as $N \to \infty$ uniformly for $3 \le l < b_*$, and similarly $N \bar{\rho}_{\ge b_*} \ge N^{\varepsilon(C_*)/2} \to \infty$. Because $p L^5 \ll \delta_N N$, $p J \ll N \bar{\rho}_l$ for every $l \in [3, b_*)$, and $p \ll N \bar{\rho}_{\ge b_*}$, triggering $\sigma_{\mathrm{bulk}}$ requires the **outside** population (the remaining $M - r$ initial seeds) to exceed half of at least one threshold. Because every outside drop's ancestral tree consists solely of outside seeds (absorption of smaller outside drops into $D_1, \dots, D_p$ only decreases outside counts and survival factors), Lemma 4.2(1) and the proof of (4.8) apply identically to the outside population with factor $1/2$ in the thresholds, yielding $\Pr_{\mathrm{out+res}}(\sigma_{\mathrm{bulk}} \le T) \le O(L^{-1/6}) + 2 C_* / L + 2 / L^2 = o(1)$ uniformly over all forced realizations!

Since $(M)_r N^{-(r-p)} = (1 - O_{p, J}(M^{-1})) M^p \eta_-^{r-p}$ with $\eta_- = M/N$, integrating gives
$$
(1 - o(1)) \left[M \left(Q_J^- * F_{J, b_1}\right)([0, T])\right]^p \le \mathbb{E}\!\left[\left(\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})\right)_p\right] \le \left[M \left(Q_J^+ * F_{J, b_1}\right)([0, T])\right]^p.
$$
Since $\eta_\pm s \to \lambda a_\infty$, the tilted law of $Q_J^\pm$ is tight in $s$-units (at most $J$ exponential intervals of mean $\le 1/s$), and Lemma 2.1 gives $M F_{b_1}(T) \to e^{x+h}$ with local limit density asymptotic to $(2 \pi V_s)^{-1/2}$ at $s t + O(1)$ (preserved upon convolving with a tight family), we obtain $M (Q_J^\pm * F_{J, b_1})([0, T]) \to D_J(\lambda a_\infty) e^{x+h}$, proving (5.2). Convergence in distribution to $\mathrm{Poisson}(D_J(\lambda a_\infty) e^{x+h})$ follows by the method of moments. $\square$

**Proposition 5.2 (Poisson convergence at $b_1 = \lceil L^5 \rceil$ in monomer time).** *For every fixed $h \in \mathbb{R}$, with $T = t_{N, b}(x) + h/s$, in Process (I) we have $X_{\mathrm{hit}}^{(b_1)}(T) \xrightarrow{d} \mathrm{Poisson}(D(\lambda a_\infty) e^{x+h})$. In particular, letting $\tau_{b_1}^{\mathrm{mono}}$ be the first monomer time any drop reaches mass $\ge b_1$,*
$$
\lim_{N \to \infty} \Pr(\tau_{b_1}^{\mathrm{mono}} > T) = \exp\!\left\{-D(\lambda a_\infty) e^{x + h}\right\}. \tag{5.3}
$$

*Proof.* Fix $C_* \ge 500$ and $J \ge 16$. By (5.1), for every integer $k \ge 0$,
$$
\left|\Pr(X_{\mathrm{hit}}^{(b_1)}(T) \ge k) - \Pr(\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}}) \ge k)\right| \le \Pr(\sigma_{\mathrm{bulk}} \le T) + \mathbb{E}\!\left[X_{\mathrm{hit}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}}) - \underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}})\right].
$$
Taking $\limsup_{N \to \infty}$ and applying Lemma 4.4 and Lemma 5.1 gives
$$
\limsup_{N \to \infty} \left|\Pr(X_{\mathrm{hit}}^{(b_1)}(T) \ge k) - \Pr(\mathrm{Pois}(D_J e^{x+h}) \ge k)\right| \le e^{x+h} \left[D_J \left(\sqrt{\frac{c_V}{c_V(C_*)}} - 1\right) + C'(C_*, w_+) J^{-1/3}\right].
$$
Letting $J \to \infty$ first (holding $C_*$ fixed, so $D_J \to D$ and $C'(C_*, w_+) J^{-1/3} \to 0$) and then $C_* \to \infty$ (so $c_V(C_*) \to c_V$) shows that $\Pr(X_{\mathrm{hit}}^{(b_1)}(T) \ge k) \to \Pr(\mathrm{Pois}(D e^{x+h}) \ge k)$ for every $k \ge 0$. Taking $k = 1$ gives (5.3). $\square$

---

## Section 6. Passage to Physical Time and Full Threshold $b = \lceil \sqrt{N} \rceil$

Let $\tau_m^{\mathrm{phys}}$ and $\tau_m^{\mathrm{mono}}$ denote the first physical and monomer times, respectively, at which any drop in the original (unremoved) Markov chain attains mass at least $m$. Note that up to $\tau_{b_1}$, the original chain is identical to Process (I), and up to $\tau_b$, the original chain is identical to Process (II). Write $t = t_{N, b}(x)$.

**Lower bound on $\Pr(\tau_b^{\mathrm{phys}} > t)$.** Because $f(v) \le 1$ deterministically, $u(t) \le t$, so $\{\tau_{b_1}^{\mathrm{mono}} > t\} \subseteq \{\tau_{b_1}^{\mathrm{phys}} > t\}$. Furthermore, $b_1 = \lceil L^5 \rceil \le \lceil \sqrt{N} \rceil = b$ for all sufficiently large $N$, whence $\tau_b^{\mathrm{phys}} \ge \tau_{b_1}^{\mathrm{phys}}$ deterministically. By Proposition 5.2 with $h = 0$,
$$
\liminf_{N \to \infty} \Pr(\tau_b^{\mathrm{phys}} > t) \ge \liminf_{N \to \infty} \Pr(\tau_{b_1}^{\mathrm{phys}} > t) \ge \lim_{N \to \infty} \Pr(\tau_{b_1}^{\mathrm{mono}} > t) = \exp\!\left\{-D(\lambda a_\infty) e^x\right\}. \tag{6.1}
$$

**Upper bound on $\Pr(\tau_b^{\mathrm{phys}} > t)$.** Fix any $\varepsilon > 0$ and $C_* = 500$, and consider Process (II) ($b$-removed) with its stopping time $\sigma_{\mathrm{bulk}}^{(b)}$ at horizon $T = t$. By Lemma 4.4 (4.8), $\Pr(\sigma_{\mathrm{bulk}}^{(b)} \le t) \to 0$. On the event $\{\sigma_{\mathrm{bulk}}^{(b)} > t\}$, since $u(t') \le t' \le t$ for every physical time $t' \in [0, t]$, we have $f(t') \ge 1 - 2 \delta_N = 1 - 2 L^{-3/2} \ge 1/2$ throughout $[0, t \wedge \tau_b^{\mathrm{phys}}]$, and in particular
$$
u(t - \varepsilon / s) \ge (1 - 2 L^{-3/2})(t - \varepsilon / s) = t - \frac{\varepsilon}{s} - O(L^{-11/6}) > t - \frac{2 \varepsilon}{s}
$$
for all sufficiently large $N$ (since $s \cdot L^{-11/6} = O(L^{-1/2}) \to 0$). Consequently,
$$
\{\tau_{b_1}^{\mathrm{mono}} \le t - 2\varepsilon / s\} \cap \{\sigma_{\mathrm{bulk}}^{(b)} > t\} \subseteq \{\tau_{b_1}^{\mathrm{phys}} \le t - \varepsilon / s\} \cap \{\sigma_{\mathrm{bulk}}^{(b)} > t\}.
$$

Now, on the event $\{\tau_{b_1}^{\mathrm{phys}} \le t - \varepsilon / s\}$, let $D^*$ be the drop achieving mass $\ge b_1$ at the physical stopping time $\tau_{b_1}^{\mathrm{phys}}$, and track the unique drop $D^*(t')$ containing $D^*$ for $t' \ge \tau_{b_1}^{\mathrm{phys}}$ until $\tau_b^{\mathrm{phys}}$. Whenever $D^*$ merges with any other drop, its mass strictly increases; whenever $D^*$ absorbs a monomer (at physical rate $f(t') k_{m(D^*(t'))}$), its mass increases by $+1$. Define a coupled auxiliary pure-birth process $\underline{M}_*(t')$ initialized at $\underline{M}_*(\tau_{b_1}^{\mathrm{phys}}) = b_1$ by thinning $D^*$'s monomer absorptions with probability $\frac{k_{\underline{M}_*}}{2 f(t') k_{m(D^*)}}$ (which lies in $[0, 1]$ whenever $f(t') \ge 1/2$ and $m(D^*) \ge \underline{M}_*$) while $f(t') \ge 1/2$ and $m(D^*(t')) < b$, and running $\underline{M}_*$ independently at rate $\frac{1}{2} k_{\underline{M}_*}$ once $f(t') < 1/2$ or $t' \ge \tau_b^{\mathrm{phys}}$. Then $(\underline{M}_*(\tau_{b_1}^{\mathrm{phys}} + r))_{r \ge 0}$ is independent of $\mathcal{F}_{\tau_{b_1}^{\mathrm{phys}}}$ and has hitting time of $b$ distributed as $2 T_{b_1, b} = 2 \sum_{m=b_1}^{b-1} E_m / k_m$. Moreover, on $\{\sigma_{\mathrm{bulk}}^{(b)} > t\}$ we have $f(t') \ge 1/2$ on $[0, t \wedge \tau_b^{\mathrm{phys}}]$, so $m(D^*(t')) \ge \underline{M}_*(t')$ up to $t \wedge \tau_b^{\mathrm{phys}}$, whence
$$
\{\tau_b^{\mathrm{phys}} > t,\ \tau_{b_1}^{\mathrm{phys}} \le t - \varepsilon / s,\ \sigma_{\mathrm{bulk}}^{(b)} > t\} \subseteq \{\tau_{b_1}^{\mathrm{phys}} \le t - \varepsilon / s,\ \underline{M}_*(\tau_{b_1}^{\mathrm{phys}} + \varepsilon/s) < b\}.
$$
By Markov's inequality and Lemma 2.1(3),
$$
\Pr\!\left(\tau_b^{\mathrm{phys}} > t,\ \tau_{b_1}^{\mathrm{phys}} \le t - \varepsilon / s,\ \sigma_{\mathrm{bulk}}^{(b)} > t\right) \le \Pr(2 T_{b_1, b} > \varepsilon / s) \le \frac{2 s \mathbb{E}[T_{b_1, b}]}{\varepsilon} = O\!\left(\frac{L^{-1/3}}{\varepsilon}\right) \to 0.
$$
Combining these inclusions with Proposition 5.2 (at $h = -2\varepsilon$) and Lemma 4.4 gives
$$
\limsup_{N \to \infty} \Pr(\tau_b^{\mathrm{phys}} > t) \le \lim_{N \to \infty} \Pr(\tau_{b_1}^{\mathrm{mono}} > t - 2\varepsilon / s) + 0 + 0 = \exp\!\left\{-D(\lambda a_\infty) e^{x - 2\varepsilon}\right\}. \tag{6.2}
$$
Letting $\varepsilon \downarrow 0$ in (6.2) and combining with (6.1) proves
$$
\lim_{N \to \infty} \Pr(\tau_b^{\mathrm{phys}} > t_{N, b}(x)) = \exp\!\left\{-D(\lambda a_\infty) e^x\right\}. \qquad \blacksquare
$$

---

## References

- **Proposer's partial proof and problem materials:** X. Zhang and Z. Cui, *The first large drop in a sparsely seeded cloud* (pinned commit `681bf3258961aee374c49fe106b8b953c002dd57`), https://github.com/DelicateNorman/rain-seeds/tree/681bf3258961aee374c49fe106b8b953c002dd57
- **Problem statement:** Physics Commons PC-91154 (GitHub issue #10088), https://github.com/OpenRSI-Foundation/physics-commons/issues/10088
- **Sedimentation kernel and collector approximation:** M. Wilkinson, *Quantifying the Lucky Droplet Model for Rainfall*, J. Stat. Phys. (2022), https://arxiv.org/abs/2207.14084v1
