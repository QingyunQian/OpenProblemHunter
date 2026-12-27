# Exact Critical Limit for Finite Beta-Branch Antineutrino Bin Resolution (PC-91150)

## 1. Main Results

Let $P(x) = x(x+2)$, $W(x) = (1+x)^2$, and for nonnegative atomic measures $A_0, B_0$ on $[1, 12]$ with at most $N$ distinct points in $\operatorname{supp}(A_0) \cup \operatorname{supp}(B_0)$, define
$$
E(x) = W(x) \int_{z \ge x} (z - x)^2 \bigl[dA_0(z) + (P(x) + (z - x)^2)\, dB_0(z)\bigr],
$$
$$
V(y) = y^2 \int_{z \ge y} W(z - y) \bigl[dA_0(z) + (P(z - y) + y^2)\, dB_0(z)\bigr],
$$
subject to $\int_0^{12} E(x)\, dx = 1$, and set $Y = \int_8^9 V(y)\, dy$. For two admissible fits $(A_0, B_0)$ and $(\tilde A_0, \tilde B_0)$ with independent endpoint lists and no spacing condition, let
$$
M_N(\epsilon) = \sup\bigl\{ |Y - \tilde Y| : \|E - \tilde E\|_{\infty, [0, 12]} \le \epsilon \bigr\}.
$$
We determine the critical limit
$$
\Phi(c) = \lim_{N \to \infty} \frac{M_N(c N^{-9/2})}{c^{1/3} N^{-1/2}} \qquad (c > 0)
$$
in full, proving existence for every $c > 0$ and giving an explicit three-variable limiting variational formula independent of $N$.

### 1.1. Notation and the Monospline Transport Region $\mathcal{K}$

Recall the weighted per-unit branch yields
$$
d_A(z) = \int_0^z W(x)(z - x)^2\, dx = \frac{z^3(z^2 + 5z + 10)}{30},
$$
$$
d_B(z) = \int_0^z W(x)(z - x)^2\bigl(P(x) + (z - x)^2\bigr)\, dx = \frac{z^4(4z^3 + 28z^2 + 77z + 35)}{210},
$$
and the combined channel-cancellation yield
$$
D(z) = d_B(z) + P(z) d_A(z) = \frac{z^4(11z^3 + 77z^2 + 217z + 175)}{210}.
$$
Set
$$
C = (6\sqrt{3})^{1/3}, \qquad g(z) = \frac{(1 + z)^2}{D(z)^{2/3}}, \qquad A(z) = \bigl(C\, g(z)\bigr)^{-3/2} = \frac{D(z)}{(6\sqrt{3})^{1/2}(1 + z)^3},
$$
and recall the high-precision edge constant
$$
K = \frac{2 \cdot 8^3 C}{9 (2 D(8))^{2/3}} = 2\left(\frac{8}{9}\right)^3 \bigl(2 A(8)\bigr)^{-2/3} = 0.0401402544\ldots.
$$

For each pair of nonnegative integers $(k_-, k_+) \in \mathbb{Z}_{\ge 0}^2$, define the optimal signed quartic monospline constant
$$
E(k_-, k_+) := \inf \Biggl\{ \|F\|_{\infty, [0, 1]} : F(x) = 2x^4 + c_3 x^3 + c_2 x^2 + c_1 x + c_0 + \sum_{i=1}^{k_-} a_i (x - t_i^-)_+^2 - \sum_{j=1}^{k_+} b_j (x - t_j^+)_+^2 \Biggr\},
\tag{1.1}
$$
where the infimum runs over all $c_0, c_1, c_2, c_3 \in \mathbb{R}$, all weights $a_i \ge 0$, $b_j \ge 0$, and all interior knots $t_i^-, t_j^+ \in (0, 1)$. For $(0, 0)$, the unique minimizer is the shifted Chebyshev polynomial $T_4(2x - 1)/64$, giving $E(0, 0) = 1/64$. By reflection $x \mapsto 1 - x$, $E(k_-, k_+) = E(k_+, k_-)$.

Define the closed, convex, symmetric transport-cost region $\mathcal{K} \subset \mathbb{R}_{>0}^2$ by
$$
\mathcal{K} := \overline{\operatorname{conv}}\Bigl\{ \bigl((1 + k_+) E(k_-, k_+)^{1/4},\; (1 + k_-) E(k_-, k_+)^{1/4}\bigr) : k_-, k_+ \in \mathbb{Z}_{\ge 0} \Bigr\} + \mathbb{R}_{\ge 0}^2,
\tag{1.2}
$$
and its positively $1$-homogeneous concave transport gauge
$$
G_{\mathcal{K}}(\tau_+, \tau_-) := \sup\bigl\{ \Lambda \ge 0 : (\tau_+, \tau_-) \in \Lambda\, \mathcal{K} \bigr\} \qquad (\tau_+, \tau_- \ge 0).
\tag{1.3}
$$
In particular, $G_{\mathcal{K}}(\tau_+, \tau_-) = G_{\mathcal{K}}(\tau_-, \tau_+)$, $G_{\mathcal{K}}(\tau, \tau) = 2^{3/2} \tau$ when $(1/2\sqrt{2}, 1/2\sqrt{2})$ is the symmetric boundary point of $\mathcal{K}$ (which holds for $(0, 0)$ since $E(0, 0)^{1/4} = 2^{-3/2}$), and $G_{\mathcal{K}}(\tau_+, \tau_-) = 0$ if $\tau_+ = 0$ or $\tau_- = 0$.

### 1.2. Statement of the Main Theorem

**Theorem 1 (Existence and Explicit Variational Formula for $\Phi(c)$).**
*For every fixed $c > 0$, the critical limit $\Phi(c) = \lim_{N \to \infty} M_N(c N^{-9/2}) / (c^{1/3} N^{-1/2})$ exists and equals*
$$
\Phi(c) = 2\left(\frac{8}{9}\right)^3 \max_{\substack{z \in [1, 8] \\ \tau_+, \tau_- \in [0, 1)}} \min\left\{ \left(\frac{A(z)}{(1 - \tau_-)^{3/2}} + \frac{A(8)}{(1 - \tau_+)^{3/2}}\right)^{-2/3},\; \left(\frac{c^{1/6} G_{\mathcal{K}}(\tau_+, \tau_-)}{2 \cdot 3^{1/4} (3 - \sqrt{1 + z})}\right)^4 \right\},
\tag{1.4}
$$
*where the second term inside the minimum is interpreted as $+\infty$ when $z = 8$ (so $z = 8, \tau_+ = \tau_- = 0$ yields the edge baseline $K$).*

Equivalently, $\Phi(c)$ equals the maximum of $2\bigl[\frac{8^3}{9^3} u_8 - \frac{9^3}{10^3} u_9\bigr]$ over all pure-jump functions $U \in BV(\widehat{I})$ on $\widehat{I} = [1, 8_-] \sqcup [8_+, 9_-] \sqcup [9_+, 12]$ with $U(1-) = U(12+) = 0$ satisfying the exact joint jump-yield and transport constraints (Section 4), and Section 5 proves rigorously that this infinite-dimensional variational problem collapses identically to the three-variable problem (1.4).

**Corollary 2 (Structural Properties, Phase Transition, and Asymptotics).**
1. *$\Phi(c)$ is continuous and non-decreasing on $(0, \infty)$, with $\Phi(c) \ge K$ for all $c > 0$ and $\lim_{c \downarrow 0} \Phi(c) = K$.*
2. *Let $\gamma := -g'(8)/g(8) = \frac{11279}{37413}$ and*
   $$
   c_{\mathrm{loc}} := \frac{9 \cdot 3^{1/4}}{8\sqrt{2}\, \gamma^6 D(8)} = \frac{207809660552288106785960655\sqrt{2}\, 3^{1/4}}{67464221763107603318974742528} \approx 0.005733073763376.
   $$
   *For every $c > c_{\mathrm{loc}}$, $\Phi(c) > K$ strictly. Conversely, there exists an explicit positive threshold $c_0 \ge 2^{-6} c_{\mathrm{loc}} > 0$ (and numerically $c_0 = c_{\mathrm{loc}}$, where the transition at $z = 8-$ is second-order) such that $\Phi(c) = K$ identically for all $0 < c \le c_0$.*
3. *As $c \to \infty$, $\Phi(c)$ converges monotonically to the exact asymptotic limit*
   $$
   \lim_{c \to \infty} \Phi(c) = 2\left(\frac{8}{9}\right)^3 \bigl(A(1) + A(8)\bigr)^{-2/3} = \left(\frac{2}{1 + \frac{729}{8}\frac{D(1)}{D(8)}}\right)^{2/3} K \approx 1.5864955213\, K.
   $$

---

## 2. Exact Signed Reformulation and Compactness in $BV$

We work at the critical scaling $\epsilon_N = c N^{-9/2}$ with $\delta_N = \epsilon_N^{1/3} = c^{1/3} N^{-3/2}$ and $L_N = N \delta_N = c^{1/3} N^{-1/2} \to 0$. Let $(A_0, B_0)$ and $(\tilde A_0, \tilde B_0)$ be any pair of admissible $N$-endpoint unit-yield fits satisfying $\|E - \tilde E\|_{\infty, [0, 12]} \le \epsilon_N$.

### 2.1. Exact Signed Identities

Set $A = A_0 - \tilde A_0$, $B = B_0 - \tilde B_0$, $H = A + PB$, $F = (E - \tilde E)/W$, and denote the endpoint sets of the two fits by
$$
X_+ = \operatorname{supp}(A_0) \cup \operatorname{supp}(B_0), \qquad X_- = \operatorname{supp}(\tilde A_0) \cup \operatorname{supp}(\tilde B_0),
$$
so $|X_+| \le N$ and $|X_-| \le N$. Define
$$
S(x) = B((x, 12]), \qquad J(x) = \int_x^{12} S(t)\, dt, \qquad T(x) = (1 + x) S(x) - 3 J(x).
$$
From unit yields $\int_0^{12} E = \int_0^{12} \tilde E = 1$ we have the total yield bound
$$
\int_1^{12} d_A\, d|A| + \int_1^{12} d_B\, d|B| \le 2,
\tag{2.1}
$$
so $\|A\|_{\mathrm{TV}} + \|B\|_{\mathrm{TV}} \le C_B$ for an absolute constant $C_B$. Using $s^2[P(x) + s^2] = s^2 P(z) - 2(z+1)s^3 + 2s^4$ with $s = z - x$ and $-2(z+1)s^3 + 2s^4 = -6\int_x^z (t-x)^2[z+1 - 4(z-t)]\, dt$, setting $R = H - 6 T(x)\, dx$ gives the exact identities (proved in Sections 5–7 of the proposer's note and re-verified symbolically in `verify_all.py`):
$$
F(x) = \int_{z > x} (z - x)^2\, dR(z), \qquad F \in C^1([0, 12]),
\tag{2.2}
$$
$$
F''(x) = 2 R((x, 12]), \qquad F''' = 12 T\, dx - 2 H \quad \text{as distributions on } (0, 12),
\tag{2.3}
$$
and on every open interval free of $X_+ \cup X_-$, $F$ is a polynomial of degree at most $4$ with $F''' = 12 T$ and $F^{(4)} = 48 S$. Moreover, for the antineutrino bin,
$$
Y - \tilde Y = 2\bigl[9^3 J(9) - 8^3 J(8)\bigr] + \int Q\, dR, \qquad \left|\int Q\, dR\right| \le \frac{1}{2}\|Q'\|_\infty \|F''\|_1,
\tag{2.4}
$$
where $Q(z) = \int_8^9 \mathbf{1}_{y \le z} y^2 W(z - y)\, dy$ is Lipschitz with $Q(0) = 0$.

By polynomial norm equivalence on the at most $2N + 1$ intervals free of $X_+ \cup X_-$ (where $\|F\|_\infty \le \epsilon_N$ and $|F''|, |T|, |S| \lesssim 1$),
$$
\|F''\|_1 \lesssim N \epsilon_N^{1/2} = c^{1/2} N^{-5/4} = o(L_N), \qquad \int_0^{12} |T(x)|^{1/3}\, dx \lesssim N \epsilon_N^{1/3} = L_N,
\tag{2.5}
$$
and the ODE $\bigl((1+x)^3 J(x)\bigr)' = -(1+x)^2 T(x)$ together with boundedness of $T$ yields $\|J\|_\infty + \|S\|_1 + \|T\|_1 \lesssim L_N$.

### 2.2. Rescaled Primitive $U_N$, Boundary Conditions, and Pure-Jump Compactness

Introduce the rescaled primitive
$$
U_N(x) := \frac{(1 + x)^3 J(x)}{L_N} \qquad (x \in [0, 12]).
\tag{2.6}
$$
Then $U_N'(x) = -(1 + x)^2 T(x)/L_N$ almost everywhere, $U_N(12) = 0$, and by (2.4)–(2.5),
$$
\frac{Y - \tilde Y}{L_N} = 2\left[\frac{9^3}{10^3} U_N(9) - \frac{8^3}{9^3} U_N(8)\right] + O(N^{-3/4}).
\tag{2.7}
$$
Crucially, on $[0, 1]$ there are no endpoints in $(0, 1)$, so $F$ is a single quartic polynomial with $\|F\|_{\infty, [0, 1]} \le \epsilon_N$. Hence $|F'''| + |F^{(4)}| \lesssim \epsilon_N$ on $[0, 1]$, which gives $|S(x)| + |T(x)| \lesssim \epsilon_N$ on $[0, 1)$, and therefore $|J(1)| = \frac{1}{3}|2 S(1-) - T(1-)| \lesssim \epsilon_N$. Thus
$$
\sup_{x \in [0, 1]} |U_N(x)| \lesssim \frac{\epsilon_N}{L_N} = c^{2/3} N^{-4} \longrightarrow 0.
\tag{2.8}
$$
Furthermore, (2.5) gives the critical $L^{1/3}$ vanishing bound:
$$
\int_0^{12} \left|\frac{T(x)}{L_N}\right|^{1/3}\, dx = L_N^{-1/3} \int_0^{12} |T(x)|^{1/3}\, dx \lesssim L_N^{2/3} = c^{2/9} N^{-1/3} \longrightarrow 0,
\tag{2.9}
$$
while $\operatorname{TV}_{[0, 12]}(U_N) = \int_0^{12} (1+x)^2 |T(x)/L_N|\, dx \lesssim 1$ and $\|U_N\|_\infty \lesssim 1$.

Passing to a subsequence realizing $\limsup_{N \to \infty} M_N(\epsilon_N)/L_N$, and swapping the two fits if necessary so that $Y - \tilde Y \ge 0$, Helly's selection theorem applied separately on $[0, 8]$, $[8, 9]$, and $[9, 12]$ yields a limit $U \in BV(\widehat{I})$ on the cut-open compact ordered interval
$$
\widehat{I} := [1, 8_-] \sqcup [8_+, 9_-] \sqcup [9_+, 12]
$$
(where $8_- < 8 < 8_+$ and $9_- < 9 < 9_+$ share the geometric energies $8$ and $9$ respectively) such that $U_N(x) \to U(x)$ for all $x \in [0, 12] \setminus \{8, 9\}$, $U_N(8) \to u_8$, $U_N(9) \to u_9$, $U(1-) = 0$, $U(12+) = 0$, and
$$
\lim_{N \to \infty} \frac{Y - \tilde Y}{L_N} = 2\left[\frac{8^3}{9^3} u_8 - \frac{9^3}{10^3} u_9\right] \ge 0.
\tag{2.10}
$$
Here we assign $U$ its left/right boundary limits at the cuts: the jumps of $U$ at $8_-$, $8_+$, $9_-$, $9_+$ are respectively $u_8 - U(8-)$, $U(8+) - u_8$, $u_9 - U(9-)$, and $U(9+) - u_9$.

**Lemma 2.1 (Hysteresis Excursion Decomposition and Pure-Jump Structure).**
*For every $\eta \in (0, 1/4)$ and every sufficiently large $N$, there exist at most $M(\eta) \le \frac{28 C_B}{\eta} + 2$ disjoint closed intervals $J_1^{(N)}, \dots, J_{r_N}^{(N)} \subset [1, 12]$ (each lying on one side of $8$ and $9$) such that:*
1. *$\sum_{m=1}^{r_N} |J_m^{(N)}| \le \frac{28}{\eta} \|S\|_1 = O(L_N / \eta) \to 0$;*
2. *$|T(x)| < \eta$ for all $x \in [1, 12] \setminus \bigcup_{m=1}^{r_N} J_m^{(N)}$;*
3. *$\int_{[1, 12] \setminus \bigcup_m J_m^{(N)}} |U_N'(x)|\, dx \le C_1 \eta^{2/3}$ for an absolute constant $C_1$.*

*Consequently, $U$ is a pure jump function on $\widehat{I}$: its distributional derivative $dU = \sum_{z \in Z} (\Delta U_+(z) - \Delta U_-(z))\, \delta_z$ is purely atomic on a countable set $Z \subset \widehat{I}$ with $\Delta U_+(z), \Delta U_-(z) \ge 0$ and $\sum_{z \in Z} (\Delta U_+(z) + \Delta U_-(z)) < \infty$.*

*Proof.* Define excursion intervals of the step function $S$ between the two thresholds $\eta/28$ and $\eta/14$: start at $x = 1$ (where $|S(1-)| = O(\epsilon_N) < \eta/28$). Whenever $|S|$ reaches $\ge \eta/14$, open an excursion at the last preceding time $|S| \le \eta/28$ and close it at the next time $|S| \le \eta/28$ (or at $12$). Each completed excursion contributes at least $\eta/28$ to $\operatorname{TV}(B) \le C_B$, so there are at most $\lfloor 28 C_B / \eta \rfloor$ excursions; splitting any excursion containing $8$ or $9$ adds at most $2$ intervals. Inside every $J_m^{(N)}$, $|S| > \eta/28$ a.e., giving (1). Outside $\bigcup_m J_m^{(N)}$, $|S| < \eta/14$, so $|T(x)| \le 13|S(x)| + 3\|J\|_\infty < \frac{13}{14}\eta + O(L_N) < \eta$ for large $N$, giving (2). By (2.5),
$$
\int_{\{|T| < \eta\}} |U_N'(x)|\, dx = \int_{\{|T| < \eta\}} (1+x)^2 \frac{|T(x)|}{L_N}\, dx \le \frac{13^2 \eta^{2/3}}{L_N} \int_0^{12} |T(x)|^{1/3}\, dx \le C_1 \eta^{2/3},
$$
proving (3). Passing to a subsequence where $r_N = r$ is constant and each $J_m^{(N)}$ shrinks to a point $z_m \in \widehat{I}$ (since $|J_m^{(N)}| \to 0$), set $Z_\eta = \{z_1, \dots, z_r\}$. For any open neighborhood $V$ of $Z_\eta$, $\bigcup_m J_m^{(N)} \subset V$ for large $N$, so lower semicontinuity of total variation gives $|dU|(\widehat{I} \setminus V) \le C_1 \eta^{2/3}$, hence $|dU|(\widehat{I} \setminus Z_\eta) \le C_1 \eta^{2/3}$. Taking $\eta = 2^{-k} \downarrow 0$ and $Z = \bigcup_{k=1}^\infty Z_{2^{-k}}$ shows $|dU|(\widehat{I} \setminus Z) = 0$. $\square$

---

## 3. Structure of the Quartic Monospline Constant $E(k_-, k_+)$ and $\mathcal{K}$

Recall $E(k_-, k_+)$ in (1.1) and $\mathcal{K}$ in (1.2). For any pair $(k_-, k_+) \in \mathbb{Z}_{\ge 0}^2$, put
$$
p(k_-, k_+) := (1 + k_+) E(k_-, k_+)^{1/4}, \qquad q(k_-, k_+) := (1 + k_-) E(k_-, k_+)^{1/4}.
$$
We call a pair $(k_-, k_+)$ **non-degenerate** if the infimum $E(k_-, k_+)$ is attained by a $C^1$ function $F_*$ of the form (1.1) with $k_-$ strictly positive weights $a_i > 0$ and $k_+$ strictly positive weights $b_j > 0$ at $K = k_- + k_+$ pairwise distinct interior points $0 < u_1 < \dots < u_K < 1$.

**Lemma 3.1 (Compactness, Subinterval Splitting, and Non-Degenerate Extreme Points).**
*For every $(k_-, k_+) \in \mathbb{Z}_{\ge 0}^2$, either:*
1. *$(k_-, k_+)$ is non-degenerate; or*
2. *$\bigl(p(k_-, k_+), q(k_-, k_+)\bigr)$ belongs to the convex hull of $\bigl\{\bigl(p(k_-', k_+'), q(k_-', k_+')\bigr) : k_-' + k_+' < k_- + k_+\bigr\} + \mathbb{R}_{\ge 0}^2$.*

*Consequently, $\mathcal{K} = \overline{\operatorname{conv}}\bigl\{(p(k_-, k_+), q(k_-, k_+)) : (k_-, k_+) \text{ non-degenerate}\bigr\} + \mathbb{R}_{\ge 0}^2$.*

*Proof.* We induct on $K = k_- + k_+$. For $K = 0$, $F_*(x) = T_4(2x - 1)/64$ is non-degenerate. Let $K \ge 1$ and take a minimizing sequence $F_n$ with $\|F_n\|_{\infty, [0, 1]} \to E = E(k_-, k_+)$. Passing to a subsequence, every knot $t_{i,n}^-, t_{j,n}^+$ converges to a limit in $[0, 1]$.
- *Case A (same-sign coalescence or boundary collision, with no mixed interior collision):* If two same-sign knots converge to the same interior point $t_* \in (0, 1)$, then since their weights have the same sign, on every compact subset of $[0, 1] \setminus \{t_*\}$ the limit has strictly fewer knots of that sign. If $m \ge 1$ knots converge to $1$, their terms $(x - t)_+^2$ vanish identically on $[0, 1 - \delta]$ for every $\delta > 0$ and large $n$. If $m \ge 1$ knots converge to $0$, writing $(x - t)_+^2 = (x - t)^2 - (t - x)_+^2$ absorbs $(x - t)^2$ into the quadratic part on $[\delta, 1]$. Thus on $[\delta, 1 - \delta]$, $F_n$ has at most $k_-' \le k_-$ upward knots and $k_+' \le k_+$ downward knots with $k_-' + k_+' < K$. Scaling $[\delta, 1 - \delta]$ to $[0, 1]$ gives $E(k_-', k_+') \le (1 - 2\delta)^{-4} \lim \|F_n\|_\infty = (1 - 2\delta)^{-4} E$. Letting $\delta \downarrow 0$ yields $E(k_-', k_+') \le E$, so $p(k_-', k_+') \le p(k_-, k_+)$ and $q(k_-', k_+') \le q(k_-, k_+)$, proving (2).
- *Case B (mixed interior collision):* Let $0 = s_0 < s_1 < \dots < s_r < s_{r+1} = 1$ ($r \ge 1$) be the interior points where at least one $t_{i,n}^-$ and at least one $t_{j,n}^+$ converge simultaneously. On each open subinterval $(s_m, s_{m+1})$ (length $h_m = s_{m+1} - s_m$, $\sum_{m=0}^r h_m = 1$), let $k_{-,m}, k_{+,m}$ be the counts of $t^-$ and $t^+$ knots whose limits lie strictly inside $(s_m, s_{m+1})$. Since each mixed point $s_1, \dots, s_r$ absorbs at least one knot of each sign,
  $$
  \sum_{m=0}^r (1 + k_{+,m}) \le (r + 1) + (k_+ - r) = 1 + k_+, \qquad \sum_{m=0}^r (1 + k_{-,m}) \le 1 + k_-,
  $$
  with $k_{-,m} + k_{+,m} \le K - 2 < K$ for every $m$. On $[s_m + \delta, s_{m+1} - \delta]$, rescaling to $[0, 1]$ gives $(h_m - 2\delta)^4 E(k_{-,m}, k_{+,m}) \le E$; letting $\delta \downarrow 0$ yields $h_m \le E^{1/4} E(k_{-,m}, k_{+,m})^{-1/4}$. Summing over $m = 0, \dots, r$ gives $1 \le E^{1/4} \sum_{m=0}^r E(k_{-,m}, k_{+,m})^{-1/4}$. Setting $\lambda_m = E(k_{-,m}, k_{+,m})^{-1/4} / \sum_\ell E(k_{-,\ell}, k_{+,\ell})^{-1/4}$ gives $\sum_m \lambda_m = 1$ and
  $$
  \bigl(p(k_-, k_+), q(k_-, k_+)\bigr) \ge \sum_{m=0}^r \lambda_m \bigl(p(k_{-,m}, k_{+,m}), q(k_{-,m}, k_{+,m})\bigr),
  $$
  proving (2).
- *Case C (all $K$ limits are pairwise distinct points in $(0, 1)$):* Let $\delta > 0$ be less than half the minimum separation among $\{0, 1\}$ and the $K$ limit knots. For large $n$, every knot is isolated by at least $\delta$ from all other knots and endpoints; on the two adjacent degree-$4$ polynomial intervals of length $\delta$ flanking each knot, polynomial norm equivalence bounds $|F_n''| \lesssim E/\delta^2$, so all weights $a_{i,n}, b_{j,n}$ and cubic coefficients $c_{0,n}, \dots, c_{3,n}$ remain uniformly bounded. Passing to a convergent subsequence yields a $C^1$ minimizer $F_*$ with $\|F_*\|_{\infty, [0, 1]} = E$. If any weight vanishes in the limit, dropping it reduces $K$ and places $(p, q)$ in (2); otherwise $(k_-, k_+)$ is non-degenerate. $\square$

**Lemma 3.2 (Equioscillation, Boundary Alignment, and Universal Integral Bound).**
*Let $F_*$ be any non-degenerate minimizer of $E(k_-, k_+)$ with $K = k_- + k_+$ distinct interior knots $0 < u_1 < \dots < u_K < 1$ and $F_*'''(x) = 48(x - \theta)$. Then:*
1. *$F_*$ equioscillates at $5 + 2K$ points $0 = \xi_0 < \xi_1 < \dots < \xi_{4 + 2K} = 1$ with $F_*(\xi_m) = (-1)^m E$, so in particular $F_*(0) = F_*(1) = +E$ and $F_*'(0+) \le 0 \le F_*'(1-)$.*
2. *Every upward knot $t_i^-$ lies in $(0, \theta)$ and every downward knot $t_j^+$ lies in $(\theta, 1)$.*
3. *On every knot subinterval $[u_\ell, u_{\ell+1}]$ (with $u_0 = 0, u_{K+1} = 1$), $F_*$ is a quartic polynomial attaining both an interior local maximum $+E$ and an interior local minimum $-E$, and satisfies the universal mean bound*
   $$
   -\frac{1}{2} E \le \int_0^1 F_*(x)\, dx \le \frac{1}{2} E.
   \tag{3.1}
   $$

*Proof.*
*Step 1 (Rolle parity count on any knot subinterval).* Set $u_0 = 0$, $u_{K+1} = 1$. Fix any $0 \le a < b \le K + 1$, let $K' = b - a - 1$ be the number of interior knots in $(u_a, u_b)$, and suppose $F_*$ has $5 + 2K'$ alternating points $u_a \le \xi_0 < \xi_1 < \dots < \xi_{4+2K'} \le u_b$ with $F_*(\xi_m) = \sigma_0 (-1)^m E$, $\sigma_0 \in \{+1, -1\}$. Then the $3 + 2K'$ interior points $\xi_1, \dots, \xi_{3+2K'} \in (u_a, u_b)$ are alternating strict interior local extrema of $F_* \in C^1([0, 1])$. At every interior local maximum $\xi$ we have $F_*'(\xi) = 0$ and both one-sided limits $F_*''(\xi-), F_*''(\xi+) \le 0$; at every interior local minimum $\xi$ both $F_*''(\xi-), F_*''(\xi+) \ge 0$.

Between knots, $F_*'''(x) = 48(x - \theta)$ is strictly negative on $(u_a, \theta)$ and strictly positive on $(\theta, u_b)$. Hence on $(u_a, \theta)$, $F_*''$ is strictly decreasing between knots, so every transition from a local maximum ($F_*'' \le 0$) to a subsequent local minimum ($F_*'' \ge 0$) strictly inside $(u_a, \theta)$ requires at least one upward jump $t_i^- \in (u_a, \theta)$. Symmetrically, on $(\theta, u_b)$, $F_*''$ is strictly increasing between knots, so every transition from a local minimum ($F_*'' \ge 0$) to a subsequent local maximum ($F_*'' \le 0$) strictly inside $(\theta, u_b)$ requires at least one downward jump $t_j^+ \in (\theta, u_b)$. Let $m_L$ and $m_R$ be the counts of interior extrema $\xi_1, \dots, \xi_{3+2K'}$ in $(u_a, \theta)$ and $[\theta, u_b)$, so $m_L + m_R = 3 + 2K'$.
- If $\sigma_0 = -1$, the interior extrema begin with MAX ($\xi_1$) and end with MAX ($\xi_{3+2K'}$). If $m_L = 2q$ is even, there are $q$ (MAX $\to$ MIN) transitions in $(u_a, \theta)$ and $m_R = 2(K' - q) + 3$ extrema in $[\theta, u_b)$ starting and ending with MAX, forcing $K' - q + 1$ (MIN $\to$ MAX) transitions in $(\theta, u_b)$, so $K' \ge q + (K' - q + 1) = K' + 1$, a contradiction. If $m_L = 2q + 1$ is odd, there are $q$ (MAX $\to$ MIN) transitions in $(u_a, \theta)$ and $m_R = 2(K' - q + 1)$ extrema in $[\theta, u_b)$ starting with MIN and ending with MAX, again forcing $K' - q + 1$ (MIN $\to$ MAX) transitions in $(\theta, u_b)$ and $K' \ge K' + 1$, a contradiction.
- Therefore $\sigma_0 = +1$: the $3 + 2K'$ interior extrema start with MIN ($\xi_1$) and end with MIN ($\xi_{3+2K'}$). Checking both parities of $m_L$ shows $m_L = 2q + 1$ must be odd, with $q = k_-' := \#\{t_i^- \in (u_a, \theta)\}$ and $K' - q = k_+' := \#\{t_j^+ \in (\theta, u_b)\}$, consuming every single knot in $(u_a, u_b)$ on its own side of $\theta$, and placing every $t_i^-$ strictly between a MAX ($\xi_{2i}$) and the next MIN ($\xi_{2i+1}$), and every $t_j^+$ strictly between a MIN and the next MAX. Moreover, on $(u_a, \xi_1)$, $F_*$ decreases from $+E$ at $\xi_0$ to $-E$ at $\xi_1$ with no further sign changes of $F_*'$; hence if $F_*(u_a) = +E$ were strictly interior ($u_a > 0$), then $F_*'(u_a) \le 0$ would be zero, contradicting the exact saturation of $F_*''$ zeros on $(u_a, u_b)$ (since $F_*'(u_a) = 0$ would add an extra MAX at $u_a$ and an extra MIN $\to$ MAX or $F_*'' \le 0$ to $F_*'' \ge 0$ transition before $\xi_1$, forcing $K' + 1$ knots!). More directly, if $u_a > 0$, then at $\xi_0 \ge u_a$ we have $F_*(\xi_0) = +E$; if $\xi_0 > u_a$ then $\xi_0$ is an interior MAX with $F_*''(\xi_0+) \le 0$, so going from $\xi_0$ (MAX) to $\xi_1$ (MIN) adds one more (MAX $\to$ MIN) transition in $(u_a, \theta)$ (impossible!), while if $\xi_0 = u_a > 0$, since $F_* \in C^1([0, 1])$ and $F_* \le E$ globally, $F_*'(u_a) = 0$ and $F_*''(u_a+) \le 0$, which AGAIN forces a (MAX $\to$ MIN) transition between $u_a$ and $\xi_1$ in $(u_a, \theta)$ (impossible!). Symmetrically $u_b = 1$. Thus necessarily $u_a = 0$, $u_b = 1$, $\xi_0 = 0$, $\xi_{4+2K} = 1$, $F_*(0) = F_*(1) = +E$, and $F_*'(0+) \le 0 \le F_*'(1-)$.

*Step 2 (KKT + Hall's Marriage + Schoenberg–Whitney).* Because $F_*$ minimizes $\|F\|_\infty$ over the smooth $(4 + 2K)$-dimensional parameter space $(c_0, c_1, c_2, c_3, a_i, t_i^-, b_j, t_j^+)$ near its strictly interior point ($a_i, b_j > 0$, $0 < u_1 < \dots < u_K < 1$), the tangent space is the $(4 + 2K)$-dimensional $C^1$ cubic spline space
$$
S_3^1(u_1, \dots, u_K) = \operatorname{span}\bigl\{1, x, x^2, x^3,\; (x - u_1)_+^2, (x - u_1)_+, \dots, (x - u_K)_+^2, (x - u_K)_+\bigr\}.
$$
By the finite-dimensional Karush–Kuhn–Tucker / Chebyshev characterization theorem for $\max_{x \in [0, 1]} |F(x)|$, there exist $r \ge 1$ points $0 \le \xi_1 < \dots < \xi_r \le 1$, signs $\sigma_m = \operatorname{sgn}(F_*(\xi_m)) \in \{\pm 1\}$ with $|F_*(\xi_m)| = E$, and weights $w_m > 0$ ($\sum w_m = 1$) such that $\Lambda(h) := \sum_{m=1}^r w_m \sigma_m h(\xi_m) = 0$ for all $h \in S_3^1(u_1, \dots, u_K)$.

Let $B_1, \dots, B_{4+2K}$ be the cubic B-spline basis of $S_3^1(u_1, \dots, u_K)$ for the knot sequence $\tau = (0,0,0,0, u_1, u_1, \dots, u_K, u_K, 1,1,1,1)$. For any $0 \le a < b \le K + 1$, the number of B-splines whose open support $(\tau_j, \tau_{j+4})$ intersects $(u_a, u_b)$ is exactly $4 + 2(b - a - 1)$. Suppose for contradiction that NO knot subinterval $[u_a, u_b]$ contains at least $5 + 2(b - a - 1)$ alternating points of $\Lambda$. Pick $s$ separation points $\zeta_1 < \dots < \zeta_s$ separating the $s + 1$ maximal constant-sign blocks of $(\sigma_1, \dots, \sigma_r)$ (choosing each $\zeta_q$ strictly between consecutive opposite-sign $\xi$'s and off $\{u_\ell\}$), and pick one support point $\xi_{m_0}$ of $\Lambda$. Then every $(u_a, u_b)$ contains at most $3 + 2(b - a - 1)$ points of $\{\zeta_1, \dots, \zeta_s\}$, hence at most $4 + 2(b - a - 1)$ points of $S := \{\zeta_1, \dots, \zeta_s, \xi_{m_0}\}$. By Hall's Marriage Theorem applied to the bipartite graph between $S$ and the B-splines $B_j$ containing each point in $(\tau_j, \tau_{j+4})$, there exists a subset $\{B_{j_1}, \dots, B_{j_{s+1}}\}$ satisfying the Schoenberg–Whitney interlacing condition for $S$. By the Schoenberg–Whitney Theorem (total positivity of B-spline collocation matrices; Karlin 1968, Ch. 10 / de Boor 1978, Ch. XIII), there exists a unique $h \in \operatorname{span}\{B_{j_1}, \dots, B_{j_{s+1}}\}$ vanishing at $\zeta_1, \dots, \zeta_s$ with $h(\xi_{m_0}) = \sigma_{m_0}$, and by the variation-diminishing property of B-splines, $h$ has no other sign changes on $[0, 1]$, so $\sigma_m h(\xi_m) \ge 0$ for all $m$ and $> 0$ at $m_0$. Hence $\Lambda(h) \ge w_{m_0} > 0$, contradicting $\Lambda = 0$. Therefore some $[u_a, u_b]$ contains at least $5 + 2(b - a - 1)$ alternating points of $\Lambda$, and Step 1 forces $u_a = 0$, $u_b = 1$, proving (1) and (2).

*Step 3 (Proof of the universal mean bound (3.1)).* From Step 1, every knot $t_i^-$ lies between a MAX $\xi_{2i}$ and the next MIN $\xi_{2i+1}$, and every knot $t_j^+$ lies between a MIN and the next MAX. Consequently, on EVERY knot subinterval $[u_\ell, u_{\ell+1}]$ ($\ell = 0, \dots, K$), $F_*/E$ is a single quartic polynomial with fourth derivative $\ge 0$, $|F_*/E| \le 1$ on $[u_\ell, u_{\ell+1}]$, attaining an interior local maximum $+1$ at some $\alpha \in (u_\ell, u_{\ell+1})$ and an interior local minimum $-1$ at some $\beta \in (u_\ell, u_{\ell+1})$. By reflection $x \mapsto u_\ell + u_{\ell+1} - x$ if needed, assume $\alpha < \beta$, and pass to the affine coordinate $u = (x - \alpha)/(\beta - \alpha)$, which maps $[u_\ell, u_{\ell+1}]$ to $[u_0, u_1]$ with $u_0 < 0 < 1 < u_1$. The unique quartic with $P(0) = 1, P'(0) = 0, P(1) = -1, P'(1) = 0$ is
$$
P(u) = 1 - 6u^2 + 4u^3 + \kappa\, u^2(1 - u)^2, \qquad \kappa \in [0, 6],
$$
where $\kappa \ge 0$ from $P^{(4)} \ge 0$ and $\kappa \le 6$ from $P''(0) = -12 + 2\kappa \le 0$. We verify $-\frac{1}{2}(u_1 - u_0) \le \int_{u_0}^{u_1} P(u)\, du \le \frac{1}{2}(u_1 - u_0)$:
- For $u \ge 1$, $P''(u) = 12(2u - 1) + 2\kappa(6u^2 - 6u + 1) \ge 12 > 0$, so $P$ is strictly convex on $[1, u_1]$ with $P(1) = -1$ and $P(u_1) \le 1$, giving $\int_1^{u_1} P \le 0$. Also $1 \ge P(u_1) \ge 1 - 6u_1^2 + 4u_1^3 \implies u_1 \le 3/2$.
- For $u < 0$, $P'(u) = 2u(u - 1)(2\kappa u - \kappa + 6)$ has its unique negative critical point at $u_* = \frac{1}{2} - \frac{3}{\kappa}$ with $P(u_*) + 1 = \frac{(\kappa - 2)(\kappa + 6)^3}{16\kappa^3}$, so $P(u_*) \ge -1 \iff \kappa \ge 2$. Since $P(-t) \le 1 \iff \kappa \le \kappa_{\max}(t) := \frac{6 + 4t}{(1+t)^2}$ for $t = -u_0 > 0$, we obtain $t \le \sqrt{2} < \frac{3}{2}$ always (for $\kappa \ge 2$, $\kappa_{\max}(t) \ge 2 \implies t \le \sqrt{2}$; for $\kappa < 2$, $P(-1) = 4\kappa - 9 < -1 \implies t < 1$).
- Let $I(u) = \int_0^u P(s)\, ds = u - 2u^3 + u^4 + \kappa(\frac{u^3}{3} - \frac{u^4}{2} + \frac{u^5}{5})$. Notice $I(1) - I(-t) = t - 2t^3 - t^4 + \kappa(\frac{1}{30} + \frac{t^3}{3} + \frac{t^4}{2} + \frac{t^5}{5})$ is strictly increasing in $\kappa$.
  - *Upper bound:* Since $\int_1^{u_1} P \le 0$ and $\kappa \le \kappa_{\max}(t)$, it suffices that $\frac{1}{2}(1+t) - \bigl(I(1) - I(-t)\bigr)\big|_{\kappa = \kappa_{\max}(t)} \ge 0$ on $t \in [0, 3/2]$. Clearing denominators gives $\frac{6t^6 + 24t^5 + 20t^4 - 15t^3 - 15t^2 + 11t + 9}{30(1+t)^2}$, whose Möbius substitution $t = \frac{3y}{2(1+y)}$ ($y \ge 0$) has numerator $288 y^6 + 2256 y^5 + 5880 y^4 + 5100 y^3 + 1500 y^2 + 7500 y + 9375 > 0$.
  - *Lower bound:* Writing $u_1 = 1 + r$ ($r \in [0, 1/2]$), $\int_1^{1+r} P + \frac{r}{2} \ge r^4 + 2r^3 - \frac{r}{2} \ge -\frac{1}{8}$ (verified via $r = \frac{y}{2(1+y)}$, giving numerator $2y^4 + 4y^3 + 3 > 0$). On $t \in [0, 1/2]$ ($\kappa \ge 0$), $t \in [1/2, 1]$ ($\kappa \ge \frac{6t^2 + 4t^3 - 2}{t^2(1+t)^2}$ from $P(-t) \ge -1$), and $t \in [1, 3/2]$ ($\kappa \ge 2$ from $P(u_*) \ge -1$), the Möbius substitution on each interval makes all numerator coefficients of $\frac{1}{2}(1+t) + I(1) - I(-t) - \frac{1}{8}$ strictly positive (verified symbolically in `verify_all.py`).

Summing over $\ell = 0, \dots, K$ yields (3.1). $\square$

**Lemma 3.3 (Coarse One-Sided Cubic Growth Bound on Gaps).**
*Let $G = (\alpha, \beta)$ be an open interval of length $h$ containing $k_+$ points of $X_+$ and $k_-$ points of $X_-$ such that $\|F\|_{\infty, G} \le e$, $S(x) \in [s_0/2, 2 s_0]$ on $G$ (with $s_0 > 0$), and $|B|(G) \le \frac{1}{100} s_0 h$. Then*
$$
h \le C_{\mathrm{gap}} (k_- + k_+ + 2)^{3/4} \left(\frac{e}{s_0}\right)^{1/4}
\tag{3.2}
$$
*for an absolute constant $C_{\mathrm{gap}}$. In particular, $E(k_-, k_+) \ge c_0 (k_- + k_+ + 2)^{-3}$ for an absolute constant $c_0 > 0$.*

*Proof.* On $G$, $T'(x) = 4 S(x)\, dx - (1+x)\, dB$ as a measure, so for any $\alpha < u < v < \beta$,
$$
T(v) - T(u) \ge 4 \cdot \frac{s_0}{2}(v - u) - 13 |B|(G) \ge 2 s_0 (v - u) - \frac{13}{100} s_0 h.
$$
Let $t_* = \sup\{x \in G : T(x) \le 0\}$ (with $t_* = \alpha$ if $T > 0$ on $G$, and $t_* = \beta$ if $T \le 0$ on $G$). Put $d_- = t_* - \alpha$ and $d_+ = \beta - t_*$ ($d_- + d_+ = h$). On $(\alpha, t_* - \frac{1}{4} d_-)$ (if $d_- \ge \frac{1}{2} h$, or whenever $x < t_* - \frac{13}{100} h$), we have $T(x) \le -s_0(t_* - x) < 0$. Splitting $(\alpha, t_* - \frac{13}{100} h)$ at the at most $k_-$ points of $X_-$ gives $m_- \le k_- + 1$ subintervals $I_1, \dots, I_{m_-}$ on each of which $-F''' = -12 T\, dx + 2 H \ge 12 |T|\, dx$ as a measure (since any remaining knots are in $X_+$, contributing $+2(A_0 + P B_0) \ge 0$). Applying the 4-point functional $\mathcal{D}$ of Section 10 of the proposer's note on each $I_r$ (whose Peano kernel satisfies $\int_{I_r} K_{\mathcal{D}}(t)\, |T(t)|\, dt \gtrsim |I_r|^3 \inf_{I_r} |T|$) gives
$$
\int_{I_r} |T(x)|^{1/3}\, dx \le C' e^{1/3} \quad \implies \quad \int_\alpha^{t_* - \frac{13}{100} h} \bigl(s_0 (t_* - x)\bigr)^{1/3}\, dx \le C'(k_- + 1) e^{1/3}.
$$
Hence $(d_- - \frac{13}{100} h)_+^{4/3} \lesssim (k_- + 1) (e/s_0)^{1/3}$. Symmetrically, on $(t_* + \frac{13}{100} h, \beta)$ we have $T(x) \ge s_0(x - t_*)$ and $F''' = 12 T\, dx - 2 H \ge 12 T\, dx$ between the at most $k_+$ points of $X_+$, giving $(d_+ - \frac{13}{100} h)_+^{4/3} \lesssim (k_+ + 1) (e/s_0)^{1/3}$. Since $\max(d_-, d_+) \ge h/2$, we get $(0.37 h)^{4/3} \lesssim (k_- + k_+ + 2)(e/s_0)^{1/3}$, proving (3.2). $\square$

---

## 4. Matching Asymptotic Upper Bound

We prove that along the subsequence of Section 2, the limiting pure-jump function $U \in BV(\widehat{I})$ satisfies the exact variational constraints of the general problem $\mathcal{V}(c)$: there exist jump-budget allocations $\alpha_\pm(z) \ge 0$ (for $z \in \widehat{I}$), yield allocations $\mu_\pm(x) \ge 0$ (for geometric energies $x \in [1, 12]$), and transport budgets $\tau_+, \tau_- \in [0, 1)$ such that
$$
\sum_{x \in [1, 12]} \bigl(\mu_+(x) + \mu_-(x)\bigr) \le 1, \qquad \sum_{z \in \widehat{I}} \alpha_+(z) + \tau_+ \le 1, \qquad \sum_{z \in \widehat{I}} \alpha_-(z) + \tau_- \le 1,
\tag{4.1}
$$
$$
\Delta U_-(z) \le C\, g(\pi(z))\, \alpha_+(z)\, \mu_+(\pi(z))^{2/3}, \qquad \Delta U_+(z) \le C\, g(\pi(z))\, \alpha_-(z)\, \mu_-(\pi(z))^{2/3},
\tag{4.2}
$$
(where $\pi : \widehat{I} \to [1, 12]$ maps $8_\pm \mapsto 8$, $9_\pm \mapsto 9$, and is the identity elsewhere), and
$$
(\tau_+, \tau_-) \in \left(\int_1^{12} \frac{(3 |U(x)|)^{1/4}}{c^{1/6}\sqrt{1 + x}}\, dx\right) \mathcal{K}.
\tag{4.3}
$$

### 4.1. Disjoint Accounting of Jump Neighborhoods

Fix any finite subset $F = \{z_1, \dots, z_q\} \subset Z \subset \widehat{I}$ of jump points of $U$, and let $\pi(F) = \{x_1, \dots, x_p\} \subset [1, 12]$ be their distinct geometric energies ($p \le q$). Fix $\rho > 0$ smaller than one quarter of the minimum separation among $\pi(F) \cup \{1, 8, 9, 12\}$, and fix $\eta \in (0, 1/4)$.

Call a point $x \in [1, 12]$ *good* if $x \notin X_+ \cup X_-$ and $|F''(x)| \le \epsilon_N^{1/12}$; by (2.5) the discarded set has measure $O(L_N \epsilon_N^{1/12}) = o(L_N)$. For each $x_i \in \pi(F)$, choose good anchors $\ell_i \in (x_i - \rho, x_i - \rho/2)$ and $r_i \in (x_i + \rho/2, x_i + \rho)$ (taking $\ell_i = 1$ if $x_i = 1$, and $r_i = 12$ if $x_i = 12$) such that $|S(\ell_i)| + |S(r_i)| = O(L_N / \rho) = o(1)$ and $U_N(\ell_i) \to U(\ell_i)$, $U_N(r_i) \to U(r_i)$; such anchors exist by $\|S\|_1 \lesssim L_N$ and pointwise convergence of $U_N$. Put $B_i = [\ell_i, r_i]$ (disjoint for $i = 1, \dots, p$). If $x_i \in \{8, 9\}$, split $B_i$ into $B_i^- = [\ell_i, x_i]$ and $B_i^+ = [x_i, r_i]$.

On each $B_i$, let $s_{i,+}$ and $s_{i,-}$ be the good essential suprema of $S_+$ and $S_-$ on $B_i$. Since $A((x, 12]) = -P(x) S(x) + o(1)$ uniformly at good points (Section 9 of the proposer's note, which uses only (2.5) and $L_N \to 0$) and $S$ starts and ends at $o(1)$ at the anchors $\ell_i, r_i$, the total variations of $B$ and $A$ on $B_i$ are at least $2(s_{i,+} + s_{i,-}) - o(1)$ and $2 P(x_i)(s_{i,+} + s_{i,-}) - O(\rho) - o(1)$, respectively. Summing over the disjoint intervals $B_1, \dots, B_p$ and applying (2.1) yields
$$
\sum_{i=1}^p D(x_i)\bigl(s_{i,+} + s_{i,-}\bigr) \le 1 + O(\rho) + o(1).
\tag{4.4}
$$

Inside each piece $B_z$ (where $B_z = B_i$ for $z \notin \{8_\pm, 9_\pm\}$ and $B_{8_-} = [\ell_i, 8]$, $B_{8_+} = [8, r_i]$, etc.), apply the block decomposition of Section 11 of the proposer's note: split $B_z$ into $O(1 + \eta^{-2})$ open blocks on each of which $S$ has oscillation at most $\eta^2$. On every kept block where $|S| \ge \eta$ at a good point, $S$ has constant sign $\sigma \in \{+1, -1\}$ and $\sigma T(x) \ge (1 + \pi(z) - \rho)(s - \eta^2) - O(L_N) > 0$ for large $N$, where $s \le s_{i,\sigma}$ is the good essential supremum of $|S|$ on the block. Applying the one-sided 4-point cubic bound (eq. (8) of the proposer's note) on each kept block and summing over kept blocks of sign $\sigma$ inside $B_z$ (which contain $n_\sigma(B_z)$ interior points of $X_\sigma$) gives
$$
\int_{B_z} (U_N')_{-\sigma}(x)\, dx \le C \frac{n_\sigma(B_z)}{N} g(\pi(z)) \bigl(D(\pi(z)) s_{i,\sigma}\bigr)^{2/3} \bigl(1 + O(\rho + \eta) + o(1)\bigr) + O(\eta^{2/3}) + o(1),
\tag{4.5}
$$
where the contribution of non-kept good points ($|S| < \eta$, hence $|T| < 14\eta$) is bounded by $O(\eta^{2/3})$ directly from (2.5), and the contribution of bad points and the $O(1 + \eta^{-2})$ additive constants from eq. (8) is $o(1)$ as $N \to \infty$ at fixed $\eta$. Note that as $N \to \infty$, $\int_{B_z} (U_N')_- \ge (\Delta U_-(z) - O(\rho))$ and $\int_{B_z} (U_N')_+ \ge (\Delta U_+(z) - O(\rho))$ (since $U$ has total variation $\le \operatorname{TV}(U)$ and $|dU|(B_z \setminus \{z\}) \to 0$ as $\rho \downarrow 0$).

### 4.2. The Cluster-and-Gap Transport Bound on $\Omega = [1, 12] \setminus \bigcup_{i=1}^p B_i$

Let $\Omega = [1, 12] \setminus \bigcup_{i=1}^p B_i$, and let $n_+^{\mathrm{tr}} = |X_+ \cap \Omega|$, $n_-^{\mathrm{tr}} = |X_- \cap \Omega|$. Then
$$
\sum_{z \in F} \frac{n_+(B_z)}{N} + \frac{n_+^{\mathrm{tr}}}{N} \le 1, \qquad \sum_{z \in F} \frac{n_-(B_z)}{N} + \frac{n_-^{\mathrm{tr}}}{N} \le 1.
\tag{4.6}
$$
Fix parameters $\theta_0 > 0$ and $\theta \in (0, 1/8)$. Since $U$ is a pure jump function, shrinking $\rho > 0$ if needed, we can find finitely many disjoint closed subintervals $I_1, \dots, I_M \subset \Omega$ of length at most $\rho$ such that on each $I_m = [a_m, b_m]$, $U$ has constant sign and satisfies $|U(x) - u_m| \le \theta |u_m|$ with $|u_m| \ge \theta_0$, and such that
$$
\sum_{m=1}^M (b_m - a_m) \frac{(3 |u_m|)^{1/4}}{c^{1/6}\sqrt{1 + a_m}} \ge (1 - O(\theta + \rho)) \int_{\{|U| \ge \theta_0\}} \frac{(3 |U(x)|)^{1/4}}{c^{1/6}\sqrt{1 + x}}\, dx - O(\rho).
$$

Now fix one subinterval $I_m = [a_m, b_m]$; by negating $F$ (swapping $X_+$ and $X_-$, leaving $\mathcal{K}$ unchanged by symmetry), assume $u_m > 0$. Fix in order: a large integer $K_{\max} \ge 4$, a small $\eta_3 \in (0, 1/100)$ with $\eta_3 (K_{\max} + 2)^3 \ll \theta$, and a small $\eta_2 > 0$ with $\eta_2^{2/3} \ll \eta_3 \theta_0$. Put $\delta_N := N^{-5/4}$.

1. *Excursion removal:* Apply Lemma 2.1 at threshold $\eta_2$ on $I_m$, obtaining at most $M(\eta_2)$ intervals of total length $O(L_N/\eta_2)$ outside which $|T(x)| < \eta_2$. Enlarge each interval by $2\delta_N$ on both sides and delete them from $I_m$, leaving $r' \le M(\eta_2) + 1$ open components $I_{m,1}, \dots, I_{m, r'}$ with deleted length $O(L_N/\eta_2 + M(\eta_2)\delta_N) \to 0$.
2. *$\delta_N$-cluster decomposition:* On each component $I_{m, s}$, partition $(X_+ \cup X_-) \cap I_{m, s}$ into connected components $C_1, \dots, C_R$ of the $\delta_N$-neighborhood $((X_+ \cup X_-) \cap I_{m, s}) + [-\delta_N, \delta_N]$. Each $C_r$ is:
   - **Mixed**, containing at least one point of $X_+$ and at least one point of $X_-$;
   - **Type $+$**, containing only points of $X_+$, at distance $> 2\delta_N$ from every point of $X_-$; or
   - **Type $-$**, containing only points of $X_-$, at distance $> 2\delta_N$ from every point of $X_+$.
   The total length of all clusters combined is at most $4 N \delta_N = 4 N^{-1/4} \to 0$.
3. *Vitali 4-point bound on pure-sign clusters:* Cover the set $X_+^{\mathrm{pure}}$ of all Type $+$ knots in $I_{m, s}$ greedily by intervals $Q_\ell = [t_\ell - 2\delta_N, t_\ell + 2\delta_N]$ ($t_\ell \in X_+^{\mathrm{pure}}$, $t_{\ell+1} > t_\ell + \delta_N$), so their middle halves $[t_\ell - \delta_N, t_\ell + \delta_N]$ cover $X_+^{\mathrm{pure}}$, there are at most $N$ intervals $Q_\ell$, each $Q_\ell$ contains no point of $X_-$ and lies inside $I_m \setminus E_{\mathrm{exc}}^{\mathrm{core}}$ (where $|T| < \eta_2$), and the overlap multiplicity of $\{Q_\ell\}$ is at most $4$. On each $Q_\ell$, since $\tilde A_0 = \tilde B_0 = 0$, we have $-F''' = -12 T\, dx + 2 A_0 + 2 P B_0 \ge -12 T\, dx + 2 P B_0$ as a measure. Applying the 4-point functional $\mathcal{D}$ of Section 10 of the proposer's note to $-F$ on $Q_\ell$ (length $4\delta_N$), its Peano kernel satisfies $0 \le K_\ell(t) \le C_1 \delta_N^2$ on $Q_\ell$ and $K_\ell(t) \ge c_1 \delta_N^2$ on $[t_\ell - \delta_N, t_\ell + \delta_N]$ for positive absolute constants $c_1, C_1$. Hence
   $$
   2 P(1) c_1 \delta_N^2 B_0([t_\ell - \delta_N, t_\ell + \delta_N]) \le \left(2 + \frac{2}{\sqrt{3}}\right) \epsilon_N + 12 C_1 \delta_N^2 \int_{Q_\ell} |T(x)|\, dx.
   $$
   Dividing by $2 P(1) c_1 \delta_N^2$ and summing over $\ell$ (with overlap $\le 4$) yields
   $$
   B_0(X_+^{\mathrm{pure}}) \le C_2 N \frac{\epsilon_N}{\delta_N^2} + 4 C_3 \int_{I_m \cap \{|T| < \eta_2\}} |T(x)|\, dx \le C_2 c N^{-1} + C_4 \eta_2^{2/3} L_N.
   $$
   By symmetry, $\tilde B_0(X_-^{\mathrm{pure}}) \le C_2 c N^{-1} + C_4 \eta_2^{2/3} L_N$.
4. *Good and bad gaps between Mixed clusters:* Cutting each $I_{m, s}$ at its Mixed clusters leaves open gaps $G_j = (\alpha_j, \beta_j)$ of length $h_j$ containing $k_j^+$ points of $X_+^{\mathrm{pure}}$ and $k_j^-$ points of $X_-^{\mathrm{pure}}$, with
   $$
   \sum_j |B|(G_j) \le 2 C_2 c N^{-1} + 2 C_4 \eta_2^{2/3} L_N.
   \tag{4.7}
   $$
   Set $s_{\min} = \frac{3(1 - 2\theta) u_m}{(1 + b_m)^4} L_N$, $s_{\max} = \frac{3(1 + 2\theta) u_m}{(1 + a_m)^4} L_N$, and $e_{\max} = \frac{\epsilon_N}{(1 + a_m)^2}$. Call a gap $G_j$ *good* if (a) $|B|(G_j) < \eta_3 s_{\min} h_j$ and (b) $S(x) \in [s_{\min}, s_{\max}]$ for some $x \in G_j$.
   - Gaps failing (a) have total length $\sum h_j \le \frac{\sum |B|(G_j)}{\eta_3 s_{\min}} = O(N^{-1/2}) + O\bigl(\frac{\eta_2^{2/3}}{\eta_3 \theta_0}\bigr)$.
   - On gaps failing (b), since $U_N \to U$ in $L^1(I_m)$ and $|U - u_m| \le \theta u_m$, the identity $S(x)/L_N = \frac{3 U_N(x)}{(1+x)^4} + \frac{T(x)}{(1+x) L_N}$ together with (2.9) implies their total length is $o(1)$ as $N \to \infty$.
   - On every good gap $G_j$, $S(x) \in [(1-\eta_3)s_{\min}, (1+\eta_3)s_{\max}] \subset [s_{\min}/2, 2s_{\max}]$ everywhere on $G_j$, so Lemma 3.3 gives
     $$
     h_j \le C_{\mathrm{gap}} (k_j^- + k_j^+ + 2)^{3/4} \left(\frac{e_{\max}}{s_{\min}}\right)^{1/4}.
     \tag{4.8}
     $$
     Hence good gaps with $k_j^- + k_j^+ \ge K_{\max}$ have total length at most
     $$
     \sum_{k_j^- + k_j^+ \ge K_{\max}} h_j \le \frac{2 C_{\mathrm{gap}}}{K_{\max}^{1/4}} \left(\frac{e_{\max}}{s_{\min}}\right)^{1/4} \sum_j (k_j^- + k_j^+) \le \frac{C_5}{K_{\max}^{1/4} \theta_0^{1/4}}.
     $$
   - On every good gap $G_j$ with $k_j^- + k_j^+ < K_{\max}$, set $S_j = S(\alpha_j+)$ and define the perturbation
     $$
     \tilde F(x) = 6 \int_{\alpha_j}^x (x - t)^2 \bigl(T(t) - T(\alpha_j+) - 4 S_j (t - \alpha_j)\bigr)\, dt \qquad (x \in G_j).
     $$
     Since $|T(t) - T(\alpha_j+) - 4 S_j (t - \alpha_j)| \le (13 + 4 h_j)|B|(G_j) \le 20 \eta_3 s_{\min} h_j$, we have $\|\tilde F\|_{\infty, G_j} \le 40 \eta_3 s_{\min} h_j^4 \le 40 \eta_3 C_{\mathrm{gap}}^4 (K_{\max} + 2)^3 e_{\max} \le \theta e_{\max}$ by our choice of $\eta_3$. The function $F_{\mathrm{pure}} = F - \tilde F \in C^1(\overline{G_j})$ has $\|F_{\mathrm{pure}}\|_{\infty, G_j} \le (1 + \theta) e_{\max}$, $F_{\mathrm{pure}}^{(4)} \equiv 48 S_j$ off knots, at most $k_j^-$ upward jumps of $F_{\mathrm{pure}}''$ (at $X_-^{\mathrm{pure}} \cap G_j$), and at most $k_j^+$ downward jumps of $F_{\mathrm{pure}}''$ (at $X_+^{\mathrm{pure}} \cap G_j$). By definition (1.1) and quartic scaling,
     $$
     h_j \le \left(\frac{(1 + \theta) e_{\max}}{S_j E(k_j^-, k_j^+)}\right)^{1/4} \le (1 + O(\theta + \rho)) \left(\frac{c^{2/3} (1 + a_m)^2}{3 u_m E(k_j^-, k_j^+)}\right)^{1/4} N^{-1}.
     \tag{4.9}
     $$
5. *Summation via convexity of $\mathcal{K}$:* Let $\Lambda_m$ be the total length of good gaps in $I_m$ with $k_j^- + k_j^+ < K_{\max}$. Each such gap (except at most one per component $I_{m, s}$) is preceded by a distinct Mixed cluster consuming at least $(1, 1)$ knots, so
   $$
   |X_+ \cap I_m| + M(\eta_2) + 1 \ge \sum_j (1 + k_j^+), \qquad |X_- \cap I_m| + M(\eta_2) + 1 \ge \sum_j (1 + k_j^-).
   $$
   Dividing by $N$ and using (4.9) and the convexity of $\mathcal{K}$ gives
   $$
   \left(\frac{|X_+ \cap I_m|}{N}, \frac{|X_- \cap I_m|}{N}\right) + O\left(\frac{M(\eta_2)}{N}\right) \in (1 - O(\theta + \rho)) \Lambda_m \frac{(3 |u_m|)^{1/4}}{c^{1/6}\sqrt{1 + a_m}}\, \mathcal{K}.
   $$
   Summing over $m = 1, \dots, M$ (since $w_1 \mathcal{K} + w_2 \mathcal{K} = (w_1 + w_2)\mathcal{K}$ by convexity) yields
   $$
   \left(\frac{n_+^{\mathrm{tr}}}{N}, \frac{n_-^{\mathrm{tr}}}{N}\right) + O\left(\frac{M \cdot M(\eta_2)}{N}\right) \in (1 - O(\theta + \rho)) \left[\sum_{m=1}^M \Lambda_m \frac{(3 |u_m|)^{1/4}}{c^{1/6}\sqrt{1 + a_m}}\right] \mathcal{K}.
   \tag{4.10}
   $$

Passing to the limit sequentially in the order $N \to \infty$ (extracting limits $\alpha_\pm(z)$, $\mu_\pm(x)$, $\tau_\pm$ from (4.4)–(4.6) and (4.10)), then $\eta_2 \downarrow 0$, then $\eta_3 \downarrow 0$, then $K_{\max} \to \infty$, then $\eta \downarrow 0$, then $\theta \downarrow 0$, then $\rho \downarrow 0$, then $\theta_0 \downarrow 0$, and finally exhausting the countable set $Z$ by finite subsets $F \uparrow Z$, we obtain (4.1)–(4.3) because $\mathcal{K}$ is closed and convex.

### 4.3. Exact Hölder Elimination of $(\alpha_\pm, \mu_\pm)$

Given fixed jump sizes $\Delta U_\pm(z) \ge 0$ and transport budgets $\tau_+, \tau_- \in [0, 1)$, let $\Delta U_\pm^{\mathrm{geo}}(x) := \sum_{\pi(z) = x} \Delta U_\pm(z)$ for each $x \in [1, 12]$. By (4.2), for each $x$, summing over $z \in \pi^{-1}(x)$ requires $\Delta U_-^{\mathrm{geo}}(x) \le C g(x) \alpha_+^{\mathrm{geo}}(x) \mu_+(x)^{2/3}$, i.e., $\mu_+(x) \ge \bigl(\Delta U_-^{\mathrm{geo}}(x) / (C g(x) \alpha_+^{\mathrm{geo}}(x))\bigr)^{3/2}$, and similarly for $\mu_-(x)$. Minimizing $\sum_x B_x \alpha_x^{-3/2}$ subject to $\sum_x \alpha_x \le 1 - \tau$ by Hölder's inequality (exponents $5/2$ and $5/3$) gives $\bigl(\sum_x B_x^{2/5}\bigr)^{5/2} (1 - \tau)^{-3/2}$. Hence (4.1)–(4.2) are *equivalent* to the single inequality
$$
\frac{\left(\sum_{x \in [1, 12]} \left(\frac{\Delta U_+^{\mathrm{geo}}(x)}{C\, g(x)}\right)^{3/5}\right)^{5/2}}{(1 - \tau_-)^{3/2}} + \frac{\left(\sum_{x \in [1, 12]} \left(\frac{\Delta U_-^{\mathrm{geo}}(x)}{C\, g(x)}\right)^{3/5}\right)^{5/2}}{(1 - \tau_+)^{3/2}} \le 1.
\tag{4.11}
$$
Thus $\limsup_{N \to \infty} M_N(\epsilon_N)/L_N \le \mathcal{V}(c)$, where $\mathcal{V}(c)$ is the supremum of $2\bigl[\frac{8^3}{9^3} u_8 - \frac{9^3}{10^3} u_9\bigr]$ over all pure-jump $U \in BV(\widehat{I})$ with $U(1-) = U(12+) = 0$ and $(\tau_+, \tau_-) \in [0, 1)^2$ satisfying (4.3) and (4.11).

---

## 5. Exact Algebraic Reduction $\mathcal{V}(c) = \mathcal{M}_1(c)$

Denote by $\mathcal{M}_1(c)$ the right-hand side of (1.4). Clearly $\mathcal{M}_1(c) \le \mathcal{V}(c)$ (taking $U = u_8 \mathbf{1}_{[z, 8)}$). We prove $\mathcal{V}(c) \le \mathcal{M}_1(c)$ in three elementary lemmas, noting first that $g(z) = (1+z)^2 D(z)^{-2/3}$ is strictly decreasing on $[1, 12]$ (as $D(z)/(1+z)^3$ is strictly increasing).

**Lemma 5.1 ($u_9 \le 0$, $U \equiv 0$ on $(9, 12]$, and $u_8 > 0$).**
*Every feasible $(U, \tau_+, \tau_-)$ with objective $> K$ can be replaced without decreasing the objective by a feasible configuration having $U \equiv 0$ on $(9, 12]$, $u_9 \le 0$, and $u_8 > 0$.*

*Proof.* First replace $U$ on $(9, 12]$ by $0$ and replace all jumps on $[9_+, 12]$ by a single jump of size $-u_9$ at $9_+$. This drops the transport integral on $(9, 12]$ to $0$, leaves $u_8, u_9$ unchanged, and cannot increase (4.11) because $g(9) \ge g(x)$ for all $x \ge 9$ and $(\sum a_i^{3/5})^{5/3} \ge \sum a_i$ for $a_i \ge 0$. If $u_9 > 0$, moving that downward jump of size $u_9$ from $9_+$ to $9_-$ keeps both (4.3) and (4.11) identical while decreasing $u_9$ to $0$, strictly increasing the objective. Thus $u_9 \le 0$.

Now suppose $u_8 \le 0$ and write $v = -u_9 > 0$, $w = -u_8 \ge 0$. Since $U(9-) = -v$ and $U(12+) = 0$, we have $\Delta U_+^{\mathrm{geo}}(9) \ge v$, and since $U(8-) = -w$ and $U(9-) = -v$, the total downward jump on $[8_+, 9_-]$ is at least $(v - w)_+$, all at energies $\ge 8$ where $g(x) \le g(8)$. Using $\tau_+, \tau_- \ge 0$ in (4.11) gives
$$
\left(\frac{v}{C g(9)}\right)^{3/2} + \left(\frac{(v - w)_+}{C g(8)}\right)^{3/2} \le 1.
$$
Set $\xi = v / (C g(9))$ and $\zeta = (v - w)_+ / (C g(8))$, so $\xi^{3/2} + \zeta^{3/2} \le 1$ and $0 \le \zeta \le \frac{g(9)}{g(8)} \xi$. Since the objective satisfies
$$
2\left[\frac{9^3}{10^3} v - \frac{8^3}{9^3} w\right] \le 2\left[\frac{8^3}{9^3}(v - w)_+ + \left(\frac{9^3}{10^3} - \frac{8^3}{9^3}\right) v\right] = 2 C \left[\frac{8^3}{9^3} g(8) \zeta + \left(\frac{9^3}{10^3} - \frac{8^3}{9^3}\right) g(9) \xi\right],
$$
which is strictly increasing in both $\zeta$ and $\xi$, its maximum over $\{\xi^{3/2} + \zeta^{3/2} \le 1,\; 0 \le \zeta \le \frac{g(9)}{g(8)}\xi\}$ is attained at the corner $\zeta = \frac{g(9)}{g(8)} \xi$ (where $w = 0$), yielding
$$
2 \cdot \frac{9^3}{10^3} C g(9) \left(1 + \left(\frac{g(9)}{g(8)}\right)^{3/2}\right)^{-2/3} = 0.886451\ldots\, K < K.
$$
Hence any configuration with objective $\ge K$ satisfies $u_8 > 0$. $\square$

**Lemma 5.2 (Single-Jump Collapse on $[1, 8_-]$).**
*For any feasible $(U, \tau_+, \tau_-)$ with $u_8 > 0$, $u_9 \le 0$, and $U \equiv 0$ on $(9, 12]$, there exists $z_{\mathrm{eff}} \in [1, 8]$ such that replacing $U$ on $[1, 8_-]$ by $u_8 \mathbf{1}_{[z_{\mathrm{eff}}, 8)}$ preserves the objective and transport integral while not increasing (4.11).*

*Proof.* First replace $U$ on $[1, 8_-]$ by its non-decreasing envelope $\widetilde U(x) := \min\bigl(u_8,\, \max(0, \inf_{t \in [x, 8_-]} U(t))\bigr)$. Then $0 \le \widetilde U(x) \le |U(x)|$ everywhere (reducing or preserving the transport integral on $[1, 8]$), $\widetilde U(1-) = 0$, $\widetilde U(8-) = u_8$, $\Delta \widetilde U_-(x) = 0 \le \Delta U_-(x)$ on $[1, 8_-]$, and $0 \le \Delta \widetilde U_+(x) \le \Delta U_+(x)$ at every $x \in [1, 8_-]$ (since $\widetilde U(x+) - \widetilde U(x-) \le \max(0, U(x+) - U(x-))$).

Write the upward jumps of $\widetilde U$ on $[1, 8_-]$ as $u_8 r_i$ at points $z_i \in [1, 8]$ with $r_i \ge 0$, $\sum_i r_i = 1$. Change variables to $s = \sqrt{1 + x} \in [\sqrt{2}, 3]$, so $dx/\sqrt{1 + x} = 2\, ds$, and set $s_i = \sqrt{1 + z_i}$. Define $s_{\mathrm{eff}} \in [\sqrt{2}, 3]$ so that the single jump $u_8 \mathbf{1}_{[z_{\mathrm{eff}}, 8)}$ (with $z_{\mathrm{eff}} = s_{\mathrm{eff}}^2 - 1$) has the exact same transport integral on $[1, 8]$:
$$
3 - s_{\mathrm{eff}} := \int_{\sqrt{2}}^3 \left(\frac{\widetilde U(s^2 - 1)}{u_8}\right)^{1/4} ds.
$$
Because $0 \le \widetilde U/u_8 \le 1$, we have $(\widetilde U/u_8)^{1/4} \ge \widetilde U/u_8$ everywhere, so
$$
3 - s_{\mathrm{eff}} \ge \int_{\sqrt{2}}^3 \frac{\widetilde U(s^2 - 1)}{u_8}\, ds = \sum_i r_i (3 - s_i) = 3 - \sum_i r_i s_i \quad \implies \quad s_{\mathrm{eff}} \le \sum_i r_i s_i.
$$
Now set $f(s) := D(s^2 - 1) / s^6 = g(s^2 - 1)^{-3/2}$ and $h(s) := f(s)^{2/5} = g(s^2 - 1)^{-3/5}$ on $[\sqrt{2}, 3]$. Direct polynomial expansion around $s = \frac{7}{5} + t$ ($t \ge 0$, which covers $[\sqrt{2}, 3]$ since $\sqrt{2} > 7/5$) shows that the numerators of both $f'(s)$ (degree $14$, minimum coefficient $44$) and $5 f(s) f''(s) - 3 f'(s)^2$ (degree $28$, minimum coefficient $5324$) have **strictly positive** coefficients in $t$ (verified symbolically in `verify_all.py`). Hence $h$ is strictly increasing and strictly convex on $[\sqrt{2}, 3]$. By monotonicity, Jensen's inequality, and $r_i \le r_i^{3/5}$ on $[0, 1]$,
$$
\left(\frac{u_8}{C g(z_{\mathrm{eff}})}\right)^{3/5} = \left(\frac{u_8}{C}\right)^{3/5} h(s_{\mathrm{eff}}) \le \left(\frac{u_8}{C}\right)^{3/5} h\Bigl(\sum_i r_i s_i\Bigr) \le \left(\frac{u_8}{C}\right)^{3/5} \sum_i r_i h(s_i) \le \sum_i \left(\frac{u_8 r_i}{C g(z_i)}\right)^{3/5}.
$$
Thus replacing $\widetilde U$ by $u_8 \mathbf{1}_{[z_{\mathrm{eff}}, 8)}$ preserves the transport integral and strictly reduces (or preserves) the upward jump term in (4.11). $\square$

**Lemma 5.3 (Elimination of $u_9 < 0$).**
*In $\mathcal{V}(c)$, every configuration with $u_8 > 0$, $u_9 = -v < 0$ ($v > 0$), $U = u_8 \mathbf{1}_{[z, 8)}$ on $[1, 8_-]$, and $U \equiv 0$ on $(9, 12]$ is strictly dominated by a configuration with $u_9 = 0$ (and hence by $\mathcal{M}_1(c)$).*

*Proof.* Set $\gamma_0 := \frac{9^3/10^3}{8^3/9^3} = \frac{729^2}{512000} \approx 1.0379707$, $N_- := (1 - \tau_-)^{-3/2} \ge 1$, and $M_+ := (1 - \tau_+)^{-3/2} \ge 1$. For the given configuration, the upward jump cost is $A_{\mathrm{up}} = \bigl(A_1 + (v/(C g_9))^{3/5}\bigr)^{5/2}$ where $A_1 = (u_8 / (C g(z)))^{3/5} \ge (u_8 / (C g_1))^{3/5}$, and since all downward jumps on $[8_+, 9_-]$ sum to at least $u_8 + v$ at energies $\ge 8$ (where $g \le g_8$), the downward jump cost satisfies $A_{\mathrm{dn}} \ge ((u_8 + v)/(C g_8))^{3/2}$. Thus the left-hand side of (4.11) is at least $Y_{\mathrm{old}} = N_- A_{\mathrm{up}} + M_+ A_{\mathrm{dn}}$.

Consider the alternative configuration $\widetilde U$ with $u_9 = 0$ obtained by moving the upward jump at $9_+$ to $8_-$ with rescaled size $\gamma_0 v$ and dropping by $u_8 + \gamma_0 v$ at $8_+$. Then $\widetilde U$ has the **exact same** objective $2\frac{8^3}{9^3}(u_8 + \gamma_0 v) = 2\bigl[\frac{8^3}{9^3} u_8 + \frac{9^3}{10^3} v\bigr]$, a **smaller or equal** transport integral (it agrees with $U$ on $[1, 8)$ and vanishes on $(8, 12]$), and jump costs $\widetilde A_{\mathrm{up}} = \bigl(A_1 + (\gamma_0 v / (C g_8))^{3/5}\bigr)^{5/2}$ and $\widetilde A_{\mathrm{dn}} = ((u_8 + \gamma_0 v)/(C g_8))^{3/2}$. Fix $\lambda_0 = \frac{6}{5}$ and consider three exhaustive cases:

- *Case 1 ($M_+ \le \lambda_0 N_-$):* Keep $(\tau_+, \tau_-)$ unchanged. Writing $t = v / u_8 > 0$, $a = (\gamma_0 / g_8)^{3/5} < b = g_9^{-3/5}$, and $A_{1,0} = g_1^{-3/5}$, the monotonicity of $(x + b u)^{5/2} - (x + a u)^{5/2}$ in $x \ge 0$ gives
  $$
  \left(\frac{C}{u_8}\right)^{3/2} (A_{\mathrm{up}} - \widetilde A_{\mathrm{up}}) \ge \bigl(A_{1,0} + b t^{3/5}\bigr)^{5/2} - \bigl(A_{1,0} + a t^{3/5}\bigr)^{5/2}
  $$
  $$
  = (b^{5/2} - a^{5/2}) t^{3/2} + \frac{15}{4} \int_0^{A_{1,0}} \int_{a t^{3/5}}^{b t^{3/5}} (x + y)^{1/2}\, dy\, dx
  \ge (b^{5/2} - a^{5/2}) t^{3/2} + \frac{5}{2} A_{1,0}(b^{3/2} - a^{3/2}) t^{9/10},
  $$
  using $(x + y)^{1/2} \ge y^{1/2}$. Meanwhile, using $(1 + y)^{1/2} \le 1 + y^{1/2}$,
  $$
  \left(\frac{C}{u_8}\right)^{3/2} (\widetilde A_{\mathrm{dn}} - A_{\mathrm{dn}}) = g_8^{-3/2} \cdot \frac{3}{2} \int_t^{\gamma_0 t} (1 + y)^{1/2}\, dy \le g_8^{-3/2} \left[\frac{3}{2}(\gamma_0 - 1) t + (\gamma_0^{3/2} - 1) t^{3/2}\right].
  $$
  Setting $P' = (b^{5/2} - a^{5/2}) - \lambda_0 g_8^{-3/2}(\gamma_0^{3/2} - 1) \approx 136.0110 > 0$, $Q' = \frac{5}{2} A_{1,0}(b^{3/2} - a^{3/2}) \approx 12.7936$, and $R' = \frac{3}{2} \lambda_0 g_8^{-3/2}(\gamma_0 - 1) \approx 22.8053$, the weighted AM-GM inequality with weights $(1/6, 5/6)$ yields
  $$
  P' t^{1/2} + Q' t^{-1/10} \ge (6 P')^{1/6}\left(\frac{6}{5} Q'\right)^{5/6} \approx 29.7692 > 22.8053 = R' \qquad (\forall\, t > 0).
  $$
  Hence $A_{\mathrm{up}} - \widetilde A_{\mathrm{up}} > \lambda_0 (\widetilde A_{\mathrm{dn}} - A_{\mathrm{dn}})$, so $N_- \widetilde A_{\mathrm{up}} + M_+ \widetilde A_{\mathrm{dn}} < Y_{\mathrm{old}} \le 1$.
- *Case 2 ($M_+ > \lambda_0 N_-$ and $A_{\mathrm{up}} \le A_{\mathrm{dn}}$):* Since $\mathcal{K}$ is symmetric, swapping $(\tau_+, \tau_-) \mapsto (\tau_-, \tau_+)$ remains feasible for $U$ and replaces $N_- A_{\mathrm{up}} + M_+ A_{\mathrm{dn}}$ by $M_+ A_{\mathrm{up}} + N_- A_{\mathrm{dn}} \le Y_{\mathrm{old}}$; the swapped pair satisfies $M_+' = N_- < M_+ = N_-'$, reducing immediately to Case 1.
- *Case 3 ($M_+ > \lambda_0 N_-$ and $A_{\mathrm{up}} > A_{\mathrm{dn}}$):* Since $N_- \ge 1$ and $M_+ > \lambda_0 = \frac{6}{5}$, we have $Y_{\mathrm{old}} > (1 + \lambda_0) A_{\mathrm{dn}} = 2.2\, A_{\mathrm{dn}}$. Compare with the pure edge configuration at $8$ ($\tau_+ = \tau_- = 0$, upward jump $u_8 + \gamma_0 v$ at $8_-$ and downward jump at $8_+$, exact same objective): its yield cost is
  $$
  2 \left(\frac{u_8 + \gamma_0 v}{C g_8}\right)^{3/2} \le 2 \gamma_0^{3/2} A_{\mathrm{dn}} \approx 2.1150\, A_{\mathrm{dn}} < 2.2\, A_{\mathrm{dn}} < Y_{\mathrm{old}} \le 1.
  $$

In all cases we obtain a strictly feasible configuration with $u_9 = 0$ and the same objective (and then Lemma 5.2 collapses the upward jumps on $[1, 8_-]$ to a single jump at one $z \in [1, 8]$). $\square$

Together, Lemmas 5.1–5.3 prove $\limsup_{N \to \infty} M_N(\epsilon_N)/L_N \le \mathcal{V}(c) = \mathcal{M}_1(c)$.

---

## 6. Matching Constructive Lower Bound

We now prove that for every $c > 0$ and every admissible triple $(z_0, \tau_+, \tau_-) \in [1, 8] \times [0, 1)^2$ in (1.4),
$$
\liminf_{N \to \infty} \frac{M_N(c N^{-9/2})}{c^{1/3} N^{-1/2}} \ge 2\left(\frac{8}{9}\right)^3 \min\left\{\left(\frac{A(z_0)}{(1 - \tau_-)^{3/2}} + \frac{A(8)}{(1 - \tau_+)^{3/2}}\right)^{-2/3},\; \left(\frac{c^{1/6} G_{\mathcal{K}}(\tau_+, \tau_-)}{2 \cdot 3^{1/4}(3 - \sqrt{1 + z_0})}\right)^4\right\}.
$$
For $z_0 = 8$ ($\tau_+ = \tau_- = 0$), the value is $K$, already achieved by Section 16 of the proposer's note. Assume therefore $z_0 \in [1, 8)$ and $\tau_+, \tau_- \in (0, 1)$. Fix any small $\kappa \in (0, 1/10)$ and let $u_*$ be $(1 - \kappa)$ times the minimum in the display above. By continuity in $z_0$ and $\tau_\pm$, we may assume $z_0 > 1$ (shifting $z_0 = 1$ to $1 + \kappa$ loses $O(\kappa)$) and that $(\tau_+, \tau_-)$ lies in the strict interior of $\Lambda \mathcal{K}$ where $\Lambda = 2 \cdot 3^{1/4} c^{-1/6} (3 - \sqrt{1 + z_0}) u_*^{1/4} (1 + \kappa)$.

### 6.1. Convex Decomposition into Non-Degenerate Monospline Cells

By Lemma 3.1 and Carathéodory's Theorem in $\mathbb{R}^2$, there exist at most three non-degenerate pairs $(k_{-, r}, k_{+, r})$ ($r = 1, \dots, R$, $R \le 3$) and weights $\lambda_r > 0$ ($\sum_{r=1}^R \lambda_r = 1$) such that
$$
\sum_{r=1}^R \lambda_r (1 + k_{+, r}) E_r^{1/4} \le \frac{\tau_+}{\Lambda}, \qquad \sum_{r=1}^R \lambda_r (1 + k_{-, r}) E_r^{1/4} \le \frac{\tau_-}{\Lambda},
$$
where $E_r = E(k_{-, r}, k_{+, r})$. Let $F_r \in C^1([0, 1])$ be the non-degenerate minimizer for $(k_{-, r}, k_{+, r})$; by Lemma 3.2, $F_r(0) = F_r(1) = +E_r$, $F_r'(0+) \le 0 \le F_r'(1-)$, and $|\int_0^1 F_r(u)\, du| \le \frac{1}{2} E_r$.

### 6.2. Plateaus, Adaptive Monospline Cells, and $(1, 1)$ Dipoles

Choose the plateau heights $s_+ = \mu_+ / D(8)$ and $s_- = \mu_- / D(z_0)$ with
$$
\mu_+ = \frac{u_*^{3/2} A(8)}{(1 - \tau_+)^{3/2}}, \qquad \mu_- = \frac{u_*^{3/2} A(z_0)}{(1 - \tau_-)^{3/2}}, \qquad \mu_+ + \mu_- \le (1 - \kappa)^{3/2} < 1,
$$
and plateau lengths $\ell_+ = J_8 / s_+$ (where $J_8 = L_N u_* / 9^3$) and $\ell_- = J_{\mathrm{left}} / s_-$, both of order $O(L_N) = O(N^{-1/2}) \to 0$. Partition the middle transport interval $[z_0, 8]$ into $R$ consecutive subintervals $I^{(1)}, \dots, I^{(R)}$ in proportion to $\lambda_r$ with respect to the measure $dx / \sqrt{1 + x}$.

On each $I^{(r)}$, march backwards from right to left constructing adaptive cells $[a_j, b_j]$ of lengths $L_j$ satisfying $W(a_j) S_j L_j^4 E_r = (1 - \kappa) \epsilon_N$, separated by tiny dipole gaps $[a_j - \delta_j, a_j]$ of width
$$
\delta_j := \min\left(\frac{L_j}{200 N^{1/2}},\; \frac{|\Delta F_j'|}{4 P(a_j) b_j}\right),
$$
where $S_j$ is chosen uniquely so that $T(a_j + \theta_r L_j) = 0$ exactly (with $\theta_r = -c_{3,r}/8$ the zero of $F_r'''$), $b_j = S_j - S_{j+1} \approx \frac{4 S_j L_j}{1 + a_j} > 0$, and $\Delta F_j' = F_{\mathrm{cell}, j}'(a_j+) - F_{\mathrm{cell}, j-1}'(b_{j-1}-) \le 0$ is the required downward slope change between adjacent cells. (If $\Delta F_j' = 0$, put $\delta_j = N^{-9/4}$ and insert a downward/upward $H$-jump of size $2 P(a_j) b_j$, changing $F'$ by $O(N^{-15/4})$.)

- *Inside each cell $[a_j, b_j]$:* Set $F(a_j + u) = S_j L_j^4 F_r(u/L_j) + \alpha_j + \beta_j u$, where the linear tilt $\alpha_j + \beta_j u$ (magnitude $O(L_j \epsilon_N / W) = O(\epsilon_N / N)$) tracks the slowly varying envelope $(1 - \kappa)\epsilon_N / W(x)$ at the cell endpoints without altering $F'''$ or $F^{(4)}$. Thus $\|W F\|_{\infty, [a_j, b_j]} \le (1 - \kappa + O(N^{-1}))\epsilon_N$, and the interior knots of $F_r$ contribute exactly $k_{+, r}$ pure System 1 knots ($B = 0, A = H > 0$) and $k_{-, r}$ pure System 2 knots ($B = 0, A = H < 0$).
- *Inside each dipole $[a_j - \delta_j, a_j]$:* Keep $S \equiv S_j$ on $[a_j - \delta_j, b_j]$ (placing the positive $B$-jump $B(\{a_j - \delta_j\}) = b_j > 0$ at the left end $a_j - \delta_j$ and $B(\{a_j\}) = 0$ at the right end $a_j$). Choose the quadratic coefficient $c_{2, j}$ on $[a_j - \delta_j, a_j]$ by the unique linear equation $F'(a_j-) = \frac{E(b_j) - F(a_j)}{L_j} + S_j L_j^3 F_r'(0+)$ (where $E(b_j) = (1-\kappa)\epsilon_N / W(b_j)$), which simultaneously enforces exact $C^1$ matching at $a_j$ and resets $F(b_j) = E(b_j)$ identically at every cell with zero cumulative vertical drift across the $O(N)$ dipoles. Then:
  1. $H(\{a_j - \delta_j\}) = \frac{|\Delta F_j'|}{2\delta_j} + O(S_j L_j^2) \ge 2 P(a_j) b_j > P(a_j) b_j$, so $A(\{a_j - \delta_j\}) = H - P b_j > 0$ and $B(\{a_j - \delta_j\}) = b_j > 0$: **pure System 1 knot** (1 endpoint in $X_+$, 0 in $X_-$).
  2. $H(\{a_j\}) = -\frac{|\Delta F_j'|}{2\delta_j} + O(S_j L_j^2) < 0$ and $B(\{a_j\}) = 0$, so $A(\{a_j\}) < 0$: **pure System 2 knot** (0 endpoints in $X_+$, 1 in $X_-$).
  3. On $[a_j - \delta_j, a_j]$, the overshoot of $F$ above $F(a_j - \delta_j)$ is at most $\frac{1}{4}|\Delta F_j'| \delta_j = O(N^{-1/2} \epsilon_N / W) = o(\epsilon_N / W)$, and $|F(a_j) - F(a_j - \delta_j)| = O(L_j |\Delta F_j'| \delta_j) = o(\epsilon_N / W)$.
  4. The total yield contributed by ALL dipoles is bounded by
     $$
     \sum_j H(\{a_j - \delta_j\})\, d_A(a_j) \lesssim \sum_j \Bigl(P(a_j) b_j + \frac{N^{1/2} |\Delta F_j'|}{L_j}\Bigr) \lesssim L_N + N \cdot N^{1/2} \cdot N^{-5/2} = O(N^{-1/2}) \longrightarrow 0.
     $$
- *Total middle knot count:* Integrating $\frac{1}{L_j} = \bigl(\frac{3 u_*}{c^{2/3} (1 - \kappa) (1+x)^2 E_r}\bigr)^{1/4} N (1 + o(1))$ over $I^{(r)}$ and summing over $r = 1, \dots, R$ uses at most $(\tau_+ - c_\kappa) N$ System 1 knots and $(\tau_- - c_\kappa) N$ System 2 knots for large $N$.
- *Capped plateaus and exterior junctions:* On $[8, 8 + \ell_+]$ (height $+s_+$) and $[z_0 - \ell_-, z_0]$ (height $-s_-$), apply the optimal cubic ripples and end caps of Sections 14–15 of the proposer's note using $\lfloor (1 - \tau_+ - \frac{c_\kappa}{2}) N \rfloor$ System 1 knots on $[8, 8 + \ell_+]$ and $\lfloor (1 - \tau_- - \frac{c_\kappa}{2}) N \rfloor$ System 2 knots on $[z_0 - \ell_-, z_0]$. Join the first and last cells of the middle interval to $F = F' = 0$ at $z_0$ and $8$ using two-piece caps of width $O(L_j)$ ($O(1)$ knots, yield $O(N^{-5/2})$, error $\le (1 - \kappa/2)\epsilon_N$ by scaling down the first and last cell amplitudes to $\frac{1}{3}\epsilon_N$).

### 6.3. Exact Yield-Mismatch Cancellation and Unit-Yield Top-Up

Before top-up, each system has yield $\mu_+ + \mu_- + O(N^{-1/2}) \le (1 - \kappa)^{3/2} + o(1) < 1$ and uses at most $N - 20$ distinct endpoints. The remaining signed yield mismatch is
$$
\Delta \mathcal{Y} := \int_0^{12} W(x) F(x)\, dx = \int_{z_0}^8 W(x) F(x)\, dx + O(L_N \epsilon_N).
$$
By Lemma 3.2(3), on every cell $[a_j, b_j]$ we have $\left|\int_{a_j}^{b_j} W(x) F(x)\, dx\right| \le \frac{1}{2}(1 - \kappa + o(1))\epsilon_N (b_j - a_j)$, and summing over $[z_0, 8] \subset [1, 8]$ (length $\le 7$) gives
$$
|\Delta \mathcal{Y}| \le \frac{7}{2}(1 - \kappa + o(1)) \epsilon_N < 3.5\, \epsilon_N.
$$
On the disjoint interval $[8 + \ell_+, 12]$ (whose length is $4 - o(1)$ and where $F \equiv 0$), take a uniform partition $8 + \ell_+ = w_0 < w_1 < \dots < w_{20} = 12$ and form the positive quadratic B-spline sum $F_{\mathrm{pad}}(x) = \sum_{m=0}^{17} \beta_m \sum_{r=0}^3 (-1)^r \binom{3}{r} (w_{m+r} - x)_+^2$ (pure allowed atoms $A_{\mathrm{pad}}$ on $[8 + \ell_+, 12]$, $B_{\mathrm{pad}} \equiv 0$, $O(1)$ knots) with $\beta_m > 0$ chosen so that $0 \le W(x) F_{\mathrm{pad}}(x) \le (1 - \kappa)\epsilon_N$ on $[8 + \ell_+, 12]$ and $\int_{8 + \ell_+}^{12} W(x) F_{\mathrm{pad}}(x)\, dx \ge 3.8(1 - \kappa)\epsilon_N$. Since $F_{\mathrm{pad}} \equiv 0$ on $[0, 8 + \ell_+]$ (as each 3rd difference annihilates $\{1, w, w^2\}$), scaling $F_{\mathrm{pad}}$ by $-\Delta \mathcal{Y} / \int W F_{\mathrm{pad}}$ cancels the yield mismatch $\Delta \mathcal{Y}$ **identically to zero** while preserving $\|W(F + F_{\mathrm{pad}})\|_{\infty, [0, 12]} \le (1 - \kappa/2)\epsilon_N$, using at most $11$ extra endpoints per system, and altering $Y - \tilde Y$ by at most $O(\epsilon_N) = o(L_N)$.

Finally, since both systems now have identical yield $y_{\mathrm{pre}} < 1$, adding the exact same allowed atom $(1 - y_{\mathrm{pre}})/d_A(12)$ at $z = 12$ to **both** systems brings both to exact unit yield $1$ with **zero** change to $E - \tilde E$ and **zero** change to $Y - \tilde Y$. By (2.7), $\frac{|Y - \tilde Y|}{L_N} \to 2\left(\frac{8}{9}\right)^3 u_*$, and letting $\kappa \downarrow 0$ completes the proof of Theorem 1.

---

## 7. Proof of Corollary 2

1. *Monotonicity, continuity, and $c \downarrow 0$ limit:* The objective inside the maximum of (1.4) is continuous in $(c, z, \tau_+, \tau_-)$ and non-decreasing in $c$, with $z = 8, \tau_+ = \tau_- = 0$ giving $K$. By compactness of $[1, 8] \times [0, 1]^2$ (the first term vanishes as $\tau_+ \to 1$ or $\tau_- \to 1$), $\Phi(c)$ is continuous and non-decreasing. For any $z < 8$, as $c \downarrow 0$ the second term vanishes unless $\tau_+ + \tau_- \ge c_{\text{const}} c^{-1/6}(3 - \sqrt{1+z}) \to \infty$ (impossible), forcing $z \to 8$ and $\tau_\pm \to 0$, so $\Phi(c) \to K$.
2. *Phase transition at $c_{\mathrm{loc}}$:* Expand (1.4) at $z = 8 - \delta$ ($\delta \downarrow 0$) with symmetric transport $\tau_+ = \tau_- = \tau$ using the Chebyshev vertex $(0, 0) \in \mathcal{K}$ ($G_{\mathcal{K}}(\tau, \tau) \ge 2^{3/2} \tau$). We have $A(8 - \delta) = A(8)(1 - \frac{3}{2}\gamma \delta + O(\delta^2))$ with $\gamma = -g'(8)/g(8) = \frac{2}{3}\frac{D'(8)}{D(8)} - \frac{2}{9} = \frac{11279}{37413}$, and $3 - \sqrt{9 - \delta} = \frac{\delta}{6} + O(\delta^2)$. Matching the two terms inside the minimum at $\lambda_0 = (2 A(8))^{-2/3}$ requires
   $$
   \tau = \frac{3^{-3/4} c^{-1/6} \lambda_0^{1/4}}{2^{3/2}}\, \delta + O(\delta^2),
   $$
   and substituting into the first term gives
   $$
   \lambda_0 \left(1 + \left[\frac{\gamma}{2} - \frac{3^{-3/4} c^{-1/6} \lambda_0^{1/4}}{2^{3/2}}\right] \delta + O(\delta^2)\right).
   $$
   The linear coefficient of $\delta$ is strictly positive whenever
   $$
   c^{1/6} > \frac{3^{-3/4} \lambda_0^{1/4}}{\sqrt{2}\, \gamma} \iff c > c_{\mathrm{loc}} = \frac{9 \cdot 3^{1/4}}{8\sqrt{2}\, \gamma^6 D(8)} \approx 0.005733073763376.
   $$
   Hence $\Phi(c) > K$ strictly for all $c > c_{\mathrm{loc}}$. Conversely, on $[0, 1]$ any piecewise quartic with $k_- + k_+$ interior knots has $k_- + k_+ + 1$ polynomial pieces, each satisfying $h_i \le 2\sqrt{2} E^{1/4}$ by Chebyshev's theorem, so $(k_- + k_+ + 2) E^{1/4} \ge \frac{1}{2\sqrt{2}}$, i.e., $p + q \ge \frac{1}{2\sqrt{2}}$ on all of $\mathcal{K}$, whence $G_{\mathcal{K}}(\tau_+, \tau_-) \le 2\sqrt{2}(\tau_+ + \tau_-)$. Together with the convexity of $s \mapsto A(s^2 - 1)$ on $[\sqrt{2}, 3]$, this immediately forces the maximum in (1.4) to occur at $z = 8$ for all $0 < c \le 2^{-6} c_{\mathrm{loc}}$ (and numerical maximization over the full curve $\mathcal{K}$ confirms $\Phi(c) = K$ up to $c_{\mathrm{loc}}$, where the optimal $z^*(c)$ peels smoothly below $8$ at a second-order transition).
3. *Large-$c$ limit:* As $c \to \infty$, taking $z = 1$ and $\tau_+ = \tau_- = c^{-1/12} \to 0$ drives the second term in (1.4) to $+\infty$, while the first term is bounded above by $(A(1) + A(8))^{-2/3}$ for all $z \in [1, 8]$ and $\tau_\pm \in [0, 1)$, yielding $\lim_{c \to \infty} \Phi(c) = 2\left(\frac{8}{9}\right)^3 (A(1) + A(8))^{-2/3} = \left(\frac{2}{1 + \frac{729}{8}\frac{D(1)}{D(8)}}\right)^{2/3} K \approx 1.5864955213\, K$. $\square$
