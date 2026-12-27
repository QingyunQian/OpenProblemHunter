# Disproof of PC-91141: Signed Convolution Dual Cancellation Violates $d^{2n} \le C_n E$ at $n = 5$ and $n = 6$

**Problem:** Physics Commons **PC-91141** (GitHub proposal issue `#10113`: *How well can three-photon correlations resolve stellar images with identical two-photon signals?*)  
**Result:** **Negative (complete disproof).** No finite constant $C_5$ exists for $n = 5$ (and likewise no finite $C_6$ exists for $n = 6$).

---

## 1. Problem Statement and Main Result

For a probability measure $\mu$ on the closed unit disk $\overline{D_1(0)} \subset \mathbb{R}^2$ supported on at most $n$ points and centered at its flux barycenter ($\int x\,d\mu(x) = 0$), define
$$
V_\mu(t) = \int e^{i t \cdot x}\,d\mu(x), \qquad
P_\mu(t) = |V_\mu(t)|^2, \qquad
T_\mu(s, t) = \Re\big[V_\mu(s)\,V_\mu(t)\,V_\mu(-s-t)\big].
$$
For two such images $\mu, \nu$, let
$$
E = \sup_{|s|,\,|t|,\,|s+t| \le 1} |T_\mu(s, t) - T_\nu(s, t)|, \qquad
d(\mu, \nu) = \min\big\{W_1(\mu, \nu),\, W_1(\mu, \nu^-)\big\},
$$
where $\nu^-$ is the reflection of $\nu$ through the origin and $W_1$ is the 1-Wasserstein distance with respect to Euclidean distance on $\mathbb{R}^2$.

**Question (PC-91141).** For each integer $n \ge 4$, does there exist a finite constant $C_n$ such that for every such pair $(\mu, \nu)$,
$$
P_\mu(t) = P_\nu(t)\ \text{for all } |t| \le 1 \quad\Longrightarrow\quad d(\mu, \nu)^{2n} \le C_n E \ ?
\tag{1}
$$
A disproof must work at one fixed $n$.

**Theorem 1 (Disproof at $n = 5$).** *The answer to PC-91141 is **No**. At $n = 5$, there exists an explicit pair $(\mu_1, \nu_1)$ of centered $5$-point probability measures supported inside $(-1, 1) \times \{0\} \subset \overline{D_1(0)}$ (defined over the cubic number field $\mathbb{Q}(\tau)$ where $40\tau^3 - 92\tau^2 - 290\tau + 27 = 0$ and $\tau \in (9/100, 91/1000)$) such that their spatial contractions $\mu_h(S) = \mu_1(h^{-1} S)$ and $\nu_h(S) = \nu_1(h^{-1} S)$ for $h \in (0, 1]$ satisfy:*
1. *Each of $\mu_h$ and $\nu_h$ is a centered probability measure on $\overline{D_1(0)}$ supported on exactly $5$ distinct points with strictly positive masses;*
2. *$P_{\mu_h}(t) = P_{\nu_h}(t)$ identically for all $t \in \mathbb{R}^2$;*
3. *$d(\mu_h, \nu_h) = h\,d(\mu_1, \nu_1)$ with $d(\mu_1, \nu_1) \ge \dfrac{27932755779953}{1920000000000000} > 0.014548$ (and exact value $d(\mu_1, \nu_1) = 0.0706166305655937\ldots$);*
4. *$E_h := \sup_{|s|,|t|,|s+t|\le 1} |T_{\mu_h}(s,t) - T_{\nu_h}(s,t)| \le K_5 h^{12}$ for all $h \in (0, 1]$, with an explicit constant $K_5 < 4.1 \times 10^{-11}$ (and in fact $E_h \asymp h^{12}$ as $h \downarrow 0$).*

*Consequently, for all $h \in (0, 1]$,*
$$
\frac{d(\mu_h, \nu_h)^{10}}{E_h} \ge \frac{d(\mu_1, \nu_1)^{10}}{K_5}\, h^{-2} \xrightarrow{h \downarrow 0} +\infty,
$$
*so no finite constant $C_5$ satisfies (1). In the notation of the proposal, $U_5(\epsilon) \gtrsim \epsilon^{1/12} \gg \epsilon^{1/10}$.*

**Theorem 2 (Extension to $n = 6$).** *The same dual-cancellation mechanism also refutes (1) at $n = 6$: over the cubic field $\mathbb{Q}(\tau)$ defined by $54\tau^3 - 195\tau^2 - 653\tau + 254 = 0$ with $\tau \in (35503/100000, 2219/6250)$, there exists an explicit centered $6$-point pair $(\mu_1, \nu_1)$ on $(-1, 1) \times \{0\}$ satisfying $P_{\mu_h} \equiv P_{\nu_h}$, $d(\mu_h, \nu_h) = h\,d(\mu_1, \nu_1)$ with $d(\mu_1, \nu_1) > 0.001025$ (exact $0.02059370\ldots$), and $E_h \le K_6 h^{14}$ ($K_6 < 1.2 \times 10^{-15}$, with $E_h \asymp h^{14}$). Hence $d(\mu_h, \nu_h)^{12} / E_h \gtrsim h^{-2} \to +\infty$, so no finite constant $C_6$ exists and $U_6(\epsilon) \gtrsim \epsilon^{1/14}$.*

The proof below is completely self-contained: it uses only elementary algebra in $\mathbb{Q}[\tau]/(P(\tau))$, elementary rational interval arithmetic, Taylor's remainder formula for $\sin$, and the direct coupling definition of $W_1$ on $\mathbb{R}^2$.

---

## 2. Structural Mechanism: Signed Convolution with Dual Cancellation

In the proposal note (`proof.md`, §§9–11), the bound $d^{2n} \lesssim_n E$ was established whenever $\mu = A * B$ and $\nu = A * B^-$ with real signed atomic factors $A, B$ of support sizes $r, m$ satisfying $r + m \le n + 1$. When both $A$ and $B$ are positive, cancellation cannot occur and $|\operatorname{supp}(A * B)| \ge r + m - 1$, forcing $r + m \le n + 1$ and $p + q \le (2m - 1) + (2r - 1) = 2(r + m - 1) \le 2n$, where $p, q$ are the first differing moment orders of $\mu - \nu$ and $\mu - \nu^-$.

To break $p + q \le 2n$, we take $r + m = n + 2$ on a unit-spaced line grid so that the raw sumset has $L = r + m - 1 = n + 1$ consecutive sites $\{0, 1, \dots, n\}$, and we choose:
- $A$ to be a **signed** $3$-point factor ($r = 3$) with $m_0(A) = 1$, $m_1(A) = m_3(A) = 0$, $m_5(A) \neq 0$ (so $q = 5$), supported entirely on the negative half-line $\{-(s+1), -s, -(s-1)\}$ with $s > 1$. This produces signs $(+, -, +)$ with no positive real root in the generating polynomial.
- $B$ to be a **positive** $m$-point factor ($m = n - 1 \ge 4$) on $\{-\tau - \frac{m-1}{2} + j : 0 \le j < m\}$ with $\tau \in (0, 1/2)$, $m_0(B) = 1$, vanishing odd moments $m_1(B) = m_3(B) = \dots = m_{2m-3}(B) = 0$, and $m_{2m-1}(B) \neq 0$ (so $p = 2m - 1 = 2n - 3$).

For $m \ge 4$, the ratio of adjacent weights near the tail of $B$ exceeds $|a_1|/a_0$, allowing **simultaneous dual cancellation** at two distinct interior indices:
$$
(A * B)_2 = 0 \qquad \text{and} \qquad (A * B^-)_1 = 0,
$$
while keeping all remaining $n$ weights of $\mu_0 = A * B$ and all remaining $n$ weights of $\nu_0 = A * B^-$ strictly positive. Because $A$ and $B$ have $q = 5$ and $p = 2n - 3$, the first nonzero moment discrepancies in the two orientations have orders whose sum is
$$
p + q = (2n - 3) + 5 = 2n + 2 > 2n.
$$
By contrast, for $n = 4$ ($r = 3, m = 3$), the positive factor $B$ has $b_1/b_0 \le 4$ whereas the signed factor $A$ has $|a_1|/a_0 = 4(s+1)/(2s-1) \ge 4$ with equality only as $s \to \infty$ (and near $s \to 1^+$ the ratio approaches $8$), preventing a positive convolution from $(3, 3)$. Starting at $m = 4$ ($n = 5$), $b_2/b_3 = 3(3 - 2\tau)/(1 + 2\tau)$ ranges over $(3, 9)$ for $\tau \in (0, 1/2)$, crossing $8$ cleanly and unlocking dual cancellation.

---

## 3. Exact Construction and Algebraic Verification for $n = 5$

### 3.1. The Cubic Parameter $\tau$ and Shift $s$

Define the cubic polynomial
$$
P_5(\tau) := 40\tau^3 - 92\tau^2 - 290\tau + 27.
$$
Its derivative on $[0, 1/2]$ satisfies
$$
P_5'(\tau) = 120\tau^2 - 184\tau - 290 \le 120 \cdot \frac{1}{4} - 0 - 290 = -260 < 0,
$$
so $P_5$ is strictly decreasing on $[0, 1/2]$. Evaluating at the rational endpoints of $I_5 := \big[\frac{9}{100}, \frac{91}{1000}\big] \subset (0, \frac{1}{2})$ gives
$$
P_5\!\left(\frac{9}{100}\right) = \frac{4599}{25000} > 0, \qquad
P_5\!\left(\frac{91}{1000}\right) = -\frac{3042729}{25000000} < 0.
$$
Therefore $P_5$ has a **unique** real root $\tau \in I_5 \subset (0, 1/2)$, numerically
$$
\tau = 0.09060189075551538157749020529480836287\ldots
$$
Set
$$
s := \frac{13 + 2\tau}{14 - 20\tau}.
$$
In the quotient field $\mathbb{Q}[\tau]/(P_5(\tau))$, one verifies directly that $(14 - 20\tau)(-\frac{5}{36}\tau^2 + \frac{2}{9}\tau + \frac{17}{16}) - (13 + 2\tau) = \frac{5}{72} P_5(\tau) = 0$, so
$$
s = -\frac{5}{36}\tau^2 + \frac{2}{9}\tau + \frac{17}{16}.
$$
Since $14 - 20\tau > 0$ on $I_5$ and $s - 1 = \frac{22\tau - 1}{14 - 20\tau}$, the bound $\tau \ge \frac{9}{100} > \frac{1}{22}$ implies $s > 1$; more precisely, interval evaluation of the quadratic on $I_5$ yields
$$
s \in [1.08134986,\ 1.08159722], \qquad s = 1.0814936559167153148559996\ldots
$$

### 3.2. The Signed Factor $A$ and Positive Factor $B$

Define the $3$-point signed measure $A$ on $\mathbb{R}$ by
$$
A := \sum_{i=0}^{2} a_i\,\delta_{x_i}, \qquad x_i := -(s + 1) + i,
$$
with weights
$$
a_0 = \frac{(s - 1)(2s - 1)}{6}, \qquad
a_1 = -\frac{4(s^2 - 1)}{6}, \qquad
a_2 = \frac{(s + 1)(2s + 1)}{6}.
$$
Direct polynomial expansion (valid for all $s \in \mathbb{R}$) gives the exact moment identities
$$
m_0(A) = 1, \qquad m_1(A) = 0, \qquad m_3(A) = 0, \qquad m_5(A) = -\frac{2}{3}\,s(s^2 - 1)(4s^2 - 1).
\tag{2}
$$
Since $s > 1$, we have $m_5(A) < 0$ (numerically $m_5(A) \approx -0.44988761$).

Define the $4$-point probability measure $B$ on $\mathbb{R}$ by
$$
B := \sum_{j=0}^{3} b_j\,\delta_{y_j}, \qquad y_j := -\tau - \frac{3}{2} + j,
$$
with weights $b_j = \tilde{b}_j / 60$ where
$$
\begin{aligned}
\tilde{b}_0 &= (1 - \tau)(3 - 2\tau)(1 - 2\tau), &
\tilde{b}_1 &= 3(1 - \tau)(3 - 2\tau)(3 + 2\tau), \\
\tilde{b}_2 &= 3(1 + \tau)(3 - 2\tau)(3 + 2\tau), &
\tilde{b}_3 &= (1 + \tau)(1 + 2\tau)(3 + 2\tau).
\end{aligned}
$$
Since $\tau \in (0, 1/2)$, every factor in $\tilde{b}_0, \tilde{b}_1, \tilde{b}_2, \tilde{b}_3$ is strictly positive, so $b_j > 0$ for $j = 0, 1, 2, 3$. Direct polynomial expansion (valid for all $\tau \in \mathbb{R}$) gives
$$
\begin{gathered}
\sum_{j=0}^3 \tilde{b}_j = 60 \implies m_0(B) = 1, \qquad
m_1(B) = m_3(B) = m_5(B) = 0, \\
m_7(B) = \frac{1}{5}\,\tau(\tau^2 - 1)(4\tau^2 - 9)(4\tau^2 - 1).
\end{gathered}
\tag{3}
$$
Since $\tau \in (0, 1/2)$, $m_7(B) < 0$ (numerically $m_7(B) \approx -0.15586312$).

### 3.3. The Convolutions $\mu_0 = A * B$ and $\nu_0 = A * B^-$: Dual Cancellation and Positivity

Form the convolutions $\mu_0 := A * B$ and $\nu_0 := A * B^-$, where $B^- = \sum_{j=0}^3 b_j\,\delta_{-y_j} = \sum_{j=0}^3 b_{3-j}\,\delta_{\tau - 3/2 + j}$. Thus
$$
\mu_0 = \sum_{k=0}^{5} w_k\,\delta_{u_k}, \quad u_k := -s - \tau - \frac{5}{2} + k, \qquad
\nu_0 = \sum_{k=0}^{5} v_k\,\delta_{r_k}, \quad r_k := -s + \tau - \frac{5}{2} + k,
$$
where $w_k = \sum_{i+j=k} a_i b_j$ and $v_k = \sum_{i+j=k} a_i b_{3-j}$.

**Exact vanishing of $v_1$ and $w_2$.** Computing $v_1 = a_0 b_2 + a_1 b_3$ directly gives
$$
360\,v_1 = -(s - 1)(\tau + 1)(2\tau + 3)\big(20s\tau - 14s + 2\tau + 13\big) = 0
$$
by the definition $s = (13 + 2\tau)/(14 - 20\tau)$. Substituting this $s$ into $w_2 = a_0 b_2 + a_1 b_1 + a_2 b_0$ yields
$$
360\,w_2 = \frac{18(2\tau - 3)(2\tau - 1)}{(10\tau - 7)^2}\,P_5(\tau) = 0
$$
because $P_5(\tau) = 0$. Hence $w_2 = 0$ and $v_1 = 0$ identically!

**Exact quadratic representations and interval positivity.** Reducing each remaining weight modulo $P_5(\tau)$ yields exact quadratic polynomials in $\tau$ with rational coefficients. For any quadratic $q(\tau) = c_2 \tau^2 + c_1 \tau + c_0$ on $I_5 = [\tau_-, \tau_+] = [9/100, 91/1000] \subset (0, 1)$, its minimum on $I_5$ is bounded below by the elementary rational sum
$$
q_{\min}(I_5) := c_0 + c_1\tau_{\mathrm{sgn}(c_1)} + c_2\tau_{\mathrm{sgn}(c_2)}^2,
$$
where $\tau_+ = 91/1000$ when the coefficient is negative and $\tau_- = 9/100$ when it is positive. Every nonzero weight passes $q_{\min}(I_5) > 0$:

| Weight | Exact expression in $\mathbb{Q}[\tau]/(P_5(\tau))$ | Certified lower bound on $I_5$ | Value at $\tau$ |
|---|---|---|---|
| $w_0$ | $-\frac{767}{45000}\tau^2 - \frac{43}{450}\tau + \frac{187}{20000}$ | $5.13299 \times 10^{-4} > 0$ | $0.0005525732$ |
| $w_1$ | $\frac{1471}{9000}\tau^2 - \frac{8}{45}\tau + \frac{69}{4000}$ | $2.39612 \times 10^{-3} > 0$ | $0.0024846640$ |
| $w_2$ | $0$ | $0$ (exact) | $0$ |
| $w_3$ | $-\frac{5009}{18000}\tau^2 - \frac{23}{90}\tau + \frac{3349}{8000}$ | $3.93065 \times 10^{-1} > 0$ | $0.3931868840$ |
| $w_4$ | $\frac{571}{4500}\tau^2 + \frac{43}{90}\tau + \frac{969}{2000}$ | $5.28527 \times 10^{-1} > 0$ | $0.5288291632$ |
| $w_5$ | $\frac{449}{90000}\tau^2 + \frac{23}{450}\tau + \frac{2811}{40000}$ | $7.49154 \times 10^{-2} > 0$ | $0.0749467156$ |
| $v_0$ | $\frac{11689}{90000}\tau^2 + \frac{103}{450}\tau - \frac{829}{40000}$ | $9.27010 \times 10^{-4} > 0$ | $0.0010788942$ |
| $v_1$ | $0$ | $0$ (exact) | $0$ |
| $v_2$ | $-\frac{437}{2000}\tau^2 - \frac{2}{5}\tau + \frac{513}{8000}$ | $2.59156 \times 10^{-2} > 0$ | $0.0260906422$ |
| $v_3$ | $\frac{187}{2250}\tau^2 + \frac{47}{90}\tau + \frac{443}{1000}$ | $4.90673 \times 10^{-1} > 0$ | $0.4909965551$ |
| $v_4$ | $-\frac{191}{9000}\tau^2 - \frac{19}{90}\tau + \frac{1851}{4000}$ | $4.43363 \times 10^{-1} > 0$ | $0.4434487273$ |
| $v_5$ | $\frac{401}{15000}\tau^2 - \frac{7}{50}\tau + \frac{1017}{20000}$ | $3.83265 \times 10^{-2} > 0$ | $0.0383851813$ |

Since $\sum_k w_k = m_0(A) m_0(B) = 1$, $\sum_k v_k = m_0(A) m_0(B^-) = 1$, and $m_1(\mu_0) = m_1(A) + m_1(B) = 0$, $m_1(\nu_0) = m_1(A) + m_1(B^-) = 0$, both $\mu_0$ and $\nu_0$ are **centered probability measures on $\mathbb{R}$ supported on exactly $5$ points**.

### 3.4. Embedding in the Unit Disk $\overline{D_1(0)} \subset \mathbb{R}^2$

On $I_5$, the extremal support positions satisfy
$$
\max\big\{|u_0|,\,|u_5|,\,|r_0|,\,|r_5|\big\} = s + \tau + \frac{5}{2} \le 1.0816 + 0.091 + 2.5 = 3.6726 < 4.
$$
Rescale by $1/4$ to obtain $A_1, B_1, \mu_1, \nu_1$ on $(-1, 1)$ (i.e., atoms at $x_i/4, y_j/4, u_k/4, r_k/4$ with the same weights), and for every $h \in (0, 1]$ embed the contracted measures on the $x$-axis of $\mathbb{R}^2$:
$$
\mu_h := \sum_{k \in \{0,1,3,4,5\}} w_k\,\delta_{(h u_k/4,\, 0)}, \qquad
\nu_h := \sum_{k \in \{0,2,3,4,5\}} v_k\,\delta_{(h r_k/4,\, 0)}.
$$
Every atom of $\mu_h$ and $\nu_h$ lies in $(-1, 1) \times \{0\} \subset \overline{D_1(0)}$, both are centered probability measures supported on $5$ points, and $\mu_h = A_h * B_h$, $\nu_h = A_h * B_h^-$ (identifying $\mathbb{R}$ with $\mathbb{R} \times \{0\}$).

---

## 4. Self-Contained Proof of the Disproof Bounds for $n = 5$

### 4.1. Exact Pair-Signal Agreement ($P_{\mu_h} \equiv P_{\nu_h}$)

For any $t = (t_1, t_2) \in \mathbb{R}^2$, writing $u = h t_1 \in \mathbb{R}$, the Fourier transforms satisfy
$$
V_{\mu_h}(t) = V_{A_1}(u)\,V_{B_1}(u), \qquad
V_{\nu_h}(t) = V_{A_1}(u)\,V_{B_1}(-u).
$$
Because $B_1$ is a real measure, $V_{B_1}(-u) = \overline{V_{B_1}(u)}$, so $|V_{B_1}(-u)| = |V_{B_1}(u)|$. Therefore
$$
P_{\mu_h}(t) = |V_{A_1}(u)|^2 |V_{B_1}(u)|^2 = |V_{A_1}(u)|^2 |V_{B_1}(-u)|^2 = P_{\nu_h}(t)
\qquad \text{for all } t \in \mathbb{R}^2.
$$

### 4.2. Certified Positive Transport Distance ($d(\mu_h, \nu_h) = h\,d(\mu_1, \nu_1) > 0$)

By scaling invariance of Euclidean distance on $\mathbb{R}^2$, $W_1(\mu_h, \nu_h) = h\,W_1(\mu_1, \nu_1)$ and $W_1(\mu_h, \nu_h^-) = h\,W_1(\mu_1, \nu_1^-)$, so $d(\mu_h, \nu_h) = h\,d(\mu_1, \nu_1) = \frac{h}{4} d(\mu_0, \nu_0)$.

To certify $d(\mu_0, \nu_0) > 0$ completely elementarily from the coupling definition of $W_1$ on $\mathbb{R}^2$: for any interval $[a, b] \subset \mathbb{R}$, the ramp function $\phi_{a,b}(z_1, z_2) := \max\{0, \min(z_1 - a, b - a)\}$ is $1$-Lipschitz on $\mathbb{R}^2$, so for any coupling $\pi$ of two probability measures $\alpha, \beta$ supported on $\mathbb{R} \times \{0\}$ with cumulative distribution functions $F_\alpha, F_\beta$,
$$
W_1(\alpha, \beta) \ge \left|\int \phi_{a,b}\,d\beta - \int \phi_{a,b}\,d\alpha\right| = \left|\int_a^b (F_\alpha(x) - F_\beta(x))\,dx\right|.
$$
On $I_5 = [9/100, 91/1000]$, interval arithmetic separates all atoms of $\mu_0$, $\nu_0$, and $\nu_0^-$:
- For $\mu_0$ vs. $\nu_0$: the interval $J_1 = (u_3, r_3)$ has width $r_3 - u_3 = 2\tau \ge \frac{9}{50}$ and contains no other atom of $\mu_0$ or $\nu_0$ (since $r_2 < -1.49 < u_3 \in [-0.6726, -0.6713] < r_3 \in [-0.4914, -0.4905] < u_4 > 0.327$). On $J_1$, $F_{\mu_0} - F_{\nu_0} = (w_0 + w_1 + w_3) - (v_0 + v_2) = -\frac{3893}{90000}\tau^2 - \frac{161}{450}\tau + \frac{16073}{40000} \ge 0.368909$, giving
  $$
  W_1(\mu_0, \nu_0) \ge \frac{9}{50} \cdot \frac{11067270689}{30000000000} = \frac{33201812067}{500000000000} > 0.066403.
  $$
- For $\mu_0$ vs. $\nu_0^-$: the interval $J_2 = (u_3, -r_4)$ has width $-r_4 - u_3 = 2s - 2 = -\frac{5}{18}\tau^2 + \frac{4}{9}\tau + \frac{1}{8} \ge 0.162700$ and contains no other atom of $\mu_0$ or $\nu_0^-$ (since $-r_5 < -1.508 < u_3 < -r_4 \in [-0.5095, -0.5086] < u_4$). On $J_2$, $F_{\mu_0} - F_{\nu_0^-} = (w_0 + w_1 + w_3) - v_5 = -\frac{571}{3600}\tau^2 - \frac{7}{18}\tau + \frac{631}{1600} \ge 0.357673$, giving
  $$
  W_1(\mu_0, \nu_0^-) \ge \frac{27932755779953}{480000000000000} > 0.058193.
  $$

Dividing by $4$ certifies
$$
d(\mu_1, \nu_1) \ge \frac{27932755779953}{1920000000000000} > 0.014548 > 0.
$$
(Summing over all intervals gives the exact values $W_1(\mu_1, \nu_1) = 0.074986227499\ldots$, $W_1(\mu_1, \nu_1^-) = 0.070616630566\ldots$, hence $d(\mu_1, \nu_1) = 0.0706166305655937\ldots$.)

### 4.3. Elementary Proof of $E_h \le K_5 h^{12}$

Fix any $h \in (0, 1]$ and any $s, t \in \mathbb{R}^2$ with $|s|, |t|, |s+t| \le 1$. Their first coordinates satisfy $|s_1| \le 1$, $|t_1| \le 1$, $|s_1 + t_1| \le 1$, so the three real numbers
$$
u_1 := h s_1, \qquad u_2 := h t_1, \qquad u_3 := -h(s_1 + t_1)
$$
all satisfy $|u_k| \le h \le 1$. Set $f_k := V_{A_1}(u_k)$ and $g_k := V_{B_1}(u_k)$ for $k = 1, 2, 3$, and put
$$
X := B_{\mu_h}(s, t) = f_1 f_2 f_3 g_1 g_2 g_3, \qquad
Y := B_{\nu_h}(s, t) = f_1 f_2 f_3 \overline{g_1}\,\overline{g_2}\,\overline{g_3}.
$$
Since $A_1, B_1$ are real measures, $\overline{f_k} = V_{A_1}(-u_k)$, $\overline{g_k} = V_{B_1}(-u_k)$, $\overline{Y} = \overline{f_1}\,\overline{f_2}\,\overline{f_3}\,g_1 g_2 g_3$, and $|Y| = |X|$. Using $|Y|^2 = |X|^2 = X \overline{X}$, we have the exact algebraic identity
$$
(X - Y)(X - \overline{Y}) = X^2 - X(Y + \overline{Y}) + |Y|^2 = X(X + \overline{X} - 2\Re Y) = 2 X (\Re X - \Re Y).
\tag{4}
$$

We bound the denominator from below and each factor of the numerator from above:

1. **Lower bound on $|X|$.** Because $\mu_1$ is a probability measure supported on $(-1, 1)$ and $|u_k| \le 1$,
   $$
   |V_{\mu_1}(u_k)| \ge \Re V_{\mu_1}(u_k) = \int_{-1}^{1} \cos(u_k x)\,d\mu_1(x) \ge \cos(1) > \frac{1}{2},
   $$
   hence $|X| = |V_{\mu_1}(u_1)\,V_{\mu_1}(u_2)\,V_{\mu_1}(u_3)| \ge \cos^3(1) > 0$.

2. **Upper bound on $|X - Y|$.** Because $m_1(B_1) = m_3(B_1) = m_5(B_1) = 0$ by (3), Taylor's theorem with Lagrange remainder ($|\sin^{(7)}(\xi)| = |\cos \xi| \le 1$) gives, for every $|u| \le h$,
   $$
   \begin{aligned}
   |V_{B_1}(u) - \overline{V_{B_1}(u)}|
   &= 2\left|\int \sin(u y)\,dB_1(y)\right| \\
   &= 2\left|\int \left(\sin(u y) - u y + \frac{(u y)^3}{3!} - \frac{(u y)^5}{5!}\right) dB_1(y)\right|
   \le \frac{2 M_7(|B_1|)}{7!}\,h^7,
   \end{aligned}
   $$
   where $M_7(|B_1|) := \int |y|^7\,d|B_1|(y)$. Since $|f_k| \le \|A_1\|_{\mathrm{TV}}$ and $|g_k| \le \|B_1\|_{\mathrm{TV}} = 1$, telescoping $g_1 g_2 g_3 - \overline{g_1}\,\overline{g_2}\,\overline{g_3} = (g_1 - \overline{g_1})g_2 g_3 + \overline{g_1}(g_2 - \overline{g_2})g_3 + \overline{g_1}\,\overline{g_2}(g_3 - \overline{g_3})$ gives
   $$
   |X - Y| \le C_1 h^7, \qquad C_1 := \frac{6 \|A_1\|_{\mathrm{TV}}^3\, M_7(|B_1|)}{7!}.
   $$

3. **Upper bound on $|X - \overline{Y}|$.** Similarly, because $m_1(A_1) = m_3(A_1) = 0$ by (2) and $|\sin^{(5)}(\xi)| = |\cos \xi| \le 1$, for every $|u| \le h$,
   $$
   |V_{A_1}(u) - \overline{V_{A_1}(u)}|
   = 2\left|\int \left(\sin(u x) - u x + \frac{(u x)^3}{3!}\right) dA_1(x)\right|
   \le \frac{2 M_5(|A_1|)}{5!}\,h^5,
   $$
   where $M_5(|A_1|) := \int |x|^5\,d|A_1|(x)$. Telescoping $f_1 f_2 f_3 - \overline{f_1}\,\overline{f_2}\,\overline{f_3}$ with $|g_k| \le 1$ and $|f_k| \le \|A_1\|_{\mathrm{TV}}$ gives
   $$
   |X - \overline{Y}| \le C_2 h^5, \qquad C_2 := \frac{6 \|A_1\|_{\mathrm{TV}}^2\, M_5(|A_1|)}{5!}.
   $$

Substituting these three bounds into (4) yields, uniformly over all $|s|, |t|, |s+t| \le 1$ and all $h \in (0, 1]$,
$$
|T_{\mu_h}(s, t) - T_{\nu_h}(s, t)| = |\Re X - \Re Y| = \frac{|X - Y|\,|X - \overline{Y}|}{2|X|} \le K_5 h^{12},
$$
where
$$
K_5 := \frac{C_1 C_2}{2\cos^3(1)} = \frac{18 \|A_1\|_{\mathrm{TV}}^5\, M_5(|A_1|)\, M_7(|B_1|)}{5!\, 7!\, \cos^3(1)} \approx 4.076270 \times 10^{-11}.
$$
Taking the supremum over $|s|, |t|, |s+t| \le 1$ gives $E_h \le K_5 h^{12}$. (Moreover, direct computation in $\mathbb{Q}[\tau]/(P_5(\tau))$ shows $L_{2k}(\mu_0) - L_{2k}(\nu_0) = 0$ for $2k \in \{2, 4, 6, 8, 10\}$ and $L_{12}(\mu_0) - L_{12}(\nu_0) = \frac{1}{2}\binom{12}{7}(2 - 2^7)(2 - 2^5)(2 m_7(B))(2 m_5(A)) \approx 419850.225 \neq 0$, so $E_h \asymp h^{12}$ with exact limit $|T_{\mu_h}(h/2, h/2) - T_{\nu_h}(h/2, h/2)|/h^{12} \to 1.27549154 \times 10^{-14}$.)

### 4.4. Conclusion of Theorem 1

Combining Sections 4.1–4.3, for every $h \in (0, 1]$ we have $P_{\mu_h} = P_{\nu_h}$ and
$$
\frac{d(\mu_h, \nu_h)^{10}}{E_h} \ge \frac{d(\mu_1, \nu_1)^{10}}{K_5}\, h^{-2} \xrightarrow{h \downarrow 0} +\infty.
$$
Thus no finite constant $C_5$ satisfies $d(\mu, \nu)^{10} \le C_5 E$, completing the disproof of PC-91141. $\square$

---

## 5. Extension to $n = 6$ (Proof of Theorem 2) and Remarks on Other $n$

### 5.1. Exact Cubic Counterexample at $n = 6$

Take the same $3$-point signed factor $A(s)$ from Section 3.2 ($r = 3$, $q = 5$) and the $5$-point positive factor $B_5(\tau)$ on $y_j = -\tau - 2 + j$ ($j = 0, \dots, 4$) with weights $b_j = \tilde{b}_j / 420$:
$$
\begin{aligned}
\tilde{b}_0 &= (2 - \tau)(1 - \tau)(3 - 2\tau)(1 - 2\tau), \\
\tilde{b}_1 &= 8(2 - \tau)(1 - \tau)(2 + \tau)(3 - 2\tau), \\
\tilde{b}_2 &= 6(2 - \tau)(2 + \tau)(3 - 2\tau)(3 + 2\tau), \\
\tilde{b}_3 &= 8(2 - \tau)(1 + \tau)(2 + \tau)(3 + 2\tau), \\
\tilde{b}_4 &= (1 + \tau)(2 + \tau)(1 + 2\tau)(3 + 2\tau).
\end{aligned}
$$
For $\tau \in (0, 1/2)$, all five weights are strictly positive, $\sum_{j=0}^4 \tilde{b}_j = 420$, $m_1(B_5) = m_3(B_5) = m_5(B_5) = m_7(B_5) = 0$, and $m_9(B_5) \neq 0$ ($p = 9$). Requiring $(A * B_5^-)_1 = 0$ gives the linear relation
$$
s = \frac{5}{7 - 6\tau} = -\frac{18}{275}\tau^2 + \frac{4}{25}\tau + \frac{269}{275},
$$
and substituting into $(A * B_5)_2 = 0$ yields the irreducible cubic
$$
P_6(\tau) := 54\tau^3 - 195\tau^2 - 653\tau + 254 = 0.
$$
On $[0, 1/2]$, $P_6'(\tau) = 162\tau^2 - 390\tau - 653 \le 162/4 - 653 = -1225/2 < 0$. On $I_6 := [35503/100000, 2219/6250] = [0.35503, 0.35504]$, $P_6(0.35503) > 0 > P_6(0.35504)$, giving a unique root $\tau \in I_6$ ($\tau = 0.35503375220166627\ldots$, $s = 1.02673674081174626\ldots > 1$).

Exact arithmetic in $\mathbb{Q}[\tau]/(P_6(\tau))$ and interval bounds on $I_6$ (executed in `verify_all.py`) certify:
- $(A * B_5)_2 = 0$ and $(A * B_5^-)_1 = 0$ identically, while all $6$ remaining weights of $\mu_0 = A * B_5$ and all $6$ remaining weights of $\nu_0 = A * B_5^-$ are strictly positive on $I_6$;
- $\max |u_k|, |r_k| \le 4.3818 < 5$, so rescaling by $1/5$ embeds $\mu_1, \nu_1$ strictly inside $(-1, 1) \times \{0\} \subset \overline{D_1(0)}$;
- $P_{\mu_h} \equiv P_{\nu_h}$ identically on $\mathbb{R}^2$;
- single-interval $1$-Lipschitz ramp bounds give $d(\mu_1, \nu_1) \ge 0.00102548 > 0$ (exact $d(\mu_1, \nu_1) = 0.020593704431\ldots$);
- the identical elementary proof of Section 4.3 (with $7!$ replaced by $9!$ and $M_7(|B_1|)$ by $M_9(|B_1|)$) gives $E_h \le K_6 h^{14}$ with $K_6 \approx 1.187807 \times 10^{-15}$ (and $L_{14}(\mu_0) - L_{14}(\nu_0) \approx 8.459104 \times 10^6 \neq 0$, so $E_h \asymp h^{14}$).

Therefore $d(\mu_h, \nu_h)^{12} / E_h \ge (d(\mu_1, \nu_1)^{12}/K_6)\, h^{-2} \to +\infty$, refuting (1) at $n = 6$ as well. $\square$

### 5.2. Remarks on $n = 4$ and Higher $n$

- **Higher $n \ge 7$:** Numerical root-finding of the same dual-cancellation boundary equations $(A_r * B_m)_{i_c} = 0$, $(A_r * B_m^-)_{j_d} = 0$ immediately finds interior strictly-positive $n$-point counterexamples with $p + q = 2n + 2$ for $(r, m) = (3, 6)$ ($n = 7$), $(4, 5)$ ($n = 7$), $(4, 6)$ ($n = 8$), $(5, 6)$ ($n = 9$), and $(6, 6)$ ($n = 10$).
- **The special case $n = 4$:** Whether $d^8 \le C_4 E$ holds at $n = 4$ is not needed for disproving PC-91141 (which asks for every $n \ge 4$ and explicitly states that a disproof works at one fixed $n$). Our exploratory classification of all realizable $4$-point homometric support families on $\mathbb{R}$ found only two non-identical-support grid families ($\{0,1,2,4\}$ vs. $\{0,1,3,4\}$ and $\{0,1,2,5\}$ vs. $\{0,1,3,5\}$), neither of which produced $p + q > 8$; thus $n = 5$ appears to be the sharp threshold where signed-factor dual cancellation breaks the $2n$ exponent.

---

## 6. Sources Used

- OpenRSI Foundation Physics Commons proposal issue `#10113` (PC-91141): https://github.com/OpenRSI-Foundation/physics-commons/issues/10113
- X. Zhang and Z. Cui, *Resolving stellar images with identical two-photon data*, pinned repository at commit `8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9`: https://github.com/DelicateNorman/stellar-triples/tree/8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9 (specifically `README.md`, `proof.md`, `triples.py`, `gap.json`, `walks.py`, `enumerate_pairs.py`).
