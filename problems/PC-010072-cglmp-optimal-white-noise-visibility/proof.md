# Disproof of DKZ Optimality and Exact Asymptotic White-Noise Visibility ($v_c^* \to 1/2$) for Projective Measurements on $|\Phi_d\rangle$

**Problem:** Physics Commons `PC-010072` (`PC-10072`, IQOQI Vienna Open Quantum Problem 27B — noise clause for complete von Neumann measurements on $|\Phi_d\rangle$).

**Answer:** **No.** The Durt–Kaszlikowski–Żukowski (DKZ) bases do **not** attain the least white-noise critical visibility $v_c$ over all four orthonormal bases on $|\Phi_d\rangle$ for every $d \ge 5$.

Specifically, we prove three completely self-contained theorems (with zero external proof dependencies):

1. **Theorem 1 (Uniform Elementary Lower Bound for DKZ, all $d \ge 3$):** An explicit four-family closed-form local hidden-variable model proves
   $$v_c(\mathrm{DKZ}_d) \ge \frac{1}{2 - 4 S(d)} > \frac{\pi^2}{16 G} = 0.6734426260\ldots \qquad \text{for every integer } d \ge 3,$$
   where $G = \sum_{r=0}^{\infty} (-1)^r (2r+1)^{-2}$ is Catalan's constant and $S(d)$ is an explicit half-sum of DKZ link probabilities.
2. **Theorem 2 (Explicit Counterexamples and Universal Disproof for All $d \ge 5760$):**
   - **(a) Concrete counterexample at $d = 1408 = 11 \times 2^7$:** The direct sum $P_{7,11} = \bigoplus_{\ell=1}^{11} \mathrm{CHSH}^{\otimes 7}$ of eleven 7-qubit parallel-CHSH blocks on $\mathbb{C}^{1408} \cong \bigoplus_{\ell=1}^{11} (\mathbb{C}^2)^{\otimes 7}$, witnessed by an explicit integer Bell inequality $B_{7,11} \le 18$, satisfies the exact $\mathbb{Q}(\sqrt{2})$ bound
     $$v_c(P_{7,11}) \le \frac{21967344 + 192484952\sqrt{2}}{437168911} = 0.672925650175\ldots < \frac{673}{1000} < \frac{67344}{100000} < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_{1408}).$$
   - **(b) Every integer $d \ge 5760$:** Writing $d = 128 q + r$ ($0 \le r < 128$), the block-diagonal strategy $P_d = (\mathrm{CHSH}^{\otimes 7})^{\oplus q} \oplus I_r$ strictly beats $\pi^2 / (16 G) < v_c(\mathrm{DKZ}_d)$ for **every single integer $d \ge 5760$**.
3. **Theorem 3 (Pure Tensor Products and Exact Asymptotic Optimum $1/2$):**
   - For every $d \ge 2$ and every choice of four orthonormal bases on $|\Phi_d\rangle$, $v_c \ge \frac{1}{2}$ (Lemma 1).
   - Along powers of two $d = 2^k$, the pure tensor-product strategy $\mathrm{CHSH}^{\otimes k}$ (with no direct sum) witnessed by the symmetric two-threshold Bell inequality $B_{k,t,s} \le 6$ ($3t + s < k$) beats $\pi^2/(16 G)$ already at $k = 555$ ($v_c \le 0.67330120\ldots$), reaches $v_c \le 0.60446116\ldots$ at $k = 1000$ and $v_c \le 0.50287924\ldots$ at $k = 5000$, and satisfies $\lim_{k\to\infty} v_c(\mathrm{CHSH}^{\otimes k}) = \frac{1}{2}$.
   - Extending via direct sums with $k(d) = \lfloor \frac{1}{2}\log_2 d \rfloor$, the infimal white-noise critical visibility over all four orthonormal bases on $|\Phi_d\rangle$ converges to the universal uniform-marginal no-signalling limit along **all** integers $d$:
     $$\lim_{d \to \infty} \inf_{\text{4 orthonormal bases on } \mathbb{C}^d} v_c(d) = \frac{1}{2} < \frac{\pi^2}{16 G} = \lim_{d \to \infty} v_c(\mathrm{DKZ}_d).$$

---

## 1. Setup and Notation

Let $d \ge 2$, and let Alice and Bob share the isotropic state
$$\rho_v = v |\Phi_d\rangle\langle\Phi_d| + (1 - v) \frac{I_{d^2}}{d^2}, \qquad v \in [0, 1], \qquad |\Phi_d\rangle = \frac{1}{\sqrt{d}} \sum_{j=0}^{d-1} |j\rangle \otimes |j\rangle.$$
Alice chooses a setting $x \in \{0, 1\}$ and measures in an orthonormal basis $\{|u_{x,a}\rangle\}_{a=0}^{d-1}$ of $\mathbb{C}^d$ (rank-one projectors $|u_{x,a}\rangle\langle u_{x,a}|$); Bob chooses $y \in \{0, 1\}$ and measures in an orthonormal basis $\{|v_{y,b}\rangle\}_{b=0}^{d-1}$ of $\mathbb{C}^d$. The Born-rule outcome table is
$$P_v(a, b \mid x, y) = \operatorname{Tr}\!\big[\rho_v (|u_{x,a}\rangle\langle u_{x,a}| \otimes |v_{y,b}\rangle\langle v_{y,b}|)\big] = v P(a, b \mid x, y) + (1 - v) u(a, b \mid x, y),$$
where $u(a, b \mid x, y) = 1/d^2$ is the uniform table and
$$P(a, b \mid x, y) = \big|\langle u_{x,a} \otimes v_{y,b} \mid \Phi_d \rangle\big|^2 = \frac{1}{d} \left| \sum_{j=0}^{d-1} (u_{x,a})_j (v_{y,b})_j \right|^2.$$
Because each measurement is an orthonormal basis of $\mathbb{C}^d$, $P$ has uniform marginals:
$$\sum_{b=0}^{d-1} P(a, b \mid x, y) = \frac{1}{d}, \qquad \sum_{a=0}^{d-1} P(a, b \mid x, y) = \frac{1}{d} \qquad \forall\, a, b, x, y.$$
Let $\mathcal{L}(2, 2, d, d)$ denote the local polytope: the convex hull of all $d^4$ deterministic tables $\delta_{f, g}(a, b \mid x, y) = \mathbf{1}[a = f(x)]\,\mathbf{1}[b = g(y)]$ indexed by pairs of functions $f, g : \{0, 1\} \to \{0, \dots, d-1\}$. The critical white-noise visibility is
$$v_c(P) := \max\big\{v \in [0, 1] : v P + (1 - v) u \in \mathcal{L}(2, 2, d, d)\big\}.$$
Any linear Bell functional $B(Q) = \sum_{x,y,a,b} W_{abxy} Q(a, b \mid x, y)$ satisfying $B(\delta_{f,g}) \le L$ for all deterministic strategies $(f, g)$ satisfies $B(Q) \le L$ for all $Q \in \mathcal{L}(2, 2, d, d)$, and therefore whenever $B(P) > L \ge B(u)$,
$$v_c(P) \le \frac{L - B(u)}{B(P) - B(u)}. \tag{1}$$

---

## 2. Universal Lower Bound $v_c(P) \ge 1/2$

**Lemma 1.** *For every $d \ge 2$ and every no-signalling outcome table $P$ with uniform marginals (in particular every four-basis strategy on $|\Phi_d\rangle$), we have $v_c(P) \ge \frac{1}{2}$.*

*Proof.* Define two probability distributions on deterministic tuples $(a_0, a_1, b_0, b_1) \in \{0, \dots, d-1\}^4$:
$$\mu_1(a_0, a_1, b_0, b_1) := P(a_0, b_0 \mid 0, 0)\, P(a_1, b_1 \mid 1, 1), \qquad \mu_2(a_0, a_1, b_0, b_1) := P(a_0, b_1 \mid 0, 1)\, P(a_1, b_0 \mid 1, 0).$$
Both $\mu_1, \mu_2$ are nonnegative and sum to $1$. Under $\mu_1$, the marginal on $(a_0, b_0)$ is $P(\cdot, \cdot \mid 0, 0)$, the marginal on $(a_1, b_1)$ is $P(\cdot, \cdot \mid 1, 1)$, and because $(a_0, b_0)$ is independent of $(a_1, b_1)$ with uniform single-party marginals $1/d$, the marginals on $(a_0, b_1)$ and $(a_1, b_0)$ are both $1/d^2 = u$. Under $\mu_2$, $(a_0, b_1)$ and $(a_1, b_0)$ carry $P$ while $(a_0, b_0)$ and $(a_1, b_1)$ carry $u$. Hence $\mu := \frac{1}{2}(\mu_1 + \mu_2)$ is a local hidden-variable model whose four $(x, y)$-marginals are identically $\frac{1}{2} P + \frac{1}{2} u$. Thus $\frac{1}{2} P + \frac{1}{2} u \in \mathcal{L}(2, 2, d, d)$ and $v_c(P) \ge \frac{1}{2}$. $\square$

---

## 3. Uniform Elementary Lower Bound on $v_c(\mathrm{DKZ}_d)$ for All $d \ge 3$

### 3.1 Exact Born Table of the DKZ Bases

In the problem statement's labeling, Alice's and Bob's DKZ basis vectors have components
$$(u_{x,a})_j = \frac{1}{\sqrt{d}} \exp\!\left[\frac{2\pi i j}{d}(a + \alpha_x)\right], \qquad (v_{y,b})_j = \frac{1}{\sqrt{d}} \exp\!\left[\frac{2\pi i j}{d}(-b + \beta_y)\right],$$
with $\alpha = (0, \tfrac{1}{2})$ and $\beta = (\tfrac{1}{4}, -\tfrac{1}{4})$. Set $\delta_{xy} := \alpha_x + \beta_y$, so $(\delta_{00}, \delta_{01}, \delta_{10}, \delta_{11}) = (\tfrac{1}{4}, -\tfrac{1}{4}, \tfrac{3}{4}, \tfrac{1}{4})$. For every $a, b \in \mathbb{Z}_d$, the geometric sum with $\theta = 2\pi(a - b + \delta_{xy})/d \notin 2\pi\mathbb{Z}$ gives
$$P_{\mathrm{DKZ}}(a, b \mid x, y) = \frac{1}{d^3} \left| \sum_{j=0}^{d-1} e^{i j \theta} \right|^2 = \frac{1}{d^3} \frac{\sin^2(\pi(a - b + \delta_{xy}))}{\sin^2(\pi(a - b + \delta_{xy})/d)} = \frac{1}{d} \cdot \frac{1}{2 d^2 \sin^2\!\left(\frac{\pi(a - b + \delta_{xy})}{d}\right)},$$
using $\sin^2(\pi \delta_{xy}) = \frac{1}{2}$. Define the probability distribution $G_d$ on $\{0, 1, \dots, d-1\}$ by
$$G_d(n) := \frac{1}{2 d^2 \sin^2\!\left(\frac{\pi(4n + 1)}{4d}\right)}, \qquad n = 0, 1, \dots, d-1,$$
and define the four adapted link variables $\Delta_{xy}(a, b) \in \{0, \dots, d-1\}$ by
$$\Delta_{00}(a, b) = (a - b) \bmod d, \qquad \Delta_{01}(a, b) = (b - a) \bmod d,$$
$$\Delta_{10}(a, b) = (b - a - 1) \bmod d, \qquad \Delta_{11}(a, b) = (a - b) \bmod d.$$
Direct inspection gives $\sin^2(\pi(a - b + \delta_{xy})/d) = \sin^2(\pi(4\Delta_{xy}(a,b) + 1)/(4d))$ for all four $(x, y) \in \{0, 1\}^2$, so
$$P_{\mathrm{DKZ}}(a, b \mid x, y) = \frac{1}{d} G_d\big(\Delta_{xy}(a, b)\big).$$
In particular, $\sum_{n=0}^{d-1} G_d(n) = 1$ by normalization of $P_{\mathrm{DKZ}}$.

### 3.2 Covariant Local Models on Adapted Link Tuples

**Lemma 2.** *Let $\mu$ be any probability distribution on the cyclic hyperplane*
$$\mathcal{H}_d := \big\{(n_1, n_2, n_3, n_4) \in \mathbb{Z}_d^4 : n_1 + n_2 + n_3 + n_4 \equiv d - 1 \pmod d\big\}$$
*whose four one-dimensional marginals all equal a distribution $Q$ on $\mathbb{Z}_d$. Then the outcome table $P_Q(a, b \mid x, y) := \frac{1}{d} Q(\Delta_{xy}(a, b))$ belongs to $\mathcal{L}(2, 2, d, d)$.*

*Proof.* Sample $(n_1, n_2, n_3, n_4) \sim \mu$ and independently sample $a_0 \sim \operatorname{Unif}(\mathbb{Z}_d)$. Output the deterministic tuple
$$A_0 = a_0, \qquad B_0 = (a_0 - n_1) \bmod d, \qquad B_1 = (a_0 + n_2) \bmod d, \qquad A_1 = (a_0 - n_1 - n_3 - 1) \bmod d.$$
Then the four adapted differences satisfy identically mod $d$:
- $\Delta_{00}(A_0, B_0) \equiv a_0 - (a_0 - n_1) \equiv n_1$,
- $\Delta_{01}(A_0, B_1) \equiv (a_0 + n_2) - a_0 \equiv n_2$,
- $\Delta_{10}(A_1, B_0) \equiv (a_0 - n_1) - (a_0 - n_1 - n_3 - 1) - 1 \equiv n_3$,
- $\Delta_{11}(A_1, B_1) \equiv (a_0 - n_1 - n_3 - 1) - (a_0 + n_2) \equiv -(n_1 + n_2 + n_3 + 1) \equiv n_4$,
using $n_1 + n_2 + n_3 + n_4 \equiv -1 \pmod d$. Conditioned on $(n_1, n_2, n_3, n_4)$, $A_x$ is uniform on $\mathbb{Z}_d$ for both $x \in \{0, 1\}$, so $\Pr[A_x = a, B_y = b] = \frac{1}{d}\Pr_\mu[n_{xy} = \Delta_{xy}(a, b)] = \frac{1}{d} Q(\Delta_{xy}(a, b))$. $\square$

### 3.3 Explicit Four-Family Local Model for $\mathrm{DKZ}_d$

**Theorem 1.** *Let $d \ge 3$, $M := \lfloor (d - 2)/2 \rfloor$, and define*
$$S(d) := \sum_{m=0}^{M} G_d(d - 1 - m) + \frac{1}{2}\,\mathbf{1}[d \text{ odd}]\, G_d\!\left(\frac{d - 1}{2}\right).$$
*Then $0 < 2 - 4 S(d) < \frac{16 G}{\pi^2}$, and*
$$v_c(\mathrm{DKZ}_d) \ge v_{\mathrm{LHV}}(d) := \frac{1}{2 - 4 S(d)} > \frac{\pi^2}{16 G} = 0.6734426260\ldots,$$
*where $G = \sum_{r=0}^{\infty} (-1)^r (2r+1)^{-2}$ is Catalan's constant.*

*Proof.* We first establish three elementary inequalities for $G_d$ ($d \ge 3$):

1. **Pairing dominance ($G_d(m) > G_d(d - 1 - m)$ for $1 \le m \le M$):**
   Note $\sin^2(\pi(4(d - 1 - m) + 1)/(4d)) = \sin^2(\pi - \pi(4m + 3)/(4d)) = \sin^2(\pi(4m + 3)/(4d))$. For $1 \le m \le \lfloor (d - 2)/2 \rfloor$, we have $0 < \frac{\pi(4m+1)}{4d} < \frac{\pi(4m+3)}{4d} \le \frac{\pi(2d-1)}{4d} < \frac{\pi}{2}$. Because $\sin$ is strictly positive and increasing on $(0, \pi/2)$, $G_d(m) > G_d(d - 1 - m)$.

2. **Corner surplus ($2 G_d(0) - 2 G_d(d - 1) - 1 > 0$):**
   Since $\sin x < x$ for all $x > 0$,
   $$G_d(0) = \frac{1}{2 d^2 \sin^2(\pi/(4d))} > \frac{1}{2 d^2 (\pi/(4d))^2} = \frac{8}{\pi^2}.$$
   For $G_d(d - 1)$, $x = \frac{3\pi}{4d} \in (0, \pi/4]$ for all $d \ge 3$. Since $\frac{\sin x}{x}$ is strictly decreasing on $(0, \pi/2)$, we have $\frac{\sin x}{x} \ge \frac{\sin(\pi/4)}{\pi/4} = \frac{2\sqrt{2}}{\pi}$, whence $\sin^2(\frac{3\pi}{4d}) \ge \frac{9}{2 d^2}$ and $G_d(d - 1) \le \frac{1}{9}$. Therefore
   $$2 G_d(0) - 2 G_d(d - 1) - 1 > \frac{16}{\pi^2} - \frac{11}{9} > 1.62 - 1.23 > 0.$$
   Also, by pairing dominance,
   $$2 S(d) = 2 G_d(d-1) + \sum_{m=1}^{M} 2 G_d(d-1-m) + \mathbf{1}[d\text{ odd}] G_d\!\left(\tfrac{d-1}{2}\right) \le 1 - G_d(0) + G_d(d-1),$$
   so $2 - 4 S(d) \ge 2(G_d(0) - G_d(d-1)) > 2(\frac{8}{\pi^2} - \frac{1}{9}) > 1 > 0$, and hence $v_{\mathrm{LHV}}(d) = \frac{1}{2 - 4 S(d)} \in (0, 1)$.

3. **Explicit construction of $\mu$ on $\mathcal{H}_d$ at $v = v_{\mathrm{LHV}}(d)$:**
   Let $U_d$ be the uniform distribution on $\mathbb{Z}_d$. Any tuple $(x_1, x_2, x_3, x_4) \in \mathcal{H}_d$ symmetrized uniformly over all $4! = 24$ permutations of its four coordinates yields a distribution on $\mathcal{H}_d$ whose four one-dimensional marginals all equal $\frac{1}{4}\sum_{i=1}^4 \delta_{x_i}$. Consider four symmetrized building blocks on $\mathcal{H}_d$:
   - **Block $C_0$:** $(0, 0, 0, d-1)$, with marginal $\frac{3}{4}\delta_0 + \frac{1}{4}\delta_{d-1}$.
   - **Block $C_m$ ($1 \le m \le M$):** $(0, 0, m, d-1-m)$, with marginal $\frac{1}{2}\delta_0 + \frac{1}{4}\delta_m + \frac{1}{4}\delta_{d-1-m}$.
   - **Block $C_{\mathrm{mid}}$ (when $d$ is odd, $\mathrm{mid} = (d-1)/2$):** $(0, 0, \mathrm{mid}, \mathrm{mid})$, with marginal $\frac{1}{2}\delta_0 + \frac{1}{2}\delta_{\mathrm{mid}}$.
   - **Block $B(R)$ (for any probability distribution $R$ on $\mathbb{Z}_d$):** draw $X \sim R$ and independently $Z \sim U_d$, and symmetrize $(X, 0, Z, (d - 1 - X - Z) \bmod d) \in \mathcal{H}_d$. Because $(d - 1 - X - Z) \bmod d$ is uniform on $\mathbb{Z}_d$ independently of $X$, its marginal is $\frac{1}{4} R + \frac{1}{4}\delta_0 + \frac{1}{2} U_d$.
   - **Block $A$:** draw $Z \sim U_d$ and symmetrize $(0, 0, Z, (d - 1 - Z) \bmod d) \in \mathcal{H}_d$, with marginal $\frac{1}{2}\delta_0 + \frac{1}{2} U_d$.

   Define the nonnegative remainder vector $R_{\mathrm{vec}}(n)$ by setting $R_{\mathrm{vec}}(m) := G_d(m) - G_d(d - 1 - m) > 0$ for $1 \le m \le M$ and $R_{\mathrm{vec}}(n) := 0$ for all other $n \in \mathbb{Z}_d$. Its total mass is
   $$r_{\mathrm{rem}} := \sum_{m=1}^{M} \big(G_d(m) - G_d(d - 1 - m)\big) = 1 - G_d(0) + G_d(d - 1) - 2 S(d) \ge 0$$
   (with $r_{\mathrm{rem}} = 0$ at $d = 3$, and $r_{\mathrm{rem}} > 0$ for $d \ge 4$; set $R := R_{\mathrm{vec}} / r_{\mathrm{rem}}$ when $r_{\mathrm{rem}} > 0$). Form the convex mixture with weights:
   $$\alpha_0 = 4 v G_d(d-1), \qquad \alpha_m = 4 v G_d(d-1-m)\;(1 \le m \le M), \qquad \alpha_{\mathrm{mid}} = 2 v\,\mathbf{1}[d\text{ odd}]\, G_d\!\left(\tfrac{d-1}{2}\right),$$
   $$\beta = 4 v r_{\mathrm{rem}}, \qquad \gamma = 2 v \big(2 G_d(0) - 2 G_d(d-1) - 1\big).$$
   Every weight is nonnegative by Steps 1–2. Their sum is
   $$\alpha_0 + \sum_{m=1}^M \alpha_m + \alpha_{\mathrm{mid}} + \beta + \gamma = 4 v S(d) + 4 v \big(1 - G_d(0) + G_d(d-1) - 2 S(d)\big) + 2 v \big(2 G_d(0) - 2 G_d(d-1) - 1\big) = v(2 - 4 S(d)) = 1$$
   at $v = v_{\mathrm{LHV}}(d) = \frac{1}{2 - 4 S(d)}$. Checking the resulting marginal componentwise:
   - On $n \in \{1, \dots, d-1\}$: matches $v G_d(n)$ identically (each $d-1-m$ gets $\frac{1}{4}\alpha_m$; each $1 \le m \le M$ gets $\frac{1}{4}\alpha_m + \frac{1}{4}\beta R(m) = v G_d(d-1-m) + v(G_d(m) - G_d(d-1-m)) = v G_d(m)$; $d-1$ gets $\frac{1}{4}\alpha_0 = v G_d(d-1)$; and for odd $d$, $\mathrm{mid}$ gets $\frac{1}{2}\alpha_{\mathrm{mid}} = v G_d(\mathrm{mid})$).
   - On $\delta_0$: $\frac{3}{4}\alpha_0 + \frac{1}{2}\sum_{m=1}^M \alpha_m + \frac{1}{2}\alpha_{\mathrm{mid}} + \frac{1}{4}\beta + \frac{1}{2}\gamma = v\big[G_d(d-1) + 2 S(d) + (1 - G_d(0) + G_d(d-1) - 2 S(d)) + (2 G_d(0) - 2 G_d(d-1) - 1)\big] = v G_d(0)$.
   - On $U_d$: $\frac{1}{2}\beta + \frac{1}{2}\gamma = v\big[2(1 - G_d(0) + G_d(d-1) - 2 S(d)) + (2 G_d(0) - 2 G_d(d-1) - 1)\big] = v(1 - 4 S(d)) = 1 - v$, using $v(2 - 4 S(d)) = 1$.

   Therefore the marginal is identically $v G_d + (1 - v) U_d$. By Lemma 2, $v_c(\mathrm{DKZ}_d) \ge v_{\mathrm{LHV}}(d)$.

4. **Strict uniform bound $S(d) > \frac{1}{2} - \frac{4 G}{\pi^2}$ for all $d \ge 3$:**
   By the partial-fraction expansion $\csc^2(\pi x) = \frac{1}{\pi^2} \sum_{j \in \mathbb{Z}} (x + j)^{-2}$,
   $$G_d(n) = \frac{8}{\pi^2} \sum_{j \in \mathbb{Z}} \frac{1}{(4n + 1 + 4 j d)^2}.$$
   For $0 \le m \le M$ (note $M + 1 = d/2$ for even $d$, and $M + 1 = (d - 1)/2$ for odd $d$), splitting $4(d - 1 - m) + 1 + 4 j d = 4(j + 1) d - (4m + 3)$ into $j \le -1$ ($\ell = -1 - j \ge 0$) and $j \ge 0$ ($\ell = j + 1 \ge 1$) yields
   $$G_d(d - 1 - m) = \frac{8}{\pi^2}\left(\sum_{\ell=0}^{\infty} \frac{1}{(4(\ell d + m) + 3)^2} + \sum_{\ell=1}^{\infty} \frac{1}{(4(\ell d - 1 - m) + 1)^2}\right).$$
   For even $d = 2(M + 1)$, the nonnegative integers $r = \ell d + m$ ($\ell \ge 0, 0 \le m \le M$) and $r = \ell d - 1 - m$ ($\ell \ge 1, 0 \le m \le M$) form an exact partition of $\mathbb{Z}_{\ge 0}$. For odd $d = 2M + 3$, they partition all $r \in \mathbb{Z}_{\ge 0}$ except the single residue class $r = \ell d + (M + 1)$ ($\ell \ge 0$), which is supplied by the middle term:
   $$\frac{1}{2} G_d(M + 1) = \frac{8}{\pi^2} \sum_{\ell=0}^{\infty} \frac{1}{2}\left(\frac{1}{(4(\ell d + M + 1) + 1)^2} + \frac{1}{(4(\ell d + M + 1) + 3)^2}\right).$$
   Since $(4r + 1)^{-2} > (4r + 3)^{-2}$ strictly for every $r \ge 0$, every $r \in \mathbb{Z}_{\ge 0}$ contributes at least $(4r + 3)^{-2}$, with strict inequality on infinitely many $r$:
   $$S(d) > \frac{8}{\pi^2} \sum_{r=0}^{\infty} \frac{1}{(4r + 3)^2} = \frac{8}{\pi^2} \cdot \frac{1}{2}\left(\sum_{k=0}^{\infty} \frac{1}{(2k + 1)^2} - \sum_{k=0}^{\infty} \frac{(-1)^k}{(2k + 1)^2}\right) = \frac{8}{\pi^2} \cdot \frac{1}{2}\left(\frac{\pi^2}{8} - G\right) = \frac{1}{2} - \frac{4 G}{\pi^2}.$$
   Consequently $0 < 2 - 4 S(d) < \frac{16 G}{\pi^2}$, and thus
   $$v_c(\mathrm{DKZ}_d) \ge \frac{1}{2 - 4 S(d)} > \frac{\pi^2}{16 G} = 0.6734426260\ldots \qquad \text{for all } d \ge 3. \quad \square$$

*Remark.* At $d = 3$, $r_{\mathrm{rem}} = 0$ and Theorem 1 gives $v_{\mathrm{LHV}}(3) = 3\sqrt{3} - \frac{9}{2} = \frac{2}{I_{\mathrm{ME}}(3)}$ exactly. For large $d$, $v_{\mathrm{LHV}}(d)$ already matches the exact asymptotic DKZ threshold $\frac{\pi^2}{16 G}$ up to $O(1/d^2)$.

---

## 4. Parallel CHSH Blocks and Disproof of PC-010072

### 4.1 The $k$-Qubit Parallel CHSH Block $\mathrm{CHSH}^{\otimes k}$

For any $\theta \in \mathbb{R}$, let $|e_0(\theta)\rangle = \cos\theta |0\rangle + \sin\theta |1\rangle$, $|e_1(\theta)\rangle = -\sin\theta |0\rangle + \cos\theta |1\rangle$ be a real orthonormal basis of $\mathbb{C}^2$. Choose the standard CHSH angles
$$\alpha_0 = 0, \qquad \alpha_1 = \frac{\pi}{4}, \qquad \beta_0 = \frac{\pi}{8}, \qquad \beta_1 = -\frac{\pi}{8}.$$
On one Bell pair $|\Phi_2\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$, since all basis vectors are real,
$$p_{\mathrm{CHSH}}(a, b \mid x, y) = \frac{1}{2}\langle e_a(\alpha_x) \mid e_b(\beta_y) \rangle^2 = \begin{cases} \frac{1}{2}\cos^2(\alpha_x - \beta_y) & a = b, \\ \frac{1}{2}\sin^2(\alpha_x - \beta_y) & a \ne b. \end{cases}$$
Define the CHSH error bit $e_{xy}(a, b) \in \{0, 1\}$ by $e_{xy}(a, b) = a \oplus b$ for $(x, y) \in \{(0,0), (0,1), (1,0)\}$ and $e_{11}(a, b) = 1 - (a \oplus b)$. Since $|\alpha_x - \beta_y| = \pi/8$ for $(0,0),(0,1),(1,0)$ and $|\alpha_1 - \beta_1| = 3\pi/8$, all four links have the identical error probability
$$p := \Pr[e_{xy}(a, b) = 1 \mid x, y] = \sin^2\!\left(\frac{\pi}{8}\right) = \frac{2 - \sqrt{2}}{4} = 0.1464466094\ldots.$$
Crucially, for every deterministic single-qubit assignment $(a_0, a_1, b_0, b_1) \in \{0, 1\}^4$, the sum of the first three error bits has the same parity as $a_1 \oplus b_1$, so
$$e_{00}(a_0, b_0) + e_{01}(a_0, b_1) + e_{10}(a_1, b_0) + e_{11}(a_1, b_1) \in \{1, 3\} \implies \sum_{x,y} e_{xy}(a_x, b_y) \ge 1.$$

Now let $k \ge 1$, $M := 2^k$, and identify $\mathbb{C}^M \cong (\mathbb{C}^2)^{\otimes k}$ so that $|\Phi_M\rangle = |\Phi_2\rangle^{\otimes k}$. Take the tensor-product orthonormal bases $|u_{x, a}\rangle = \bigotimes_{r=1}^k |e_{a_r}(\alpha_x)\rangle$ and $|v_{y, b}\rangle = \bigotimes_{r=1}^k |e_{b_r}(\beta_y)\rangle$ indexed by $a, b \in \{0, 1\}^k$. Define the total error count
$$N_{xy}(a, b) := \sum_{r=1}^k e_{xy}(a_r, b_r) \in \{0, 1, \dots, k\}.$$
Then:
1. **Deterministic constraint:** For every deterministic tuple $(a_0, a_1, b_0, b_1) \in (\{0, 1\}^k)^4$, summing the single-qubit inequality over $r = 1, \dots, k$ gives
   $$N_{00}(a_0, b_0) + N_{01}(a_0, b_1) + N_{10}(a_1, b_0) + N_{11}(a_1, b_1) \ge k. \tag{2}$$
2. **Quantum and noise laws:** Under $P = \mathrm{CHSH}^{\otimes k}$, each $N_{xy}$ follows $\operatorname{Binomial}(k, p)$ identically; under uniform noise $u(a, b \mid x, y) = 4^{-k}$, each $N_{xy}$ follows $\operatorname{Binomial}(k, \tfrac{1}{2})$ identically.

### 4.2 Block Direct Sums and Lifted Bell Inequalities

Let $k \ge 1$, $M = 2^k$, and for any integer $d \ge M$ write $d = q M + r$ with $q = \lfloor d / M \rfloor \ge 1$ and $0 \le r < M$. Decompose
$$\mathbb{C}^d = \left(\bigoplus_{\ell=1}^{q} \mathbb{C}^M\right) \oplus \mathbb{C}^r.$$
Define four orthonormal bases of $\mathbb{C}^d$ by placing $\mathrm{CHSH}^{\otimes k}$ on each of the $q$ blocks $\mathbb{C}^M$ and placing the computational basis $\{|qM\rangle, \dots, |d-1\rangle\}$ on $\mathbb{C}^r$ for all four measurements. Let $P_{k, d}$ denote the resulting Born-rule table on $|\Phi_d\rangle$. Because $|\Phi_d\rangle = \frac{1}{\sqrt{d}}\sum_{j=0}^{d-1}|jj\rangle$ splits orthogonally across blocks, $P_{k, d}$ is block-diagonal: outcomes $(a, b)$ always lie in the same block, landing in block $\ell \in \{1, \dots, q\}$ with probability $M/d$ (total $qM/d = 1 - r/d$) and in the remainder $\mathbb{C}^r$ with probability $r/d$.

**Lemma 3 (Block-Lifted Bell Inequality).** *Let $g : \{0, 1, \dots, k\} \to \mathbb{R}$ and $c, L \in \mathbb{R}$ satisfy:*
- *(i) $g(n_1) + g(n_2) + g(n_3) + g(n_4) \le L$ whenever $n_1, n_2, n_3, n_4 \in \{0, \dots, k\}$ satisfy $n_1 + n_2 + n_3 + n_4 \ge k$;*
- *(ii) $2 g_{\max} + 2 c \le L$ and $4 c \le L$, where $g_{\max} := \max_{0 \le n \le k} g(n)$.*

*Define the linear functional $B(Q) := \sum_{x, y} \sum_{a, b} W_{xy}(a, b)\, Q(a, b \mid x, y)$ by setting $W_{xy}(a, b) = g(N_{xy}(\mathrm{bit}(a), \mathrm{bit}(b)))$ when $a$ and $b$ belong to the same CHSH block $\ell \in \{1, \dots, q\}$, and $W_{xy}(a, b) = c$ otherwise (different blocks, or either outcome in $\mathbb{C}^r$). Then:*
1. *$B(Q) \le L$ for every $Q \in \mathcal{L}(2, 2, d, d)$.*
2. *$B(P_{k, d}) = 4\left[\frac{q M}{d}\,\mathbb{E}_{N \sim \operatorname{Bin}(k, p)}[g(N)] + \frac{r}{d}\, c\right]$.*
3. *$B(u) = 4\left[c - \frac{q M^2}{d^2}\big(c - \mathbb{E}_{N \sim \operatorname{Bin}(k, 1/2)}[g(N)]\big)\right]$.*

*Proof.* For (1), consider any deterministic tuple $(a_0, a_1, b_0, b_1) \in \{0, \dots, d-1\}^4$.
- If all four outcomes lie in the same block $\ell \in \{1, \dots, q\}$, then (2) and condition (i) give $\sum_{x,y} W_{xy}(a_x, b_y) = \sum_{x,y} g(N_{xy}) \le L$.
- Otherwise, not all four vertices of the 4-cycle $(a_0 - b_0 - a_1 - b_1 - a_0)$ share the same CHSH block. If at least one vertex lies in $\mathbb{C}^r$ or two distinct CHSH blocks are occupied, then at least two edges of the 4-cycle either touch $\mathbb{C}^r$ or cross between distinct blocks (indeed, any 3 edges of a 4-cycle span all 4 vertices, so if $\ge 3$ edges lay inside CHSH blocks, all 4 vertices would share one CHSH block). Thus at least two edges have weight $c$ and the remaining at most two edges have weight $\le \max(g_{\max}, c)$, giving a total of at most $\max(2 g_{\max} + 2c,\, g_{\max} + 3c,\, 4c) \le L$ by condition (ii).

For (2), under $P_{k,d}$ the event "same CHSH block $\ell$" has total probability $q M / d$ (carrying $\mathbb{E}_{\operatorname{Bin}(k, p)}[g(N)]$ on each link), and the remainder has probability $r / d$ (carrying $c$ on each link). For (3), under $u$ each pair $(a, b) \in \{0, \dots, d-1\}^2$ lands in the same CHSH block with probability $q M^2 / d^2$ (conditionally carrying $\operatorname{Bin}(k, 1/2)$) and off-block/remainder with probability $1 - q M^2 / d^2$ (carrying $c$). $\square$

### 4.3 Concrete Counterexample at $d = 1408$ and Universal Disproof for All $d \ge 5760$

**Theorem 2.** *Choose $k = 7$ ($M = 128$), $c = 3$, $L = 18$, and integer weights*
$$g = (6, 6, 4, 2, 0, 0, 0, 0) \qquad \text{on } n \in \{0, 1, 2, 3, 4, 5, 6, 7\}.$$
*Then Lemma 3 applies with local bound $L = 18$, and:*
- **(a) ($d = 1408 = 11 \times 128$):** *The strategy $P_{7, 1408} = \bigoplus_{\ell=1}^{11} \mathrm{CHSH}^{\otimes 7}$ satisfies the exact $\mathbb{Q}(\sqrt{2})$ bound*
  $$v_c(P_{7, 1408}) \le \frac{21967344 + 192484952\sqrt{2}}{437168911} = 0.672925650175\ldots < \frac{673}{1000} < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_{1408}).$$
- **(b) (Every integer $d \ge 5760$):** *For every single integer $d \ge 5760$, writing $d = 128 q + r$ ($0 \le r \le 127$), the four-basis strategy $P_{7, d} = (\mathrm{CHSH}^{\otimes 7})^{\oplus q} \oplus I_r$ satisfies*
  $$v_c(P_{7, d}) < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_d).$$

*Proof.* First verify hypotheses (i) and (ii) of Lemma 3:
- Condition (ii): $g_{\max} = 6$, so $2 g_{\max} + 2 c = 12 + 6 = 18 = L$ and $4 c = 12 \le 18 = L$.
- Condition (i): Notice $g$ is nonincreasing and satisfies $g(n) = \min(6, \max(0, 8 - 2n))$. Let $n_1, n_2, n_3, n_4 \in \{0, \dots, 7\}$ with $\sum_{i=1}^4 n_i \ge 7$. Let $s = |\{i : n_i \ge 1\}|$ be the number of positive terms:
  - If $s = 1$, say $n_4 \ge 7$, then $g(n_4) = 0$ and $\sum g(n_i) = 6 + 6 + 6 + 0 = 18$.
  - If $s = 2$, say $n_1 = n_2 = 0$ and $n_3 + n_4 \ge 7$, then $g(n_3) + g(n_4) \le \max(8 - 2n_3, 0) + \max(8 - 2n_4, 0) \le 6$ (if both $n_3, n_4 \le 3$ then $n_3 + n_4 \le 6 < 7$, impossible; hence at least one is $\ge 4$ with $g = 0$, and the other is $\le 6$), so $\sum g(n_i) \le 6 + 6 + 6 = 18$.
  - If $s = 3$, say $n_1 = 0$ and $n_2, n_3, n_4 \ge 1$ with $n_2 + n_3 + n_4 \ge 7$. Since $g(n) \le 8 - 2n$ for all $n \ge 1$ (checking $n=1: 6 \le 6$; $n=2: 4 \le 4$; $n=3: 2 \le 2$; $n=4: 0 \le 0$; and for $n \ge 5$, if any $n_i \ge 5$ then $g(n_i) = 0$ and the other two have $g \le 6$, sum $\le 6 + 6 + 6 = 18$), whenever all $n_2, n_3, n_4 \in \{1, 2, 3, 4\}$ we get $g(n_2) + g(n_3) + g(n_4) \le 24 - 2(n_2 + n_3 + n_4) \le 24 - 14 = 10 \le 12$, so $\sum g(n_i) \le 6 + 12 = 18$.
  - If $s = 4$ (all $n_i \ge 1$), if any $n_i \ge 4$ then $g(n_i) = 0$ and $\sum g \le 18$; if all $n_i \in \{1, 2, 3\}$, then $\sum g(n_i) = 32 - 2\sum n_i \le 32 - 14 = 18$.

  Thus condition (i) holds for all tuples (also verified exhaustively over all $8^4 = 4096$ tuples in `verify_all.py`).

Next compute the exact expectations in $\mathbb{Q}(\sqrt{2})$ with $p = \frac{2-\sqrt{2}}{4}$ and $1 - p = \frac{2+\sqrt{2}}{4}$:
$$\mathbb{E}_P[g] = \sum_{n=0}^{3} \binom{7}{n} g(n) p^n (1-p)^{7-n} = \frac{1361}{512} + \frac{1907}{1024}\sqrt{2} = 5.291899671333\ldots,$$
$$\mathbb{E}_u[g] = \frac{1}{128}\big(6\binom{7}{0} + 6\binom{7}{1} + 4\binom{7}{2} + 2\binom{7}{3}\big) = \frac{6 + 42 + 84 + 70}{128} = \frac{202}{128} = \frac{101}{64} = 1.578125.$$
Set $\Delta_P^{\mathrm{full}} := 4\mathbb{E}_P[g] - 12 = -\frac{175}{128} + \frac{1907}{256}\sqrt{2} \approx 9.16759869$ and $\delta_u^{\mathrm{full}} := 12 - 4\mathbb{E}_u[g] = \frac{91}{16} = 5.6875$. For any $d = 128 q + r$ ($0 \le r \le 127$), Lemma 3 and Eq. (1) give
$$v_c(P_{7, d}) \le \frac{6 + \delta_u(d)}{\Delta_P(d) + \delta_u(d)}, \qquad \Delta_P(d) := \frac{128 q}{d}\Delta_P^{\mathrm{full}}, \qquad \delta_u(d) := \frac{128^2 q}{d^2}\delta_u^{\mathrm{full}}. \tag{3}$$

**Proof of (a):** At $d = 1408$ ($q = 11, r = 0$), $\Delta_P(1408) = \Delta_P^{\mathrm{full}}$ and $\delta_u(1408) = \frac{91}{176}$, yielding the exact $\mathbb{Q}(\sqrt{2})$ value
$$v_c(P_{7, 1408}) \le \frac{6 + \frac{91}{176}}{\Delta_P^{\mathrm{full}} + \frac{91}{176}} = \frac{21967344 + 192484952\sqrt{2}}{437168911} = 0.672925650175\ldots < \frac{673}{1000}.$$
Exact rational enclosures of $\pi$ (via Machin's formula) and $G$ (via alternating partial sums) certify $\frac{\pi^2}{16 G} > \frac{6734425}{10^7} > \frac{673}{1000}$, so by Theorem 1, $v_c(P_{7, 1408}) < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_{1408})$.

**Proof of (b):** Since $r \le 127$ and $128 q \le d$, for every integer $d \ge 5888$ we have $\Delta_P(d) \ge \left(1 - \frac{127}{d}\right)\Delta_P^{\mathrm{full}} > 6$ and $0 \le \delta_u(d) \le \frac{128}{d}\delta_u^{\mathrm{full}}$. Because $(x, y) \mapsto \frac{6 + y}{x + y}$ is strictly decreasing in $x > 6$ and strictly increasing in $y \ge 0$, for every integer $d \ge 5888$,
$$v_c(P_{7, d}) \le \frac{6 + \frac{128}{d}\delta_u^{\mathrm{full}}}{\left(1 - \frac{127}{d}\right)\Delta_P^{\mathrm{full}} + \frac{128}{d}\delta_u^{\mathrm{full}}} \le \frac{6 + \frac{128}{5888}\delta_u^{\mathrm{full}}}{\left(1 - \frac{127}{5888}\right)\Delta_P^{\mathrm{full}} + \frac{128}{5888}\delta_u^{\mathrm{full}}} = 0.673408521075\ldots < \frac{6734425}{10^7} < \frac{\pi^2}{16 G}.$$
The remaining 128 integers $5760 \le d \le 5887$ are verified individually in exact $\mathbb{Q}(\sqrt{2})$ arithmetic in `verify_all.py`, achieving maximum upper bound $0.673315923291\ldots$ at $d = 5887$, strictly below $\frac{6734425}{10^7} < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_d)$. $\square$

---

## 5. Pure Tensor-Product Disproof and Exact Asymptotic Limit $v_c^*(d) \to 1/2$

**Theorem 3.** *Let $v_c^*(d)$ denote the infimum of $v_c$ over all quadruples of orthonormal bases on $|\Phi_d\rangle$.*
1. *(Pure tensor products, $d = 2^k$): For every integer $k \ge 1$ and integers $0 \le t < s \le k$ satisfying $3t + s < k$, the symmetric two-threshold Bell functional*
   $$B_{k, t, s}(Q) := \sum_{x, y \in \{0, 1\}} \Big(\Pr_Q[N_{xy} \le t \mid x, y] + \Pr_Q[N_{xy} \le s \mid x, y]\Big)$$
   *satisfies $B_{k, t, s}(Q) \le 6$ for every $Q \in \mathcal{L}(2, 2, 2^k, 2^k)$. Consequently, for $\mathrm{CHSH}^{\otimes k}$:*
   - *At $k = 555$ ($t = 88, s = 290$): $v_c(\mathrm{CHSH}^{\otimes 555}) \le 0.6733012037\ldots < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_{2^{555}})$.*
   - *At $k = 1000$ ($t = 159, s = 522$): $v_c(\mathrm{CHSH}^{\otimes 1000}) \le 0.6044611554\ldots$.*
   - *At $k = 2000$ ($t = 318, s = 1045$): $v_c(\mathrm{CHSH}^{\otimes 2000}) \le 0.5386960106\ldots$.*
   - *At $k = 5000$ ($t = 799, s = 2602$): $v_c(\mathrm{CHSH}^{\otimes 5000}) \le 0.5028792398\ldots$.*
   - *Asymptotically, $\lim_{k \to \infty} v_c(\mathrm{CHSH}^{\otimes k}) = \frac{1}{2}$ with exponential convergence $v_c(\mathrm{CHSH}^{\otimes k}) \le \frac{1}{2} + O(e^{-c k})$.*
2. *(All integers $d \to \infty$):*
   $$\lim_{d \to \infty} v_c^*(d) = \frac{1}{2} < \frac{\pi^2}{16 G} = \lim_{d \to \infty} v_c(\mathrm{DKZ}_d).$$

*Proof.*
**Part 1 (Local bound and pure tensor-product asymptotics):**
For any deterministic tuple $(a_0, a_1, b_0, b_1) \in (\{0, 1\}^k)^4$, define $f(n) := \mathbf{1}[n \le t] + \mathbf{1}[n \le s] \in \{0, 1, 2\}$. Suppose for contradiction that $\sum_{x,y} f(N_{xy}) \ge 7$. Because each $f(N_{xy}) \in \{0, 1, 2\}$, at least three of the four summands must equal $2$ (i.e. $N \le t$) and the fourth must be at least $1$ (i.e. $N \le s$). Then $\sum_{x,y} N_{xy} \le 3t + s < k$, contradicting (2). Hence $B_{k,t,s}(Q) \le 6$ for all $Q \in \mathcal{L}(2, 2, 2^k, 2^k)$.

Exact evaluations at $k \in \{555, 1000, 2000, 5000\}$ are carried out in exact $\mathbb{Z}[\sqrt{2}]$ arithmetic in `verify_all.py` using the identity $4^k \binom{k}{n} p^n (1-p)^{k-n} = \binom{k}{n} 2^{\min(n, k-n)} (2 + \operatorname{sgn}(k - 2n)\sqrt{2})^{|k - 2n|}$.

For the asymptotic limit, set $t = \lfloor 0.16 k \rfloor$ and $s = \lfloor 0.51 k \rfloor$. For every $k \ge 1$, $3t + s \le 0.99 k < k$. For all $k \ge 200$, we have $\frac{t}{k} - p > 0.008$, $\frac{1}{2} - \frac{t}{k} \ge 0.34$, and $\frac{s}{k} - \frac{1}{2} \ge 0.005$. By Hoeffding's inequality for $\operatorname{Bin}(k, q)$:
- $\Pr[\operatorname{Bin}(k, p) \le s] \ge \Pr[\operatorname{Bin}(k, p) \le t] \ge 1 - e^{-2(0.008)^2 k} = 1 - e^{-0.000128 k}$,
- $\Pr[\operatorname{Bin}(k, \tfrac{1}{2}) \le t] \le e^{-2(0.34)^2 k} = e^{-0.2312 k}$,
- $\Pr[\operatorname{Bin}(k, \tfrac{1}{2}) \le s] \ge 1 - e^{-2(0.005)^2 k} = 1 - e^{-0.00005 k}$.

Thus $B_{k,t,s}(\mathrm{CHSH}^{\otimes k}) \ge 8 - 8 e^{-0.000128 k} \to 8$ while $B_{k,t,s}(u) \in [4 - 4 e^{-0.00005 k}, 4 + 4 e^{-0.2312 k}] \to 4$. Combining Lemma 1 with Eq. (1) yields
$$\frac{1}{2} \le v_c(\mathrm{CHSH}^{\otimes k}) \le \frac{6 - B_{k,t,s}(u)}{B_{k,t,s}(\mathrm{CHSH}^{\otimes k}) - B_{k,t,s}(u)} \longrightarrow \frac{6 - 4}{8 - 4} = \frac{1}{2} \qquad (k \to \infty).$$

**Part 2 (All integers $d \to \infty$):**
For arbitrary $d \ge 2^{200}$, set $k(d) := \lfloor \frac{1}{2}\log_2 d \rfloor \ge 100$, $M := 2^{k(d)} \le \sqrt{d}$, and $t := \lfloor (k(d) - 1)/4 \rfloor$, so $4t < k(d)$. Write $d = q M + r$ with $0 \le r < M$, noting $\frac{r}{d} < \frac{M}{d} \le d^{-1/2}$ and $\frac{q M^2}{d^2} \le \frac{M}{d} \le d^{-1/2}$. Apply Lemma 3 to $P_{k(d), d}$ with $g(n) = 2\,\mathbf{1}[n \le t]$, $c = 1$, and $L = 6$:
- Condition (i): if $\sum_{i=1}^4 g(n_i) > 6$, all four must equal $2$, so $\sum n_i \le 4t < k(d)$, impossible.
- Condition (ii): $2 g_{\max} + 2c = 4 + 2 = 6 = L$ and $4c = 4 \le 6$.

Since $\frac{t}{k(d)} - p \ge \frac{1}{4} - \frac{1}{k(d)} - p > 0.09$ for $k(d) \ge 100$, Hoeffding's inequality gives $\Pr[\operatorname{Bin}(k(d), p) \le t] \ge 1 - e^{-0.0162 k(d)} \to 1$. By Lemma 3,
$$B(P_{k(d), d}) \ge 8\left(1 - d^{-1/2}\right)\left(1 - e^{-0.0162 k(d)}\right) \longrightarrow 8, \qquad \big|B(u) - 4\big| \le 4 d^{-1/2} \longrightarrow 0.$$
Combining Lemma 1 with Eq. (1) gives $\frac{1}{2} \le v_c^*(d) \le v_c(P_{k(d), d}) \to \frac{6 - 4}{8 - 4} = \frac{1}{2}$ as $d \to \infty$. $\square$

---

## 6. Relation to Prior Results

- **Low dimensions $d = 2, 3, 4$ and covariant strategies ($d = 5, 6, 7$):** Mishra & Senthilkumar (`IQOQI-OQP-27`) proved that DKZ attains the minimum $v_c$ over all complete von Neumann measurements on $|\Phi_d\rangle$ for $d = 2, 3, 4$, proved $v_c(\mathrm{DKZ}_d) = 2/I_{\mathrm{ME}}(d)$ and strict local optimality of DKZ for all $d \ge 3$, and proved optimality of DKZ among $\mathbb{Z}_d$-covariant strategies for $d = 5, 6, 7$, while finding no counterexample in numerical searches up to $d = 12$.
- **Why DKZ fails at larger $d$:** The CGLMP inequality is linear in the adapted link variable $n$, so it captures only the first moment $\mathbb{E}[n]/(d-1)$ and saturates at $v_c \to \pi^2 / (16 G) \approx 0.67344$. In contrast, parallel tensor products $\mathrm{CHSH}^{\otimes k}$ (and block direct sums thereof) break $\mathbb{Z}_d$-covariance into $(\mathbb{Z}_2)^k$-symmetry where Hamming-error concentration of measure allows nonlinear threshold Bell inequalities to approach the universal uniform-marginal no-signalling floor $v_c = 1/2$.
- **Open finite-dimension window:** Whether DKZ remains optimal for individual small dimensions $5 \le d < 1408$ (in particular $d = 5, 6, 7$ outside the covariant class) remains an interesting refinement; the question of `PC-010072` ("for every $d \ge 5$") is definitively answered **No**.

---

## 7. Sources

- O. Krüger and R. F. Werner (eds.), *Some Open Problems in Quantum Information Theory*, arXiv:quant-ph/0504166 (2005), https://arxiv.org/abs/quant-ph/0504166.
- A. Mishra and A. Senthilkumar, *IQOQI Vienna Open Problem 27B: optimal CGLMP measurements on maximally entangled states* (`IQOQI-OQP-27`), specifically `clauses/noise-dkz-threshold/THEOREM.md`, `clauses/noise-covariant/THEOREM.md`, `clauses/noise-complete-vn/THEOREM.md`, and `clauses/noise-literal/THEOREM.md`, https://github.com/anshM123/IQOQI-OQP-27.
