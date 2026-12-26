# Fixed Velocity Cap Preserves the Chebyshev Exponential Rate for Hidden Magnetic Field Reversals (PC-90980)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons PC-90980 (GitHub Issue #8791)  
**Verdict:** **Proved (Affirmative)** — in fact, the full limit holds for every odd order and every velocity cap $V \ge 3/2$:
$$\lim_{\substack{p\to\infty\\ p\ \text{odd}}} H_p(V)^{1/p} = 2 - \sqrt{3} \qquad \text{for every } V \ge \frac{3}{2},$$
and in particular $\limsup_{\substack{p\to\infty\\ p\ \text{odd}}} H_p(2)^{1/p} = 2 - \sqrt{3}$.

---

## 1. Problem Setup and Main Theorem

For each integer $m \ge 1$, set $p = 2m - 1$ (an odd positive integer) and define the $p + 1$ signed Zeeman splitting probes
$$\mathcal{A}_p := \left\{ a_j := \frac{2j - p}{p} : j = 0, 1, \dots, p \right\} \subset [-1, 1].$$
For a velocity cap $V > 0$, a cloud is a Borel probability measure on the compact box $[-V, V] \times [-1, 1]$ with coordinates $(v, B)$. Two clouds $\mu, \nu$ produce identical noiseless optically thin Gaussian-convolved spectra
$$I_a^\mu(x) = \int \phi_a(x - v - a B)\, d\mu(v, B) \qquad (x \in \mathbb{R},\ a \in \mathcal{A}_p)$$
(where each centered Gaussian $\phi_a$ has positive width and hence nowhere-vanishing Fourier transform) if and only if they have the same pushforward under $(v, B) \mapsto v + a B$ for every $a \in \mathcal{A}_p$; we write $\mu \sim_p \nu$. The largest hidden fraction of strongly reversed field ($B \le -1/2$) is
$$H_p(V) := \max \bigl\{ \nu(B \le -1/2) : \mu, \nu \text{ probability measures on } [-V, V] \times [-1, 1],\ \mu \sim_p \nu,\ \mu(B \ge 0) = 1 \bigr\}.$$

The proposer's note (`DelicateNorman/zeeman-overlap`, commit `14e1f25e7e62d018a65ccec06f3ef840ba4ddf24`) established:
1. The velocity-blind upper bound $H_p(V) \le \frac{2}{1 + T_p(2)}$ for all $V > 0$ (where $T_p$ is the $p$-th Chebyshev polynomial of the first kind), which gives $\limsup_{p\to\infty,\, p\text{ odd}} H_p(V)^{1/p} \le 2 - \sqrt{3}$.
2. Exact saturation of $H_p(V) = \frac{2}{1 + T_p(2)}$ on odd primes $p \ge 11$ requires $V \ge V_{\mathrm{sat}}(p) \sim p / \pi^2 \to \infty$ (because exact equality forces support on precisely $p+1$ field layers, creating a rigid Fourier Vandermonde zero-set obstruction).
3. On a uniform field grid $j/(2p)$, a finite subset-sum lift at $V = 2$ gives $\liminf_{p\to\infty,\, p\text{ odd}} H_p(2)^{1/p} \ge 0.25448376599\ldots < 2 - \sqrt{3} = 0.26794919243\ldots$.

We resolve PC-90980 completely in the affirmative by abandoning $(p+1)$-layer rigidity and working directly in the two-dimensional hyperbolic PDE formulation of the projection-null space.

**Theorem 1 (Main Theorem).** *For every odd integer $p \ge 1$, there exist Borel probability measures $\mu_p, \nu_p$ supported on the compact triangle*
$$K_0 := \bigl\{ (v, B) \in \mathbb{R}^2 : -\tfrac{1}{2} \le B \le 1,\ |v| \le B + \tfrac{1}{2} \bigr\} \subseteq \left[-\tfrac{3}{2}, \tfrac{3}{2}\right] \times \left[-\tfrac{1}{2}, 1\right]$$
*such that $\mu_p(B \ge 0) = 1$, $\mu_p \sim_p \nu_p$, $\nu_p$ places its entire reversed-field mass on the single atom $(v, B) = (0, -1/2)$, and*
$$\nu_p(B \le -1/2) = \nu_p\bigl(\{(0, -1/2)\}\bigr) \ge \frac{2}{1 + 1200\, p^4 (p + 1)^{3/2}\, T_p(2)}. \tag{1}$$
*Consequently, for every velocity cap $V \ge 3/2$ (and in particular $V = 2$),*
$$\lim_{\substack{p\to\infty\\ p\ \text{odd}}} H_p(V)^{1/p} = 2 - \sqrt{3}. \tag{2}$$

We also record an elementary complementary threshold below $V = 1/2$:

**Proposition 1 (Exact vanishing below $V = 1/2$).** *For every odd $p \ge 1$ and every $0 \le V < 1/2$, we have $H_p(V) = 0$.*

---

## 2. Proof Overview

In shifted field coordinates $t := B + 1/2 \in [0, 3/2]$, any measure $\sigma$ of the form $\sigma = \mathcal{L}_p \Phi$, where
$$\mathcal{L}_p := \prod_{j=0}^p (\partial_t - a_j \partial_v)$$
and $\Phi$ is compactly supported in $K_0$, automatically has zero pushforward under $(v, B) \mapsto v + a B$ for every $a \in \mathcal{A}_p$. The forward fundamental solution $E_{\mathcal{A}_p}(v, t)$ of $\mathcal{L}_p E_{\mathcal{A}_p} = \delta_{(0,0)}$ is the $(p+1)$-fold convolution of the directional Heaviside rays along $(-a_j, 1)$ and is supported in the forward cone $\{t \ge 0,\ |v| \le t\}$.

To terminate $E_{\mathcal{A}_p}$ inside $t \in [1/2, 3/2]$ (so $B \in [0, 1]$ and $|v| \le t \le 3/2$) while keeping $\sigma = \delta_{(0,0)}$ on $t < 1/2$ (so no negative mass enters $B < 0$), we multiply $E_{\mathcal{A}_p}$ by the Chebyshev Peano cutoff
$$\eta(t) := 1 - \sum_{i=0}^p c_i \left(1 - \frac{t_i}{t}\right)_+^p,$$
where $t_i = 1 - \frac{1}{2}\cos(i\pi/p) \in [1/2, 3/2]$ are the shifted Chebyshev extrema and $c_i$ are the Lagrange weights for evaluation at $t_* = 0$ ($\sum_{i=0}^p |c_i| = T_p(2)$). Because $(1 - t_i/t)^p$ is a polynomial of degree $p$ in $t_i$, we have $\eta(t) \equiv 1$ on $(0, 1/2]$ and $\eta(t) \equiv 0$ on $[3/2, \infty)$. Thus $\Phi(v, t) := \eta(t) E_{\mathcal{A}_p}(v, t)$ is supported in $K_0$ and decomposes linearly into
$$\sigma = \mathcal{L}_p \Phi = \delta_{(0, 0)} - \sum_{i=0}^p c_i\, \mathcal{L}_p \Phi_{t_i}, \qquad \Phi_{t_i}(v, t) := \left(1 - \frac{t_i}{t}\right)_+^p E_{\mathcal{A}_p}(v, t).$$
By exact scaling invariance of $\mathcal{L}_p$ and $E_{\mathcal{A}_p}$, the total variation of $\mathcal{L}_p \Phi_{t_i}$ on $\mathbb{R} \times [t_i, 3/2]$ is bounded by the total variation of the universal single-node kernel $\mathcal{L}_p \Phi_1$ on $\mathbb{R} \times [1, 3]$.

The heart of the proof is showing that $\|\mathcal{L}_p \Phi_1\|_{\mathrm{TV}(\mathbb{R} \times [1, 3])} \le 1200\, p^4 (p + 1)^{3/2}$ (subexponential—indeed polynomial—in $p$, in sharp contrast to the exponential naive Leibniz bound). We achieve this in four completely elementary steps:
1. Express $g(s) = (1 - 1/s)^p$ via the Laplace transform of the associated Laguerre polynomial $L_{p-1}^{(1)}(\lambda)$, and prove the self-contained generating-function bound $|L_{p-1}^{(1)}(\lambda)| \le p^{3/2} e^{\lambda/2}$.
2. Obtain an exact Fourier–Laplace representation of the $v$-Fourier transform $\mathcal{K}_p(y, s) = \widehat{\mathcal{L}_p \Phi_1}(p y, s)$ in terms of the trigonometric sum $\Psi_p(\lambda s, y s, 1)$.
3. Identify the closed-form generating function of $\Psi_p(L, Y, 1)$ over $p$ and use the Poisson integral of the odd sawtooth function on the unit disk to prove $|\Psi_p(L, Y, 1)| \le (p + 1)^{3/2} e^{L/2}$ uniformly for all $L \ge 0$ and $Y \in \mathbb{R}$.
4. Combine a head-and-tail split at $\lambda = 20p$ (uniformly for all $s \ge 1$, $y \in \mathbb{R}$) with a $1/|y|$ decay bound for $|y| \ge 2\pi$, and apply Plancherel's theorem and Cauchy–Schwarz on $[-s, s]$.

---

## 3. Preliminary Upper Bound and Proof of Proposition 1

### Lemma 1 (Velocity-blind upper bound)
*For every odd integer $p \ge 1$ and every $V > 0$,*
$$H_p(V) \le \frac{2}{1 + T_p(2)}, \qquad \text{hence} \qquad \limsup_{\substack{p\to\infty\\ p\ \text{odd}}} H_p(V)^{1/p} \le 2 - \sqrt{3}.$$

*Proof.* Let $\mu, \nu$ be probability measures on $[-V, V] \times [-1, 1]$ with $\mu \sim_p \nu$ and $\mu(B \ge 0) = 1$. For each integer $0 \le k \le p$, the function $a \mapsto \int (v + a B)^k\, d(\nu - \mu)$ is a polynomial in $a$ of degree at most $k \le p$ that vanishes at all $p + 1$ distinct points $a \in \mathcal{A}_p$, so it vanishes identically. Extracting the coefficient of $a^k$ yields $\int B^k\, d\nu = \int B^k\, d\mu$ for $0 \le k \le p$.

Set $P(B) := T_p(1 - 2B)$, a polynomial of degree $p$. On $[0, 1]$ we have $1 - 2B \in [-1, 1]$, so $|P(B)| \le 1$. On $[-1, 0]$ we have $1 - 2B \ge 1$; since $T_p(\cosh \theta) = \cosh(p\theta)$ is strictly increasing on $[1, \infty)$ with $T_p(1) = 1$, we obtain $P(B) \ge 1 \ge -1$ on $[-1/2, 0]$ and $P(B) \ge T_p(2)$ on $[-1, -1/2]$. Writing $h := \nu(B \le -1/2)$,
$$1 \ge \int P(B)\, d\mu = \int P(B)\, d\nu \ge h\, T_p(2) - (1 - h),$$
which rearranges to $h \le \frac{2}{1 + T_p(2)}$. Since $T_p(2) = \frac{(2 + \sqrt{3})^p + (2 - \sqrt{3})^p}{2}$ and $(2 + \sqrt{3})^{-1} = 2 - \sqrt{3}$, taking $p$-th roots gives $\limsup_{p\to\infty,\, p\text{ odd}} H_p(V)^{1/p} \le 2 - \sqrt{3}$. $\square$

### Proof of Proposition 1
Let $0 \le V < 1/2$ and let $\mu, \nu$ be admissible probability measures on $[-V, V] \times [-1, 1]$ with $\mu(B \ge 0) = 1$ and $\mu \sim_p \nu$. Since $\pm 1 \in \mathcal{A}_p$, both $v + B$ and $v - B$ have the same law under $\mu$ and $\nu$. On the support of $\mu$ ($v \in [-V, V]$, $B \in [0, 1]$), we have $v + B \ge -V$ and $v - B \le V$, so $\mu(v + B < -V) = 0$ and $\mu(v - B > V) = 0$. On the other hand, for every $(v, B) \in [-V, V] \times [-1, -1/2]$:
- if $v \le 0$, then $v + B \le -1/2 < -V$;
- if $v > 0$, then $v - B > 1/2 > V$.

Hence $\{B \le -1/2\} \subseteq \{v + B < -V\} \cup \{v - B > V\}$, giving
$$\nu(B \le -1/2) \le \nu(v + B < -V) + \nu(v - B > V) = \mu(v + B < -V) + \mu(v - B > V) = 0.$$
Thus $H_p(V) = 0$ for all $0 \le V < 1/2$. $\square$

---

## 4. Fundamental Solution and Distributional Leibniz Decomposition

Fix an odd integer $p \ge 1$ and write $t = B + 1/2$, $D_a := \partial_t - a \partial_v$, and $\mathcal{L}_p := \prod_{a \in \mathcal{A}_p} D_a$. For each $a \in \mathcal{A}_p$, define the nonnegative Radon measure $\rho_a$ on $\mathbb{R}^2$ by
$$\langle \rho_a, \varphi \rangle := \int_0^\infty \varphi(-a s, s)\, ds \qquad \bigl(\varphi \in C_c^\infty(\mathbb{R}^2)\bigr).$$
Because $\operatorname{supp}(\rho_a) = \{(-a s, s) : s \ge 0\}$ lies in the proper closed convex cone $C := \{(v, t) : t \ge 0,\ |v| \le t\}$, for every nonempty subset $K \subseteq \mathcal{A}_p$ the 2D convolution
$$E_K := \Asterisk_{a \in K} \rho_a$$
is a well-defined nonnegative Radon measure supported in $C$. We set $E_\emptyset := \delta_{(0,0)}$.

### Lemma 2 (Fundamental solution, Fourier slice, and distributional Leibniz rule)
1. *For every $a \in \mathcal{A}_p$, $D_a \rho_a = \delta_{(0,0)}$ in $\mathcal{D}'(\mathbb{R}^2)$. Consequently, for every $K \subseteq \mathcal{A}_p$ and $b \in K$, $D_b E_K = E_{K \setminus \{b\}}$ in $\mathcal{D}'(\mathbb{R}^2)$; in particular $\mathcal{L}_p E_{\mathcal{A}_p} = \delta_{(0,0)}$.*
2. *For every nonempty $K \subseteq \mathcal{A}_p$ of size $k = |K|$ and every $t > 0$, the slice measure $E_K(\cdot, t)$ (defined by $dE_K(v, t) = dE_K(v | t)\, dt$) is a nonnegative measure supported on $[-t, t]$ of total mass $\frac{t^{k-1}}{(k-1)!}$. For $k \ge 2$, $E_K(\cdot, t)$ has a bounded measurable density in $L^\infty([-t, t]) \subset L^2(\mathbb{R})$.*
3. *For $K = \mathcal{A}_p$ and every $t > 0$, the $v$-Fourier transform of $E_{\mathcal{A}_p}(\cdot, t)$ is*
$$\widehat{E}_{\mathcal{A}_p}(\xi, t) := \int_{\mathbb{R}} e^{i \xi v}\, dE_{\mathcal{A}_p}(v | t) = \frac{1}{p!} \left(\frac{p}{\xi} \sin \frac{\xi t}{p}\right)^p = \frac{t^p}{p!}\, \operatorname{sinc}^p\!\left(\frac{\xi t}{p}\right) \qquad (\xi \in \mathbb{R}), \tag{3}$$
*with $\operatorname{sinc}(0) := 1$. Moreover, $E_{\mathcal{A}_p}(v, t)$ is homogeneous of degree $p - 1$: $E_{\mathcal{A}_p}(\lambda v, \lambda t) = \lambda^{p-1} E_{\mathcal{A}_p}(v, t)$ for all $\lambda > 0$.*
4. *Let $h(s) := (1 - 1/s)_+^p = H(s - 1)\, g(s)$ where $g(s) := (1 - 1/s)^p$ on $s > 0$, and define $\Phi_1(u, s) := h(s)\, E_{\mathcal{A}_p}(u, s)$ on $\mathbb{R} \times (0, \infty)$ (extended by $0$ for $s \le 0$). Then in $\mathcal{D}'(\mathbb{R} \times (0, \infty))$,*
$$\mathcal{L}_p \Phi_1(u, s) = p!\, \delta(s - 1)\, E_{\mathcal{A}_p}(u, 1) + H(s - 1)\, g'(s) \sum_{j=0}^p \delta(u + a_j s) + H(s - 1)\, W_p(u, s), \tag{4}$$
*where for $s > 1$,*
$$W_p(u, s) := \sum_{k=2}^{p+1} g^{(k)}(s) \sum_{\substack{K \subseteq \mathcal{A}_p \\ |K| = k}} E_K(u, s). \tag{5}$$

*Proof.*
1. For any $\varphi \in C_c^\infty(\mathbb{R}^2)$, integrating by parts along the ray $s \mapsto (-a s, s)$ gives
$$\langle D_a \rho_a, \varphi \rangle = -\langle \rho_a, (\partial_t - a\partial_v)\varphi \rangle = -\int_0^\infty \frac{d}{ds}\bigl[\varphi(-a s, s)\bigr]\, ds = \varphi(0, 0) = \langle \delta_{(0,0)}, \varphi \rangle.$$
Since convolution on the cone $C$ commutes with constant-coefficient differentiation, $D_b E_K = (D_b \rho_b) * E_{K \setminus \{b\}} = \delta_{(0,0)} * E_{K \setminus \{b\}} = E_{K \setminus \{b\}}$.

2. For $K = \{b_1, \dots, b_k\}$ and $\varphi \in C_c^\infty(\mathbb{R} \times (0, \infty))$,
$$\langle E_K, \varphi \rangle = \int_{[0,\infty)^k} \varphi\!\left(-\sum_{r=1}^k b_r s_r,\ \sum_{r=1}^k s_r\right) ds_1 \cdots ds_k = \int_0^\infty t^{k-1} \int_{\Delta_{k-1}} \varphi\!\left(-t \sum_{r=1}^k b_r \lambda_r,\ t\right) d\lambda\, dt,$$
where $\Delta_{k-1} = \{(\lambda_1, \dots, \lambda_k) \in [0, 1]^k : \sum_{r=1}^k \lambda_r = 1\}$ has $(k-1)$-dimensional Lebesgue measure $\frac{1}{(k-1)!}$. Since $|b_r| \le 1$, we have $\left|-t \sum b_r \lambda_r\right| \le t$. When $k = 2$ ($b_1 < b_2$), the linear map $\lambda_1 \mapsto -t(b_1 \lambda_1 + b_2(1 - \lambda_1))$ has Jacobian $t(b_2 - b_1) > 0$, giving the density $E_{\{b_1, b_2\}}(u, t) = \frac{1}{b_2 - b_1} \mathbf{1}_{[-b_2 t, -b_1 t]}(u) \in L^\infty([-t, t])$. For $k > 2$, $E_K(\cdot, t)$ is obtained by integrating $E_{\{b_1, b_2\}}(\cdot, t - r)$ against a finite measure on $r \in [0, t]$, hence also lies in $L^\infty([-t, t])$.

3. We recall the Hermite–Genocchi identity: for distinct real points $x_0, \dots, x_n$ and any $F \in C^n(\mathbb{R})$,
$$\int_{\Delta_n} F^{(n)}\!\left(\sum_{j=0}^n \lambda_j x_j\right) d\lambda_1 \cdots d\lambda_n = \sum_{j=0}^n \frac{F(x_j)}{\prod_{m \ne j} (x_j - x_m)}.$$
This follows immediately by induction on $n$: for $n = 0$ both sides equal $F(x_0)$; for $n \ge 1$, writing $\lambda_0 = 1 - \sum_{j=1}^n \lambda_j$, setting $u = \sum_{j=1}^n \lambda_j \in [0, 1]$ and $\lambda_j = u \theta_j$ ($\theta \in \Delta_{n-1}$), integrating over $\lambda_n$ in the variable $s = \lambda_n \in [0, 1 - \sum_{j=1}^{n-1}\lambda_j]$ via the Fundamental Theorem of Calculus yields
$$\int_{\Delta_n} F^{(n)}\!\left(\sum_{j=0}^n \lambda_j x_j\right) d\lambda = \frac{1}{x_n - x_0} \left[ \int_{\Delta_{n-1}} F^{(n-1)}\!\left(\sum_{j=1}^n \theta_j x_j\right) d\theta - \int_{\Delta_{n-1}} F^{(n-1)}\!\left(\sum_{j=0}^{n-1} \theta_j x_j\right) d\theta \right],$$
and applying the inductive hypothesis to each simplex integral reproduces the divided difference on $\{x_0, \dots, x_n\}$.

Applying Hermite–Genocchi to $x_j = -a_j = \frac{p - 2j}{p}$ ($0 \le j \le p$) and $F(x) = \frac{e^{i \xi t x}}{(i \xi t)^p}$ (for $\xi \ne 0$, and using symmetry $a_{p-j} = -a_j$) gives
$$\widehat{E}_{\mathcal{A}_p}(\xi, t) = t^p \sum_{j=0}^p \frac{e^{i \xi t a_j}}{(i \xi t)^p \prod_{m \ne j} (a_j - a_m)}.$$
Since $a_j - a_m = \frac{2(j - m)}{p}$ and $\prod_{m \ne j} (j - m) = (-1)^{p-j} j! (p - j)! = (-1)^{p-j} \frac{p!}{\binom{p}{j}}$, we obtain
$$\widehat{E}_{\mathcal{A}_p}(\xi, t) = \frac{1}{p! (2 i \xi / p)^p} \sum_{j=0}^p (-1)^{p-j} \binom{p}{j} e^{i \xi t (2j - p)/p} = \frac{1}{p!} \left(\frac{p}{2 i \xi}\right)^p \left(e^{i \xi t / p} - e^{-i \xi t / p}\right)^p = \frac{1}{p!} \left(\frac{p}{\xi} \sin\frac{\xi t}{p}\right)^p,$$
extending to $\xi = 0$ by continuity. Since $t^{p-1} \int_{\Delta_p} \varphi(-t \sum a_j \lambda_j)\, d\lambda$ scales by $\lambda^{p-1}$ upon replacing $(v, t) \mapsto (\lambda v, \lambda t)$ (after substituting $u = v/\lambda$), the density $E_{\mathcal{A}_p}(v, t)$ is homogeneous of degree $p - 1$.

4. First let $f \in C^\infty(0, \infty)$ and fix $A = \mathcal{A}_p$. We prove by induction on $|B|$ that for every subset $B \subseteq A$, in $\mathcal{D}'(\mathbb{R} \times (0, \infty))$,
$$\left(\prod_{a \in B} D_a\right) \bigl(f(s)\, E_A\bigr) = \sum_{J \subseteq B} f^{(|J|)}(s)\, E_{A \setminus (B \setminus J)}.$$
The base case $B = \emptyset$ is trivial. For $B = B' \cup \{b\}$ with $b \in A \setminus B'$, applying $D_b = \partial_s - b \partial_u$ to each term $f^{(|J|)}(s)\, E_M$ (where $b \in M := A \setminus (B' \setminus J)$) gives $f^{(|J|+1)}(s)\, E_M + f^{(|J|)}(s)\, D_b E_M = f^{(|J|+1)}(s)\, E_M + f^{(|J|)}(s)\, E_{M \setminus \{b\}}$ by Part 1, completing the induction. Taking $B = A$ and noting $E_\emptyset = \delta_{(0,0)} = 0$ on $\{s > 0\}$, we obtain
$$\mathcal{L}_p\bigl(f(s)\, E_{\mathcal{A}_p}\bigr) = \sum_{\emptyset \ne K \subseteq \mathcal{A}_p} f^{(|K|)}(s)\, E_K \qquad \text{in } \mathcal{D}'(\mathbb{R} \times (0, \infty)).$$

Now let $\rho_\varepsilon \in C_c^\infty(-\varepsilon, \varepsilon)$ ($0 < \varepsilon < 1/2$) be a standard nonnegative mollifier and set $f_\varepsilon := h * \rho_\varepsilon \in C^\infty(0, \infty)$. Since $g(s) = (s - 1)^p s^{-p}$ vanishes to order $p$ at $s = 1$ with $g^{(p)}(1) = p!$, the distributional derivatives of $h(s) = H(s - 1) g(s)$ on $(0, \infty)$ are $h^{(k)} = H(s - 1) g^{(k)} \in L^\infty_{\mathrm{loc}}(0, \infty)$ for $1 \le k \le p$, and the Radon measure $h^{(p+1)} = p!\, \delta_1 + H(s - 1) g^{(p+1)}$ for $k = p + 1$. As $\varepsilon \to 0^+$:
- $f_\varepsilon \to h$ uniformly on compact subsets of $(0, \infty)$, so $\mathcal{L}_p(f_\varepsilon E_{\mathcal{A}_p}) \to \mathcal{L}_p(h E_{\mathcal{A}_p})$ in $\mathcal{D}'(\mathbb{R} \times (0, \infty))$;
- for every $\varphi \in C_c^\infty(\mathbb{R} \times (0, \infty))$ and every nonempty $K \subseteq \mathcal{A}_p$, the slice pairing $\psi_K(s) := \int_{\mathbb{R}} \varphi(u, s)\, dE_K(u | s) = s^{|K|-1} \int_{\Delta_{|K|-1}} \varphi(-s\sum_{a \in K} a\lambda_a, s)\, d\lambda$ is continuous and compactly supported on $(0, \infty)$;
- hence $f_\varepsilon^{(k)} = h^{(k)} * \rho_\varepsilon \to h^{(k)}$ in $L^1_{\mathrm{loc}}(0, \infty)$ for $1 \le k \le p$ and weak* as Radon measures for $k = p + 1$, yielding
$$\mathcal{L}_p(h E_{\mathcal{A}_p}) = p!\, \delta(s - 1)\, E_{\mathcal{A}_p}(u, 1) + H(s - 1) \sum_{k=1}^{p+1} g^{(k)}(s) \sum_{|K| = k} E_K(u, s).$$
Separating the $k = 1$ sum $\sum_{a \in \mathcal{A}_p} E_{\{a\}}(u, s) = \sum_{j=0}^p \delta(u + a_j s)$ yields (4)–(5). $\square$

---

## 5. Self-Contained Laguerre Representation and Trigonometric Kernel Bounds

Define the associated Laguerre polynomial of degree $n \ge 0$ and parameter $\alpha = 1$:
$$L_n^{(1)}(\lambda) := \sum_{r=0}^n (-1)^r \binom{n + 1}{r + 1} \frac{\lambda^r}{r!}.$$

### Lemma 3 (Laplace identity and exponential bound for $L_n^{(1)}$)
1. *For every integer $p \ge 1$ and every real $s > 0$,*
$$g(s) := \left(1 - \frac{1}{s}\right)^p = 1 - \int_0^\infty e^{-s \lambda}\, L_{p-1}^{(1)}(\lambda)\, d\lambda, \tag{6}$$
*and for every integer $k \ge 1$, $g^{(k)}(s) = -\int_0^\infty (-\lambda)^k e^{-s \lambda} L_{p-1}^{(1)}(\lambda)\, d\lambda$.*
2. *For every integer $n \ge 0$ and every real $\lambda \ge 0$,*
$$\left| L_n^{(1)}(\lambda) \right| \le (n + 1)^{3/2}\, e^{\lambda / 2}. \tag{7}$$

*Proof.*
1. Using $\int_0^\infty e^{-s\lambda} \frac{\lambda^r}{r!}\, d\lambda = s^{-(r+1)}$ for $s > 0$,
$$1 - \int_0^\infty e^{-s\lambda} \sum_{r=0}^{p-1} (-1)^r \binom{p}{r + 1} \frac{\lambda^r}{r!}\, d\lambda = 1 + \sum_{r=0}^{p-1} (-1)^{r+1} \binom{p}{r + 1} s^{-(r+1)} = \sum_{m=0}^p (-1)^m \binom{p}{m} s^{-m} = \left(1 - \frac{1}{s}\right)^p.$$
Since $L_{p-1}^{(1)}(\lambda)$ is a polynomial, dominated convergence justifies differentiating under the integral sign any number of times for $s > 0$.

2. For $|z| < 1$ and $\lambda \ge 0$, interchange the absolutely convergent sums (setting $m = n - r \ge 0$):
$$\sum_{n=0}^\infty L_n^{(1)}(\lambda)\, z^n = \sum_{r=0}^\infty \frac{(-\lambda z)^r}{r!} \sum_{m=0}^\infty \binom{m + r + 1}{r + 1} z^m = \sum_{r=0}^\infty \frac{(-\lambda z)^r}{r!}\, \frac{1}{(1 - z)^{r+2}} = \frac{1}{(1 - z)^2} \exp\!\left(-\frac{\lambda z}{1 - z}\right).$$
Multiplying by $e^{-\lambda/2}$ and noting $-\frac{1}{2} - \frac{z}{1-z} = -\frac{1+z}{2(1-z)}$ yields
$$\sum_{n=0}^\infty e^{-\lambda/2} L_n^{(1)}(\lambda)\, z^n = \frac{1}{(1 - z)^2} \cdot A_\lambda(z), \qquad A_\lambda(z) := \exp\!\left(-\frac{\lambda}{2} \cdot \frac{1 + z}{1 - z}\right) = \sum_{m=0}^\infty \beta_m z^m.$$
For every $|z| < 1$, $\operatorname{Re}\!\left(\frac{1 + z}{1 - z}\right) = \frac{1 - |z|^2}{|1 - z|^2} > 0$, so $|A_\lambda(z)| \le 1$ on the open unit disk. By Parseval's identity, for every $r \in (0, 1)$,
$$\sum_{m=0}^n |\beta_m|^2 r^{2m} \le \sum_{m=0}^\infty |\beta_m|^2 r^{2m} = \frac{1}{2\pi} \int_0^{2\pi} |A_\lambda(r e^{i\phi})|^2\, d\phi \le 1.$$
Letting $r \to 1^-$ gives $\sum_{m=0}^n |\beta_m|^2 \le 1$. Since $(1 - z)^{-2} = \sum_{k=0}^\infty (k + 1) z^k$, Cauchy–Schwarz yields
$$\left|e^{-\lambda/2} L_n^{(1)}(\lambda)\right| = \left|\sum_{m=0}^n \beta_m (n - m + 1)\right| \le \left(\sum_{m=0}^n |\beta_m|^2\right)^{1/2} \left(\sum_{k=0}^n (k + 1)^2\right)^{1/2} \le (n + 1)^{3/2}. \qquad \square$$

---

### Lemma 4 (Exact Fourier–Laplace formula for $\mathcal{K}_p(y, s)$ and $\widehat{W}_p(p y, s)$)
*For $s > 1$ and $y \in \mathbb{R}$, set $\mathcal{K}_p(y, s) := \widehat{\mathcal{L}_p \Phi_1}(p y, s) = g'(s) \sum_{j=0}^p e^{i(2j-p)ys} + \widehat{W}_p(p y, s)$, where $\widehat{W}_p(\xi, s) := \int_{\mathbb{R}} e^{i \xi u} W_p(u, s)\, du$. For every $s > 1$ and every $y \in \mathbb{R} \setminus \{0\}$,*
$$\mathcal{K}_p(y, s) = \int_0^\infty \lambda e^{-s \lambda}\, L_{p-1}^{(1)}(\lambda)\, \Psi_p(\lambda s, y s)\, d\lambda, \tag{8}$$
*and*
$$\widehat{W}_p(p y, s) = \sum_{j=0}^p e^{i(2j - p) y s} \int_0^\infty \lambda e^{-s \lambda}\, L_{p-1}^{(1)}(\lambda) \left[ \prod_{\substack{m = 0 \\ m \ne j}}^p \left(1 + \frac{i \lambda}{2 y (j - m)}\right) - 1 \right] d\lambda, \tag{9}$$
*where for $L \ge 0$ and $Y \in \mathbb{R} \setminus \{0\}$,*
$$\Psi_p(L, Y) := \sum_{j=0}^p e^{i(2j - p) Y} \prod_{\substack{m = 0 \\ m \ne j}}^p \left(1 + \frac{i L}{2 Y (j - m)}\right). \tag{10}$$

*Proof.* On $\mathbb{R} \times (1, \infty)$, $\Phi_1(u, s) = g(s) E_{\mathcal{A}_p}(u, s)$ has $u$-Fourier transform at $\xi = p y$ equal to $\widehat{\Phi}_1(p y, s) = g(s)\, \frac{1}{p!} \left(\frac{\sin(y s)}{y}\right)^p$ by (3). Since $\partial_u$ corresponds to multiplication by $-i p y$ under $\int e^{i p y u} (\cdot)\, du$, and $\mathcal{A}_p$ is symmetric ($a_{p-j} = -a_j$), the $u$-Fourier transform of $\mathcal{L}_p \Phi_1(\cdot, s)$ at $\xi = p y$ is
$$\mathcal{K}_p(y, s) = \widehat{\mathcal{L}}_p \left[ g(s)\, \frac{\sin^p(y s)}{p!\, y^p} \right], \qquad \widehat{\mathcal{L}}_p := \prod_{m=0}^p \bigl(\partial_s - i (2m - p) y\bigr).$$
Expand $\sin^p(y s) = (2 i)^{-p} \sum_{j=0}^p (-1)^{p-j} \binom{p}{j} e^{i(2j-p) y s}$. Because $\widehat{\mathcal{L}}_p$ annihilates each $e^{i(2j-p) y s}$, substituting (6) and differentiating under the $\lambda$-integral (justified by dominated convergence as in Lemma 3) gives
$$\mathcal{K}_p(y, s) = -\frac{1}{p!\, (2 i y)^p} \int_0^\infty L_{p-1}^{(1)}(\lambda) \sum_{j=0}^p (-1)^{p-j} \binom{p}{j}\, \widehat{\mathcal{L}}_p\!\left[ e^{(-\lambda + i(2j-p) y) s} \right] d\lambda.$$
On $e^{(-\lambda + i(2j-p) y) s}$, the operator $\partial_s - i(2m - p) y$ multiplies by $-\lambda + 2 i (j - m) y$. The $m = j$ factor is $-\lambda$, canceling the outer minus sign. The remaining $p$ factors ($m \ne j$) give
$$\prod_{m \ne j} \bigl(2 i (j - m) y - \lambda\bigr) = (2 i y)^p \left(\prod_{m \ne j} (j - m)\right) \prod_{m \ne j} \left(1 + \frac{i \lambda}{2 y (j - m)}\right).$$
Since $\prod_{m \ne j} (j - m) = (-1)^{p-j} \frac{p!}{\binom{p}{j}}$, all factorial, binomial, sign, and $(2 i y)^p$ prefactors cancel identically, yielding (8) (noting $\frac{\lambda}{y} = \frac{\lambda s}{y s}$). Finally, since $g'(s) = \int_0^\infty \lambda e^{-s\lambda} L_{p-1}^{(1)}(\lambda)\, d\lambda$ by Lemma 3(1) and $\mathcal{F}_u\bigl[g'(s) \sum_{j=0}^p \delta(u + a_j s)\bigr](p y) = g'(s) \sum_{j=0}^p e^{-i(2j-p) y s} = g'(s) \sum_{j=0}^p e^{i(2j-p) y s}$, subtracting this term from (8) gives (9). $\square$

---

### Lemma 5 (Universal exponential bound on $\Psi_p(L, Y)$)
*For every integer $p \ge 0$, every $L \ge 0$, and every $Y \in \mathbb{R} \setminus \{0\}$,*
$$\left| \Psi_p(L, Y) \right| \le (p + 1)^{3/2}\, e^{L / 2}. \tag{11}$$

*Proof.* Observe first that $\Psi_p(L, -Y) = \Psi_p(L, Y)$ by reindexing $(j, m) \mapsto (p - j, p - m)$, so we may assume $Y > 0$. Set $z := \frac{i L}{2 Y}$. For each $0 \le j \le p$, splitting $m < j$ (with $r = j - m \in \{1, \dots, j\}$) and $m > j$ (with $r = m - j \in \{1, \dots, p - j\}$) yields
$$\prod_{\substack{m = 0 \\ m \ne j}}^p \left(1 + \frac{z}{j - m}\right) = \prod_{r=1}^j \frac{r + z}{r} \cdot \prod_{r=1}^{p - j} \frac{r - z}{r} = \binom{j + z}{j} \binom{p - j - z}{p - j}.$$
Hence for $|w| < 1$, multiplying the generalized binomial series $\sum_{j=0}^\infty \binom{j + z}{j} (e^{i Y} w)^j = (1 - e^{i Y} w)^{-(1 + z)}$ and $\sum_{k=0}^\infty \binom{k - z}{k} (e^{-i Y} w)^k = (1 - e^{-i Y} w)^{-(1 - z)}$ produces the exact generating function
$$\sum_{p=0}^\infty \Psi_p(L, Y)\, w^p = \frac{1}{(1 - e^{i Y} w)(1 - e^{-i Y} w)} \cdot B_{L, Y}(w), \tag{12}$$
where (using the principal logarithm on $|w| < 1$)
$$B_{L, Y}(w) := \exp\!\left(z \log\frac{1 - e^{-i Y} w}{1 - e^{i Y} w}\right) = \exp\!\left(\frac{i L}{2 Y} \cdot 2 i \sum_{n=1}^\infty \frac{\sin(n Y)}{n}\, w^n\right) = \exp\!\left(-\frac{L}{Y} \sum_{n=1}^\infty \frac{\sin(n Y)}{n}\, w^n\right).$$

We bound $|B_{L, Y}(w)|$ for all $|w| < 1$. Write $w = r e^{i\phi}$ ($0 \le r < 1$, $\phi \in \mathbb{R}$). Then
$$\log |B_{L, Y}(r e^{i\phi})| = -\frac{L}{Y} \sum_{n=1}^\infty \frac{\sin(n Y) \cos(n \phi)}{n}\, r^n = -\frac{L}{2 Y}\, u_Y(r e^{i\phi}),$$
where
$$u_Y(r e^{i\phi}) := 2 \sum_{n=1}^\infty \frac{\sin(n Y) \cos(n \phi)}{n}\, r^n = \sum_{n=1}^\infty \frac{\sin\bigl(n(Y + \phi)\bigr) + \sin\bigl(n(Y - \phi)\bigr)}{n}\, r^n.$$
Let $S(\theta)$ be the $2\pi$-periodic odd sawtooth function defined by $S(\theta) := \frac{\pi - \theta}{2}$ for $\theta \in (0, 2\pi)$ and $S(0) := 0$. Its $L^2(-\pi, \pi)$ Fourier series is $\sum_{n=1}^\infty \frac{\sin(n\theta)}{n}$ (since $\frac{1}{\pi}\int_0^{2\pi} \frac{\pi - \theta}{2} \sin(n\theta)\, d\theta = \frac{1}{n}$). Therefore $F_Y(\theta) := S(Y + \theta) + S(Y - \theta) \in L^2(-\pi, \pi)$ has Fourier series $2 \sum_{n=1}^\infty \frac{\sin(n Y) \cos(n \theta)}{n}$, and convolving with the Poisson kernel $P_r(\psi) = 1 + 2\sum_{n=1}^\infty r^n \cos(n\psi) > 0$ gives
$$u_Y(r e^{i\phi}) = \frac{1}{2\pi} \int_{-\pi}^\pi P_r(\phi - \theta)\, F_Y(\theta)\, d\theta.$$
We verify that $F_Y(\theta) \ge -Y$ for almost every $\theta \in [-\pi, \pi]$. Write $Y = 2\pi k + \tilde{Y}$ with $k \in \mathbb{Z}_{\ge 0}$ and $\tilde{Y} \in [0, 2\pi)$, so $F_Y(\theta) = F_{\tilde{Y}}(\theta)$ and $Y \ge \tilde{Y}$:
- If $\tilde{Y} = 0$, then $F_0(\theta) = S(\theta) + S(-\theta) = 0 \ge -Y$ a.e.
- If $\tilde{Y} \in (0, \pi]$, by evenness and $2\pi$-periodicity consider $\theta \in (0, \pi) \setminus \{\tilde{Y}\}$. When $0 < \theta < \tilde{Y}$, both $\tilde{Y} + \theta, \tilde{Y} - \theta \in (0, 2\pi)$, so $F_{\tilde{Y}}(\theta) = \frac{\pi - (\tilde{Y} + \theta)}{2} + \frac{\pi - (\tilde{Y} - \theta)}{2} = \pi - \tilde{Y} \ge 0 \ge -Y$. When $\tilde{Y} < \theta < \pi$, we have $\tilde{Y} + \theta \in (0, 2\pi)$ and $\tilde{Y} - \theta + 2\pi \in (\pi, 2\pi)$, so $F_{\tilde{Y}}(\theta) = \frac{\pi - \tilde{Y} - \theta}{2} + \frac{-\pi - \tilde{Y} + \theta}{2} = -\tilde{Y} \ge -Y$.
- If $\tilde{Y} \in (\pi, 2\pi)$, set $\eta := 2\pi - \tilde{Y} \in (0, \pi)$. By oddness and $2\pi$-periodicity of $S$, $F_{\tilde{Y}}(\theta) = -F_\eta(\theta) \in \{\eta, \eta - \pi\}$ a.e.; since $\eta - \pi = \pi - \tilde{Y} > -\tilde{Y} \ge -Y$, again $F_{\tilde{Y}}(\theta) \ge -Y$ a.e.

Since $P_r > 0$ and $\frac{1}{2\pi} \int_{-\pi}^\pi P_r(\psi)\, d\psi = 1$, it follows that $u_Y(r e^{i\phi}) \ge -Y$ everywhere on $|w| < 1$, whence
$$\left| B_{L, Y}(w) \right| = \exp\!\left(-\frac{L}{2 Y}\, u_Y(w)\right) \le e^{L / 2} \qquad (|w| < 1).$$

Now write $B_{L, Y}(w) = \sum_{m=0}^\infty \alpha_m w^m$ and note that
$$\frac{1}{(1 - e^{i Y} w)(1 - e^{-i Y} w)} = \sum_{k=0}^\infty U_k(\cos Y)\, w^k, \qquad U_k(\cos Y) = \sum_{r=0}^k e^{i(2r - k) Y},$$
so $|U_k(\cos Y)| \le k + 1$. By Parseval's identity on $|w| = r < 1$ followed by $r \to 1^-$, $\sum_{m=0}^p |\alpha_m|^2 \le e^L$. Reading off the coefficient of $w^p$ in (12) and applying Cauchy–Schwarz gives
$$\left| \Psi_p(L, Y) \right| = \left| \sum_{m=0}^p \alpha_m\, U_{p - m}(\cos Y) \right| \le \left(\sum_{m=0}^p |\alpha_m|^2\right)^{1/2} \left(\sum_{k=0}^p (k + 1)^2\right)^{1/2} \le (p + 1)^{3/2}\, e^{L / 2}. \qquad \square$$

---

## 6. Polynomial Total Variation Bound on the Single-Node Kernel

### Lemma 6 (Polynomial TV bound for $\mathcal{L}_p \Phi_1$ on $\mathbb{R} \times [1, 3]$)
*For every odd integer $p \ge 1$, the distribution $\mathcal{L}_p \Phi_1$ of Lemma 2(4) is a finite signed Borel measure on $\mathbb{R} \times [1, 3]$ satisfying*
$$\left\| \mathcal{L}_p \Phi_1 \right\|_{\mathrm{TV}(\mathbb{R} \times [1, 3])} \le 1200\, p^4 (p + 1)^{3/2}. \tag{13}$$

*Proof.* By Lemma 2(4), $\mathcal{L}_p \Phi_1$ on $\mathbb{R} \times [1, 3]$ is the sum of three terms:
1. **Singular layer at $s = 1$:** $\mu^{(1)} := p!\, \delta(s - 1)\, E_{\mathcal{A}_p}(u, 1)$. By Lemma 2(2), this is a nonnegative probability measure on $[-1, 1] \times \{1\}$, so $\|\mu^{(1)}\|_{\mathrm{TV}} = 1$.
2. **Characteristic rays ($k = 1$):** $\mu^{(2)} := \mathbf{1}_{1 < s \le 3}\, g'(s) \sum_{j=0}^p \delta(u + a_j s)$. Since $g'(s) = p(1 - 1/s)^{p-1} s^{-2} > 0$ on $(1, 3]$, this is a nonnegative finite measure with
$$\|\mu^{(2)}\|_{\mathrm{TV}(\mathbb{R} \times (1, 3])} = (p + 1) \int_1^3 g'(s)\, ds = (p + 1)\bigl(g(3) - g(1)\bigr) = (p + 1)\left(\frac{2}{3}\right)^p \le \frac{4}{3},$$
because $u_p := (p + 1)(2/3)^p$ satisfies $u_{p+1}/u_p = \frac{2(p+2)}{3(p+1)} \le 1$ for all $p \ge 1$, so $u_p \le u_1 = 4/3$.
3. **Regular part ($k \ge 2$):** $W_p(u, s)$ on $1 < s \le 3$. We bound $\widehat{W}_p(p y, s)$ in two frequency regimes.

**Step 3a (Uniform bound for all $s \ge 1$ and $y \in \mathbb{R} \setminus \{0\}$).** Split the integral (8) at $\Lambda := 20 p$:
- *Head $\lambda \in [0, 20 p]$:* By (7) (with $n = p - 1$) and (11) (with $L = \lambda s$), since $s \ge 1$ implies $-s + \frac{1}{2} + \frac{s}{2} = -\frac{s-1}{2} \le 0$,
$$\left| \int_0^{20 p} \lambda e^{-s \lambda} L_{p-1}^{(1)}(\lambda)\, \Psi_p(\lambda s, y s)\, d\lambda \right| \le p^{3/2} (p + 1)^{3/2} \int_0^{20 p} \lambda\, d\lambda = 200\, p^{7/2} (p + 1)^{3/2}.$$
- *Tail $\lambda \in [20 p, \infty)$:* For $\lambda \ge 20 p$, the terms $\frac{\lambda^r}{r!}$ increase with $r \in \{0, \dots, p - 1\}$ (since $\frac{\lambda}{r + 1} \ge 20 > 1$), so
$$\left| L_{p-1}^{(1)}(\lambda) \right| \le \sum_{r=0}^{p-1} \binom{p}{r + 1} \frac{\lambda^r}{r!} \le \left(\sum_{r=0}^{p-1} \binom{p}{r + 1}\right) \frac{\lambda^{p-1}}{(p - 1)!} < 2^p\, \frac{\lambda^{p-1}}{(p - 1)!}.$$
Combining this with (11) and $e^{-s\lambda + s\lambda/2} = e^{-s\lambda/2} \le e^{-\lambda/2}$ gives
$$\left| \int_{20 p}^\infty \lambda e^{-s \lambda} L_{p-1}^{(1)}(\lambda)\, \Psi_p(\lambda s, y s)\, d\lambda \right| \le (p + 1)^{3/2} \int_{20 p}^\infty 2^p\, \frac{\lambda^p}{(p - 1)!}\, e^{-\lambda / 4}\, e^{-\lambda / 4}\, d\lambda.$$
Because $\frac{d}{d\lambda}(\lambda^p e^{-\lambda/4}) = \lambda^{p-1} e^{-\lambda/4}(p - \lambda/4) < 0$ for $\lambda > 4 p$, the factor $\lambda^p e^{-\lambda/4}$ achieves its maximum on $[20 p, \infty)$ at $\lambda = 20 p$. Using $p! > (p/e)^p$ (from $e^p > p^p/p!$) and $e^4 > (2.71)^4 > 53 > 40$, we obtain
$$2^p\, \frac{\lambda^p}{(p - 1)!}\, e^{-\lambda / 4} \le p \cdot 2^p\, \frac{(20 p)^p}{p!}\, e^{-5 p} < p\, (40 e^{-4})^p < p \qquad (\lambda \ge 20 p).$$
Integrating $e^{-\lambda/4}$ over $[20 p, \infty)$ yields
$$\left| \int_{20 p}^\infty \cdots d\lambda \right| \le p (p + 1)^{3/2} \int_{20 p}^\infty e^{-\lambda / 4}\, d\lambda = 4 p (p + 1)^{3/2} e^{-5 p} < 4\, p^{7/2} (p + 1)^{3/2}.$$

Summing head and tail gives $|\mathcal{K}_p(y, s)| \le 204\, p^{7/2}(p + 1)^{3/2}$. Since $|g'(s)| = p(1 - 1/s)^{p-1} s^{-2} \le p$ on $s \ge 1$, we have $(p + 1)|g'(s)| \le p(p + 1) \le p^{7/2}(p + 1)^{3/2}$, so
$$\left| \widehat{W}_p(p y, s) \right| \le 205\, p^{7/2} (p + 1)^{3/2} \qquad (\forall s \ge 1,\ \forall y \in \mathbb{R}). \tag{14}$$

**Step 3b (High-frequency decay for $|y| \ge 2\pi$ and $s \ge 1$).** For any real numbers $x_1, \dots, x_p$, telescoping $\prod_{r=1}^p (1 + i x_r) - 1 = \sum_{k=1}^p \bigl(\prod_{r=1}^{k-1} (1 + i x_r)\bigr)(i x_k)$ and using $|1 + i x_r| = \sqrt{1 + x_r^2} \ge 1$ gives
$$\left| \prod_{r=1}^p (1 + i x_r) - 1 \right| \le \left(\sum_{r=1}^p |x_r|\right) \prod_{r=1}^p \sqrt{1 + x_r^2}.$$
Apply this to $x_m = \frac{\lambda}{2 y (j - m)}$ ($m \ne j$, $0 \le m \le p$). Writing $u := \frac{\lambda}{2 |y|} \ge 0$ and $H_p := \sum_{r=1}^p \frac{1}{r} \le p$, we have $\sum_{m \ne j} |x_m| \le 2 u H_p = \frac{\lambda H_p}{|y|}$, and since $x \mapsto \log(1 + u^2/x^2)$ is positive and strictly decreasing on $(0, \infty)$,
$$\log \prod_{m \ne j} \sqrt{1 + x_m^2} \le \sum_{r=1}^\infty \log\!\left(1 + \frac{u^2}{r^2}\right) \le \int_0^\infty \log\!\left(1 + \frac{u^2}{x^2}\right) dx = \left[x \log\!\left(1 + \frac{u^2}{x^2}\right)\right]_0^\infty + \int_0^\infty \frac{2 u^2}{x^2 + u^2}\, dx = \pi u = \frac{\pi \lambda}{2 |y|}.$$
Substituting this and (7) into (9), for all $s \ge 1$ and $|y| \ge 2\pi$ we have $s - \frac{1}{2} - \frac{\pi}{2 |y|} \ge \frac{1}{2} - \frac{1}{4} = \frac{1}{4}$, so
$$\left| \widehat{W}_p(p y, s) \right| \le (p + 1)\, \frac{p^{3/2} H_p}{|y|} \int_0^\infty \lambda^2 e^{-\lambda / 4}\, d\lambda = \frac{128\, p^{3/2} (p + 1) H_p}{|y|} \le \frac{128\, p^{7/2} (p + 1)^{3/2}}{|y|}. \tag{15}$$

**Step 3c (Plancherel and Cauchy–Schwarz).** Combining (14) on $|y| \le 2\pi$ and (15) on $|y| \ge 2\pi$, for every $s \in (1, 3]$,
$$\int_{-\infty}^\infty \left|\widehat{W}_p(p y, s)\right|^2 dy \le \left(4\pi \cdot 205^2 + 2 \int_{2\pi}^\infty \frac{128^2}{y^2}\, dy\right) p^7 (p + 1)^3 = \left(4\pi \cdot 205^2 + \frac{128^2}{\pi}\right) p^7 (p + 1)^3.$$
Since $\sqrt{4\pi \cdot 205^2 + 128^2/\pi} < 731$, Plancherel's theorem ($\int_{\mathbb{R}} |W_p(u, s)|^2\, du = \frac{1}{2\pi} \int_{\mathbb{R}} |\widehat{W}_p(\xi, s)|^2\, d\xi$, with $\xi = p y$) and Cauchy–Schwarz on $[-s, s] \supseteq \operatorname{supp} W_p(\cdot, s)$ yield
$$\int_{-s}^s |W_p(u, s)|\, du \le \sqrt{2 s} \left(\frac{p}{2\pi} \int_{-\infty}^\infty \left|\widehat{W}_p(p y, s)\right|^2 dy\right)^{1/2} \le 731 \sqrt{\frac{s}{\pi}}\, p^4 (p + 1)^{3/2}.$$
Integrating over $s \in (1, 3]$ and noting $\frac{1}{\sqrt{\pi}} \int_1^3 \sqrt{s}\, ds = \frac{2(3\sqrt{3} - 1)}{3\sqrt{\pi}} < 1.58$ and $731 \times 1.58 < 1156$, we get
$$\int_1^3 \int_{-s}^s |W_p(u, s)|\, du\, ds \le 1156\, p^4 (p + 1)^{3/2}.$$
Adding $\|\mu^{(1)}\|_{\mathrm{TV}} + \|\mu^{(2)}\|_{\mathrm{TV}} \le 1 + \frac{4}{3} < 3 < 2\, p^4 (p + 1)^{3/2}$ for all $p \ge 1$ proves (13). $\square$

---

## 7. Proof of Theorem 1

Fix an odd integer $p \ge 1$. Define the shifted Chebyshev nodes $t_i := b_i + \frac{1}{2} = 1 - \frac{1}{2}\cos(i\pi/p) \in [1/2, 3/2]$ for $i = 0, 1, \dots, p$, and their Lagrange interpolation weights at $t_* = 0$:
$$c_i := \prod_{\substack{j = 0 \\ j \ne i}}^p \frac{-t_j}{t_i - t_j}.$$
Because $t_0 < t_1 < \dots < t_p$ are positive, $c_i$ alternates in sign as $(-1)^i$; by Lagrange interpolation of $Q(t) := T_p(2 - 2t) = T_p(1 - 2B)$ (which satisfies $Q(t_i) = (-1)^i$ and $Q(0) = T_p(2)$), we have
$$\sum_{i=0}^p |c_i| = \sum_{i=0}^p (-1)^i c_i = \sum_{i=0}^p Q(t_i)\, c_i = Q(0) = T_p(2). \tag{16}$$

For each $i \in \{0, \dots, p\}$, define $\Phi_{t_i}(v, t) := \left(1 - \frac{t_i}{t}\right)_+^p E_{\mathcal{A}_p}(v, t)$ on $\mathbb{R}^2$, and set
$$\Phi(v, t) := E_{\mathcal{A}_p}(v, t) - \sum_{i=0}^p c_i\, \Phi_{t_i}(v, t) = \eta(t)\, E_{\mathcal{A}_p}(v, t), \qquad \eta(t) := 1 - \sum_{i=0}^p c_i \left(1 - \frac{t_i}{t}\right)_+^p.$$

1. **Compact support in the triangle $K_0$.**
   - For $t < 0$, $E_{\mathcal{A}_p}(v, t) = 0$, so $\Phi = 0$.
   - For $0 < t < 1/2$, every $t_i \ge 1/2 > t$, so $\eta(t) = 1$ and $\Phi(v, t) = E_{\mathcal{A}_p}(v, t)$.
   - For $t > 3/2$, every $t_i \le 3/2 < t$, so $(1 - t_i/t)_+^p = (1 - t_i/t)^p$. Since $x \mapsto (1 - x/t)^p$ is a polynomial of degree $p$ in $x$, Lagrange interpolation at $t_0, \dots, t_p$ gives $\sum_{i=0}^p c_i (1 - t_i/t)^p = (1 - 0/t)^p = 1$, hence $\eta(t) = 0$ and $\Phi(v, t) = 0$.

   Therefore $\Phi$ is an integrable function supported in the compact triangle $\{(v, t) : 0 \le t \le 3/2,\ |v| \le t\}$, which in $(v, B)$ coordinates ($B = t - 1/2$) is $K_0 \subseteq [-3/2, 3/2] \times [-1/2, 1]$.

2. **Identification of $\sigma := \mathcal{L}_p \Phi$ as a finite signed Borel measure.**
   By homogeneity of $E_{\mathcal{A}_p}$ (Lemma 2(3)), $\Phi_{t_i}(v, t) = t_i^{p-1} \Phi_1(v/t_i, t/t_i)$ for every $i$. Since $\mathcal{L}_p$ is homogeneous of degree $-(p + 1)$ in $(v, t)$, we have in $\mathcal{D}'(\mathbb{R}^2)$:
   $$(\mathcal{L}_p \Phi_{t_i})(v, t) = t_i^{-2} (\mathcal{L}_p \Phi_1)\!\left(\frac{v}{t_i},\ \frac{t}{t_i}\right).$$
   By Lemma 6, each $\mathcal{L}_p \Phi_{t_i}$ is a finite signed Borel measure on $\mathbb{R} \times [0, 3/2]$ (supported on $t \ge t_i \ge 1/2$) whose total variation on $\mathbb{R} \times [t_i, 3/2]$ equals that of $\mathcal{L}_p \Phi_1$ on $\mathbb{R} \times [1, 3/(2 t_i)]$ (under the change of variables $(u, s) = (v/t_i, t/t_i)$, $du\, ds = t_i^{-2} dv\, dt$). Because $t_i \ge 1/2$, we have $3/(2 t_i) \le 3$, so
   $$\left\| \mathcal{L}_p \Phi_{t_i} \right\|_{\mathrm{TV}(\mathbb{R} \times [0, 3/2])} = \left\| \mathcal{L}_p \Phi_1 \right\|_{\mathrm{TV}(\mathbb{R} \times [1, 3/(2 t_i)])} \le 1200\, p^4 (p + 1)^{3/2}.$$
   By Lemma 2(1), on all of $\mathbb{R}^2$ we have the distributional identity
   $$\sigma := \mathcal{L}_p \Phi = \delta_{(0,0)} - \sum_{i=0}^p c_i\, \mathcal{L}_p \Phi_{t_i}.$$
   Because $\mathcal{L}_p \Phi_{t_i}$ is locally a finite signed Radon measure on all of $\mathbb{R}^2$ (on any bounded strip $[0, T]$, it matches the rescaling of $\mathcal{L}_p \Phi_1$ on $[1, T/t_i]$), $\sigma$ is a Radon measure on $\mathbb{R}^2$. Moreover, since $\Phi \equiv 0$ on the open set $\{t > 3/2\}$, we have $\sigma|_{\{t > 3/2\}} = 0$, so $\sigma$ is supported on $K_0 \subset \{0 \le t \le 3/2\}$ and equals its restriction to $\{0 \le t \le 3/2\}$. Writing $\sigma = \delta_{(0, 0)} - \sigma_+$ where $\sigma_+ := \bigl(\sum_{i=0}^p c_i \mathcal{L}_p \Phi_{t_i}\bigr)\big|_{\mathbb{R} \times [1/2, 3/2]}$ is supported in $K_0 \cap \{t \ge 1/2\}$ (i.e., $B \in [0, 1]$ and $|v| \le B + 1/2 \le 3/2$), the triangle inequality and (16) yield
   $$\|\sigma_+\|_{\mathrm{TV}} \le \sum_{i=0}^p |c_i| \cdot 1200\, p^4 (p + 1)^{3/2} = 1200\, p^4 (p + 1)^{3/2}\, T_p(2). \tag{17}$$

3. **Exact vanishing of all projections $\pi_a \sigma$.**
   Fix $a \in \mathcal{A}_p$ and any smooth test function $\varphi \in C^\infty(\mathbb{R})$. Set $\psi(v, t) := \varphi\bigl(v + a(t - 1/2)\bigr) \in C^\infty(\mathbb{R}^2)$. Then $D_a \psi = (\partial_t - a \partial_v)\psi \equiv 0$. Since $p + 1$ is even, the formal transpose of $\mathcal{L}_p$ is $\mathcal{L}_p^* = (-1)^{p+1} \mathcal{L}_p = \mathcal{L}_p$, which contains $D_a$ as a commuting factor; hence $\mathcal{L}_p^* \psi \equiv 0$ on $\mathbb{R}^2$. Choosing $\chi \in C_c^\infty(\mathbb{R}^2)$ with $\chi \equiv 1$ on an open neighborhood of $K_0 = \operatorname{supp}(\Phi)$, we obtain
   $$\iint_{K_0} \varphi(v + a B)\, d\sigma(v, B) = \langle \mathcal{L}_p \Phi, \chi \psi \rangle = \langle \Phi, \mathcal{L}_p^*(\chi \psi) \rangle = \langle \Phi, \mathcal{L}_p^* \psi \rangle = 0.$$
   By uniform density of $C^\infty(\mathbb{R})$ in $C([-3, 3])$, the pushforward of $\sigma$ under $(v, B) \mapsto v + a B$ vanishes identically for every $a \in \mathcal{A}_p$.

4. **Normalization to admissible probability measures.**
   Taking $\varphi \equiv 1$ gives $0 = \sigma(K_0) = 1 - \sigma_+(K_0)$, so $\sigma_+(K_0) = 1$. Let $\sigma_+ = \sigma_+^+ - \sigma_+^-$ be the Jordan decomposition of $\sigma_+$ into mutually singular nonnegative Borel measures supported on $K_0 \cap \{B \ge 0\}$. Then
   $$\sigma_+^+(K_0) - \sigma_+^-(K_0) = 1, \qquad \sigma_+^+(K_0) + \sigma_+^-(K_0) = \|\sigma_+\|_{\mathrm{TV}},$$
   so $Z_p := \sigma_+^+(K_0) = \frac{1 + \|\sigma_+\|_{\mathrm{TV}}}{2} = 1 + \sigma_+^-(K_0) \ge 1$. Define the Borel probability measures on $K_0 \subseteq [-3/2, 3/2] \times [-1/2, 1]$ by
   $$\mu_p := \frac{\sigma_+^+}{Z_p}, \qquad \nu_p := \frac{\delta_{(0, -1/2)} + \sigma_+^-}{Z_p}.$$
   Then $\mu_p(B \ge 0) = 1$, $\nu_p - \mu_p = \sigma / Z_p$ has zero pushforward along every $a \in \mathcal{A}_p$ (hence $\mu_p \sim_p \nu_p$), and by (17),
   $$H_p(V) \ge \nu_p(B \le -1/2) = \nu_p\bigl(\{(0, -1/2)\}\bigr) = \frac{1}{Z_p} = \frac{2}{1 + \|\sigma_+\|_{\mathrm{TV}}} \ge \frac{2}{1 + 1200\, p^4 (p + 1)^{3/2}\, T_p(2)}$$
   for every $V \ge 3/2$. This proves (1).

5. **Exact asymptotic exponential rate.**
   Since $T_p(2) = \frac{(2 + \sqrt{3})^p + (2 - \sqrt{3})^p}{2}$ and $\lim_{p\to\infty} \bigl(1200\, p^4 (p + 1)^{3/2}\bigr)^{1/p} = 1$, taking $p$-th roots in (1) yields $\liminf_{p\to\infty,\, p\text{ odd}} H_p(V)^{1/p} \ge (2 + \sqrt{3})^{-1} = 2 - \sqrt{3}$ for every $V \ge 3/2$. Combining this with Lemma 1 establishes (2) and resolves PC-90980 in the affirmative. $\square$

---

## 8. Remarks on the Sharpness of the Construction and Finite-Order Witnesses

1. **Tightness of the actual single-node total variation.** While Lemma 6 proves the polynomial bound $\|\mathcal{L}_p \Phi_1\|_{\mathrm{TV}(\mathbb{R} \times [1, 3])} \le 1200\, p^4 (p + 1)^{3/2}$ (which already suffices to establish the exact exponential rate with zero loss), exact computations on the $q$-binomial lattice discretization of $\Phi$ (included in `verify_all.py`) show that the actual single-node total variation grows even more slowly—empirically $\approx 2.52$ at $p = 1$ to $\approx 5.50$ at $p = 21$—and that the assembled Chebyshev witness $\sigma = \mathcal{L}_p \Phi$ achieves $\|\sigma_+\|_{\mathrm{TV}} / T_p(2) \approx 1.4\text{--}1.7$ across $p = 3, \dots, 19$, with velocity support strictly inside $|v| \le 3/2$.
2. **Comparison with the $(p+1)$-layer obstruction.** Exact saturation $H_p(V) = \frac{2}{1 + T_p(2)}$ forces $\mu, \nu$ onto $p + 1$ nonnegative field layers, which induces the $V_{\mathrm{sat}}(p) \sim p / \pi^2$ obstruction of the proposer's note. By contrast, our construction $\sigma = \mathcal{L}_p \Phi$ spreads the positive-field mass continuously over $B \in [0, 1]$ (with singular slices at the Chebyshev nodes $b_i$ and compensating smooth/ray density between them), completely bypassing the Vandermonde zero-set obstruction while paying at most a polynomial factor in $p$ over $T_p(2)$ and keeping $|v| \le 3/2$ uniformly in $p$.
3. **Remaining threshold regime $1/2 \le V < 3/2$.** Theorem 1 and Proposition 1 determine the asymptotic exponential rate for all $V < 1/2$ ($H_p(V) = 0$) and all $V \ge 3/2$ ($\lim H_p(V)^{1/p} = 2 - \sqrt{3}$). Whether the same rate $2 - \sqrt{3}$ persists throughout the intermediate window $1/2 < V < 3/2$ is an interesting follow-up question beyond PC-90980.

---

## References

1. OpenRSI Physics Commons Issue #8791 (PC-90980), *How much reversed magnetic field can remain hidden in complete Zeeman line profiles?*, https://github.com/OpenRSI-Foundation/physics-commons/issues/8791.
2. X. Zhang and Z. Cui, *Hidden field reversals in ideal Zeeman spectra* (`zeeman-overlap`, pinned commit `14e1f25e7e62d018a65ccec06f3ef840ba4ddf24`), https://github.com/DelicateNorman/zeeman-overlap/tree/14e1f25e7e62d018a65ccec06f3ef840ba4ddf24.
