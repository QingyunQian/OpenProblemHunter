# Global stripe optimality at the transverse threshold with a weighted endpoint argument

The linked file is a retrospective summary. No fuller publishable export of the discovery session is present in the materials available for this revision. The verification output records a reproducibility check only.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9868#issuecomment-8114310429) identifies the failed smoothing step at a cone tip and the need to control zero slope.

**Problem:** Physics Commons **PC-90993** (GitHub Issue `#8937`: *"Does a stripe optimize tracer dispersion all the way to its transverse instability?"*).
**Answer:** **YES.** For every elliptic parameter $m \in (0, 1)$, the 1D stripe $U_*(x) = (\operatorname{dn}^2(x \mid m) - R(m))/\sqrt{S(m)}$ is a global maximizer at the exact transverse instability threshold $c = c_*(m)$, i.e., $c_{\mathrm{g}}(m) = c_*(m)$ for all $m \in (0, 1)$.

---

## 1. Statement and Proof Architecture

For $m \in (0, 1)$, let $K = K(m) = \int_0^{\pi/2} (1 - m\sin^2\theta)^{-1/2}\,d\theta$ and $E = E(m) = \int_0^{\pi/2} (1 - m\sin^2\theta)^{1/2}\,d\theta$ be the complete elliptic integrals of the first and second kind, and set
$$
h = 1 - m, \qquad \omega = 2 - m, \qquad R = \frac{E}{K}, \qquad M_2 = \frac{2\omega R - h}{3}, \qquad S = M_2 - R^2,
$$
$$
q = 2\sqrt{S}, \qquad \lambda = \omega - 2R, \qquad c_*(m) = 2 - m + 2\sqrt{1 - m + m^2}.
$$
Let $\mathbb{T}_{2K} \times \mathbb{T}_{2\pi} = (\mathbb{R}/2K\mathbb{Z}) \times (\mathbb{R}/2\pi\mathbb{Z})$ with normalized mean $\langle F \rangle := \frac{1}{4\pi K}\int_0^{2K}\int_0^{2\pi} F(x, y)\,dy\,dx$, and let $\langle \cdot \rangle_x$, $\langle \cdot \rangle_y$ denote the normalized 1D averages over $\mathbb{T}_{2K}$ and $\mathbb{T}_{2\pi}$, respectively.

**Main Theorem.** *For every $m \in (0, 1)$ and every real periodic function $f \in H^1_{\mathrm{per}}(\mathbb{T}_{2K} \times \mathbb{T}_{2\pi})$,*
$$
\langle f_x^2 + c_*(m) f_y^2 + \lambda(m) f^2 \rangle \;\ge\; 2\sqrt{S(m)}\sqrt{\langle f^4 \rangle - \langle f^2 \rangle^2}. \tag{M}
$$
*Equivalently, $\lambda_{\max}(\partial_x^2 + c_*(m)\partial_y^2 + q(m) U) \le \lambda(m)$ for every periodic shear $U$ with $\langle U \rangle = 0$ and $\langle U^2 \rangle = 1$, with equality attained by the 1D stripe $U_*(x) = (d(x)^2 - R)/\sqrt{S}$, where $d(x) = \operatorname{dn}(x \mid m)$.*

### Proof Architecture

The proof is completely self-contained and proceeds in four modular stages:

1. **Exact 2D-to-1D $y$-RMS Reduction (Section 2).** Factoring any smooth positive trial function $f(x, y) = g(x) u(x, y)$ with $g(x) = \sqrt{\langle f(x, \cdot)^2 \rangle_y}$ and expanding $u(x, y) = \sum_{k \in \mathbb{Z}} v_k(x) e^{iky}$ yields an exact kinetic-energy decomposition with zero loss. Combined with the 1D Circle Lemma (Theorem 1), the full 2D inequality (M) reduces to a mode-by-mode 1D spectral condition for every $k \ge 1$.
2. **Theorem 1 — Sharp 1D Circle Lemma (Section 3).** For every real $h \in H^1_{\mathrm{per}}(\mathbb{T}_{2\pi})$ and $\gamma = \frac{53}{20} = 2.65 < \frac{8}{3}$,
   $$
   \langle h^4 \rangle_y - \langle h^2 \rangle_y^2 \;\le\; \langle h^2 \rangle_y\Big[(4 - \gamma)\big(\langle h^2 \rangle_y - \langle h \rangle_y^2\big) + \gamma \langle h_y^2 \rangle_y\Big].
   $$
   Proved via an exact quartic Fourier expansion, exact 24-term rational AM-GM diagonal-scaling certificates for the off-diagonal Toeplitz forms $\langle \cos(dy) w^2 \rangle_y$ ($d = 1, 2$), symmetric Fourier Cauchy–Schwarz for $\langle w^4 \rangle_y$, and a rigorous `mpmath.iv` mean-value branch-and-bound (`verify_all.py`, Part 2).
3. **Theorem 2 — Higher Transverse Modes $k \ge 2$ via Exact Elliptic Bogomolny (Section 4, 100% Pure Analytic).** We prove the standalone exact 1D Bogomolny stripe inequality: for every $m \in (0, 1)$ and every $g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$ with $\|g\|_\infty = 1$,
   $$
   A_1(g) - B_1(g) \;\ge\; S(m),
   $$
   where $A_1(g) := \langle g_x^2 + \lambda g^2 \rangle_x$ and $B_1(g) := \langle g^4 \rangle_x - \langle g^2 \rangle_x^2$. This 15-line pure-calculus theorem simultaneously yields 1D optimality $A_1(g) \ge 2\sqrt{S B_1(g)}$ (by AM-GM) and closes all higher transverse modes $k \ge 2$ for every $m \in (0, 1)$ whenever $\gamma < \frac{8}{3}$ — with zero computer assistance.
4. **Theorem 3 — First Transverse Mode $k = 1$ via Exact Hamiltonian Wronskian Rigidity (Section 5).** The remaining $k = 1$ condition is equivalent to the exact 1D coupled system inequality
   $$
   \langle g_x^2 + \lambda g^2 + g^2(v_x^2 + c_*(m) v^2) \rangle_x \;\ge\; 2\sqrt{S(m)}\sqrt{B_1(g) + 4\langle g^4 v^2 \rangle_x}.
   $$
   Assuming for contradiction a nontrivial global maximizer $(g, v)$ at $c = c_{\mathrm{g}}^{(1\mathrm{D})} > c_*(m)$, we prove $C^\infty$ regularity and strict positivity $g > 0, v > 0$, establish $N := \langle g^2 \rangle_x \le R(m)$ via a self-contained fixed-$L^2$-norm minimization, and show an exact $N^2$-cancellation giving $6\Gamma > 24 c N_v > 0$. Applying an exact SymPy-verified Neutral-Mode Wronskian identity to $z = v/\phi$ with $\phi(g) = (A + g^2)/g$ and $A = (c - 3\tilde\omega)/6$ eliminates Case 1 ($A \ge 0$) in 3 lines of algebra ($k = 3 - 12 A/c$) and eliminates Case 2 ($A < 0$, arbitrary number of bumps $n \ge 1$) via a 4-line zero-bump-counting global bound and exact closed-form antiderivatives (`1/12` and `1/60`), certified rigorously over all $(\tilde c, \tau) \in (2, 3) \times (0, 1)$ by analytic edge bounds plus 233 `mpmath.iv` boxes (`verify_all.py`, Part 4).

---

## 2. Exact 2D-to-1D $y$-RMS Reduction

First approximate a real periodic $f$ by smooth real periodic functions in $H^1$, hence in $L^4$ by the two-dimensional Sobolev embedding. For each smooth approximant $u$ use $\sqrt{u^2+\varepsilon^2}$. Its Dirichlet terms do not exceed those of $u$ and the relevant moments converge as $\varepsilon\downarrow0$. It therefore suffices to prove (M) for smooth strictly positive functions.

Define the $y$-RMS profile $g \in C^\infty_{\mathrm{per}}(\mathbb{T}_{2K})$ and normalized angular profile $u \in C^\infty_{\mathrm{per}}(\mathbb{T}_{2K} \times \mathbb{T}_{2\pi})$ by
$$
g(x) := \sqrt{\langle f(x, \cdot)^2 \rangle_y} > 0, \qquad u(x, y) := \frac{f(x, y)}{g(x)}, \qquad \langle u(x, \cdot)^2 \rangle_y \equiv 1.
$$
Differentiating $\langle u(x, \cdot)^2 \rangle_y \equiv 1$ in $x$ gives $\langle u u_x \rangle_y \equiv 0$. Since $f_x = g_x u + g u_x$ and $f_y = g u_y$, the cross term $2 g g_x \langle u u_x \rangle_y$ vanishes identically:
$$
\langle f_x^2 + c_* f_y^2 + \lambda f^2 \rangle = A_1(g) + \langle g^2 (u_x^2 + c_* u_y^2) \rangle,
$$
where $A_1(g) := \langle g_x^2 + \lambda g^2 \rangle_x$ and $B_1(g) := \langle g^4 \rangle_x - \langle g^2 \rangle_x^2$. Expand $u$ in $y$-Fourier modes:
$$
u(x, y) = \sum_{k \in \mathbb{Z}} v_k(x) e^{iky}, \qquad v_{-k} = \overline{v_k}, \qquad \sum_{k \in \mathbb{Z}} |v_k(x)|^2 \equiv 1.
$$
By Parseval in $y$ (discarding the nonnegative $k = 0$ gradient term $\langle g^2 (v_0')^2 \rangle_x \ge 0$),
$$
\langle g^2 (u_x^2 + c_* u_y^2) \rangle \;\ge\; \sum_{k \ne 0} E_k, \qquad E_k := \langle g^2 (|v_k'|^2 + c_* k^2 |v_k|^2) \rangle_x.
$$
For the fourth moment, note that $\langle f^2 \rangle = \langle g^2 \rangle_x$ and $\langle f^4 \rangle = \langle g^4 \langle u^4 \rangle_y \rangle_x$, so
$$
\langle f^4 \rangle - \langle f^2 \rangle^2 = B_1(g) + \Big\langle g^4 \big(\langle u^4 \rangle_y - 1\big) \Big\rangle_x.
$$
Applying Theorem 1 (Section 3) pointwise in $x$ to $h(y) = u(x, y)$ (which has $\langle h^2 \rangle_y = 1$, $\langle h^2 \rangle_y - \langle h \rangle_y^2 = \sum_{k \ne 0} |v_k|^2$, and $\langle h_y^2 \rangle_y = \sum_{k \ne 0} k^2 |v_k|^2$) yields, for $\gamma = \frac{53}{20}$,
$$
\langle f^4 \rangle - \langle f^2 \rangle^2 \;\le\; B_1(g) + \sum_{k \ne 0} W_k, \qquad W_k := (4 - \gamma + \gamma k^2)\langle g^4 |v_k|^2 \rangle_x.
$$
For each integer $k \ge 1$, define the Rayleigh quotient supremum (for fixed nonzero $g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$):
$$
\mu_k(g) := \sup_{\substack{v \in H^1_{\mathrm{per}}(\mathbb{T}_{2K}) \\ v \not\equiv 0}} \frac{(4 - \gamma + \gamma k^2)\langle g^4 v^2 \rangle_x}{\langle g^2(v_x^2 + c_*(m) k^2 v^2) \rangle_x}.
$$
Setting $E := \sum_{k \ne 0} E_k \ge 0$ and $\mu_{\max}(g) := \sup_{k \ge 1} \mu_k(g)$, we have $\sum_{k \ne 0} W_k \le \mu_{\max}(g) E$ (treating real and imaginary parts of $v_k$ separately). Thus (M) follows from
$$
\big(A_1(g) + E\big)^2 - 4 S(m)\big(B_1(g) + \mu_{\max}(g) E\big) \;\ge\; 0 \qquad \forall E \ge 0.
$$
This quadratic in $E$ equals $E^2 + 2(A_1(g) - 2 S \mu_{\max}(g)) E + (A_1(g)^2 - 4 S B_1(g))$. Given 1D optimality $A_1(g)^2 \ge 4 S B_1(g)$ (proved independently in Section 4), its minimum over $E \ge 0$ is nonnegative if and only if
$$
2 S(m)\,\mu_k(g) \;\le\; A_1(g) + \sqrt{A_1(g)^2 - 4 S(m) B_1(g)} \qquad \forall k \ge 1,\;\forall g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K}). \tag{R}
$$
Indeed, if $2 S \mu_{\max} \le A_1$ then all coefficients of the quadratic are nonnegative; if $2 S \mu_{\max} > A_1$ then its minimum over $E \ge 0$ is $A_1^2 - 4 S B_1 - (2 S \mu_{\max} - A_1)^2 \ge 0 \iff 2 S \mu_{\max} - A_1 \le \sqrt{A_1^2 - 4 S B_1}$.

Notice the exact dichotomy in (R):
- For **$k \ge 2$**, $\mu_k(g) \le \frac{4 - \gamma + \gamma k^2}{c_* k^2}\|g\|_\infty^2 \le \frac{4 + 3\gamma}{4 c_*}\|g\|_\infty^2$ (since $(4 - \gamma + \gamma k^2)/k^2 = \gamma + (4-\gamma)/k^2$ decreases in $k$ for $\gamma < 4$). This is closed purely analytically by **Theorem 2** (Section 4).
- For **$k = 1$**, the factor $4 - \gamma + \gamma(1)^2 = 4$ is independent of $\gamma$, and condition (R) for $k = 1$ is equivalent (by reversing the $E \ge 0$ minimization above!) to the exact 1D Master Inequality:
  $$
  \langle g_x^2 + \lambda g^2 + g^2(v_x^2 + c_*(m) v^2) \rangle_x \;\ge\; 2\sqrt{S(m)}\sqrt{B_1(g) + 4\langle g^4 v^2 \rangle_x}. \tag{1D-M}
  $$
  This is proved for all $m \in (0, 1)$ by **Theorem 3** (Section 5).

---

## 3. Theorem 1: Sharp 1D Circle Lemma ($\gamma = 53/20 = 2.65$)

**Theorem 1.** *For $\gamma = \frac{53}{20} = 2.65 < \frac{8}{3}$ and every real $h \in H^1_{\mathrm{per}}(\mathbb{T}_{2\pi})$,*
$$
\langle h^4 \rangle_y - \langle h^2 \rangle_y^2 \;\le\; \langle h^2 \rangle_y \Big[(4 - \gamma)\big(\langle h^2 \rangle_y - \langle h \rangle_y^2\big) + \gamma \langle h_y^2 \rangle_y\Big]. \tag{C}
$$

*Proof.* The case $h \equiv 0$ is trivial. By homogeneity, normalize $\langle h^2 \rangle_y = 1$. Translating $y$ and replacing $h$ by $-h$ if necessary, we may write
$$
h(y) = a + z_1(y) + w(y), \qquad z_1(y) := \sqrt{2s}\cos y, \qquad a \ge 0,\; s \ge 0,
$$
where $w \in H^1_{\ge 2} := \{w \in H^1_{\mathrm{per}}(\mathbb{T}_{2\pi}) : \langle w \rangle_y = \langle w\cos y \rangle_y = \langle w\sin y \rangle_y = 0\}$. Let $u := \langle w^2 \rangle_y \ge 0$, so $a^2 + s + u = 1$, and define
$$
T := \langle w_y^2 \rangle_y - \langle w^2 \rangle_y = \sum_{|k| \ge 2} (k^2 - 1)|c_k|^2 \;\ge\; 3u,
$$
where $w(y) = \sum_{|k| \ge 2} c_k e^{iky}$ with $c_{-k} = \overline{c_k}$. The right-hand side of (C) equals $(4 - \gamma)(s + u) + \gamma(s + u + T) = 4(s + u) + \gamma T$. If $T = 0$, then $w \equiv 0$, $u = 0$, and $\langle h^4 \rangle_y - 1 - 4s = -\frac{7}{2}s^2 \le 0$. Assume therefore $T > 0$ (hence $u > 0$).

Expanding $\langle (a + z_1 + w)^4 \rangle_y$ using $\langle z_1^2 \rangle_y = s$, $\langle z_1^3 \rangle_y = 0$, $\langle z_1^4 \rangle_y = \frac{3}{2}s^2$, $z_1^2 = s(1 + \cos 2y)$, $z_1^3 = (2s)^{3/2}(\frac{3}{4}\cos y + \frac{1}{4}\cos 3y)$, and $a^2 = 1 - s - u$ yields the exact identity (verified symbolically in `verify_all.py`, Part 1A):
$$
\begin{aligned}
\langle h^4 \rangle_y - 1 - 4(s + u)
&= -\Big(\frac{7}{2}s^2 + 4su + 5u^2\Big) + 12 a s \langle w\cos 2y \rangle_y + (2s)^{3/2}\langle w\cos 3y \rangle_y \\
&\quad + 12 a\sqrt{2s}\langle \cos(y) w^2 \rangle_y + 6s\langle \cos(2y) w^2 \rangle_y + 4\langle (a + z_1) w^3 \rangle_y + \langle w^4 \rangle_y.
\end{aligned}
$$
We bound each term in terms of $(s, u, T)$:

1. **Linear-$w$ terms.** Writing $w(y) = \sum_{k \ge 2} \sqrt{2}(\alpha_k \cos ky + \beta_k \sin ky)$ gives $\langle w\cos 2y \rangle_y = \alpha_2/\sqrt{2}$, $\langle w\cos 3y \rangle_y = \alpha_3/\sqrt{2}$, and $3\alpha_2^2 + 8\alpha_3^2 \le T$. By Cauchy–Schwarz,
   $$
   12 a s \langle w\cos 2y \rangle_y + (2s)^{3/2}\langle w\cos 3y \rangle_y = 6\sqrt{2} a s \alpha_2 + 2 s^{3/2}\alpha_3 \;\le\; \sqrt{24 a^2 s^2 + \frac{1}{2} s^3}\,\sqrt{T}.
   $$
2. **Quadratic-$w$ Toeplitz forms.** For $d \in \{1, 2\}$, orthogonality gives $\langle \cos(dy) w^2 \rangle_y = \sum_{k=2}^\infty (\alpha_k \alpha_{k+d} + \beta_k \beta_{k+d})$. For any positive weights $\{p_k\}_{k \ge 2}$, weighted AM-GM yields
   $$
   \left|\sum_{k=2}^\infty x_k x_{k+d}\right| \;\le\; \sum_{k=2}^\infty \frac{p_k + \mathbf{1}_{k \ge 2+d}\,p_{k-d}^{-1}}{2(k^2 - 1)}\,(k^2 - 1) x_k^2.
   $$
   Setting $p_k = 1$ for $k > 24$ (for which $(1 + 1)/(2(k^2 - 1)) \le 1/675 < 0.0015$) and choosing explicit rational $p_2, \dots, p_{24} > 0$, exact rational arithmetic (`verify_all.py`, Part 2A) certifies
   $$
   |\langle \cos(y) w^2 \rangle_y| \;\le\; c_1 T, \quad c_1 := \frac{11237}{100000}; \qquad
   |\langle \cos(2y) w^2 \rangle_y| \;\le\; c_2 T, \quad c_2 := \frac{7773}{100000}.
   $$
3. **Quartic-$w$ term.** By Parseval and Cauchy–Schwarz with weight $(j^2 - 1) + (k^2 - 1)$,
   $$
   \langle w^4 \rangle_y = u^2 + \sum_{n \ne 0} \left|\sum_{\substack{j + k = n \\ |j|, |k| \ge 2}} c_j c_k\right|^2 \;\le\; u^2 + S_{\max}\sum_{|j|,|k|\ge 2}\big((j^2-1)+(k^2-1)\big)|c_j|^2|c_k|^2 = u^2 + 2 S_{\max} u T,
   $$
   where $S_{\max} := \sup_{n \ge 1} S(n)$ and $S(n) := \sum_{j+k=n,\,|j|,|k|\ge 2} [(j^2 - 1) + (k^2 - 1)]^{-1}$. For every $n \ge 20$, splitting into $j, k \ge 2$ and opposite-sign indices ($j = n + r$, $r \ge 2$, where $(n + r)^2 + r^2 - 2 \ge n^2 + 2 r^2$) gives
   $$
   S(n) \;\le\; \frac{n - 3}{n^2/2 - 2} + 2\int_1^\infty \frac{dx}{n^2 + 2x^2} \;<\; \frac{2}{n} + \frac{\pi}{\sqrt{2}\,n} \;\le\; 0.212 < 0.5214.
   $$
   For $1 \le n \le 19$, summing $|r| \le 2000$ in `mpmath.iv` plus the analytic tail $2\int_{2000}^\infty \frac{dx}{2x^2} = \frac{1}{2000}$ certifies $S_{\max} \le 0.521396$, hence $2 S_{\max} < 1.0428 =: \kappa_4$ (`verify_all.py`, Part 2B).
4. **Cubic-$w$ term.** By Cauchy–Schwarz, $4\langle (a + z_1) w^3 \rangle_y \le 4\sqrt{\langle (a + z_1)^2 w^2 \rangle_y \langle w^4 \rangle_y}$, where
   $$
   \langle (a + z_1)^2 w^2 \rangle_y = (1 - u) u + 2\sqrt{2} a\sqrt{s}\langle \cos(y) w^2 \rangle_y + s\langle \cos(2y) w^2 \rangle_y \;\le\; (1 - u)u + (2\sqrt{2} c_1 a\sqrt{s} + c_2 s) T.
   $$

Setting $y := u/T \in (0, 1/3]$, dividing $\langle h^4 \rangle_y - 1 - 4(s + u)$ by $T$ gives $\text{LHS}/T \le F(s, u, y)$, where
$$
\begin{aligned}
F(s, u, y) &:= -\Big(\frac{7}{2}s^2 + 4su + 5u^2\Big)\frac{y}{u} + \sqrt{24(1 - s - u)s^2 + \frac{1}{2}s^3}\sqrt{\frac{y}{u}} + 12\sqrt{2}c_1 a\sqrt{s} + 6 c_2 s \\
&\qquad + 4\sqrt{\big((1 - u)y + 2\sqrt{2}c_1 a\sqrt{s} + c_2 s\big)\big(u y + \kappa_4 u\big)} + u y + \kappa_4 u.
\end{aligned}
$$
- **Small-$u$ regime $u \in (0, 0.005]$.** Since $A(s, u) := \frac{7}{2}s^2 + 4su + 5u^2 \ge \frac{7}{2}s^2$, completing the square in $\sqrt{y/u}$ removes the $1/u$ singularity completely:
  $$
  -A(s, u)\frac{y}{u} + \sqrt{24 a^2 s^2 + \frac{1}{2}s^3}\sqrt{\frac{y}{u}} \;\le\; \frac{24(1 - s) + \frac{1}{2}s}{14} = \frac{48 - 47 s}{28}.
  $$
  Partitioning $s \in [0, 1]$ into 200 intervals in `mpmath.iv` certifies $F(s, u, y) \le 2.4876 < 2.65$ on $u \in (0, 0.005]$ (`verify_all.py`, Part 2C-1).
- **Compact 3D regime $u \ge 0.005$, $s \ge 0$, $s + u \le 1$, $y \in [0, 1/3]$.** Combining the dependency-free $\sigma$-bound ($\sigma := s\sqrt{y/u}$) with rigorous forward-mode `mpmath.iv` automatic differentiation (Mean-Value Theorem + monotonicity pruning) on interior smooth boxes certifies $F(s, u, y) \le 2.649986 < 2.65$ in 16,979 boxes (`verify_all.py`, Part 2C-2). $\square$

---

## 4. Theorem 2: Exact Elliptic Bogomolny Inequality and Higher Modes $k \ge 2$ (Pure Analytic)

We first record three one-line elementary elliptic integral facts for every $m \in (0, 1)$ ($h = 1 - m$):
1. **$R(m) > h$:** Pointwise on $(0, \pi/2)$, $\sqrt{1 - m\sin^2\theta} > (1 - m)/\sqrt{1 - m\sin^2\theta}$, so integrating gives $E(m) > (1 - m) K(m)$.
2. **$0 < \lambda(m) < m$:** First, $(2 - m)K - 2E = m\int_0^{\pi/2}\frac{-\cos 2\theta}{\sqrt{1 - m\sin^2\theta}}\,d\theta > 0$ because $-\cos 2\theta$ is odd about $\theta = \pi/4$ and positive on $(\pi/4, \pi/2]$ where $(1 - m\sin^2\theta)^{-1/2}$ is strictly larger; hence $\lambda = 2 - m - 2R > 0$. Second, $\lambda = 2 - m - 2R < 2 - m - 2(1 - m) = m$ by fact 1.
3. **$c_*(m) > 3$:** On $(0, 1)$, $c_*'(m) = -1 + \frac{2m - 1}{\sqrt{1 - m + m^2}} < 0$ (since $(2m - 1)^2 < 1 - m + m^2 \iff 3m(1 - m) > 0$), so $c_*(m) > c_*(1) = 3$.

**Theorem 2A (Exact Bogomolny 1D Stripe Inequality).** *For every $m \in (0, 1)$ and every $g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$ with $\|g\|_\infty = 1$,*
$$
A_1(g) - B_1(g) \;\ge\; S(m), \tag{B}
$$
*with equality if and only if $g(x) = \pm \operatorname{dn}(x - x_0 \mid m)$. Consequently, for every $g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$, 1D optimality $A_1(g) \ge 2\sqrt{S(m) B_1(g)}$ holds.*

*Proof.* Replacing $g$ by $|g|$ and then by its symmetric decreasing rearrangement on $[-K, K]$ preserves $\|g\|_\infty = 1$, $N := \langle g^2 \rangle_x$, and $B_1(g) = \langle g^4 \rangle_x - N^2$, while not increasing $D := \langle g_x^2 \rangle_x$. Thus we may assume $g$ is even and nonincreasing on $[0, K]$ with $g(0) = 1$ and $g(K) = g_0 \in [0, 1]$. Set $t := g_0^2 \in [0, 1]$, so $N \in [t, 1]$.

On $[0, K]$, $(g^2 - t)(1 - g^2) \ge 0$. By AM-GM (Bogomolny completion of squares),
$$
\frac{1}{K}\int_0^K \big(g_x^2 + (g^2 - t)(1 - g^2)\big)\,dx \;\ge\; \frac{2}{K}\int_0^K \sqrt{(g^2 - t)(1 - g^2)}\,(-g_x)\,dx = \frac{I_{\mathrm{ell}}(\sqrt{t})}{K},
$$
where
$$
I_{\mathrm{ell}}(\sqrt{t}) := 2\int_{\sqrt{t}}^1 \sqrt{(g^2 - t)(1 - g^2)}\,dg = \frac{2}{3}\Big((1 + t) E(1 - t) - 2 t K(1 - t)\Big).
$$
Since $\langle (g^2 - t)(1 - g^2) \rangle_x = (1 + t)N - t - \langle g^4 \rangle_x = (1 - N)(N - t) - B_1(g)$, this implies
$$
K\big(A_1(g) - B_1(g) - S\big) \;\ge\; I_{\mathrm{ell}}(\sqrt{t}) + K\big(q_t(N) - S\big), \qquad q_t(N) := N^2 - (1 - \lambda + t) N + t.
$$
Minimizing the upward-opening quadratic $q_t(N)$ over $N \in [t, 1]$ gives its exact minimum at $N_*(t) = \min\big(1, \max(t, \frac{1 - \lambda + t}{2})\big)$. Since $0 < h < 1 - \lambda < 1$ (by facts 1–2: $1 - \lambda - h = 2(R - h) > 0$ and $\lambda > 0$), we obtain the $C^1((0, 1]) \cap C([0, 1])$ lower-bound function
$$
\Phi_m(t) := I_{\mathrm{ell}}(\sqrt{t}) + K\big(q_t(N_*(t)) - S\big) =
\begin{cases}
I_{\mathrm{ell}}(\sqrt{t}) + K\Big(t - \dfrac{(1 - \lambda + t)^2}{4} - S\Big), & t \in [0, 1 - \lambda], \\[8pt]
I_{\mathrm{ell}}(\sqrt{t}) + K(\lambda t - S), & t \in [1 - \lambda, 1].
\end{cases}
$$
We compute its derivatives. Differentiating $I_{\mathrm{ell}}(\sqrt{t})$ under the integral sign (the integrand vanishes at $g = \sqrt{t}$) and substituting $g = \sqrt{1 - (1 - t)\sin^2\theta}$ yields
$$
\frac{d}{dt} I_{\mathrm{ell}}(\sqrt{t}) = -\int_{\sqrt{t}}^1 \sqrt{\frac{1 - g^2}{g^2 - t}}\,dg = -\int_0^{\pi/2}\frac{(1 - t)\sin^2\theta}{\sqrt{1 - (1 - t)\sin^2\theta}}\,d\theta = -\big(K(1 - t) - E(1 - t)\big).
$$
Using the standard Legendre derivatives $\frac{dK}{dm'} = \frac{E - (1-m')K}{2m'(1-m')}$ and $\frac{dE}{dm'} = \frac{E - K}{2m'}$ at $m' = 1 - t$ gives $\frac{d}{dm'}(K(m') - E(m')) = \frac{E(m')}{2(1 - m')}$, and hence
$$
\frac{d^2}{dt^2} I_{\mathrm{ell}}(\sqrt{t}) = \frac{E(1 - t)}{2 t} = \frac{1}{2}\int_0^{\pi/2}\sqrt{\frac{\cos^2\theta}{t^2} + \frac{\sin^2\theta}{t}}\,d\theta,
$$
which is strictly positive and strictly decreasing in $t \in (0, 1]$.

Now check $\Phi_m$ at the critical point $t = h = 1 - m \in (0, 1 - \lambda)$ (where $1 - \lambda + h = 2R$):
- $\Phi_m(h) = \frac{2}{3}((1+h)E - 2hK) + K(h - R^2 - S) = 0$ identically;
- $\Phi_m'(h) = -(K(m) - E(m)) + K(m)(1 - R(m)) = 0$;
- $\Phi_m''(h) = \frac{E(m)}{2 h} - \frac{K(m)}{2} = \frac{K(m)}{2 h}(R(m) - h) > 0$.

Furthermore, at the transition point $t = 1 - \lambda$, using fact 2 ($\lambda < m$) and strict monotonicity of $K$:
$$
\Phi_m'(1 - \lambda) = \lambda K(m) - \big(K(\lambda) - E(\lambda)\big) = \lambda K(m) - \lambda\int_0^{\pi/2}\frac{\sin^2\theta}{\sqrt{1 - \lambda\sin^2\theta}}\,d\theta \;>\; \lambda\big(K(m) - K(\lambda)\big) \;>\; 0.
$$
We immediately deduce the sign of $\Phi_m'(t)$ across all of $(0, 1]$:
- On $(0, h)$: $\Phi_m''(t) = \frac{E(1-t)}{2t} - \frac{K(m)}{2} > \Phi_m''(h) > 0$, so $\Phi_m'(t) < \Phi_m'(h) = 0$.
- On $(h, 1 - \lambda]$: $\Phi_m''(t)$ is strictly decreasing, so $\Phi_m'$ changes from increasing to decreasing at most once; since $\Phi_m'(h) = 0$, $\Phi_m''(h) > 0$, and $\Phi_m'(1 - \lambda) > 0$, we have $\Phi_m'(t) > 0$ on $(h, 1 - \lambda]$.
- On $[1 - \lambda, 1]$: $\Phi_m''(t) = \frac{E(1 - t)}{2t} > 0$, so $\Phi_m'(t) \ge \Phi_m'(1 - \lambda) > 0$.

Thus $\Phi_m$ is strictly decreasing on $[0, h]$ and strictly increasing on $[h, 1]$, giving $\Phi_m(t) \ge \Phi_m(h) = 0$ for all $t \in [0, 1]$ with equality iff $t = h$. This proves (B). Finally, for any nonzero $g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$, applying (B) to $\hat{g} = g/\|g\|_\infty$ and AM-GM gives
$$
A_1(g) \;\ge\; S(m)\|g\|_\infty^2 + \frac{B_1(g)}{\|g\|_\infty^2} \;\ge\; 2\sqrt{S(m) B_1(g)}. \qquad \square
$$

**Theorem 2B (Closure of All Higher Transverse Modes $k \ge 2$).** *For every $m \in (0, 1)$, every integer $k \ge 2$, and every nonzero $g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$, condition (R) holds strictly with $\gamma = \frac{53}{20}$:*
$$
2 S(m)\,\mu_k(g) \;<\; A_1(g) + \sqrt{A_1(g)^2 - 4 S(m) B_1(g)}.
$$

*Proof.* By homogeneity, normalize $\|g\|_\infty = 1$. Since $k \ge 2$ and $\gamma = \frac{53}{20} < 4$,
$$
\mu_k(g) \;\le\; \frac{4 - \gamma + \gamma k^2}{c_*(m) k^2}\|g\|_\infty^2 \;\le\; \frac{4 + 3\gamma}{4 c_*(m)} =: \beta(m) \;<\; \frac{4 + 3\cdot\frac{53}{20}}{12} = \frac{239}{240} < 1.
$$
We prove $2 S \beta < A_1(g) + \sqrt{A_1(g)^2 - 4 S B_1(g)}$:
- If $A_1(g) \ge 2 S \beta$: since $A_1(g)^2 \ge 4 S B_1(g)$ (by Theorem 2A), $A_1 + \sqrt{A_1^2 - 4 S B_1} \ge A_1 \ge 2 S \beta$ (strictly unless $A_1 = 2 S \beta$ and $A_1^2 = 4 S B_1$, which gives $B_1 = S\beta^2$ and $A_1 - B_1 = S(2\beta - \beta^2) < S$, contradicting Theorem 2A!).
- If $A_1(g) < 2 S \beta$: squaring shows $2 S \beta - A_1 < \sqrt{A_1^2 - 4 S B_1} \iff \beta A_1 - B_1 - S\beta^2 > 0$. By the exact algebraic identity (`verify_all.py`, Part 1B) and Theorem 2A:
  $$
  \beta A_1(g) - B_1(g) - S\beta^2 = \underbrace{\big(A_1(g) - B_1(g) - S\big)}_{\ge 0} + \underbrace{(1 - \beta)\big(2 S \beta - A_1(g)\big)}_{> 0} + \underbrace{S(1 - \beta)^2}_{> 0} \;>\; 0. \qquad \square
  $$

---

## 5. Theorem 3: First Transverse Mode $k = 1$ (1D Master Inequality)

**Theorem 3.** *For every $m \in (0, 1)$ and all real periodic $g, v \in H^1_{\mathrm{per}}(\mathbb{T}_{2K})$,*
$$
\langle g_x^2 + \lambda(m) g^2 + g^2(v_x^2 + c_*(m) v^2) \rangle_x \;\ge\; 2\sqrt{S(m)}\sqrt{B_1(g) + 4\langle g^4 v^2 \rangle_x}. \tag{1D-M}
$$

*Proof.* Define for any $c > 0$ the optimal dual eigenvalue
$$
\Lambda_{1\mathrm{D}}(c) := \sup_{(g, v) \in \mathcal{A}} \left[ 2\sqrt{S}\sqrt{B_1(g) + 4\langle g^4 v^2 \rangle_x} - \langle g_x^2 + g^2(v_x^2 + c v^2) \rangle_x \right]
$$
over $\mathcal{A} := \{(g, v) \in H^1_{\mathrm{per}}(\mathbb{T}_{2K}) \times H^1_{\mathrm{per}}(\mathbb{T}_{2K}) : \langle g^2 \rangle_x = 1\}$ (equivalently, $\Lambda_{1\mathrm{D}}(c) \le \lambda$ iff (1D-M) holds with $c_*$ replaced by $c$). The supremum is nonincreasing in $c$ and the set where it is at most $\lambda$ is closed relative to $c>0$ by intersection of the closed constraints for individual pairs, with $\Lambda_{1\mathrm{D}}(c) \ge \lambda(m)$ (attained at $(g, v) = (d/\sqrt{R}, 0)$). Moreover, for $c$ sufficiently large, $\Lambda_{1\mathrm{D}}(c) = \lambda(m)$: setting $g = \hat{g}\|g\|_\infty$, the $k=1$ Rayleigh ratio satisfies $\mu_1(g) \le \frac{4}{c}\|g\|_\infty^2$, so for $c > 4$ we have $\frac{4}{c} < 1$, and the exact proof of Theorem 2B gives $\Lambda_{1\mathrm{D}}(c) = \lambda(m)$ for all $c > 4$!

Thus the global 1D threshold $c_{\mathrm{g}}^{(1\mathrm{D})} := \inf\{c > 0 : \Lambda_{1\mathrm{D}}(c) = \lambda(m)\}$ satisfies $c_*(m) \le c_{\mathrm{g}}^{(1\mathrm{D})} \le 4$. Suppose for contradiction that
$$
c := c_{\mathrm{g}}^{(1\mathrm{D})} > c_*(m).
$$

### Step 5.1: Existence, Smoothness, and Strict Positivity of a Nontrivial Maximizer

Take a sequence $c_j \uparrow c$ with $c_j > c_*(m)$ and pairs $(g_j, v_j)$ (normalized to $B_1(g_j) + 4\langle g_j^4 v_j^2 \rangle_x = S$, replacing $g_j, v_j$ by $|g_j|, |v_j|$) such that
$$
A_1(g_j) + E_j < 2 S, \qquad E_j := \langle g_j^2((v_j')^2 + c_j v_j^2) \rangle_x > 0,
$$
where $v_j \not\equiv 0$ by Theorem 2A ($A_1(g_j) \ge 2\sqrt{S B_1(g_j)}$). Since $A_1(g_j) < 2 S$, the sequence $\{g_j\}$ is uniformly bounded in $H^1_{\mathrm{per}}(\mathbb{T}_{2K}) \hookrightarrow C^{0,1/2}(\mathbb{T}_{2K})$, hence converges strongly in $C(\mathbb{T}_{2K})$ along a subsequence to $g \ge 0$, while $w_j := g_j v_j$ is bounded in $L^2(\mathbb{T}_{2K})$ (since $c_j \langle w_j^2 \rangle_x \le E_j < 2S$). On any sublevel set $\{g \le \varepsilon\}$, for $j$ large enough that $g_j \le 2\varepsilon$ there,
$$
\int_{\{g \le \varepsilon\}} g_j^4 v_j^2\,dx \;\le\; \frac{4\varepsilon^2}{c_j} \int_{\{g \le \varepsilon\}} c_j g_j^2 v_j^2\,dx \;\le\; \frac{8\varepsilon^2 K E_j}{c_j} = O(\varepsilon^2),
$$
so zero $L^4$ mass escapes into $\{g = 0\}$. On every compact subset of $\{g > 0\}$, $v_j$ is uniformly bounded in $H^1_{\mathrm{loc}}$ and converges strongly in $L^\infty_{\mathrm{loc}}$ to $v \ge 0$. Hence $\langle g_j^4 v_j^2 \rangle_x \to \langle g^4 v^2 \rangle_x$, $B_1(g) + 4\langle g^4 v^2 \rangle_x = S$, and by weak lower semicontinuity $A_1(g) + \langle g^2(v_x^2 + c v^2) \rangle_x \le 2 S$, with equality justified by the following extension.

**Extension to pairs with finite weighted energy.** Put $O=\{g>0\}$. Here $g$ is nonnegative, periodic and in $H^1$, and $v$ is only in $H^1_{\rm loc}(O)$, with $\int_O g^2(v'^2+v^2)<\infty$. Define the weighted integrands involving $v$ to be zero off $O$. No agreement of traces of $v$ on opposite sides of a zero is imposed. At the threshold, the inequality for ordinary periodic pairs passes to this class. Indeed first truncate $v$ to $[-M,M]$. Then multiply the truncation by $\chi(g/\epsilon)$ with $\chi=0$ up to 1, $\chi=1$ from 2 on and bounded derivative, extending by zero. This is in ordinary periodic $H^1$ because its support is compactly contained in $O$. For fixed $M$ the squared weighted norm of the extra derivative term is at most
$$4 M^2 \|\chi'\|_\infty^2\int_{\{\epsilon<g<2\epsilon\}}|g'|^2\longrightarrow 0.$$
Dominated convergence for the other terms, then $M\to\infty$, proves the extension. The compactness bound above therefore gives equality for the limit. Write
$$
 D=B_1(g)+4\langle g^4v^2\rangle_x,\quad
 \mathcal I=A_1(g)+\langle g^2(v'^2+c v^2)\rangle_x-2\sqrt S\sqrt D .
$$
Our limit has $D=S>0$ and minimizes $\mathcal I$ with value zero in this class. At this point the differential of the square-root term is exactly $dD$.

**The angular variable is nonzero on at least one component.** Otherwise $B_1(g)=S$ and $A_1(g)=2S$. The normalization and equality case of Theorem 2A give $g=d$ after translation. One need not assume nondegeneracy in the radial variable. In fact for any $w$,
$$
 \langle d^2(w'^2+(c-4d^2)w^2)\rangle_x
 =\langle |(dw)'|^2+(\omega+c-6d^2)(dw)^2\rangle_x .
$$
The positive periodic eigenfunction $\psi_0=d^2-(\omega-\sqrt{1-m+m^2})/3$ of $-\partial_x^2+\omega-6d^2$ has eigenvalue $-c_*$ by substitution using $d''=\omega d-2d^3$, $d'^2=(1-d^2)(d^2-h)$. Positivity follows from $d^2\ge h$ and $\sqrt{1-m+m^2}>2m-1$. Dividing $dw$ by $\psi_0$ and integrating by parts gives the lower bound $(c-c_*)\|dw\|_2^2$ in normalized norms. Together with the positive derivative coefficient and bounded potential this controls $\|w\|_{H^1}^2$ by a positive multiple. Consequently for all large $j$ the quadratic form
$$
 \left\langle g_j^2(w'^2+c_j w^2)-4\sqrt{S/B_1(g_j)}\,g_j^4 w^2\right\rangle_x
$$
is nonnegative by uniform convergence of all coefficients. Concavity of the square root at $B_1(g_j)>0$ bounds $\mathcal I(g_j,v_j)$ at $c_j$ below by $A_1(g_j)-2\sqrt{S B_1(g_j)}$ plus this form at $v_j$. This contradicts the strict violation. The same identity with $w=\psi_0/d$ and a small angular amplitude at $g=d$ justifies the lower threshold $c_{\rm g}^{(1\mathrm D)}\ge c_*$ used above.

**Euler equations and a single Hamiltonian.** On each component of $O$, compactly supported variations of $g,v$ give
$$
 -(g^2v')'+c g^2v=4g^4v,\tag{EL1}
$$
$$
 -g''+(\tilde\omega+v'^2+c v^2)g=2(1+4v^2)g^3,\tag{EL2}
$$
where $N=\langle g^2\rangle_x$ and $\tilde\omega=\lambda+2N>0$. Indeed $\lambda>0$ follows by averaging $\sin^2\theta$ against the strictly increasing weight $(1-m\sin^2\theta)^{-1/2}$ on $[0,\pi/2]$, giving a mean strictly above $1/2$. Locally $g$ is bounded below, so (EL1) gives continuous $v'$ and then (EL2) and bootstrapping give smoothness. The nonnegative $v$ is either positive or identically zero on each component, by uniqueness in (EL1).

At this stage the Hamiltonian must be shown to have the **same** value on all components. For a smooth periodic $\eta$ change coordinates to $y=x+t\eta(x)$ and transport both values unchanged to $y$. This is admissible in the extended class for sufficiently small $|t|$. The derivative energy in $x$ gains the factor $(1+t\eta')^{-1}$ and each potential integral gains $1+t\eta'$. Differentiating at zero, including $d(N^2)=2N\,dN$, yields
$$
 0=-\int_0^{2K}\eta'(x)\big[g'^2+g^2v'^2-\tilde\omega g^2-c g^2v^2+g^4(1+4v^2)\big]\,dx .
$$
All terms are integrable. Hence the bracket equals a common constant $2H$ almost everywhere on the circle, and pointwise on $O$:
$$
 2H=g'^2+g^2v'^2-\tilde\omega g^2-c g^2v^2+g^4(1+4v^2).\tag{H}
$$

**Endpoint estimates allowing unrelated angular traces.** Suppose $O$ is proper and $(a,b)$ is any of its components, lifting the circle at a zero. For $p=g^2v'$ we have $p'=g^2(c-4g^2)v\in L^1(a,b)$ by the weighted energy. Its finite trace at $a$ is zero, since a nonzero trace would force $\int p^2/g^2=\infty$ by $g(x)^2\le (x-a)\int_a^x|g'|^2$. Near $a$, $p'\ge0$, hence $p\ge0$ and $v$ is increasing in the weak sense. In particular $0\le v(x)\le v(x_0)$ for $a<x<x_0$ sufficiently close to $a$, giving a finite trace. Also
$$
 g''=g\,[\tilde\omega-2g^2+v'^2+(c-8g^2)v^2]\ge0
$$
there. Convexity with $g(a)=0$ gives $g'>0$ and $g$ increasing to the right. Integrating $p'$ and using this monotonicity,
$$
 0\le v'(x)=\frac{1}{g(x)^2}\int_a^x g(s)^2(c-4g(s)^2)v(s)\,ds
 \le c\,v(x_0)(x-a).
$$
It follows that $0\le g''\le Cg$ near $a$. In particular $g'$ has a finite right trace. If it were zero, integration twice would give $\sup_{[a,a+\delta]}g\le(C\delta^2/2)\sup_{[a,a+\delta]}g$, impossible for small positive $\delta$. The reflected estimates hold at $b$. Thus every component has positive inward slopes and $2H=g'(a+)^2>0$. We have not joined the two angular traces at any zero.

**Excluding components with endpoints.** First use the algebra of Steps 5.2–5.3 below. It remains valid before positivity is known. Indeed multiplying (EL1) by $v$ and (EL2) by $g$ and integrating on each component produces vanishing endpoint terms $pv$ and $g'g$ by the estimates just proved. All resulting volume integrals sum absolutely by finite weighted energy and bounded $g$, and $g'=0$ almost everywhere on the zero set. The scalar fixed-mass lemma in Step 5.2 only requires $g\in H^1$. Consequently $N\le R$ and $\Gamma>0$ as computed there. By definition,
$$ (c-3\tilde\omega)(c+\tilde\omega)=6\Gamma+24H>0. $$
In particular $A=(c-3\tilde\omega)/6>0$. Choose a component on which $v>0$. The identity (W) of Step 5.3 holds on **this one interval**. To see this integrate the displayed derivation there over compact truncations. The only boundary terms are $Qz$ and a multiple of $p v^3$, where
$$
 Q=(A+g^2)g v'-(g^2-A)g'v,\qquad z=\frac{gv}{A+g^2}.
$$
At each endpoint $Q$ is bounded, $z\to0$ and $pv^3\to0$. The integrands extend boundedly from the interior, since $g',v,v'$ are bounded and $A>0$. This proves the interval version. The polynomial choice of Step 5.4 makes its integrand strictly positive throughout the interior, a contradiction.

Hence $O$ is the full circle, and both $g$ and $v$ are smooth and strictly positive. The following steps give the algebra invoked above and handle the remaining positive periodic case.

### Step 5.2: Self-Contained Proof of $N \le R(m)$

**Lemma 5.1.** *For every $m \in (0, 1)$, the global minimum of $J(\tilde g) := \langle \tilde g_x^2 \rangle_x - \langle \tilde g^4 \rangle_x$ over $\mathcal{M}_R := \{\tilde g \in H^1_{\mathrm{per}}(\mathbb{T}_{2K}) : \langle \tilde g^2 \rangle_x = R(m)\}$ is attained uniquely (up to translation and sign) by $d(x) = \operatorname{dn}(x \mid m)$. Consequently, $A_1(\tilde g) - B_1(\tilde g) \ge S(m)$ for all $\tilde g \in \mathcal{M}_R$, and our maximizer $(g, v)$ satisfies $N = \langle g^2 \rangle_x \le R(m)$.*

*Proof.* By 1D Gagliardo–Nirenberg ($\langle \tilde g^4 \rangle_x \le C_1 \langle \tilde g_x^2 \rangle_x^{1/2} R^{3/2} + C_2 R^2$), $J$ is coercive and weakly lower semicontinuous on $\mathcal{M}_R$, so it attains a global minimum at some $\tilde g_* \in \mathcal{M}_R$. Symmetric decreasing rearrangement on $[-K, K]$ preserves $\langle \tilde g_*^2 \rangle_x = R$ and $\langle \tilde g_*^4 \rangle_x$ without increasing $\langle (\tilde g_*')^2 \rangle_x$, so we may take $\tilde g_* \ge 0$ even and nonincreasing on $[0, K]$. It solves $-\tilde g_*'' + \omega_0 \tilde g_* = 2\tilde g_*^3$, and ODE uniqueness at any zero implies $\tilde g_* > 0$.

The constant function $\tilde g \equiv \sqrt{R}$ is not a local minimum of $J$ on $\mathcal{M}_R$: the family $\tilde g_\varepsilon(x) = \sqrt{R}\,(1 + \varepsilon\sqrt{2}\cos(\pi x/K))/\sqrt{1 + \varepsilon^2} \in \mathcal{M}_R$ satisfies
$$
J(\tilde g_\varepsilon) - J(\sqrt{R}) = R\left(\frac{\pi^2}{K^2} - 4 R\right)\varepsilon^2 + O(\varepsilon^4) = \frac{R(\pi^2 - 4 K E)}{K^2}\varepsilon^2 + O(\varepsilon^4) < 0,
$$
where $4 K(m) E(m) > \pi^2$ by strict Cauchy–Schwarz: $K E = \big(\int_0^{\pi/2}(1-m\sin^2\theta)^{-1/2}\big)\big(\int_0^{\pi/2}(1-m\sin^2\theta)^{1/2}\big) > (\pi/2)^2$.

Hence $\tilde g_*$ is a positive, nonconstant, even, single-bump periodic solution of $-\tilde g'' + \omega_0 \tilde g = 2\tilde g^3$ of minimal period $2K$, which forces $\omega_0 > 0$ and $\tilde g_*(x) = \alpha \operatorname{dn}(\alpha x \mid m')$ with $\alpha = K(m')/K(m)$ for some $m' \in (0, 1)$. The normalization $\langle \tilde g_*^2 \rangle_x = R(m)$ reads
$$
K(m') E(m') = K(m) E(m).
$$
Now for every $m' \in (0, 1)$ and $\theta \in (0, \pi/2)$,
$$
(1 - m'\sin^2\theta)(1 - m'\cos^2\theta) = 1 - m' + (m')^2\sin^2\theta\cos^2\theta > 1 - m',
$$
so $\sqrt{1 - m'\cos^2\theta} > \sqrt{1 - m'}/\sqrt{1 - m'\sin^2\theta}$; integrating over $[0, \pi/2]$ gives $E(m') > \sqrt{1 - m'}\,K(m')$. Therefore
$$
\frac{d}{dm'}\big(K(m') E(m')\big) = \frac{E(m')^2 - (1 - m') K(m')^2}{2 m'(1 - m')} > 0.
$$
Hence $m' = m$ is unique, so $\tilde g_* = d$ and $A_1(\tilde g) - B_1(\tilde g) = J(\tilde g) + \lambda R + R^2 \ge J(d) + \lambda R + R^2 = S(m)$ on $\mathcal{M}_R$.

Finally, apply this inequality to $\tilde g := \sqrt{R/N}\,g \in \mathcal{M}_R$. For our maximizer $(g, v)$, multiplying (EL1) by $v$ gives $\langle g^2(v_x^2 + c v^2) \rangle_x = 4\langle g^4 v^2 \rangle_x$, while $B_1(g) + 4\langle g^4 v^2 \rangle_x = S$ and $A_1(g) + 4\langle g^4 v^2 \rangle_x = 2 S$ yield $A_1(g) = S + B_1(g)$ with $B_1(g) < S$. Substituting into $\frac{R}{N}A_1(g) - \frac{R^2}{N^2}B_1(g) \ge S$ gives
$$
\left(\frac{R}{N} - 1\right)\left(S - \frac{R}{N} B_1(g)\right) \;\ge\; 0.
$$
If $N > R$, then $\frac{R}{N} - 1 < 0$ while $S - \frac{R}{N} B_1(g) > S - B_1(g) = 4\langle g^4 v^2 \rangle_x > 0$, a contradiction. Hence $N \le R(m)$, and consequently $\tilde\omega = \lambda + 2 N \le \lambda + 2 R = \omega = 2 - m$. $\square$

### Step 5.3: Exact Hamiltonian $N^2$-Cancellation and Neutral-Mode Wronskian Identity

Set $N_v := \langle g^2 v^2 \rangle_x > 0$. Averaging (EL1)$\cdot v$, (EL2)$\cdot g$, and the conserved Hamiltonian (H) gives:
- $\langle g^2 v_x^2 \rangle_x = 4\langle g^4 v^2 \rangle_x - c N_v$;
- $\langle g_x^2 \rangle_x = 2\langle g^4 \rangle_x + 4\langle g^4 v^2 \rangle_x - \tilde\omega N = 2 S - \lambda N - 4\langle g^4 v^2 \rangle_x$;
- $\langle g^4 \rangle_x + 4\langle g^4 v^2 \rangle_x = S + N^2$.

Summing all terms in $\langle 2H \rangle_x$ yields the exact average
$$
2 H = 3 S - 2\lambda N - N^2 - 2 c N_v.
$$
Define
$$
A := \frac{c - 3\tilde\omega}{6}, \qquad 6\Gamma := c^2 - 2\tilde\omega c - 3\tilde\omega^2 - 24 H.
$$
Substituting $\tilde\omega = \lambda + 2N$ and $24 H = 12(2H)$ produces an **exact cancellation of $N^2$** (`verify_all.py`, Part 1C-2 & 1C-3):
$$
6\Gamma = \underbrace{6\Gamma_{\mathrm{stripe}}}_{=\,0} + (c - c_*)(c + c_* - 2\tilde\omega) + (4 c_* - 12\lambda)(R - N) + 24 c N_v.
$$
The terms after the zero stripe term are nonnegative, with strict positivity in the first and last:
- $c > c_* > 2\omega \ge 2\tilde\omega$, so $(c - c_*)(c + c_* - 2\tilde\omega) > 0$;
- Using $R > 1 - m$ (Section 4, fact 1), $c_* - 3\lambda = 6 R - 4 + 2m + 2\sqrt{1 - m + m^2} > 2(\sqrt{1 - m + m^2} - (2m - 1)) > 0$ (since $(1 - m + m^2) - (2m - 1)^2 = 3m(1 - m) > 0$), and $R - N \ge 0$ by Lemma 5.1;
- $24 c N_v > 0$.

Therefore,
$$
6\Gamma > 24 c N_v > 0 \quad \Longrightarrow \quad c N_v < \frac{\Gamma}{4}. \tag{$\Gamma$}
$$

**Lemma 5.2 (Exact Neutral-Mode Wronskian Identity).** *Let $\phi(g) := (A + g^2)/g$ and $z := v/\phi$, and assume $A + g(x)^2 > 0$ on $\mathbb{T}_{2K}$. Then for every real parameter $k \in \mathbb{R}$,*
$$
0 = \int_0^{2K} \left[ g^2 \phi^2 z_x^2 + (1 + 3k) g^2 v^2 v_x^2 + \frac{g^2 v^2}{A + g^2}\Big(\Gamma + P_k(g^2)\, v^2\Big) \right] dx, \tag{W}
$$
*where $P_k(X) := A c (k + 1) + (-4 A k - 8 A + c k - 3 c) X + (16 - 4 k) X^2$.*

*Proof.* Set $Q := g^2\phi^2 z_x = (A + g^2)g v_x - (g^2 - A)g_x v$. Integrating by parts on $\mathbb{T}_{2K}$ gives $\int_0^{2K} [g^2\phi^2 z_x^2 + Q' \cdot \frac{g v}{A + g^2}]\,dx = 0$. Adding $k$ times the integrated-by-parts identity $0 = \int_0^{2K} [3 g^2 v^2 v_x^2 + c g^2 v^4 - 4 g^4 v^4]\,dx$ (obtained by multiplying (EL1) by $v^3$), expanding $Q'$ via (EL1)–(EL2), and eliminating $g_x^2$ using the Hamiltonian (H) yields (W) identically (verified symbolically in `verify_all.py`, Part 1C-1). $\square$

### Step 5.4: Case 1 ($c \ge 3\tilde\omega$, i.e., $A \ge 0$) — 3-Line Pure-Analytic Proof

Since $\tilde\omega > 0$ and $c \ge 3\tilde\omega$, we have $t := A/c = \frac{1}{6} - \frac{\tilde\omega}{2c} \in [0, \frac{1}{6})$. Thus $A + g^2 > 0$ everywhere on $\mathbb{T}_{2K}$. Choose $k := 3 - 12 t \in (1, 3]$. Then:
- $1 + 3k > 4 > 0$;
- $\Gamma > 0$ by ($\Gamma$);
- $P_k(X)$ is a quadratic with positive leading coefficient $16 - 4k = 4 + 48 t > 0$ and exact discriminant (`verify_all.py`, Part 1C-4)
  $$
  \operatorname{disc}_X P_k = -64 c^2 t(1 - 6t)\left(6\Big(t - \frac{1}{12}\Big)^2 + \frac{23}{24}\right) \;\le\; 0 \qquad \forall t \in \Big[0, \frac{1}{6}\Big).
  $$
Hence $P_k(g^2) \ge 0$ everywhere, so the integrand of (W) is strictly positive (since $\Gamma > 0$ and $g, v > 0$), contradicting (W). $\square$

### Step 5.5: Case 2 ($2\tilde\omega < c < 3\tilde\omega$, i.e., $A < 0$) — Zero-Bump-Counting Rigidity

Rescale $\hat{x} = \sqrt{\tilde\omega}\,x$, $\hat{g} = g/\sqrt{\tilde\omega}$, $\hat{v} = v$, dropping hats: the rescaled solution on $\mathbb{T}_{2\tilde K}$ (with $\tilde K := \sqrt{\tilde\omega}\,K(m)$) satisfies (EL1)–(EL2) with $\tilde\omega = 1$, parameter $\tilde c := c/\tilde\omega \in (2, 3)$, $A = (\tilde c - 3)/6 \in (-1/6, 0)$, and $\tilde c \tilde N_v < \tilde\Gamma / 4$.

**1. Exact 1-parameter period bound $\tilde K < K_{\max}(\tilde c)$.** Since $\tilde c = c/\tilde\omega > c_*(m)/\omega(m) = 1 + \frac{2\sqrt{1 - m + m^2}}{2 - m}$ and the right-hand side is strictly increasing on $(0, 1)$ (derivative $\frac{3m}{(2-m)^2\sqrt{1-m+m^2}} > 0$), we have $m < \tilde m(\tilde c)$, where $\tilde m(\tilde c) = 2 / \big(1 + \sqrt{3 / ((\tilde c - 1)^2 - 1)}\big) \in (0, 1)$ solves $c_*(\tilde m)/(2 - \tilde m) = \tilde c$ (`verify_all.py`, Part 1C-5). Moreover, $m \mapsto \sqrt{2 - m}\,K(m)$ is strictly increasing on $(0, 1)$: using $\frac{dK}{dm} = \frac{E - (1-m)K}{2m(1-m)}$ and the exact identity $(2 - m)E - 2(1 - m)K = \frac{3}{2} I_{\mathrm{ell}}(\sqrt{1 - m}) = 3\int_{\sqrt{1-m}}^1 \sqrt{(g^2 - 1 + m)(1 - g^2)}\,dg > 0$, we obtain
$$
\frac{d}{dm}\big(\sqrt{2 - m}\,K(m)\big) = \frac{(2 - m)E - 2(1 - m)K}{2 m(1 - m)\sqrt{2 - m}} = \frac{3\,I_{\mathrm{ell}}(\sqrt{1 - m})}{4 m(1 - m)\sqrt{2 - m}} > 0.
$$
Combining this monotonicity with $\tilde\omega \le 2 - m$ (Lemma 5.1) and $m < \tilde m(\tilde c)$ gives
$$
\tilde K = \sqrt{\tilde\omega}\,K(m) \;\le\; \sqrt{2 - m}\,K(m) \;<\; \sqrt{2 - \tilde m(\tilde c)}\,K(\tilde m(\tilde c)) =: K_{\max}(\tilde c).
$$

**2. Parameterization of $2\tilde H$ and 4-line zero-bump-counting global bound.** Integrating (EL1) over $\mathbb{T}_{2\tilde K}$ gives $\int_0^{2\tilde K} g^2(4g^2 - \tilde c) v\,dx = 0$, so $g$ crosses $g_c := \sqrt{\tilde c}/2$ unless it is identically that constant. The constant would give constant $v$ by (EL1) and $1-\tilde c/2-\tilde c v^2=0$ by (EL2), impossible for $\tilde c>2$. At a crossing the two derivatives cannot vanish together, since uniqueness and time reversal would then give reflection symmetry and preclude a sign change. Evaluating (H) at a point where $g = g_c$ gives $2\tilde H > H_{\min}(\tilde c) := g_c^4 - g_c^2 = \frac{\tilde c^2}{16} - \frac{\tilde c}{4}$, while $\tilde\Gamma > 0$ gives $2\tilde H < H_{\max}(\tilde c) := \frac{\tilde c^2 - 2\tilde c - 3}{12}$. Thus
$$
2\tilde H = H_{\min}(\tilde c) + \tau\big(H_{\max}(\tilde c) - H_{\min}(\tilde c)\big), \qquad \tau \in (0, 1),
$$
with $H_{\max} - H_{\min} = \frac{(\tilde c - 2)(\tilde c + 6)}{48}$ and $\tilde\Gamma = 2(1 - \tau)(H_{\max} - H_{\min})$. Let $F_0(X) := 2\tilde H + X - X^2 = (r_+ - X)(X - r_-)$, where $r_\pm = \frac{1 \pm \sqrt{1 + 8\tilde H}}{2}$. Since $F_0(g_c^2) = 2\tilde H - H_{\min} > 0$ and $F_0(-A) = -\frac{\tilde c(3 - \tilde c)}{18} - \frac{1}{2}\tilde\Gamma < 0$, we have $-A < r_- < g_c^2 < r_+$. At the global maximum of $g$, $g_x = 0$ and $4g_{\max}^2 > \tilde c$, so $F_0(g_{\max}^2) = g_{\max}^2 v_x^2 + g_{\max}^2(4g_{\max}^2 - \tilde c)v^2 > 0$, forcing $g_{\max}^2 < r_+$.

Set $U_- := \{x \in \mathbb{T}_{2\tilde K} : 4g(x)^2 < \tilde c\}$, $U_+ := \{x \in \mathbb{T}_{2\tilde K} : 4g(x)^2 > \tilde c\}$, and $L := \int_{U_-} g^2(\tilde c - 4g^2)v^2\,dx > 0$. Multiplying (EL1) by $v$ and integrating over $\mathbb{T}_{2\tilde K}$ yields:
1. $L \le \tilde c \int_{U_-} g^2 v^2\,dx \implies \int_{U_-} g^2 v^2\,dx \ge L/\tilde c$;
2. $L < \int_{U_+} g^2(4g^2 - \tilde c)v^2\,dx \le (4r_+ - \tilde c)\int_{U_+} g^2 v^2\,dx = (4r_+ - \tilde c)\big(2\tilde K \tilde N_v - \int_{U_-} g^2 v^2\,dx\big) \le (4r_+ - \tilde c)\big(2\tilde K \tilde N_v - L/\tilde c\big)$;
3. Rearranging gives $\frac{4 r_+}{\tilde c} L < (4 r_+ - \tilde c)(2\tilde K \tilde N_v)$, and using $\tilde c \tilde N_v < \tilde\Gamma/4$ and $\tilde K < K_{\max}(\tilde c)$ yields the **zero-bump-counting global bound** (valid for ANY number of bumps $n \ge 1$!):
$$
L \;<\; \frac{4 r_+ - \tilde c}{8 r_+}\,K_{\max}(\tilde c)\,\tilde\Gamma =: \mathrm{RHS}(\tilde c, \tau). \tag{GB}
$$

**3. Exact closed-form 1-leg lower bound $\Phi_{\mathrm{cf}}(X_0, V)$.** Suppose $[a_0, b_0] \subset \overline{U_-}$ is any interval with $g(a_0) \le \sqrt{X_0}$ (where $0 < X_0 < r_-$), $g(b_0) = g_c$, and $v(x) \ge \sqrt{V} > 0$ on $[a_0, b_0]$. On $U_-$, the Hamiltonian (H) gives $|g_x| \le \sqrt{F_0(g^2)_+ + g^2(\tilde c - 4g^2)v^2}$. Since $s \mapsto s^2/\sqrt{F_0 + s^2}$ is strictly increasing for $s > 0$, we have pointwise on $[a_0, b_0]$:
$$
g^2(\tilde c - 4g^2)v^2 \;\ge\; \frac{g^2(\tilde c - 4g^2) V}{\sqrt{F_0(g^2)_+ + g^2(\tilde c - 4g^2) V}}\,g_x.
$$
Integrating from $a_0$ to $b_0$ via the Fundamental Theorem of Calculus (no monotonicity of $g$ is required!) and splitting at $\sqrt{r_-}$ (where $F_0(g^2)_+ \equiv 0$ on $[\sqrt{X_0}, \sqrt{r_-}]$, while $F_0(g^2) \le \frac{1 + 8\tilde H}{4}$ and $g^2(\tilde c - 4g^2) \le \frac{\tilde c^2}{16}$ on $[\sqrt{r_-}, g_c]$) gives the exact closed-form lower bound (`verify_all.py`, Part 1C-5):
$$
L \;\ge\; \int_{a_0}^{b_0} g^2(\tilde c - 4g^2) v^2\,dx \;\ge\; \Phi_{\mathrm{cf}}(X_0, V) := \frac{\sqrt{V}}{12}\Big((\tilde c - 4 X_0)^{3/2} - (\tilde c - 4 r_-)^{3/2}\Big) + \frac{I_{\mathrm{num}}(\tilde c, r_-)\,V}{\sqrt{\frac{1 + 8\tilde H}{4} + \frac{\tilde c^2}{16} V}},
$$
where $I_{\mathrm{num}}(\tilde c, r_-) := \int_{\sqrt{r_-}}^{g_c} g^2(\tilde c - 4g^2)\,dg = \frac{\tilde c^{5/2}}{60} - \frac{\tilde c}{3} r_-^{3/2} + \frac{4}{5} r_-^{5/2}$. Note that $\Phi_{\mathrm{cf}}(X_0, V)$ is strictly increasing in $V > 0$.

**4. Pole avoidance: $g(x)^2 > -A$ everywhere on $\mathbb{T}_{2\tilde K}$.** Suppose for contradiction $g_{\min}^2 \le -A$ at $x_{\min} \in I \subset U_-$, where $I = (c_1, c_2)$ is a connected component of $U_-$. On $I$, $(g^2 v_x)_x = g^2(\tilde c - 4g^2) v > 0$, so $g^2 v_x$ is strictly increasing; hence on at least one of $[x_{\min}, c_2]$ or $[c_1, x_{\min}]$ (say $[x_{\min}, c_2]$ after reflecting if needed), $v(x) \ge v(x_{\min})$ throughout. At $x_{\min}$, $g_x = 0$, so (H) gives
$$
v(x_{\min})^2 \;\ge\; \psi(g_{\min}^2) := \frac{-2\tilde H}{g_{\min}^2(\tilde c - 4g_{\min}^2)} - \frac{1 - g_{\min}^2}{\tilde c - 4g_{\min}^2}.
$$
Since $-2\tilde H > -H_{\max}(\tilde c) > 0$, $\tilde c < 4$, and $X \mapsto X(\tilde c - 4X)$ is increasing on $(0, 1/6]$, both terms of $\psi(X)$ are strictly decreasing on $(0, -A] \subset (0, 1/6]$, whence $v(x_{\min})^2 \ge \psi(-A) =: V_{\mathrm{pole}} = \frac{\tilde c(3 - \tilde c)/18 + \tilde\Gamma/2}{(-A)(\tilde c + 4A)}$. Applying the 1-leg bound gives $L \ge \Phi_{\mathrm{cf}}(-A, V_{\mathrm{pole}})$.

**5. Tail dominance at $k = 7$.** Once $g(x)^2 > -A$ everywhere, $A + g^2 > 0$ on $\mathbb{T}_{2\tilde K}$, so Lemma 5.2 applies with $k = 7$ (`verify_all.py`, Part 1C-5):
$$
P_7(X) = 12\Big(F_0(X) + \frac{1}{2}\tilde\Gamma + A^2 - A X\Big) = 12\Big(-X^2 + (1 - A)X + \frac{2}{3} A \tilde c\Big) = 12(X_+ - X)(X - X_-),
$$
where $X_\pm(\tilde c) = \frac{1}{2}\big((1 - A) \pm \sqrt{(1 - A)^2 + \frac{8}{3}A\tilde c}\big)$ depend only on $\tilde c$. Since $P_7(r_\pm) = 12(\frac{1}{2}\tilde\Gamma + A^2 - A r_\pm) > 0$ and $P_7(-A) = -\frac{2}{3}(3 - \tilde c)(2\tilde c - 3) < 0$, we have $-A < X_- < r_- < r_+ < X_+$ for every $(\tilde c, \tau) \in (2, 3) \times (0, 1)$.

Whenever $g(x)^2 \ge X_-$, we have $P_7(g(x)^2) \ge 0$, so $\tilde\Gamma + P_7(g^2)v^2 > 0$. On any connected component $[a_j, b_j]$ of $\{g^2 \le X_-\}$ (which lies strictly inside a component $I$ of $U_-$, since $X_- < r_- < g_c^2$), $(g^2 v_x)_x > 0$ implies $v$ attains its maximum $v_{\max, j}$ on $[a_j, b_j]$ at an endpoint (say $b_j$, with $g(b_j) = \sqrt{X_-}$ and $v_x(b_j) > 0$; if $v_x(b_j) \le 0$ then $g^2 v_x < 0$ on $[a_j, b_j)$ would force $v(a_j) > v(b_j)$). Continuing right from $b_j$ to the first point $d_j > b_j$ where $g(d_j) = g_c$, we have $[b_j, d_j] \subset \overline{I} \subset \overline{U_-}$, so $v_x > 0$ and $v(x) \ge v_{\max, j}$ on $[b_j, d_j]$.

Define $V_{\mathrm{crit}} := \frac{\tilde\Gamma}{12 X_+ (X_- + A)}$. If $v_{\max, j}^2 < V_{\mathrm{crit}}$ on every component $[a_j, b_j]$, then since $g(x)^2 > -A$ everywhere,
$$
-P_7(g(x)^2) v(x)^2 = 12(X_+ - g(x)^2)(X_- - g(x)^2) v(x)^2 \;<\; 12 X_+(X_- + A)\,V_{\mathrm{crit}} = \tilde\Gamma,
$$
so $\tilde\Gamma + P_7(g^2) v^2 > 0$ pointwise on all of $\mathbb{T}_{2\tilde K}$, contradicting (W) at $k = 7$ (where $1 + 3k = 22 > 0$). Otherwise, on some component $v_{\max, j}^2 \ge V_{\mathrm{crit}}$, and monotonicity of $V \mapsto \Phi_{\mathrm{cf}}(X_-, V)$ gives $L \ge \Phi_{\mathrm{cf}}(X_-, V_{\mathrm{crit}})$.

**6. Global certification of $\Phi_{\mathrm{cf}}(-A, V_{\mathrm{pole}}) > \mathrm{RHS}$ and $\Phi_{\mathrm{cf}}(X_-, V_{\mathrm{crit}}) > \mathrm{RHS}$ on $(2, 3) \times (0, 1)$.**
Both inequalities hold with large margins across the entire 2D parameter square (`verify_all.py`, Part 4):
- **Edge $\tilde c \in (2, 2.02]$:** Elementary bounds $(4r_+ - \tilde c) < \sqrt{(\tilde c - 2)(\tilde c + 6)/3}$, $V_{\mathrm{pole}} > 1/3$, and the left antiderivative alone certify pole ratio $\ge 79.0\times$ and tail ratio $\ge 8.03\times$ (`verify_all.py`, Part 4A).
- **Edge $\tilde c \in [2.98, 3)$ ($\varepsilon := 3 - \tilde c \in (0, 0.02]$):** Using $K(1 - \tilde h) \le \frac{1}{2\sqrt{1 - \tilde h}}\log\frac{4}{\tilde h} + \log 2$ (proved in 3 lines by writing $\frac{1}{\sqrt{(1-s^2)(s^2+\tilde h(1-s^2))}} = \frac{1}{\sqrt{(1-\tilde h)s^2 + \tilde h}} + \frac{1-\sqrt{1-s^2}}{\sqrt{(1-s^2)(s^2+\tilde h(1-s^2))}} \le \frac{1}{\sqrt{(1-\tilde h)s^2 + \tilde h}} + \frac{s}{\sqrt{1-s^2}(1+\sqrt{1-s^2})}$ and integrating on $[0, 1]$!) gives $K_{\max}(3 - \varepsilon) \le 0.51\log(1/\varepsilon) + 2.0$, and the right polynomial antiderivative $I_{\mathrm{num}} > 0.15$ alone certifies pole ratio $\ge 3.03\times$ and tail ratio $\ge 2.72\times$ (`verify_all.py`, Part 4B).
- **Compact interior $(\tilde c, \tau) \in [2.02, 2.98] \times [0, 1]$:** Dividing the tail inequality by $\tilde\Gamma$ removes the $\tau \to 1^-$ degeneracy completely; rigorous AGM-based `mpmath.iv` branch-and-bound certifies both inequalities in **233 boxes (0.17 s)** with certified lower bounds $\ge 1.537\times$ (pole, true min $\approx 9.98\times$) and $\ge 1.016\times$ (tail, true min $\approx 2.56\times$) (`verify_all.py`, Part 4C).

In every case we reach a contradiction. Thus $c_{\mathrm{g}}^{(1\mathrm{D})} = c_*(m)$, completing the proof of Theorem 3 and of the Main Theorem (M) for all $m \in (0, 1)$. $\blacksquare$

---

## 6. Verification Summary

All symbolic, exact rational, interval-arithmetic, and independent numerical stress checks are packaged in the self-contained script `verify_all.py` (total runtime ~10 seconds on a single CPU thread; full captured log in `verification_output.txt`):

| Component | Method | Certified Result |
|---|---|---|
| Exact algebraic identities (Theorems 1, 2, 3) | SymPy symbolic proof | 7/7 exact identities passed |
| Theorem 1 Toeplitz forms $c_1, c_2$ | Exact rational AM-GM ($N = 24$) | $c_1 \le 11237/100000$, $c_2 \le 7773/100000$ |
| Theorem 1 quartic constant $2 S_{\max}$ | `mpmath.iv` + analytic tail ($n \ge 20$) | $2 S_{\max} \le 1.042792 < 1.0428$ |
| Theorem 1 global 3D bound ($\gamma = 53/20 = 2.65$) | `mpmath.iv` small-$u$ + `IVJet` mean-value (16,979 boxes) | $\max \le 2.649986 < 2.65$ |
| Theorem 2 ($k \ge 2$, all $m \in (0, 1)$) | **100% pure analytic** (Exact Bogomolny) | $\beta(m) < 239/240 < 1$, all identities checked to $10^{-22}$ |
| Theorem 3 Case 1 ($A \ge 0$) | **100% pure analytic** ($k = 3 - 12A/c$) | $\operatorname{disc} \le 0$ verified symbolically |
| Theorem 3 Case 2 ($A < 0$, all $n \ge 1$ bumps) | Analytic edges + 233 `mpmath.iv` boxes (0.17 s) | Pole ratio $> 1.53\times$, tail ratio $> 1.01\times$ everywhere |
| Independent stress tests | 2000 $S^1$ + 1000 1D + 600 $4M$-dealiased 2D trials | Zero violations |

---

## 7. Sources

- Physics Commons Problem PC-90993 (GitHub Issue `#8937`): https://github.com/OpenRSI-Foundation/physics-commons/issues/8937
- Proposer repository (pinned commit `a2944abe8b8e3442b372bf440a2ba86d86ca66d6`): https://github.com/DelicateNorman/shear-dispersion-threshold/tree/a2944abe8b8e3442b372bf440a2ba86d86ca66d6
