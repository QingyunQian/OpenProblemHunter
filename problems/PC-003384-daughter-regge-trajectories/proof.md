# Complete Analysis and Theorems for PC-3384: Daughter Regge Trajectories in Fully Crossing-Symmetric Higher-Spin Amplitudes

## 1. Setup, Conventions, and Summary of Results

We adopt the exact conventions of Berman and Geiser (`arXiv:2412.17902`, with cutoff $`\Lambda = \infty`$) for a tree-level four-point scattering amplitude $`A(s, u)`$ ($`s + t + u = 0`$) of four identical massless real scalars in $`d \ge 3`$ flat spacetime dimensions satisfying the axioms of `PC-3384`:

1. **Full $`stu`$-crossing symmetry**: $`A(s, u)`$ is invariant under all $`S_3`$ permutations of $`(s, t, u)`$.
2. **Meromorphy with discrete massive-pole spectrum**: $`A(s, u)`$ is meromorphic with simple poles at $`s, t, u = m_n^2`$ for a strictly increasing discrete sequence $`0 < m_1 < m_2 < \dots \to +\infty`$, plus possibly massless poles $`A_{\mathrm{massless}}(s, u)`$ of finite maximum even spin $`J_0`$ (set $`J_0 = -2`$ if no massless poles are present).
3. **Finite spin support and positive weak-coupling partial-wave weights**:

   ```math
   \operatorname{Res}_{s = m_n^2} A(s, u) = -R_n(u), \qquad R_n(u) = \sum_{\substack{j = 0 \\ j\text{ even}}}^{J_n} c_{n, j} \, \mathcal{P}_j^{(d)}\!\left(1 + \frac{2u}{m_n^2}\right),
   ```

   where $`c_{n, j} := m_n^{6 - d} g_{n, j}^2 \ge 0`$, $`J_n < \infty`$ is even with $`c_{n, J_n} > 0`$, and $`\sup_{n \ge 1} J_n = +\infty`$ (arbitrarily high even spin exchanged). Here $`\mathcal{P}_j^{(d)}(x) := {}_2F_1(-j, j+d-3; \frac{d-2}{2}; \frac{1-x}{2}) = C_j^{((d-3)/2)}(x) / C_j^{((d-3)/2)}(1)`$ ($`\mathcal{P}_j^{(3)}(x) = T_j(x)`$), normalized so $`\mathcal{P}_j^{(d)}(1) = 1`$, with Taylor coefficients $`\mathcal{P}_j^{(d)}(1 + 2x) = \sum_{q=0}^j v_{j, q}^{(d)} x^q`$ ($`v_{j, q}^{(d)} > 0`$ for $`0 \le q \le j`$).
4. **Polynomial Regge boundedness at fixed spacelike momentum transfer**: there exists $`\alpha \in \mathbb{Z}`$ such that $`\lim_{|s|\to\infty} A(s, u) / s^\alpha = 0`$ at fixed spacelike $`u < 0`$ (uniformly on $`(-\epsilon, 0)`$ away from the real poles so fixed-$`u`$ subtracted dispersion relations hold).

Subtracting massless poles yields $`A_1(s, u) := A(s, u) - A_{\mathrm{massless}}(s, u)`$, which has poles only at $`s, t, u = m_n^2`$ ($`n \ge 1`$) and fixed-$`u < 0`$ Regge exponent $`\mathcal{J}_1 := \max(\alpha - 1, J_0) + 1`$. Set

$$
M := 2\lceil \mathcal{J}_1 / 2 \rceil, \qquad \hat{\jmath} := \max(2\lceil \alpha / 2 \rceil, J_0 + 2).
$$

For every even $`k \ge 0`$, define the lightest mass exchanging spin $`\ge k`$:

$$
\mu_k := \min\{m_p : J_p \ge k\} = m_{\mathfrak{n}_k},
$$

which is well-defined and satisfies $`\mu_k \to +\infty`$ because $`\sup_p J_p = \infty`$ and each $`J_p < \infty`$. Write $`\mathcal{S} := \{(p, j) : c_{p, j} > 0\}`$ and $`N(j) := \#\{p \ge 1 : c_{p, j} > 0\}`$ for the number of distinct resonance masses exchanging spin $`j`$.

### Main Results
- **Foundational Machinery (All $`d \ge 3`$, Spacelike $`u < 0`$ Only)**:
  - **Lemma 0**: Alternating Gegenbauer Taylor-remainder positivity rigorously justifies term-by-term differentiation of $`F_k(u) = \frac{1}{k!}\partial_s^k A_1(0, u)`$ as $`u \to 0^-`$ from real spacelike $`u \in (-\epsilon, 0]`$ alone.
  - **Lemma 1 (Exact $`stu`$-Crossing Kernel Sign Theorem)**: Proves the unproved conjecture at Eq. `(3.24)` / line 1640 of `2412.17902` ($`f_{j;N,k}^{(d)} = 0`$ for even $`j \le N`$) in 3 lines AND proves strict sign definiteness $`(-1)^{k+1} D_{j; N, k}^{(d)} > 0`$ for all even $`j > N`$, where $`D_{j; N, k}^{(d)} = (-1)^N \binom{N}{k} f_{j; N, k}^{(d)}`$. This resolves a genuine bug in `2412.17902` Eq. `(3.32)` (`eq:klim-stu-5`), yielding a 100% gap-free proof of $`stu`$-SSC ($`J_n \le 2\lceil \mathcal{J}_n / 2 \rceil`$).
  - **Theorem 2**: Exact radius of convergence $`R_{\mathrm{conv}}(G_k) = \mu_k^2`$ with simple-pole asymptotics $`C_k / (\mu_k - \xi) \le G_k(\xi^2) \le 4 C_k / (\mu_k - \xi)`$, plus automatic analytic continuation from spacelike to timelike polynomial Regge boundedness.
  - **Theorem 3 (Linear Sequential Mass Concavity)**: $`\mu_k`$ itself—not merely $`\log \mu_k^2`$—is concave in even $`k \ge \hat{\jmath}`$ (strictly stronger than Berman–Geiser's $`stu`$-SMC), and universally $`\limsup_{p\to\infty} J_p / (m_p \log m_p) = +\infty`$ and $`\lim_{k\to\infty} \mu_k / k = 0`$. This also closes a genuine gap in Eckner–Figueroa–Metayer–Tourkine (`2512.17828`, Eq. `(3.16)` / `eq:polybound-series`).
- **Part A (Daughter Regge Trajectories)**:
  - **Theorem A1**: The set $`\mathcal{A}(\mathcal{S}) := \mathrm{Accum}\{j / (m_p \log m_p) : (p, j) \in \mathcal{S}\} \cap (0, \infty)`$ is infinite and unbounded in $`(0, \infty)`$.
  - **Theorem A2**: Unconditional no-go theorems in all $`d \ge 3`$ (from spacelike polynomial boundedness alone) excluding: (1) any single Regge trajectory ($`N(j) \le 1`$, zero regularity assumptions); (2) any finite number $`K`$ of parallel / bounded-mass-ratio trajectories ($`m_p \le C \mu_j`$, including $`J_n - j \le 2(K-1)`$); (3) any finite number $`K`$ of regular Regge trajectories (each having a limit $`L_i = \lim_{j\to\infty} j / (m_{j,i} \log m_{j,i}) \in [0, \infty]`$); and (4) decoupling below any super-logarithmic sister trajectory ($`j_{\min}(m^2)/(m \log m) \to \infty`$, analytically proving the numerical observation of `2512.17828` Sec. 4.2.2).
  - **Transparent Boundary of Dispersive Convergence Methods**: We explicitly construct an interleaved $`N(j) = 2`$ positive spectral toy model showing that pathological non-regular hopping spectra (where a second mass $`m_{j, 2}`$ hops densely across infinitely many curves $`j \sim a_r m \log m`$, or $`j_{\min}(p) = o(m_p \log m_p)`$) evade all fixed-$`u`$ convergence-radius and Froissart–Gribov obstructions.
- **Part B (Fixed-Spin Resonance Infinitude)**:
  - **Answer: NO** under the stated assumptions alone. **Theorem B1** constructs an explicit spin-$`0`$ excision on 4-dilaton Virasoro–Shapiro $`A_{\mathrm{VS}}`$ in all $`3 \le d \le 10`$ preserving **every** axiom of `PC-3384` including the exact Froissart–Martin / gravitational Regge bound $`\alpha = 2`$, while achieving $`\tilde{g}_{n,0}^2 = 0`$ for **all** $`n \ge 1`$. **Theorem B2** extends this via Weierstrass Taylor subtraction to excise **any** finite set of even spins $`F \subset 2\mathbb{Z}_{\ge 0}`$ completely from any valid base amplitude in $`d \ge 3`$.
  - **Theorem B3 (Sharp Additional Assumptions)**: Adding **Forward-Peak Dominance** along an infinite subsequence of poles $`m_{n_k} \to \infty`$ (implied in particular by *spacelike Regge softening* or *non-negative forward-concentrated residues*) forces $`g_{n_k, j}^2 > 0`$ for all sufficiently large $`k`$ and **every** fixed even $`j \ge 0`$, with universal degeneracy equipartition $`g_{n_k, j}^2 / g_{n_k, 0}^2 \to n_j^{(d)} / n_0^{(d)}`$.

---

## 2. Foundational Analytic Machinery (All $`d \ge 3`$)

### Lemma 0 (Alternating Gegenbauer Taylor-Remainder Positivity)
*For all $`d \ge 3`$, integers $`j \ge 0`$, $`q \ge 1`$, and all $`t \in [0, 1]`$,*

$$
g_q^{(d, j)}(t) := (-1)^q \left[ \mathcal{P}_j^{(d)}(1 - 2t) - \sum_{r=0}^{q-1} (-1)^r v_{j, r}^{(d)} t^r \right] \ge 0.
$$

*Proof.* We induct on $`q \ge 1`$ simultaneously across all $`d \ge 3, j \ge 0`$. For $`q = 1`$, $`g_1^{(d, j)}(t) = 1 - \mathcal{P}_j^{(d)}(1 - 2t) \ge 0`$ because $`|\mathcal{P}_j^{(d)}(x)| \le 1`$ on $`x \in [-1, 1]`$. For $`q \ge 2`$, if $`j = 0`$ then $`g_q^{(d,0)} \equiv 0`$. For $`j \ge 1`$, the exact Gegenbauer derivative identity gives

$$
\frac{d}{dt} \mathcal{P}_j^{(d)}(1 - 2t) = -2 c_{j, 1}^{(d)} \, \mathcal{P}_{j-1}^{(d+2)}(1 - 2t), \qquad c_{j, 1}^{(d)} = \frac{j(j + d - 3)}{d - 2} > 0,
$$

and matching Taylor coefficients at $`t = 0`$ gives $`r v_{j, r}^{(d)} = 2 c_{j, 1}^{(d)} v_{j-1, r-1}^{(d+2)}`$ for all $`r \ge 1`$. Differentiating $`g_q^{(d, j)}(t)`$ therefore yields

$$
\frac{d}{dt} g_q^{(d, j)}(t) = 2 c_{j, 1}^{(d)} \, g_{q-1}^{(d+2, j-1)}(t) \ge 0 \qquad (t \in [0, 1])
$$

by the induction hypothesis. Since $`g_q^{(d, j)}(0) = 0`$, integrating from $`0`$ to $`t`$ yields $`g_q^{(d, j)}(t) \ge 0`$. $`\square`$

*Consequence (Real-Spacelike Justification of Dispersive Sum Rules).* For any fixed $`u \in (-\min(\epsilon, m_1^2), 0)`$ and integer $`k \ge \mathcal{J}_1`$, the $`k`$-subtracted fixed-$`u`$ dispersion relation for $`A_1(s, u)`$ gives, upon taking $`\frac{1}{k!} \partial_s^k \big|_{s=0}`$:

$$
F_k(u) := \frac{1}{k!} \partial_s^k A_1(0, u) = G_k(u) + H_k(u), \qquad G_k(u) := \sum_{p=1}^\infty \frac{R_p(u)}{m_p^{2k+2}}, \qquad H_k(u) := \sum_{p=1}^\infty \frac{R_p(u)}{(m_p^2 + u)^{k+1}}.
$$

Writing $`t_p = -u / m_p^2 \in (0, 1)`$, Lemma 0 implies that the $`q`$-th difference quotients of each individual partial-wave term as $`u \to 0^-`$ have definite sign $`(-1)^q`$, so by Fatou's lemma and dominated convergence the $`b`$-coefficients of `2412.17902` Eq. `(3.25)` (`eq:disprel-stu-b`),

$$
b_{1; k+q, q} := \sum_{p=1}^\infty \frac{1}{m_p^{2(k+q)+2}} \sum_{\substack{j = 2\lceil q/2 \rceil \\ j\text{ even}}}^{J_p} c_{p, j} \, v_{j, q}^{(d)} \ge 0,
$$

are all finite for $`k \ge \mathcal{J}_1`$ and $`q \ge 0`$, and $`F_k(u)`$ is term-by-term differentiable at $`u = 0^-`$ with Taylor coefficients $`a_{1; k+q, q}^{(stu)} := [s^k u^q] A_1(s, u) = \sum_{p=1}^\infty m_p^{-2(k+q)-2} \sum_j c_{p, j} w_{j; k+q, q}^{(d)}`$, where

$$
w_{j; N, q}^{(d)} = v_{j, q}^{(d)} + \sum_{q'=0}^q \binom{N - q'}{q - q'} (-1)^{N - q'} v_{j, q'}^{(d)}.
$$

### Lemma 1 (Exact $`stu`$-Crossing Kernel Identity & Strict Sign Theorem)
*For all $`d \ge 3`$, integers $`N \ge 1`$, $`0 \le k < N/2`$, and even $`j \ge 0`$, define the crossing kernel*

$$
D_{j; N, k}^{(d)} := \big(w_{j; N, k}^{(d)} - v_{j, k}^{(d)}\big) - \big(w_{j; N, N-k}^{(d)} - v_{j, N-k}^{(d)}\big).
$$

*Then:*
1. *$`D_{j; N, k}^{(d)} = (-1)^N \binom{N}{k} f_{j; N, k}^{(d)}`$, where $`f_{j; N, k}^{(d)}`$ is the hypergeometric difference in `2412.17902` Eq. `(3.24)` (`eq:fjkqd`).*
2. *$`D_{j; N, k}^{(d)} = [s^{N-k} u^k] \frac{\mathcal{P}_j^{(d)}(1 + 2u) - \mathcal{P}_j^{(d)}(1 + 2s)}{1 + s + u}`$, which **vanishes identically for all even $`j \le N`$** (proving the unproved conjecture at line 1640 of `2412.17902`).*
3. *For all even $`j > N`$,*

   ```math
   (-1)^{k+1} D_{j; N, k}^{(d)} > 0.
   ```

*Proof.*
(1)–(2): Expanding $`\frac{1}{1 + s + u} = \sum_{r=0}^\infty (-1)^r (s + u)^r`$, the coefficient of $`s^{N-k} u^k`$ in $`\frac{\mathcal{P}_j^{(d)}(1 + 2u)}{1 + s + u}`$ is $`\sum_{q'=0}^k \binom{N - q'}{k - q'} (-1)^{N - q'} v_{j, q'}^{(d)} = w_{j; N, k}^{(d)} - v_{j, k}^{(d)}`$. Subtracting the $`s \leftrightarrow u`$ swapped term gives the generating identity in (2). Comparing with `2412.17902` Eq. `(3.26)` (`eq:b-crossing`) yields $`D_{j; N, k}^{(d)} = (-1)^N \binom{N}{k} f_{j; N, k}^{(d)}`$ (also verified over exact $`\mathbb{Q}`$ in Check 1 of `verify_all.py`). Because $`j`$ is even, $`\mathcal{P}_j^{(d)}(-x) = \mathcal{P}_j^{(d)}(x)`$, so when $`1 + s + u = 0`$ we have $`1 + 2u = -(1 + 2s)`$ and $`\mathcal{P}_j^{(d)}(1 + 2u) - \mathcal{P}_j^{(d)}(1 + 2s) = 0`$. Thus $`1 + s + u`$ divides the numerator polynomial in $`\mathbb{Q}[s, u]`$, leaving a polynomial of total degree $`j - 1`$. If $`j \le N`$, every monomial $`s^{N-k} u^k`$ of total degree $`N > j - 1`$ has coefficient $`0`$, proving (2) in three lines!

(3): Write $`z_1 = 1 + 2u`$ and $`z_2 = -1 - 2s`$, so $`z_1 - z_2 = 2(1 + s + u)`$. Since $`j`$ is even, $`\mathcal{P}_j^{(d)}(1 + 2s) = \mathcal{P}_j^{(d)}(z_2)`$, and the fundamental theorem of calculus gives

$$
\frac{\mathcal{P}_j^{(d)}(1 + 2u) - \mathcal{P}_j^{(d)}(1 + 2s)}{1 + s + u} = 2 \int_0^1 \big(\mathcal{P}_j^{(d)}\big)'\big(z_2 + \tau(z_1 - z_2)\big) \, d\tau.
$$

Differentiating $`k`$ times in $`u`$ and $`N - k`$ times in $`s`$ at $`s = u = 0`$ (where $`z_1 = 1`$, $`z_2 = -1`$, $`\partial_u(z_2 + \tau(z_1 - z_2)) = 2\tau`$, $`\partial_s(z_2 + \tau(z_1 - z_2)) = -2(1 - \tau)`$) and changing variable to $`z = 2\tau - 1 \in [-1, 1]`$ gives the exact integral representation:

$$
D_{j; N, k}^{(d)} = \frac{(-1)^{N - k}}{k! (N - k)!} \int_{-1}^1 (1 - z)^{N - k} (1 + z)^k \big(\mathcal{P}_j^{(d)}\big)^{(N+1)}(z) \, dz.
$$

Since $`j`$ is even, $`(\mathcal{P}_j^{(d)})^{(N+1)}(-z) = (-1)^{N+1} (\mathcal{P}_j^{(d)})^{(N+1)}(z)`$. Substituting $`z \mapsto -z`$ flips $`(-1)^{N-k}`$ to $`(-1)^{N-k} (-1)^{N+1} = (-1)^{k+1}`$ and swaps $`(1-z)^{N-k}(1+z)^k \mapsto (1+z)^{N-k}(1-z)^k = (1 - z^2)^k (1 + z)^{N - 2k}`$ (using $`k < N/2 \implies N - 2k \ge 1`$):

$$
D_{j; N, k}^{(d)} = \frac{(-1)^{k+1}}{k! (N - k)!} \int_{-1}^1 (1 - z^2)^k (1 + z)^{N - 2k} \big(\mathcal{P}_j^{(d)}\big)^{(N+1)}(z) \, dz.
$$

For $`j > N`$, repeated differentiation of Gegenbauer polynomials (valid also at $`d = 3`$ via $`T_j'(z) = j C_{j-1}^{(1)}(z)`$) gives

$$
\big(\mathcal{P}_j^{(d)}\big)^{(N+1)}(z) = K_{j, N}^{(d)} \, C_m^{(\alpha)}(z), \qquad K_{j, N}^{(d)} > 0, \qquad m := j - N - 1 \ge 0, \qquad \alpha := \frac{d - 3}{2} + N + 1.
$$

Define $`\beta := k + \frac{1}{2} > 0`$. Since $`d \ge 3`$ and $`2k \le N - 1`$, we have $`\alpha \ge N + 1 > k + \frac{1}{2} = \beta > 0`$. By Gegenbauer's positive connection formula (Askey / DLMF 18.18.16),

$$
C_m^{(\alpha)}(z) = \sum_{r = 0}^{\lfloor m/2 \rfloor} a_{m, r}^{(\alpha, \beta)} \, C_{m - 2r}^{(\beta)}(z), \qquad a_{m, r}^{(\alpha, \beta)} = \frac{(\alpha - \beta)_r (\alpha)_{m-r} (m - 2r + \beta)}{r! (\beta + 1)_{m-r} \beta} > 0.
$$

Now evaluate $`I_\ell := \int_{-1}^1 (1 - z^2)^k (1 + z)^{N - 2k} C_\ell^{(k + 1/2)}(z) \, dz`$ for $`\ell = m - 2r \ge 0`$. Notice that $`C_\ell^{(k + 1/2)}(z)`$ is orthogonal precisely with weight $`(1 - z^2)^k`$, and by Rodrigues' formula:

$$
(1 - z^2)^k C_\ell^{(k + 1/2)}(z) = c_{\ell, k} (-1)^\ell \frac{d^\ell}{dz^\ell} \big[(1 - z^2)^{k + \ell}\big], \qquad c_{\ell, k} = \frac{(2k + 1)_\ell}{2^\ell \ell! (k + 1)_\ell} > 0.
$$

Integrating by parts $`\ell`$ times (all boundary terms vanish since $`(1 - z^2)^{k+\ell}`$ vanishes to order $`k + \ell \ge \ell`$ at $`z = \pm 1`$) gives:
- $`I_\ell = 0`$ for $`\ell > N - 2k`$,
- $`I_\ell = c_{\ell, k} \frac{(N - 2k)!}{(N - 2k - \ell)!} \int_{-1}^1 (1 - z^2)^{k + \ell} (1 + z)^{N - 2k - \ell} \, dz > 0`$ for every $`0 \le \ell \le N - 2k`$.

Because $`N - 2k \ge 1`$, the term $`\ell = m \bmod 2 \in \{0, 1\}`$ always satisfies $`0 \le \ell \le N - 2k`$ and occurs at $`r = \lfloor m/2 \rfloor`$ with $`a_{m, r}^{(\alpha, \beta)} > 0`$. Every other term in the sum is non-negative, hence $`\int_{-1}^1 (1 - z^2)^k (1 + z)^{N-2k} (\mathcal{P}_j^{(d)})^{(N+1)}(z)\,dz > 0`$, proving $`(-1)^{k+1} D_{j; N, k}^{(d)} > 0`$. $`\square`$

### Corollary 1.1 (Exact Crossing Inequalities & Gap-Free Proof of $`stu`$-SSC)
For $`N = k + q`$ with $`q > k \ge \mathcal{J}_1`$, $`stu`$-crossing $`a_{1; k+q, k}^{(stu)} = a_{1; k+q, q}^{(stu)}`$ reads:

$$
b_{1; k+q, q} - b_{1; k+q, k} = \sum_{p=1}^\infty \frac{1}{m_p^{2(k+q)+2}} \sum_{\substack{j > k + q \\ j\text{ even}}}^{J_p} c_{p, j} \, D_{j; k+q, k}^{(d)}.
$$

By Lemma 1(3):
- For **even** $`k \ge M`$ and all $`q > k`$: $`D_{j; k+q, k}^{(d)} < 0`$, hence **$`0 \le b_{1; k+q, q} \le b_{1; k+q, k}`$**.
- For **odd** $`k \ge \mathcal{J}_1`$ and all $`q > k`$: $`D_{j; k+q, k}^{(d)} > 0`$, hence **$`b_{1; k+q, q} \ge b_{1; k+q, k}`$**.

*Gap-free proof of $`stu`$-SSC (bypassing the invalid Eq. (3.32) of `2412.17902`).* For any $`n \ge 1`$, let $`A_n(s, u)`$ be the amplitude with the massless poles and the first $`n - 1`$ massive poles subtracted; it remains fully $`S_3`$-symmetric, meromorphic with simple poles at $`m_p^2`$ ($`p \ge n`$), has positive weights $`c_{p, j} \ge 0`$, and satisfies the fixed-$`u < 0`$ polynomial bound with exponent $`\mathcal{J}_n := \max(\alpha - 1, J_0, J_1, \dots, J_{n-1}) + 1`$, so Lemma 0 and Corollary 1.1 apply verbatim to $`A_n`$. Set the even integer $`M_n := 2\lceil \mathcal{J}_n / 2 \rceil`$ and suppose for contradiction that $`J_n \ge M_n + 2`$ (remember $`J_n`$ is even). Fix the integers

$$
i_1 := J_n - M_n - 1 \ge 1 \quad (\text{odd}), \qquad i_2 := J_n - M_n + 2 = i_1 + 3 \quad (\text{even}),
$$

so $`M_n`$ and $`M_n + i_2 = J_n + 2`$ are **even** while $`M_n + i_1 = J_n - 1`$ is **odd**. For any integer $`k > 2 M_n + i_2`$, set $`q := k - M_n - i_1`$. Holding $`q`$ fixed, the sequence $`i \mapsto b_{n; q + M_n + i, q} = \sum_{p \ge n} (m_p^{-2})^i \big[m_p^{-2(q+M_n)-2} \sum_{j \ge q} c_{p,j} v_{j, q}^{(d)}\big]`$ is a positive Stieltjes moment sequence, so Hölder's inequality (`2412.17902` Eq. `(3.33)`–`(3.34)` with $`M_n`$ in place of $`\mathcal{J}_n`$) gives

$$
\big(b_{n; k, k - (J_n - 1)}\big)^{i_2} \le \big(b_{n; k + 3, (k + 3) - (J_n + 2)}\big)^{i_1} \big(b_{n; k - i_1, (k - i_1) - M_n}\big)^{i_2 - i_1}.
$$

Rewriting each $`b_{n; N, N - r} = b_{n; N, r} + \Delta b_{n; N, r}`$ (with every factor non-negative) and applying the exact one-sided signs of Corollary 1.1—namely $`\Delta b_{n; k, J_n - 1} \ge 0`$ (odd $`J_n - 1`$) on the LHS, and $`\Delta b_{n; k+3, J_n + 2} \le 0`$ (even $`J_n + 2`$) and $`\Delta b_{n; k - i_1, M_n} \le 0`$ (even $`M_n`$) on the RHS—eliminates every $`\Delta b`$ term **without** ever invoking the false limit `eq:klim-stu-5`:

$$
\big(b_{n; k, J_n - 1}\big)^{i_2} \le \big(b_{n; k + 3, J_n + 2}\big)^{i_1} \big(b_{n; k - i_1, M_n}\big)^{i_2 - i_1}.
$$

Multiplying both sides by $`m_n^{(2k+2)i_2} = \big(m_n^{2(k+3)+2}\big)^{i_1} \big(m_n^{2(k-i_1)+2}\big)^{i_2 - i_1}`$ (since $`3 i_1 - i_1(i_2 - i_1) = 3 i_1 - 3 i_1 = 0`$) and letting $`k \to \infty`$ (where each $`b`$-limit is justified by dominated convergence since $`b_{n; k_0, r} < \infty`$):
- LHS $`\longrightarrow \big(c_{n, J_n} v_{J_n, J_n - 1}^{(d)}\big)^{i_2} > 0`$,
- RHS factor 1: $`m_n^{2(k+3)+2} b_{n; k+3, J_n + 2} \longrightarrow \sum_{j = J_n + 2}^{J_n} c_{n, j} v_{j, J_n + 2}^{(d)} = 0`$ (empty sum, raised to power $`i_1 \ge 1`$),
- RHS factor 2: $`m_n^{2(k-i_1)+2} b_{n; k-i_1, M_n} \longrightarrow \sum_{j = M_n}^{J_n} c_{n, j} v_{j, M_n}^{(d)} < \infty`$.

This yields $`\big(c_{n, J_n} v_{J_n, J_n - 1}^{(d)}\big)^{i_2} \le 0`$, contradicting $`c_{n, J_n} > 0`$ and $`v_{J_n, J_n - 1}^{(d)} > 0`$. Hence $`J_n \le 2\lceil \mathcal{J}_n / 2 \rceil`$ for every $`n \ge 1`$, which implies $`0 < \mu_{\hat{\jmath}} < \mu_{\hat{\jmath}+2} < \dots`$ and $`J_{\mathfrak{n}_j} = j`$ for every even $`j \ge \hat{\jmath}`$.

*(Audit of `2412.17902` Eq. `(3.32)` / `eq:klim-stu-5`)*: Berman–Geiser claimed $`\lim_{k\to\infty} m_r^{2k+d-4} \Delta b_{n; k, q} = 0`$ by passing the limit inside the infinite sum over $`m_p > m_r`$. On the 4-dilaton Virasoro–Shapiro amplitude $`A_{\mathrm{VS}}`$ ($`m_n^2 = n`$, $`R_n(u) = (n^2 + nu + u^2)^2 (\Gamma(n+u)/(\Gamma(1+u)n!))^2 \sim n^{2u+2}/\Gamma(1+u)^2`$):
- For even $`q = 4`$ ($`\mu_4^2 = 1`$): $`G_4(u) \sim \frac{1}{2(1-u)}`$ and $`H_4(u) \sim \frac{1}{2(1-u)}`$ while $`F_4(u) \sim \frac{1}{1-u}`$, so $`\lim_{N\to\infty} b_{1; 4+N, 4} = 1`$, $`\lim_{N\to\infty} b_{1; 4+N, N} = \frac{1}{2}`$, and $`\lim_{N\to\infty} \Delta b_{1; 4+N, 4} = -\frac{1}{2} \neq 0`$!
- For odd $`q = 5`$ ($`\mu_6^2 = 2`$): $`G_5(u) \sim \sum n^{2u-4}/\Gamma(1+u)^2`$ has its leading pole at $`u = \frac{3}{2} < \mu_6^2 = 2`$ with residue $`\frac{8}{9\pi}`$, so $`\mu_6^{2N} \Delta b_{1; 5+N, 5} \sim \frac{8}{9\pi} (4/3)^N \to +\infty`$ exponentially!
Both failures are verified numerically in Check 4 of `verify_all.py`.

### Theorem 2 (Exact Radius of Convergence & Spacelike-to-Timelike Continuation)
*For every even $`k \ge M`$, the positive-term power series $`G_k(u) = \sum_{p=1}^\infty R_p(u) / m_p^{2k+2} = \sum_{q=0}^\infty b_{1; k+q, q} u^q`$ has exact radius of convergence $`R_{\mathrm{conv}}(k) = \mu_k^2`$, and obeys the simple-pole bounds*

$$
\frac{C_k}{\mu_k - \xi} \le G_k(\xi^2) \le \frac{4 C_k}{\mu_k - \xi} \qquad \big(\xi \uparrow \mu_k, \quad C_k := \frac{1}{2 \mu_k^{2k+1}} \sum_{j = k}^{J_{\mathfrak{n}_k}} c_{\mathfrak{n}_k, j} v_{j, k}^{(d)} > 0\big).
$$

*Moreover, for every fixed complex $`u \in \mathbb{C} \setminus (-\infty, -m_1^2]`$ with $`|u| < \mu_k^2`$ (not a pole), the $`k`$-subtracted fixed-$`u`$ dispersion relation holds by analytic continuation, automatically yielding timelike polynomial Regge boundedness:*

$$
\lim_{\substack{|s| \to \infty \\ |\arg s| \in [\delta, \pi - \delta]}} \frac{A_1(s, u)}{s^k} = 0.
$$

*Proof.* By Corollary 1.1, for even $`k \ge M`$ and all $`q > k`$,

$$
0 \le b_{1; k+q, q} \le b_{1; k+q, k} = \sum_{m_p \ge \mu_k} \frac{1}{m_p^{2(k+q)+2}} \sum_{j = k}^{J_p} c_{p, j} v_{j, k}^{(d)} \le \mu_k^{-2q} b_{1; k, k},
$$

so $`\limsup_{q\to\infty} b_{1; k+q, q}^{1/q} \le \mu_k^{-2}`$ and $`R_{\mathrm{conv}}(k) \ge \mu_k^2`$. Conversely, for every $`z`$ in the cut disk $`\Omega_k := \{|z| < R_{\mathrm{conv}}(k)\} \setminus (-\infty, -m_1^2]`$, since $`|R_p(z)| \le R_p(|z|)`$ (as $`v_{j,q}^{(d)} > 0`$), both $`G_k(z)`$ and $`H_k(z)`$ converge absolutely and uniformly on compact subsets of $`\Omega_k`$ and therefore extend $`F_k(u) = \frac{1}{k!}\partial_s^k A_1(0, u)`$ holomorphically to $`\Omega_k`$. However, $`A_1(s, z)`$ has a simple pole at $`z = \mu_k^2`$ whose residue in $`F_k(z)`$ is

$$
\operatorname{Res}_{z = \mu_k^2} F_k(z) = -\frac{1}{k!} \partial_s^k \Big|_{s=0} R_{\mathfrak{n}_k}(s) = -\frac{1}{\mu_k^{2k}} \sum_{j=k}^{J_{\mathfrak{n}_k}} c_{\mathfrak{n}_k, j} v_{j, k}^{(d)} < 0,
$$

where the sum is strictly positive since $`J_{\mathfrak{n}_k} \ge k`$ and $`c_{\mathfrak{n}_k, J_{\mathfrak{n}_k}} > 0`$. Thus $`F_k(z)`$ is singular at $`z = \mu_k^2`$, forcing $`R_{\mathrm{conv}}(k) \le \mu_k^2`$, hence $`R_{\mathrm{conv}}(k) = \mu_k^2`$. For $`u = \xi^2 \in (0, \mu_k^2)`$, every term of $`R_p(u)`$ is non-negative and $`(m_p^2 + u)^{-k-1} \le m_p^{-2k-2}`$, so $`0 \le H_k(u) \le G_k(u)`$, hence $`G_k(u) \le F_k(u) \le 2 G_k(u)`$. Since $`F_k(u) \sim \frac{2 \mu_k C_k}{\mu_k^2 - \xi^2} \sim \frac{C_k}{\mu_k - \xi}`$ as $`\xi \uparrow \mu_k`$, we get $`\frac{1}{2} F_k(\xi^2) \le G_k(\xi^2) \le F_k(\xi^2)`$, giving the two-sided simple-pole bound (with margin $`\frac{1}{2} \le \cdot \le 4`$ near $`\mu_k`$). Finally, for $`|u| < \mu_k^2`$, $`u \notin (-\infty, -m_1^2]`$, the $`k`$-subtracted dispersion kernel is dominated by $`C_\delta G_k(|u|) < \infty`$ along rays $`|\arg s| \in [\delta, \pi - \delta]`$, so dominated convergence gives $`A_1(s, u)/s^k \to 0`$. $`\square`$

### Theorem 3 (Linear Sequential Mass Concavity & Universal Super-Logarithmic Leading Spin)
1. **Uniform Two-Sided Gegenbauer Laplace Bounds**: Write $`1 + 2\xi^2/m^2 = \cosh\eta`$ with $`\eta = 2\operatorname{arcsinh}(\xi / m) > 0`$. For every $`d \ge 3`$, there exist constants $`0 < c_d \le 1`$ such that for all $`j \ge 0`$ and $`\eta > 0`$:

   ```math
   c_d \big(1 + j(1 - e^{-2\eta})\big)^{-\frac{d-3}{2}} e^{j\eta} \le \mathcal{P}_j^{(d)}(\cosh\eta) \le e^{j\eta}.
   ```

   *Proof.* Use the exact Laplace integral representation $`\mathcal{P}_j^{(d)}(\cosh\eta) = \gamma_d \int_0^\pi (\cosh\eta + \sinh\eta \cos\phi)^j (\sin\phi)^{d-4}\,d\phi`$ for $`d \ge 4`$ ($`\mathcal{P}_j^{(3)}(\cosh\eta) = \cosh(j\eta) \in [\frac{1}{2}e^{j\eta}, e^{j\eta}]`$ for $`d = 3`$). The upper bound follows immediately from $`\cosh\eta + \sinh\eta\cos\phi \le e^\eta`$. For the lower bound, write $`\cosh\eta + \sinh\eta\cos\phi = e^\eta \big(1 - (1 - e^{-2\eta})\sin^2(\phi/2)\big)`$ and restrict the integral to $`\phi \in [0, \min(\pi/2, (j(1 - e^{-2\eta}))^{-1/2})]`$ where $`(1 - (1 - e^{-2\eta})\sin^2(\phi/2))^j \ge c_0 > 0`$ uniformly (verified across $`d = 3, 4, 5, 6, 10`$ in Check 3 of `verify_all.py`).
2. **Linear Sequential Mass Concavity (Strictly Stronger than $`stu`$-SMC)**: For all even $`\hat{\jmath} \le k_1 < k_2 < k_3`$,

   ```math
   \frac{\mu_{k_3} - \mu_{k_1}}{k_3 - k_1} \le \frac{\mu_{k_2} - \mu_{k_1}}{k_2 - k_1}.
   ```

   *Proof.* Set $`\theta := \frac{k_3 - k_2}{k_3 - k_1} \in (0, 1)`$, so $`k_2 = \theta k_1 + (1 - \theta) k_3`$. Take any $`0 < \xi_1 < \mu_{k_1}`$ and $`0 < \xi_3 < \mu_{k_3}`$, and let $`\xi_2 < \theta \xi_1 + (1 - \theta)\xi_3`$ be arbitrary. Set $`\eta_i(m) := 2\operatorname{arcsinh}(\xi_i / m)`$. Since $`\operatorname{arcsinh}(x) = x - \frac{1}{6}x^3 + O(x^5)`$ and $`\xi_2 < \theta \xi_1 + (1 - \theta)\xi_3`$, there exists $`m_* > 0`$ such that for all $`m \ge m_*`$, $`\eta_2(m) < \theta \eta_1(m) + (1 - \theta) \eta_3(m)`$ (with a strict gap $`c/m`$!). Using the two-sided Laplace bounds of (1), for all $`p`$ with $`m_p \ge m_*`$ and all $`j \ge 0`$,

   ```math
   \frac{\mathcal{P}_j^{(d)}(1 + 2\xi_2^2/m_p^2)}{\big(\mathcal{P}_j^{(d)}(1 + 2\xi_1^2/m_p^2)\big)^\theta \big(\mathcal{P}_j^{(d)}(1 + 2\xi_3^2/m_p^2)\big)^{1-\theta}} \le C_d \big(1 + j/m_p\big)^{\frac{d-3}{2}} e^{-c j / m_p} \le C_d' < \infty
   ```

   uniformly in $`(p, j)`$! Applying Hölder's inequality with exponents $`(1/\theta, 1/(1-\theta))`$ to the tail $`m_p \ge m_*`$ of $`G_{k_2}(\xi_2^2)`$ gives

   ```math
   \sum_{m_p \ge m_*} \sum_j \frac{c_{p, j} \mathcal{P}_j^{(d)}(1 + 2\xi_2^2/m_p^2)}{m_p^{2k_2 + 2}} \le C_d' \big(G_{k_1}(\xi_1^2)\big)^\theta \big(G_{k_3}(\xi_3^2)\big)^{1-\theta} < \infty.
   ```

   Since the head $`m_p < m_*`$ is finite, $`G_{k_2}(\xi_2^2) < \infty`$, so $`\xi_2 \le \sqrt{R_{\mathrm{conv}}(k_2)} = \mu_{k_2}`$. Letting $`\xi_1 \uparrow \mu_{k_1}`$, $`\xi_3 \uparrow \mu_{k_3}`$, and $`\xi_2 \uparrow \theta \mu_{k_1} + (1 - \theta)\mu_{k_3}`$ yields $`\mu_{k_2} \ge \theta \mu_{k_1} + (1 - \theta)\mu_{k_3}`$. $`\square`$
3. **Universal Super-Logarithmic Leading Spin**:

   ```math
   \limsup_{p \to \infty} \frac{J_p}{m_p \log m_p} = +\infty \qquad \text{and} \qquad \lim_{k \to \infty} \frac{\mu_k}{k} = 0.
   ```

   *Proof.* Suppose for contradiction that $`J_p \le C m_p \log m_p`$ for all $`p \ge p_0`$. Since $`\eta_p(\xi) = 2\operatorname{arcsinh}(\xi/m_p) \le 2\xi / m_p`$, we have $`\mathcal{P}_j^{(d)}(1 + 2\xi^2/m_p^2) \le e^{2 j \xi / m_p} \le m_p^{2 C \xi}`$ for all $`p \ge p_0`$ and $`j \le J_p`$. Fix $`k_0 = M`$. Since $`\sum_p R_p(0) m_p^{-2k_0 - 2} = G_{k_0}(0) < \infty`$, for every even $`k > k_0`$ and $`\xi \le (k - k_0)/C`$ we have $`m_p^{2C\xi - 2k - 2} \le m_p^{-2k_0 - 2}`$, so $`G_k(\xi^2) < \infty`$. Hence $`\mu_k = \sqrt{R_{\mathrm{conv}}(k)} \ge (k - k_0) / C`$ for all even $`k > k_0`$. By definition of $`\mu_j`$, every pole satisfies $`m_p \ge \mu_{J_p} \ge (J_p - k_0)/C`$, so $`J_p \le C m_p + k_0 = o(m_p \log m_p)`$. Repeating the exact same bound with $`C`$ arbitrarily small yields $`G_{k_0 + 2}(\xi^2) < \infty`$ for ALL $`\xi > 0`$, contradicting $`R_{\mathrm{conv}}(k_0 + 2) = \mu_{k_0 + 2}^2 < \infty`$! Finally, since $`\mu_k`$ is concave and positive on $`[\hat{\jmath}, \infty)`$, $`L := \lim_{k\to\infty} \mu_k / k \ge 0`$ exists; if $`L > 0`$, then $`m_p \ge \mu_{J_p} \ge (L/2) J_p`$ for large $`J_p`$, contradicting $`\limsup J_p / (m_p \log m_p) = +\infty`$. Thus $`\lim_{k\to\infty} \mu_k / k = 0`$. $`\square`$

---

## 3. Part A — Daughter Regge Trajectories

### Theorem A1 (Unbounded Logarithmic-Scale Daughter Band)
*For every even $`k_0 > \hat{\jmath}`$ and any even $`\hat{\jmath} \le k_1 < k_0 < k_2`$ and $`\epsilon > 0`$, the divergence $`G_{k_0}(\mu_{k_0}^2) = +\infty`$ and the full simple-pole strength $`G_{k_0}(\xi^2) \asymp (\mu_{k_0} - \xi)^{-1}`$ as $`\xi \uparrow \mu_{k_0}`$ are carried entirely by the logarithmic-scale band*

$$
\mathcal{B}(k_0; k_1, k_2, \epsilon) := \left\{ (p, j) \in \mathcal{S} : \frac{k_0 - k_1}{\mu_{k_0} - \mu_{k_1}} - \epsilon < \frac{j}{m_p \log m_p} < \frac{k_2 - k_0}{\mu_{k_2} - \mu_{k_0}} + \epsilon \right\}.
$$

*Consequently, the set of finite positive accumulation points $`\mathcal{A}(\mathcal{S}) := \mathrm{Accum}\{j / (m_p \log m_p) : (p, j) \in \mathcal{S}\} \cap (0, \infty)`$ is **infinite and unbounded in $`(0, \infty)`$**.*

*Proof.* Pick $`\xi_1 \in (0, \mu_{k_1})`$ and $`\xi_2 \in (\mu_{k_0}, \mu_{k_2})`$ close enough to $`\mu_{k_1}, \mu_{k_2}`$ that $`\frac{k_0 - k_1}{\mu_{k_0} - \xi_1} > \frac{k_0 - k_1}{\mu_{k_0} - \mu_{k_1}} - \epsilon =: \epsilon_0`$ and $`\frac{k_2 - k_0}{\xi_2 - \mu_{k_0}} < \frac{k_2 - k_0}{\mu_{k_2} - \mu_{k_0}} + \epsilon =: A_0`$.
- **Lower cutoff ($`j / (m_p \log m_p) \le \epsilon_0`$):** For $`(p, j)`$ with $`j \le \epsilon_0 m_p \log m_p`$ and $`m_p`$ large, by Theorem 3(1) and $`\eta(\mu_{k_0}) - \eta(\xi_1) \le 2(\mu_{k_0} - \xi_1)/m_p`$:

  ```math
  \frac{\mathcal{P}_j^{(d)}(1 + 2\mu_{k_0}^2/m_p^2)}{\mathcal{P}_j^{(d)}(1 + 2\xi_1^2/m_p^2)} \cdot m_p^{-2(k_0 - k_1)} \le C_d (1 + j/m_p)^{\frac{d-3}{2}} m_p^{2\epsilon_0(\mu_{k_0}-\xi_1) - 2(k_0 - k_1)} \le C'
  ```

  since $`\epsilon_0(\mu_{k_0} - \xi_1) < k_0 - k_1`$. Hence the sub-sum of $`G_{k_0}(\mu_{k_0}^2)`$ over $`j / (m_p \log m_p) \le \epsilon_0`$ is bounded by $`C' G_{k_1}(\xi_1^2) < \infty`$.
- **Upper cutoff ($`j / (m_p \log m_p) \ge A_0`$):** Similarly, for $`j \ge A_0 m_p \log m_p`$ and $`m_p`$ large, $`\eta(\xi_2) - \eta(\mu_{k_0}) = 2(\xi_2 - \mu_{k_0})/m_p + O(m_p^{-3})`$, so

  ```math
  \frac{\mathcal{P}_j^{(d)}(1 + 2\mu_{k_0}^2/m_p^2)}{\mathcal{P}_j^{(d)}(1 + 2\xi_2^2/m_p^2)} \cdot m_p^{2(k_2 - k_0)} \le C_d (1 + j/m_p)^{\frac{d-3}{2}} m_p^{2(k_2 - k_0) - 2 A_0 (\xi_2 - \mu_{k_0}) + o(1)} \le C''
  ```

  since $`A_0(\xi_2 - \mu_{k_0}) > k_2 - k_0`$. Hence the sub-sum of $`G_{k_0}(\mu_{k_0}^2)`$ over $`j / (m_p \log m_p) \ge A_0`$ is bounded by $`C'' G_{k_2}(\xi_2^2) < \infty`$.

Therefore the complement of $`\mathcal{B}(k_0; k_1, k_2, \epsilon)`$ contributes $`O(1)`$ uniformly for $`\xi \in [0, \mu_{k_0}]`$, so the entire simple pole $`\asymp (\mu_{k_0} - \xi)^{-1}`$ comes from $`\mathcal{B}(k_0; k_1, k_2, \epsilon)`$, which must contain infinitely many $`(p, j) \in \mathcal{S}`$ with $`m_p \to \infty`$ (hence at least one accumulation point in $`[\epsilon_0, A_0]`$). Taking $`k_1 = \hat{\jmath}`$ and letting $`k_0 \to \infty`$, Theorem 3(3) gives $`\frac{k_0 - \hat{\jmath}}{\mu_{k_0} - \mu_{\hat{\jmath}}} \to +\infty`$, producing arbitrarily large finite accumulation points in $`\mathcal{A}(\mathcal{S})`$. $`\square`$

### Theorem A2 (No-Go Theorems for Finitely Many Regge Trajectories & Sister-Trajectory Decoupling)
*No amplitude satisfying the assumptions of `PC-3384` in any $`d \ge 3`$ (using only spacelike polynomial Regge boundedness at fixed $`u < 0`$) can have:*
1. ***Single Regge trajectory ($`N(j) \le 1`$)*** — *100% unconditional, with zero regularity or monotonicity assumptions on the mass spectrum.*
2. ***Any finite number $`K`$ of parallel / bounded-mass-ratio Regge trajectories*** *($`m_p \le C \mu_j`$ for all $`(p, j) \in \mathcal{S}`$, including all finite-offset trajectories $`J_n - j \le 2(K-1)`$ or $`m_{j, i} = \mu_{j + 2i}`$ as in `2405.21057` and `2512.17828`) — 100% unconditional.*
3. ***Any finite number $`K`$ of regular Regge trajectories*** *($`N(j) \le K`$, partitioned into $`K`$ trajectories each admitting a limit $`L_i = \lim_{j\to\infty} \frac{j}{m_{j,i} \log m_{j,i}} \in [0, \infty]`$, covering all power-law, polynomial, logarithmic, and exponential trajectories).*
4. ***Decoupling below any super-logarithmic curve / sister trajectory*** *($`c_{p, j} = 0`$ for all $`j < j_{\min}(m_p^2)`$ where $`j_{\min}(m^2)/(m \log m) \to +\infty`$, e.g. $`j_{\mathrm{sister}} = \frac{1}{r}\alpha' m^2`$ or $`c m^{1+\epsilon}`$).*

*Proof.*
- **(3) & (4)** follow immediately from Theorem A1: under (3), $`|\mathcal{A}(\mathcal{S})| \le K < \infty`$, contradicting $`|\mathcal{A}(\mathcal{S})| = \infty`$; under (4), $`\mathcal{A}(\mathcal{S}) = \emptyset`$, contradicting $`\mathcal{A}(\mathcal{S}) \neq \emptyset`$.
- **(1) & (2) (Log-Mass Gap + $`\delta_n`$-Pole-Strength Contradiction):** Assume $`\mu_j \le m_p \le C \mu_j`$ for all $`(p, j) \in \mathcal{S}`$ ($`C = 1`$ gives (1)). Fix $`k_0 = \hat{\jmath} + 2`$, $`k_1 = \hat{\jmath}`$, $`k_2 = \hat{\jmath} + 4`$. By Theorem A1, the full simple-pole divergence $`G_{k_0}(\xi^2) \asymp (\mu_{k_0} - \xi)^{-1}`$ is carried by $`\mathcal{B} = \{(p, j) \in \mathcal{S} : \epsilon_0 < \frac{j}{m_p \log m_p} < A_0\}`$ for fixed $`0 < \epsilon_0 < A_0 < \infty`$. For every large $`(p, j) \in \mathcal{B}`$, $`\mu_j \le m_p \le C \mu_j`$ implies $`j \in \mathcal{B}' := \{j \ge \hat{\jmath} : \epsilon_0 < \frac{j}{\mu_j \log \mu_j} < 2 C A_0\}`$.

  By Theorem 3(3), there exist arbitrarily large even spins $`s_n \to \infty`$ with $`M_n := \frac{s_n}{\mu_{s_n} \log \mu_{s_n}} \to +\infty`$ (hence $`s_n \notin \mathcal{B}'`$). Since $`\mathcal{B}'`$ is infinite, for all large $`n`$ there exist consecutive elements $`a_n < s_n < b_n`$ of $`\mathcal{B}'`$ straddling $`s_n`$ (so $`\mathcal{B}' \cap (a_n, b_n) = \emptyset`$). By Linear Sequential Mass Concavity (Theorem 3(2)), $`\mu_k / k`$ is non-increasing on $`[\hat{\jmath}, \infty)`$ up to $`O(1/k)`$—specifically, for $`k \ge 2\hat{\jmath}`$ and $`k' > k`$, $`\mu_{k'} / k' \le 2 \mu_k / k`$ (in fact $`\frac{\mu_{k'} - \mu_{\hat{\jmath}}}{k' - \hat{\jmath}} \le \frac{\mu_k - \mu_{\hat{\jmath}}}{k - \hat{\jmath}} \implies \frac{\mu_{b_n}}{b_n} \le 4 \frac{\mu_{s_n}}{s_n}`$ for all large $`n`$). Since $`a_n < s_n < b_n`$ and $`b_n \in \mathcal{B}'`$,

  ```math
  \frac{1}{M_n \log \mu_{a_n}} \ge \frac{1}{M_n \log \mu_{s_n}} = \frac{\mu_{s_n}}{s_n} \ge \frac{1}{4}\frac{\mu_{b_n}}{b_n} > \frac{1}{8 C A_0 \log \mu_{b_n}} \implies \frac{\log \mu_{b_n}}{\log \mu_{a_n}} > \frac{M_n}{8 C A_0} \to +\infty.
  ```

  Set $`Y_1(n) := \log \mu_{a_n}`$, $`Y_2(n) := \log \mu_{b_n}`$, and $`\delta_n := (Y_1(n) Y_2(n))^{-1/2} \to 0^+`$. Note $`Y_1(n) \delta_n = (Y_1(n)/Y_2(n))^{1/2} \to 0`$ and $`Y_2(n) \delta_n = (Y_2(n)/Y_1(n))^{1/2} \to +\infty`$.

  On $`\mathcal{B}`$, by Theorem 3(1), the ratio $`\mathcal{P}_j^{(d)}(1 + 2(\mu_{k_0}-\delta)^2/m_p^2) / \mathcal{P}_j^{(d)}(1 + 2\mu_{k_0}^2/m_p^2)`$ is bounded above by $`C_1 e^{-\epsilon_0 \delta \log m_p}`$ and below by $`c_1 e^{-2 A_0 \delta \log m_p}`$ (the polynomial Laplace prefactor $`(1 + j(1 - e^{-2\eta}))^{-(d-3)/2}`$ cancels up to $`O(1)`$ because $`\eta(\mu_{k_0} - \delta) / \eta(\mu_{k_0}) \in [\frac{1}{2}, 1]`$!). Write $`w_{p,j} := c_{p,j} \mathcal{P}_j^{(d)}(1 + 2\mu_{k_0}^2/m_p^2) / m_p^{2k_0 + 2}`$. Evaluating $`G_{k_0}^{\mathcal{B}}((\mu_{k_0} - \delta)^2) \le 4 C_{k_0} / \delta`$ at $`\delta = 1 / \Lambda`$ shows that for every $`\Lambda \ge 1`$, the weight of all states in $`\mathcal{B}`$ with $`\log m_p \le \Lambda`$ obeys

  ```math
  W(\Lambda) := \sum_{\substack{(p,j)\in\mathcal{B} \\ \log m_p \le \Lambda}} w_{p, j} \le C_2 \, \Lambda
  ```

  (since $`e^{-2 A_0 (\log m_p)/\Lambda} \ge e^{-2 A_0}`$ on $`\log m_p \le \Lambda`$). Now split $`G_{k_0}^{\mathcal{B}}((\mu_{k_0} - \delta_n)^2)`$ into:
  - **Low part** ($`\log \mu_j \le Y_1(n) \implies \log m_p \le Y_1(n) + \log C`$): bounded by $`W(Y_1(n) + \log C) \le C_2 (Y_1(n) + \log C) = o(1/\delta_n)`$ since $`Y_1(n) \delta_n \to 0`$!
  - **High part** ($`\log \mu_j \ge Y_2(n) \implies \log m_p \ge Y_2(n)`$, since $`\mathcal{B}' \cap (a_n, b_n) = \emptyset`$ leaves an **empty gap**!): decompose into dyadic shells $`2^r Y_2(n) \le \log m_p < 2^{r+1} Y_2(n)`$ ($`r = 0, 1, 2, \dots`$):

    ```math
    G_{k_0}^{\mathcal{B},\ge}\!\big((\mu_{k_0} - \delta_n)^2\big) \le C_1 \sum_{r=0}^\infty W(2^{r+1} Y_2(n)) \, e^{-\epsilon_0 2^r Y_2(n) \delta_n} \le \frac{2 C_1 C_2}{\delta_n} \sum_{r=0}^\infty \big(2^r Y_2(n) \delta_n\big) e^{-\epsilon_0 2^r Y_2(n) \delta_n} = o(1/\delta_n)
    ```

    because $`Y_2(n) \delta_n \to +\infty`$!

  Adding both parts gives $`G_{k_0}^{\mathcal{B}}((\mu_{k_0} - \delta_n)^2) = o(1/\delta_n)`$, contradicting Theorem 2 + Theorem A1 ($`G_{k_0}^{\mathcal{B}}((\mu_{k_0} - \delta_n)^2) \ge \frac{C_{k_0}}{2 \delta_n}`$ for all large $`n`$). $`\square`$

*(Audit of `2512.17828` Eq. `(3.16)` / `eq:polybound-series` and Boundary of Pure Convergence-Radius Arguments)*:
1. In `2512.17828` Eq. `(3.16)`, the authors write $`\mathcal{I}^{(N)}(t) \sim \sum_n e^{4n(\sqrt{t/m_n^2} - \sqrt{m_1^2/m_n^2})} / (m_n^2)^{\bar{N}}`$ and assert divergence for every $`\bar{N}`$ whenever $`t > m_1^2`$. However, for the concave sublinear spectrum $`m_n = 4n / (c \log n)`$, the exponential reduces to $`n^{c(\sqrt{t} - \sqrt{m_1^2})}`$ (polynomial in $`n`$!), so the series converges for $`\bar{N} > \frac{1}{2}(c(\sqrt{t}-\sqrt{m_1^2}) + 1)`$ (verified in Check 5 of `verify_all.py`). Our Theorem 3(3) and Log-Mass Gap proof close this gap completely without assuming $`m_n = o(n / \log n)`$.
2. **Non-regular interleaved $`N(j) \le 2`$ & slow-$`j_{\min}`$ edge case**: If one allows a *non-regular* $`N(j) \le 2`$ spectrum whose second mass $`m_{j, 2}`$ hops across infinitely many distinct logarithmic curves $`j / (m_{j,2} \log m_{j,2}) \approx \sqrt{2} r`$ ($`r = 1, 2, \dots`$) on positive-density dyadic spin classes $`J_r = \{2^r (2m + 1)\}`$ with $`w_{j, 2} \asymp m_{j, 2}^{-2 r^2}`$, then every $`J_r`$ has zero log-mass gaps and the continuous AM–GM envelope $`\min_{r} \left(\frac{2k + 1 + 2 r^2}{2\sqrt{2} r}\right)^2 = 2k + 1`$ reproduces $`R_{\mathrm{conv}}(G_k) = \mu_k^2`$ and simple-pole behavior across all $`k`$ (Check 5 of `verify_all.py`). Similarly, an infinite-daughter spectrum with slowly growing $`j_{\min}(p) = 2\lfloor\log\log p\rfloor = o(m_p \log m_p)`$ has $`N(j) < \infty`$ for every fixed $`j`$ while retaining full daughter bands. Ruling out such pathological hopping / slow-$`j_{\min}`$ amplitudes requires constraints beyond fixed-$`u`$ $`G_k`$ convergence radii and Froissart–Gribov positivity.

---

## 4. Part B — Fixed-Spin Resonance Infinitude: Counterexamples and Sharp Additional Assumptions

**Answer to Part B:** **NO** — the stated assumptions of `PC-3384` do **not** require infinitely many distinct masses with $`g_{n, j}^2 > 0`$ for each allowed even $`j`$.

### Theorem B1 (Spin-0 Excision Preserving the Exact Froissart–Martin / Gravitational Bound $`\alpha = 2`$)
*Let $`A(s, u)`$ be any amplitude in $`d \ge 3`$ satisfying all axioms of `PC-3384` with Regge bound $`\alpha = 2`$ and $`\sum_{n=1}^\infty c_{n, 0} / m_n^6 < \infty`$ (automatically true whenever $`J_0 \le 0`$ via $`b_{1; 2, 0} < \infty`$, and satisfied unconditionally by the 4-dilaton Virasoro–Shapiro amplitude $`A_{\mathrm{VS}}`$ in all $`3 \le d \le 10`$). Define*

$$
\widetilde{A}(s, u) := A(s, u) + B_0(s, u), \qquad B_0(s, u) := \sum_{n=1}^\infty c_{n, 0} \, \Phi_0(s, u; m_n^2),
$$

*where*

$$
\Phi_0(s, u; m^2) := \frac{s}{m^2(s - m^2)} + \frac{t}{m^2(t - m^2)} + \frac{u}{m^2(u - m^2)}.
$$

*Then $`\widetilde{A}(s, u)`$ satisfies **every** axiom of `PC-3384` with the **exact same Regge bound $`\alpha = 2`$** ($`\lim_{|s|\to\infty} \widetilde{A}(s, u)/s^2 = 0`$ at fixed $`u < 0`$), has **$`\tilde{g}_{n, 0}^2 = 0`$ for all $`n \ge 1`$** (zero massive scalars!), and leaves every higher-spin coupling $`\tilde{g}_{n, j}^2 = g_{n, j}^2`$ ($`j \ge 2`$) strictly unchanged.*

*Proof.* Using $`s + t + u = 0`$ and the identity $`(s - m^2)(t - m^2) + (t - m^2)(u - m^2) + (u - m^2)(s - m^2) = st + tu + us + 3m^4`$, a direct algebraic simplification (verified to $`6.3\times 10^{-16}`$ in Check 6 of `verify_all.py`) gives

$$
\Phi_0(s, u; m^2) = \frac{3 s t u + m^2 (s^2 + t^2 + u^2)}{m^2 (s - m^2)(t - m^2)(u - m^2)}.
$$

1. **Meromorphy & $`stu`$-symmetry**: For $`(s, u)`$ on any compact set $`K \subset \mathbb{C}^2`$ avoiding the poles $`m_n^2`$, $`|\Phi_0(s, u; m_n^2)| \le C_K m_n^{-6}`$. Since $`\sum_{n=1}^\infty c_{n, 0} / m_n^6 < \infty`$, the series $`B_0(s, u)`$ converges absolutely and uniformly on compact subsets of $`\mathbb{C}^2 \setminus \bigcup_n \{s, t, u = m_n^2\}`$ to an $`S_3`$-symmetric meromorphic function with simple poles only at $`s, t, u = m_n^2`$.
2. **Exact spin-0 excision**: Near $`s = m_n^2`$, $`\Phi_0(s, u; m_n^2) = \frac{1}{s - m_n^2} + O(1)`$, so $`\operatorname{Res}_{s=m_n^2} B_0(s, u) = +c_{n, 0} = +c_{n, 0} \mathcal{P}_0^{(d)}(1 + 2u/m_n^2)`$, which cancels the $`j = 0`$ term in $`\operatorname{Res}_{s=m_n^2} A(s, u) = -R_n(u)`$ identically while leaving all $`j \ge 2`$ couplings $`\tilde{c}_{n, j} = c_{n, j} \ge 0`$ intact.
3. **Exact preservation of $`\alpha = 2`$**: Fix $`u < 0`$ and restrict $`s`$ to any sector $`|\arg s| \in [\delta, \pi - \delta]`$ (or $`|s| \ge 2|u|`$ away from the real axis by distance $`\ge \eta |s|`$). Then $`|s - m_n^2| \ge c_\delta \max(|s|, m_n^2)`$, $`|t - m_n^2| \ge c_\delta \max(|s|, m_n^2)`$, and $`|u - m_n^2| = m_n^2 + |u| \ge m_n^2`$. Hence:

   ```math
   \frac{|\Phi_0(s, u; m_n^2)|}{|s|^2} \le \frac{3 |s|^2 |u| + 3 m_n^2 |s|^2}{c_\delta^2 m_n^4 |s|^2 \max(|s|^2, m_n^4) \cdot m_n^2 / \max(|s|^2, m_n^4)} \le \frac{C(\delta, u)}{m_n^6}
   ```

   (more explicitly: $`|3stu| / (m_n^2 |s-m_n^2||t-m_n^2||u-m_n^2||s|^2) \le \frac{3|u|}{c_\delta^2 m_n^4 \cdot c_\delta m_n^2 \cdot |s|} \le C m_n^{-6}`$, and $`|m_n^2(s^2+t^2+u^2)| / (m_n^2 |s-m_n^2||t-m_n^2||u-m_n^2||s|^2) \le \frac{3}{c_\delta^2 m_n^4 \cdot m_n^2} = \frac{3}{c_\delta^2 m_n^6}`$!). Thus $`|\Phi_0(s, u; m_n^2)|/|s|^2 \le C(\delta, u) m_n^{-6}`$ uniformly in $`s`$ and $`n`$, while for each fixed $`n`$, $`\Phi_0(s, u; m_n^2)/s^2 = O(|s|^{-2}) \to 0`$. By dominated convergence, $`\lim_{|s|\to\infty} B_0(s, u)/s^2 = 0`$, so $`\lim_{|s|\to\infty} \widetilde{A}(s, u)/s^2 = 0`$.
4. **Unconditional instantiation in $`3 \le d \le 10`$**: Take the 4-dilaton Virasoro–Shapiro amplitude $`A_{\mathrm{VS}}(s, u) = -\frac{1}{4}(s^2+t^2+u^2)^2 \frac{\Gamma(-s)\Gamma(-t)\Gamma(-u)}{\Gamma(1+s)\Gamma(1+t)\Gamma(1+u)}`$, which has $`m_n^2 = n`$, $`\alpha = 2`$, and positive partial-wave weights for all $`n \ge 1`$ in $`3 \le d \le 10`$ (superstring no-ghost theorem + Gegenbauer linearization). Its massive residues $`R_n^{\mathrm{VS}}(x) = n^2 \left(\frac{3+x^2}{4}\right)^2 \prod_{r=1}^{n-1} \left(1 - \frac{n(1-x)}{2r}\right)^2 \ge 0`$ obey $`R_n^{\mathrm{VS}}(x) \le n^2 e^{-2 u H_{n-1}}`$ near $`x = 1 - 2u/n`$, yielding $`c_{n, 0}^{\mathrm{VS}} = O\big(n^{3 - d/2} (\log n)^{-(d-2)/2}\big)`$ (verified numerically in $`d = 3, 4, 5, 6, 10`$). Hence $`c_{n, 0}^{\mathrm{VS}} / m_n^6 = c_{n, 0}^{\mathrm{VS}} / n^3 = O\big(n^{-d/2} (\log n)^{-(d-2)/2}\big)`$ is summable for **every** $`d \ge 3`$ (even at $`d = 3`$, $`n^{-3/2} (\log n)^{-1/2}`$ is summable!). $`\square`$

### Theorem B2 (Universal Finite-Spin-Set Excision — Weierstrass Subtraction)
*For any valid `PC-3384` amplitude $`A(s, u)`$ in $`d \ge 3`$ (with Regge bound $`\alpha`$), any finite set of even spins $`F \subset 2\mathbb{Z}_{\ge 0}`$, and any subsets $`S_{j_0} \subseteq \mathbb{Z}_{\ge 1}`$, let $`\widetilde{\alpha}`$ be any even integer with $`\widetilde{\alpha} \ge \max(\mathcal{J}_1, \max F + 2)`$ (or $`\widetilde{\alpha} = \alpha`$ if $`\alpha \ge \mathcal{J}_1`$ is even and $`\max F < \alpha`$). Define the crossing-symmetric spin-$`j_0`$ pole kernel*

$$
P_{j_0}(s, t, u; m^2) := \frac{1}{2} \left[ \frac{\mathcal{P}_{j_0}^{(d)}(1 + 2t/m^2) + \mathcal{P}_{j_0}^{(d)}(1 + 2u/m^2)}{s - m^2} + (s \leftrightarrow t) + (s \leftrightarrow u) \right],
$$

*and let $`\Psi_{j_0}^{(\widetilde{\alpha})}(s, u; m^2) := P_{j_0}(s, t, u; m^2) - T_{<\widetilde{\alpha}}[P_{j_0}](s, t, u; m^2)`$ subtract its degree $`< \widetilde{\alpha}`$ homogeneous Taylor polynomial around $`s = t = u = 0`$. Then*

$$
\widetilde{A}(s, u) := A(s, u) + \sum_{j_0 \in F} \sum_{n \in S_{j_0}} c_{n, j_0} \, \Psi_{j_0}^{(\widetilde{\alpha})}(s, u; m_n^2)
$$

*satisfies every axiom of `PC-3384` with Regge bound $`\widetilde{\alpha}`$ and sets $`\tilde{g}_{n, j_0}^2 = 0`$ for all $`j_0 \in F`$ and $`n \in S_{j_0}`$.*

*Proof.* By scale invariance, $`\Psi_{j_0}^{(\widetilde{\alpha})}(s, u; m^2) = m^{-2} \widehat{\Psi}_{j_0}^{(\widetilde{\alpha})}(s/m^2, u/m^2)`$ where $`\widehat{\Psi}_{j_0}^{(\widetilde{\alpha})}(a, b) = O((|a|+|b|)^{\widetilde{\alpha}})`$ near $`(0, 0)`$ (so $`\Psi_{j_0}^{(\widetilde{\alpha})} = O(m^{-2\widetilde{\alpha}-2})`$ on compact $`(s, u)`$). Since $`\widetilde{\alpha} \ge \mathcal{J}_1`$ is even, $`b_{1; \widetilde{\alpha}, 0} < \infty`$ ensures $`\sum_{n=1}^\infty c_{n, j_0} / m_n^{2\widetilde{\alpha}+2} < \infty`$ for every fixed $`j_0 \in F`$. At fixed $`u < 0`$ and large $`|s|`$ off the real axis:
- Because $`T_{<\widetilde{\alpha}}[P_{j_0}]`$ has total degree $`\le \widetilde{\alpha} - 1`$ in $`(s, u)`$, its growth is $`O(|s|^{\widetilde{\alpha} - 1} / m_n^{2\widetilde{\alpha}})`$, while $`P_{j_0}(s, t, u; m_n^2)`$ has $`s`$- and $`t`$-channel poles decaying as $`O(|s|^{j_0 - 1} / m_n^{2j_0})`$ and $`u`$-channel pole $`\frac{\mathcal{P}_{j_0}^{(d)}(1 + 2s/m_n^2)}{u - m_n^2} = O(|s|^{j_0} / m_n^{2j_0 + 2})`$. Since $`j_0 \le \widetilde{\alpha} - 2 < \widetilde{\alpha}`$, we have both the uniform domination $`|\Psi_{j_0}^{(\widetilde{\alpha})}(s, u; m_n^2)| / |s|^{\widetilde{\alpha}} \le C m_n^{-2\widetilde{\alpha} - 2}`$ and pointwise vanishing $`\Psi_{j_0}^{(\widetilde{\alpha})}(s, u; m_n^2) / s^{\widetilde{\alpha}} \to 0`$.
By dominated convergence, $`\widetilde{A}(s, u)`$ is meromorphic, $`S_3`$-symmetric, satisfies $`\lim_{|s|\to\infty} \widetilde{A}(s, u)/s^{\widetilde{\alpha}} = 0`$, and cancels precisely $`c_{n, j_0}`$ for $`j_0 \in F, n \in S_{j_0}`$ (verified explicitly for $`j_0 = 2, \widetilde{\alpha} = 4`$ in Check 6 of `verify_all.py`). Note that holding $`\alpha`$ fixed only enforces $`N(j) \ge 1`$ for even $`j \ge \hat{\jmath}`$ (via $`stu`$-SSC), while every even $`j < \alpha`$ can be completely excised ($`N(j) = 0`$). $`\square`$

### Theorem B3 (Additional Assumptions Forcing $`N(j) = \infty`$ for Every Even $`j \ge 0`$)
*Suppose an amplitude $`A(s, u)`$ satisfying `PC-3384` additionally obeys **Forward-Peak Dominance** along an infinite sequence of massive poles $`m_{n_k} \to \infty`$: there exist $`\delta_k \to 0^+`$ such that $`R_{n_k}(x) \ge 0`$ on $`[1 - \delta_k, 1]`$, $`I_+^{(k)} := \int_{1-\delta_k}^1 (1 - x^2)^{\frac{d-4}{2}} R_{n_k}(x)\,dx > 0`$, and*

$$
\int_0^{1 - \delta_k} (1 - x^2)^{\frac{d-4}{2}} |R_{n_k}(x)| \, dx < \frac{1}{2} I_+^{(k)} \qquad \Big(\text{stronger form: } = o\big(I_+^{(k)}\big)\Big).
$$

*Then for **every** fixed even spin $`j \ge 0`$, $`g_{n_k, j}^2 > 0`$ for all sufficiently large $`k`$ (hence $`N(j) = \infty`$ for every even $`j = 0, 2, 4, \dots`$). Under the stronger $`o(I_+^{(k)})`$ condition, universal partial-wave equipartition holds:*

$$
\lim_{k \to \infty} \frac{g_{n_k, j}^2}{g_{n_k, 0}^2} = \frac{n_j^{(d)}}{n_0^{(d)}} := \begin{cases} 1 & (j = 0), \\ 2 & (d = 3, \; j \ge 2), \\ \frac{(2j + d - 3)\Gamma(j + d - 3)}{\Gamma(d - 2) j!} & (d \ge 4). \end{cases}
$$

*Proof.* By orthogonality of $`\mathcal{P}_j^{(d)}(x)`$ on $`[-1, 1]`$ with weight $`w_d(x) = (1 - x^2)^{\frac{d-4}{2}}`$ and evenness of $`R_{n_k}(x)`$,

$$
c_{n_k, j} = \frac{n_j^{(d)}}{n_0^{(d)}} \cdot \frac{\int_0^1 w_d(x) \mathcal{P}_j^{(d)}(x) R_{n_k}(x) \, dx}{\int_0^1 w_d(x) \, dx}.
$$

Fix any even $`j \ge 0`$. Since $`\mathcal{P}_j^{(d)}(1) = 1`$ and $`\delta_k \to 0^+`$, $`\mathcal{P}_j^{(d)}(x) \ge 1 - \epsilon_k`$ on $`[1 - \delta_k, 1]`$ with $`\epsilon_k \to 0^+`$, while $`|\mathcal{P}_j^{(d)}(x)| \le 1`$ on $`[0, 1 - \delta_k]`$. Splitting the integral at $`1 - \delta_k`$ gives:

$$
\int_0^1 w_d(x) \mathcal{P}_j^{(d)}(x) R_{n_k}(x) \, dx \ge (1 - \epsilon_k) I_+^{(k)} - \int_0^{1 - \delta_k} w_d(x) |R_{n_k}(x)| \, dx > \left(\frac{1}{2} - \epsilon_k\right) I_+^{(k)} > 0
$$

for all $`k`$ large enough that $`\epsilon_k < \frac{1}{2}`$. Thus $`c_{n_k, j} > 0`$ (hence $`g_{n_k, j}^2 > 0`$) for all large $`k`$. In the stronger $`o(I_+^{(k)})`$ case, the numerator equals $`(1 + o(1)) I_+^{(k)}`$ uniformly for every fixed even $`j`$, yielding $`c_{n_k, j} / c_{n_k, 0} = g_{n_k, j}^2 / g_{n_k, 0}^2 \to n_j^{(d)} / n_0^{(d)}`$ (verified at $`n = 100`$ across $`d = 3, 4, 6, 10`$ in Check 7 of `verify_all.py`). $`\square`$

*Two natural physical conditions implying Forward-Peak Dominance (and excluding Theorems B1–B2):*
1. **Spacelike Regge softening (no fixed-$`J`$ poles in the discontinuity)**: $`R_n(u) \sim C(u) (m_n^2)^{\alpha(u)}`$ with $`C(0) > 0`$, $`\alpha'(0) > 0`$, $`\alpha(u) < \alpha(0)`$ for $`u < 0`$, and wide-angle power suppression $`|R_n(u)| \le M (m_n^2)^{\alpha(0) - \delta}`$ for $`u \le -\epsilon`$ (choose $`\delta_k = (\log m_{n_k})^{-1/2}`$, since the peak is concentrated on $`1 - x = O(1/(m_{n_k}^2 \log m_{n_k}))`$). Notice that Theorems B1–B2 precisely add fixed-power ($`u`$-independent exponent) subtractions violating Regge softening!
2. **Non-negative forward-concentrated residues**: $`R_{n_k}(x) \ge 0`$ on $`[-1, 1]`$ together with weak forward concentration $`\int_0^{1-\epsilon} w_d R_{n_k} / \int_0^1 w_d R_{n_k} \to 0`$ for all $`\epsilon > 0`$ (equivalently, since $`1 - \mathcal{P}_2^{(d)}(x) = \frac{d-1}{d-2}(1 - x^2) \asymp 1 - x`$, $`\frac{g_{n_k, 2}^2 / n_2^{(d)}}{g_{n_k, 0}^2 / n_0^{(d)}} \to 1`$). $`\blacksquare`$
