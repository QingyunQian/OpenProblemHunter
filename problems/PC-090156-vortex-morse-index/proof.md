# Unconditional Proof that the Real Morse Index of a Planar Ginzburg–Landau Vortex Never Exceeds $`n(n-1)`$ (PC-90156)

## Main Theorem

**Theorem.** *For every integer $`n \ge 1`$, let $`u_n(r,\theta) = f_n(r)e^{in\theta}`$ on $`\mathbb{R}^2`$ be the standard degree-$`n`$ nonmagnetic Ginzburg–Landau vortex, where $`f_n:(0,\infty)\to(0,\infty)`$ is the unique positive increasing solution of*

```math
f_n'' + \frac{1}{r} f_n' - \frac{n^2}{r^2} f_n + (1 - f_n^2) f_n = 0, \qquad f_n(0) = 0, \quad f_n(\infty) = 1.
```

*On $`H^1(\mathbb{R}^2;\mathbb{C})`$ viewed as a real vector space, define the second-variation quadratic form*

```math
Q_n(v) = \int_{\mathbb{R}^2} \left( |\nabla v|^2 + (f_n^2 - 1)|v|^2 + 2\big[\operatorname{Re}(\overline{u_n} v)\big]^2 \right) dx,
```

*and let $`I_n`$ be the supremum of real dimensions of subspaces $`S \subset H^1(\mathbb{R}^2;\mathbb{C})`$ on which $`Q_n(v) < 0`$ for every $`v \in S \setminus \{0\}`$. Then*

```math
I_n \le n(n - 1) \qquad \text{for every integer } n \ge 1.
```

*Moreover, $`I_1 = 0`$ and the strict inequality $`I_n < n(n-1)`$ holds for every integer $`n \ge 7`$.*

This unconditionally settles the conjecture of del Pino, Liu, Musso, Wei, and Yang [1, after Theorem 1.2] for **every** integer degree $`n \ge 1`$. No conditional hypotheses from unrefereed preprints or external computer-assisted certificates are assumed: the proof relies solely on elementary calculus, the problem statement's profile properties, Theorem 1.2 of Filonov, Levitin, Polterovich, and Sher [3] (the published, purely analytic Dirichlet Pólya bound for planar disks), and our self-contained verification script `verify_all.py` (interval arithmetic via `mpmath.iv` for $`2 \le n \le 63`$, exact integer/rational arithmetic for $`n \ge 64`$, and SymPy exact symbolic verification of all algebraic identities).

---

## Proof Overview

The proof is organized into five self-contained stages covering every integer $`n \ge 1`$:

1. **Section 1 (Functional-Analytic Reduction & Exact Fourier Decomposition, all $`n \ge 1`$)**: We prove density of finite angular Fourier sums with radial coefficients in $`C_c^\infty((0,\infty))`$ in $`H^1(\mathbb{R}^2;\mathbb{C})`$, deduce exact orthogonal block decomposition $`I_n = \mathrm{ind}(Q_{n,0}^+) + \mathrm{ind}(Q_{n,0}^-) + 2\sum_{m=1}^\infty \mathrm{ind}(Q_{n,m})`$, and verify monotonicity of $`Q_{n,m}`$ with respect to any pointwise lower barrier $`0 \le g \le f_n`$.
2. **Section 2 (Exact Nonnegativity of $`m = 0`$, $`m = 1`$, and $`m \ge 2n-1`$, all $`n \ge 1`$)**: Without invoking any asymptotic expansions of $`f_n`$ at $`0`$ or $`\infty`$, we prove $`0 < f_n < 1`$ and $`p(r) = \frac{n}{r}f_n(r) - f_n'(r) > 0`$ on $`(0,\infty)`$, establish the exact ground-state factorizations for $`m=0`$ and $`m=1`$, and compare $`Q_{n,m} \ge Q_{n,1} \ge 0`$ for all $`m \ge 2n-1`$. This immediately proves **$`I_1 = 0 = 1(1-1)`$** and reduces every $`n \ge 2`$ to $`I_n = 2\sum_{m=2}^{2n-2} \mathrm{ind}(Q_{n,m})`$.
3. **Section 3 (Piecewise-$`C^2`$ Subsolution Comparison, Scalar Reduction, and Piecewise-Constant Prüfer Upper Bound)**: We prove (i) a 5-line ratio maximum principle for piecewise-$`C^2`$ subsolutions with upward derivative kinks, (ii) the scalar square-completion reduction $`Q_{n,m,g}[a,b] \ge \ell_{n,m}[d]`$ whenever $`A_2 = (n+2)^2 - r^2(1-g^2) > 0`$, together with reflection monotonicity $`V_{2n-m} \ge V_m`$ for $`2 \le m < n`$, and (iii) an exact **Piecewise-Constant Prüfer Comparison Theorem** bounding $`\mathrm{ind}(\ell_{n,m})`$ via elementary calculus with zero cutoff technicalities.
4. **Section 4 (Unconditional Certification of All Finite Degrees $`2 \le n \le 63`$)**: Combining the explicit analytic tail subsolution $`g_{\mathrm{tail}}(s) = \sqrt{1 - e^{-2s} - 4 n^{-2} e^{-4s}}`$ on $`[7/5,\infty)`$ (where both $`R_n[g_{\mathrm{tail}}] > 0`$ and $`V_{n,m} > 0`$ hold for all $`n \ge 2, m \ge 2`$) with interval-certified quintic Hermite splines on $`[s_{\mathrm{start}}, 7/5]`$ and rigorous `mpmath.iv` Prüfer angle propagation, we certify $`I_n \le n(n-1)`$ for all $`2 \le n \le 6`$ and strict inequality $`I_n < n(n-1)`$ for all $`7 \le n \le 63`$.
5. **Section 5 (Unconditional Certification of All Large Degrees $`n \ge 64`$)**: Following the barrier-and-bracketing method of Zhang and Cui [4] (independently audited and fully re-verified from scratch inside `verify_all.py`), we use the analytic barrier $`w(s) = \frac{\sqrt{y}}{x}(1 - b^2/y^2)^2`$, Dirichlet disk bracketing via Filonov–Levitin–Polterovich–Sher [3, Theorem 1.2], piecewise-constant Neumann bracketing on $`c \le y \le 2+c`$, and exterior phase-trace cancellation on $`y \ge 2+c`$ to prove $`I_n < n(n-1)`$ for every $`64 \le n \le 319`$ (via exact integer generation and independent determinant/$`\operatorname{atanh}`$ replay) and uniformly for every $`n \ge 320`$ (via exact rational arithmetic with $`b=1/28`$ and an independent 40-digit `mpmath.iv` check with $`b=1/29`$).

---

## 1. Functional-Analytic Reduction and Exact Fourier Decomposition

### 1.1 Elementary Global Properties of $`f_n`$

**Lemma 1.1.** *For every integer $`n \ge 1`$, the profile $`f_n`$ belongs to $`C^\infty((0,\infty))`$ and satisfies $`0 < f_n(r) < 1`$ and $`f_n'(r) \ge 0`$ for all $`r \in (0,\infty)`$.*

*Proof.* By the problem statement, $`f_n \in C^2((0,\infty))`$ is positive, increasing ($`f_n' \ge 0`$), and satisfies $`f_n(\infty) = 1`$, hence $`0 < f_n(r) \le 1`$ on $`(0,\infty)`$. If $`f_n(r_0) = 1`$ at some $`r_0 > 0`$, monotonicity and $`f_n(\infty) = 1`$ force $`f_n \equiv 1`$ on $`[r_0,\infty)`$, so $`0 = f_n'' + r^{-1}f_n' + (1-f_n^2)f_n = n^2 r^{-2} > 0`$, a contradiction. Thus $`0 < f_n(r) < 1`$ everywhere on $`(0,\infty)`$. Solving the ODE for $`f_n'' = -r^{-1}f_n' + n^2 r^{-2} f_n - (1 - f_n^2)f_n`$ and bootstrapping on $`(0,\infty)`$ yields $`f_n \in C^\infty((0,\infty))`$. $`\square`$

### 1.2 Density of Compactly Supported Finite Angular Harmonics

Let $`\mathcal{D} \subset H^1(\mathbb{R}^2;\mathbb{C})`$ denote the real vector space of finite angular Fourier sums

```math
v(r,\theta) = \sum_{|k| \le N} \hat{v}_k(r) e^{i k \theta}, \qquad \hat{v}_k \in C_c^\infty((0,\infty);\mathbb{C}).
```

**Lemma 1.2.** *The space $`\mathcal{D}`$ is dense in $`H^1(\mathbb{R}^2;\mathbb{C})`$, and*

```math
I_n = \sup\big\{ \dim_{\mathbb{R}} S : S \subset \mathcal{D} \text{ finite-dimensional},\ Q_n(v) < 0 \ \forall\, v \in S \setminus \{0\} \big\}.
```

*Proof.* First, $`C_c^\infty(\mathbb{R}^2;\mathbb{C})`$ is dense in $`H^1(\mathbb{R}^2;\mathbb{C})`$. For any $`u \in C_c^\infty(\mathbb{R}^2;\mathbb{C})`$ and $`\varepsilon \in (0,1/4)`$, define the radial Lipschitz cutoff $`\chi_\varepsilon(r) = 0`$ for $`r \le \varepsilon^2`$, $`\chi_\varepsilon(r) = \frac{\log(r/\varepsilon^2)}{\log(1/\varepsilon)}`$ for $`\varepsilon^2 \le r \le \varepsilon`$, and $`\chi_\varepsilon(r) = 1`$ for $`r \ge \varepsilon`$. Then $`\chi_\varepsilon u \to u`$ in $`L^2(\mathbb{R}^2)`$ by dominated convergence, and

```math
\int_{\mathbb{R}^2} |\nabla(\chi_\varepsilon u - u)|^2\,dx
\le 2\int_{r \le \varepsilon} (1 - \chi_\varepsilon)^2 |\nabla u|^2\,dx
  + 2\|u\|_{L^\infty}^2 \int_{\varepsilon^2}^{\varepsilon} \frac{2\pi r\,dr}{r^2 (\log(1/\varepsilon))^2}
= o(1) + \frac{4\pi \|u\|_{L^\infty}^2}{\log(1/\varepsilon)} \longrightarrow 0
```

as $`\varepsilon \to 0^+`$. Standard mollification at scale $`\ll \varepsilon^2`$ approximates $`\chi_\varepsilon u`$ in $`H^1(\mathbb{R}^2)`$ by elements of $`C_c^\infty(\mathbb{R}^2 \setminus \{0\};\mathbb{C})`$. Any $`w \in C_c^\infty(\mathbb{R}^2\setminus\{0\};\mathbb{C})`$ has radial support in some compact $`[r_1, r_2] \subset (0,\infty)`$, so its angular Fourier partial sums $`\sum_{|k| \le N} \hat{w}_k(r)e^{ik\theta} \in \mathcal{D}`$ converge to $`w`$ in $`H^1(\mathbb{R}^2;\mathbb{C})`$ by Parseval's identity on $`S^1`$ applied to $`w, \partial_r w, r^{-1}\partial_\theta w`$. Hence $`\mathcal{D}`$ is dense in $`H^1(\mathbb{R}^2;\mathbb{C})`$.

Because $`0 < f_n(r) < 1`$, the symmetric real bilinear form $`B_n(v,w)`$ associated with $`Q_n`$ satisfies $`|B_n(v,w)| \le 4\|v\|_{H^1}\|w\|_{H^1}`$ and is therefore continuous on $`H^1(\mathbb{R}^2;\mathbb{C}) \times H^1(\mathbb{R}^2;\mathbb{C})`$. If $`S \subset H^1(\mathbb{R}^2;\mathbb{C})`$ has $`\dim_{\mathbb{R}} S = D < \infty`$ with $`Q_n < 0`$ on $`S \setminus \{0\}`$, then on any basis $`\{v_1,\dots,v_D\}`$ of $`S`$ the Gram matrix $`G = (B_n(v_i,v_j))_{1 \le i,j \le D}`$ is strictly negative definite. Since strict negative definiteness is an open condition on real symmetric $`D \times D`$ matrices, approximating each $`v_i`$ sufficiently closely in $`H^1`$ by $`\tilde{v}_i \in \mathcal{D}`$ yields a strictly negative definite Gram matrix $`\tilde{G} = (B_n(\tilde{v}_i,\tilde{v}_j))`$, forcing $`\tilde{v}_1,\dots,\tilde{v}_D`$ to be linearly independent and $`Q_n < 0`$ on $`\operatorname{span}_{\mathbb{R}}\{\tilde{v}_1,\dots,\tilde{v}_D\} \setminus \{0\}`$. $`\square`$

### 1.3 Orthogonal Angular Decomposition and Real Multiplicities

For any $`v = \sum_{|k| \le N} \hat{v}_k(r)e^{ik\theta} \in \mathcal{D}`$, partition $`\mathbb{Z}`$ into the singleton $`\{n\}`$ ($`m=0`$) and the disjoint pairs $`\{n-m, n+m\}`$ for $`m \ge 1`$. Write:
- for $`m = 0`$: $`\hat{v}_n(r) = \alpha(r) + i\beta(r)`$ with real $`\alpha, \beta \in C_c^\infty((0,\infty))`$;
- for each $`m \ge 1`$: $`\hat{v}_{n-m}(r) = a_c(r) + i a_s(r)`$ and $`\hat{v}_{n+m}(r) = b_c(r) - i b_s(r)`$ with real $`a_c, b_c, a_s, b_s \in C_c^\infty((0,\infty))`$.

Note that every $`k \in \mathbb{Z}`$ appears **exactly once** in $`\{n\} \sqcup \bigsqcup_{m \ge 1}\{n-m, n+m\}`$ (including $`k=0`$ paired with $`k=2n`$ at $`m=n`$, which are distinct since $`n \ge 1`$). A direct calculation gives

```math
\operatorname{Re}(e^{-in\theta} v) = \alpha(r) + \sum_{m=1}^\infty \big[(a_c(r) + b_c(r))\cos(m\theta) + (a_s(r) + b_s(r))\sin(m\theta)\big].
```

Integrating $`|\nabla v|^2 + (f_n^2 - 1)|v|^2 + 2 f_n^2 [\operatorname{Re}(e^{-in\theta} v)]^2`$ over $`\theta \in [0, 2\pi]`$ using orthogonality of $`\{1, \cos(m\theta), \sin(m\theta)\}_{m \ge 1}`$ ($`\int_0^{2\pi} 1^2 = 2\pi`$, $`\int_0^{2\pi}\cos^2(m\theta) = \int_0^{2\pi}\sin^2(m\theta) = \pi`$) yields the exact orthogonal direct sum

```math
Q_n(v) = 2\pi Q_{n,0}^+[\alpha] + 2\pi Q_{n,0}^-[\beta] + 2\pi \sum_{m=1}^\infty \Big( Q_{n,m}[a_c, b_c] + Q_{n,m}[a_s, b_s] \Big),
```

where for real $`\alpha, \beta, a, b \in C_c^\infty((0,\infty))`$,

```math
Q_{n,0}^+[\alpha] = \int_0^\infty \left(\alpha'^2 + \left(\frac{n^2}{r^2} + 3f_n^2 - 1\right)\alpha^2\right) r\,dr, \qquad
Q_{n,0}^-[\beta] = \int_0^\infty \left(\beta'^2 + \left(\frac{n^2}{r^2} + f_n^2 - 1\right)\beta^2\right) r\,dr,
```

```math
Q_{n,m}[a,b] = \int_0^\infty \left[ a'^2 + b'^2 + \left(\frac{(n-m)^2}{r^2} + 2f_n^2 - 1\right)a^2 + \left(\frac{(n+m)^2}{r^2} + 2f_n^2 - 1\right)b^2 + 2f_n^2 a b \right] r\,dr.
```

(This matches [1, eq. (2.1)].)

**Lemma 1.3 (Additivity of Index & Profile Monotonicity).** *Let $`\mathrm{ind}(q)`$ denote the supremum of real dimensions of subspaces on which a quadratic form $`q`$ is strictly negative on nonzero vectors. Then:*
1. *$`I_n = \mathrm{ind}(Q_{n,0}^+) + \mathrm{ind}(Q_{n,0}^-) + 2\sum_{m=1}^\infty \mathrm{ind}(Q_{n,m})`$.*
2. *If $`0 \le g(r) \le f_n(r)`$ for all $`r > 0`$, let $`Q_{n,m,g}`$ denote $`Q_{n,m}`$ with $`f_n`$ replaced by $`g`$. Then $`Q_{n,m}[a,b] \ge Q_{n,m,g}[a,b]`$ for all $`a,b \in C_c^\infty((0,\infty))`$, and hence $`\mathrm{ind}(Q_{n,m}) \le \mathrm{ind}(Q_{n,m,g})`$.*

*Proof.* (1) For any finite-dimensional subspace $`S \subset \mathcal{D}`$ with $`Q_n < 0`$ on $`S \setminus \{0\}`$, only finitely many modes appear in $`S`$, so $`S`$ embeds in a finite direct sum $`W = \bigoplus_{\ell=1}^M W_\ell`$ of finite-dimensional coordinate projections with $`Q_n|_W = \bigoplus_{\ell=1}^M q_\ell|_{W_\ell}`$. Diagonalizing each $`q_\ell|_{W_\ell}`$ by Sylvester's law of inertia gives $`W_\ell = W_\ell^- \oplus W_\ell^{\ge 0}`$ with $`\dim W_\ell^- \le \mathrm{ind}(q_\ell)`$ and $`q_\ell \ge 0`$ on $`W_\ell^{\ge 0}`$. Then $`Q_n \ge 0`$ on $`\bigoplus_\ell W_\ell^{\ge 0}`$, so $`S \cap \bigoplus_\ell W_\ell^{\ge 0} = \{0\}`$ and $`\dim S \le \sum_\ell \dim W_\ell^- \le \sum_\ell \mathrm{ind}(q_\ell)`$. The reverse inequality is immediate by taking direct sums of negative subspaces in each block.

(2) Since $`2(a^2 + ab + b^2) = \frac{3}{2}(a+b)^2 + \frac{1}{2}(a-b)^2 \ge 0`$, we have

```math
Q_{n,m}[a,b] - Q_{n,m,g}[a,b] = 2\int_0^\infty (f_n^2 - g^2)(a^2 + ab + b^2)\,r\,dr \ge 0,
```

so any subspace on which $`Q_{n,m} < 0`$ on nonzero vectors also has $`Q_{n,m,g} < 0`$ on nonzero vectors. $`\square`$

---

## 2. Exact Nonnegativity of $`m = 0`$, $`m = 1`$, and $`m \ge 2n - 1`$ for All $`n \ge 1`$

### 2.1 Mode $`m = 0`$

For any $`\beta \in C_c^\infty((0,\infty))`$, since $`f_n > 0`$ satisfies $`f_n'' + r^{-1}f_n' = (n^2 r^{-2} + f_n^2 - 1)f_n`$, expanding $`f_n^2((\beta/f_n)')^2`$ and integrating by parts (zero boundary terms by compact support in $`(0,\infty)`$) gives the identity (verified symbolically in `verify_all.py` Part 1a):

```math
Q_{n,0}^-[\beta] = \int_0^\infty f_n^2 \left(\left(\frac{\beta}{f_n}\right)'\right)^2 r\,dr \ge 0,
\qquad
Q_{n,0}^+[\alpha] = Q_{n,0}^-[\alpha] + 2\int_0^\infty f_n^2 \alpha^2 r\,dr \ge 0.
```

Thus $`\mathrm{ind}(Q_{n,0}^+) = \mathrm{ind}(Q_{n,0}^-) = 0`$ for every $`n \ge 1`$.

### 2.2 Mode $`m = 1`$ (Translation Ground-State Factorization)

Define $`q(r) := \frac{n}{r}f_n(r) + f_n'(r)`$ and $`p(r) := \frac{n}{r}f_n(r) - f_n'(r)`$ on $`(0,\infty)`$.

**Lemma 2.1.** *For every integer $`n \ge 1`$ and all $`r \in (0,\infty)`$, we have $`q(r) > 0`$ and $`p(r) > 0`$.*

*Proof.* Positivity of $`q`$ is immediate from $`f_n > 0`$ and $`f_n' \ge 0`$. For $`p`$, let $`t = \log r`$, $`F(t) = f_n(e^t) \in (0,1)`$, and $`\sigma(t) := \dot{F}(t)/F(t) = r f_n'(r)/f_n(r) \ge 0`$, where dots denote $`d/dt`$. The profile ODE becomes $`\ddot{F} = (n^2 - e^{2t}(1 - F^2))F`$, so $`\sigma`$ satisfies the Riccati equation

```math
\dot{\sigma} = n^2 - \sigma^2 - e^{2t}(1 - F^2) < n^2 - \sigma^2 \qquad \forall\, t \in \mathbb{R}.
```

Suppose for contradiction that $`\sigma(t_0) \ge n`$ for some $`t_0 \in \mathbb{R}`$. Then $`\dot{\sigma}(t_0) < 0`$, so for any $`t_1 < t_0`$ close to $`t_0`$ we have $`c := \sigma(t_1) > n`$. Moreover, $`\sigma(t) > n`$ for all $`t \le t_1`$ (at a largest $`t < t_1`$ where $`\sigma(t) = n`$ we would need $`\dot{\sigma}(t) \ge 0`$, contradicting $`\dot{\sigma} < 0`$). Hence on $`(-\infty, t_1]`$,

```math
\frac{d}{dt}\left(\frac{1}{2n}\log\frac{\sigma(t) - n}{\sigma(t) + n}\right) = \frac{\dot{\sigma}(t)}{\sigma(t)^2 - n^2} < -1.
```

Integrating from $`t < t_1`$ to $`t_1`$ yields

```math
\frac{1}{2n}\log\frac{\sigma(t) - n}{\sigma(t) + n} > \frac{1}{2n}\log\frac{c - n}{c + n} + (t_1 - t).
```

The left-hand side is strictly negative for all $`t < t_1`$ (since $`0 < \frac{\sigma-n}{\sigma+n} < 1`$), yet the right-hand side vanishes at the finite point $`t_* := t_1 - \frac{1}{2n}\log\frac{c+n}{c-n} \in (-\infty, t_1)`$, a contradiction. Thus $`\sigma(t) < n`$ for all $`t \in \mathbb{R}`$, so $`p(r) = \frac{f_n(r)}{r}(n - \sigma(\log r)) > 0`$. $`\square`$

Differentiating the profile ODE once with respect to $`r`$ (using $`f_n \in C^3((0,\infty))`$) shows that $`(q, p)`$ solves the $`m = 1`$ linearized system (verified symbolically in `verify_all.py` Part 1b):

```math
-q'' - \frac{1}{r}q' + \left(\frac{(n-1)^2}{r^2} + 2f_n^2 - 1\right) q - f_n^2 p = 0,
```

```math
-p'' - \frac{1}{r}p' + \left(\frac{(n+1)^2}{r^2} + 2f_n^2 - 1\right) p - f_n^2 q = 0.
```

Setting $`b = -c`$ for any $`a, c \in C_c^\infty((0,\infty))`$, integrating by parts (zero boundary terms by compact support in $`(0,\infty)`$) gives the exact nonnegative factorization (verified symbolically in Part 1b, matching [1, eq. (3.6)]):

```math
Q_{n,1}[a, -c] = \int_0^\infty \left[ q^2\left(\left(\frac{a}{q}\right)'\right)^2 + p^2\left(\left(\frac{c}{p}\right)'\right)^2 + f_n^2 p q \left(\frac{a}{q} - \frac{c}{p}\right)^2 \right] r\,dr \ge 0.
```

Hence $`\mathrm{ind}(Q_{n,1}) = 0`$ for every $`n \ge 1`$.

### 2.3 Modes $`m \ge 2n - 1`$ and Immediate Resolution of $`n = 1`$

For any integer $`m \ge 2n - 1`$ and any $`a, b \in C_c^\infty((0,\infty))`$,

```math
Q_{n,m}[a,b] - Q_{n,1}[a,b] = \int_0^\infty \left[ \frac{(m-1)(m - (2n-1))}{r^2} a^2 + \frac{(m-1)(m + 2n + 1)}{r^2} b^2 \right] r\,dr \ge 0.
```

Since $`Q_{n,1}[a,b] \ge 0`$, we obtain $`Q_{n,m}[a,b] \ge 0`$, hence $`\mathrm{ind}(Q_{n,m}) = 0`$ for all $`m \ge 2n - 1`$.

**Corollary 2.2.** *For $`n = 1`$, every mode $`m \ge 0`$ is nonnegative, so $`I_1 = 0 = 1(1-1)`$. For every integer $`n \ge 2`$,*

```math
I_n = 2 \sum_{m=2}^{2n-2} \mathrm{ind}(Q_{n,m}).
```

---

## 3. Subsolution Comparison, Scalar Reduction, and Prüfer Upper Bound

Introduce the scaled logarithmic coordinate $`s := \log(r/n) \in \mathbb{R}`$, so $`x = e^s = r/n`$, $`u = e^{2s} = x^2`$, and $`r^2 = n^2 e^{2s}`$. Writing $`g_n^{\mathrm{true}}(s) := f_n(n e^s)`$ and denoting $`d/ds`$ by prime or dot, the profile ODE becomes

```math
R_n[g](s) := g''(s) + n^2 \big(e^{2s} - 1 - e^{2s} g(s)^2\big) g(s) = 0, \qquad g(-\infty) = 0, \quad g(+\infty) = 1.
```

### 3.1 Piecewise-$`C^2`$ Subsolution Comparison Principle

**Lemma 3.1.** *Let $`g:\mathbb{R} \to [0, \infty)`$ be continuous, piecewise $`C^2`$ with finitely many knots $`s_0 < s_1 < \dots < s_L`$, such that:*
1. *$`g(s) = 0`$ on $`(-\infty, s_0]`$, $`g(s) > 0`$ on $`(s_0, \infty)`$, and $`\lim_{s\to+\infty} g(s) \le 1`$;*
2. *on each open subinterval $`(s_j, s_{j+1})`$ ($`j = 0, \dots, L-1`$) and on $`(s_L, \infty)`$, $`R_n[g](s) \ge 0`$;*
3. *at every knot $`s_j`$ ($`j = 0, \dots, L`$), the one-sided derivatives satisfy the upward-kink condition $`g'(s_j^+) \ge g'(s_j^-)`$.*

*Then $`g(s) \le f_n(n e^s)`$ for every $`s \in \mathbb{R}`$.*

*Proof.* Set $`G(s) := f_n(n e^s) > 0`$ and $`w(s) := g(s)/G(s)`$ on $`[s_0, \infty)`$. Then $`w(s_0) = 0`$ and $`\limsup_{s\to\infty} w(s) \le 1`$ (since $`G(\infty) = 1`$). Suppose for contradiction that $`M := \sup_{s \ge s_0} w(s) > 1`$. Because $`w(s_0) = 0 < 1 < M`$ and $`\limsup_{s\to\infty} w(s) \le 1 < M`$, continuity of $`w`$ implies that $`w`$ attains its global maximum $`M > 1`$ at some interior point $`s_* \in (s_0, \infty)`$.

Because $`s_*`$ is a local maximum of $`w`$, we have $`w'(s_*^-) \ge 0 \ge w'(s_*^+)`$. On the other hand, since $`G > 0`$ is $`C^1`$ and $`g`$ is continuous with $`g'(s_*^+) \ge g'(s_*^-)`$,

```math
w'(s_*^+) - w'(s_*^-) = \frac{g'(s_*^+) - g'(s_*^-)}{G(s_*)} \ge 0.
```

Thus $`w'(s_*^+) = w'(s_*^-) = 0`$. Since $`w`$ is $`C^2`$ on $`[s_*, s_* + \delta]`$ for sufficiently small $`\delta > 0`$ and $`w(s_* + \tau) \le M = w(s_*)`$, Taylor's theorem from the right forces $`w''(s_*^+) \le 0`$. Substituting $`g = w G`$ into $`R_n[g]`$ and taking the right-hand limit $`s \to s_*^+`$, using $`w'(s_*^+) = 0`$ and $`R_n[G] = 0`$, we obtain

```math
0 \le R_n[g](s_*^+) = w''(s_*^+) G(s_*) + n^2 e^{2s_*} M G(s_*)^3 (1 - M^2) < 0,
```

since $`w''(s_*^+) \le 0`$, $`G(s_*) > 0`$, and $`1 - M^2 < 0`$. This contradiction proves $`w(s) \le 1`$ for all $`s \ge s_0`$, and $`g = 0 < G`$ on $`(-\infty, s_0]`$. $`\square`$

### 3.2 Scalar Reduction and Reflection Symmetry

Fix $`n \ge 2`$ and a continuous function $`g: \mathbb{R} \to [0,1)`$ with $`0 \le g(s) \le f_n(n e^s)`$. Define

```math
P(s) := n^2 e^{2s}(1 - g(s)^2), \qquad W(s) := n^2 e^{2s} g(s)^2, \qquad A_m(s) := (n + m)^2 - P(s).
```

Substituting $`s = \log(r/n)`$, $`a = -d`$, $`b = c`$ (with $`c, d \in C_c^\infty(\mathbb{R})`$) into $`Q_{n,m,g}[a,b]`$ yields (verified symbolically in Part 1c, matching [1, Lemma 3.1]):

```math
Q_{n,m,g}[-d, c] = \int_{-\infty}^\infty \left[ \dot{c}^2 + \dot{d}^2 + A_m(s) c^2 + \big((n-m)^2 - P(s)\big) d^2 + W(s)(c - d)^2 \right] ds.
```

**Lemma 3.2 (Scalar Reduction & Reflection Monotonicity).** *Assume $`A_2(s) > 0`$ for all $`s \in \mathbb{R}`$. Then for every $`m \ge 2`$, $`A_m(s) \ge A_2(s) > 0`$ on $`\mathbb{R}`$, and with*

```math
V_{n,m}(s) := (n - m)^2 - P(s) + \frac{A_m(s) W(s)}{A_m(s) + W(s)}, \qquad \ell_{n,m}[d] := \int_{-\infty}^\infty \big(\dot{d}^2 + V_{n,m}(s) d^2\big)\,ds,
```

*we have:*
1. *$`\mathrm{ind}(Q_{n,m}) \le \mathrm{ind}(Q_{n,m,g}) \le \mathrm{ind}(\ell_{n,m})`$ (where $`\mathrm{ind}(\ell_{n,m})`$ is taken on $`C_c^\infty(\mathbb{R})`$);*
2. *for every $`2 \le m < n`$, the reflected mode $`m^* := 2n - m`$ satisfies $`V_{n,m^*}(s) \ge V_{n,m}(s)`$ on $`\mathbb{R}`$, hence $`\mathrm{ind}(Q_{n, 2n-m}) \le \mathrm{ind}(\ell_{n,m})`$.*

*Proof.* (1) Completing the square in $`c`$ gives

```math
Q_{n,m,g}[-d, c] = \ell_{n,m}[d] + \int_{-\infty}^\infty \left[ \dot{c}^2 + (A_m + W)\left(c - \frac{W}{A_m + W} d\right)^2 \right] ds \ge \ell_{n,m}[d].
```

Let $`S \subset C_c^\infty(\mathbb{R})^2`$ be a finite-dimensional subspace with $`Q_{n,m,g}[-d, c] < 0`$ for all nonzero $`(d, c) \in S`$. The linear projection $`\pi(d, c) = d`$ is injective on $`S`$: if $`(0, c) \in S`$ then $`Q_{n,m,g}[0, c] = \int (\dot{c}^2 + (A_m + W) c^2)\,ds \ge 0`$, forcing $`c \equiv 0`$. On $`\pi(S) \subset C_c^\infty(\mathbb{R})`$, $`\ell_{n,m}[d] \le Q_{n,m,g}[-d, c] < 0`$ for every nonzero $`d \in \pi(S)`$, so $`\dim S = \dim \pi(S) \le \mathrm{ind}(\ell_{n,m})`$. Lemma 1.3(2) gives $`\mathrm{ind}(Q_{n,m}) \le \mathrm{ind}(Q_{n,m,g})`$.

(2) For $`2 \le m < n`$ and $`m^* = 2n - m`$, we have $`(n - m^*)^2 = (n - m)^2`$ and $`A_{m^*} = (3n - m)^2 - P > (n + m)^2 - P = A_m > 0`$. Since $`A \mapsto \frac{AW}{A+W}`$ is nondecreasing for $`A > 0, W \ge 0`$, it follows that $`V_{n,m^*} \ge V_{n,m}`$ pointwise on $`\mathbb{R}`$, so $`\mathrm{ind}(Q_{n,m^*}) \le \mathrm{ind}(\ell_{n,m^*}) \le \mathrm{ind}(\ell_{n,m})`$. $`\square`$

### 3.3 Piecewise-Constant Prüfer Comparison Theorem

**Theorem 3.3.** *Fix integers $`n \ge 2`$, $`m \ge 2`$, and set $`k := |n - m| \ge 0`$. Suppose a piecewise continuous function $`V: \mathbb{R} \to \mathbb{R}`$ satisfies:*
1. *On $`(-\infty, s_0]`$: $`V(s) \ge k^2 - n^2 e^{2s}`$ where $`r_0 := n e^{s_0}`$ obeys $`r_0^2 < 4(k + 1)`$.*
2. *On $`[s_{\mathrm{tail}}, +\infty)`$: $`V(s) \ge 0`$.*
3. *On a partition $`s_0 = t_0 < t_1 < \dots < t_N = s_{\mathrm{tail}}`$, there exist real constants $`v_0, \dots, v_{N-1}`$ such that $`V(s) \ge v_i`$ for all $`s \in [t_i, t_{i+1}]`$.*

*Define $`\rho_0 := k - \frac{r_0^2}{2(k+1) - r_0^2/2}`$ and real numbers $`\theta_0, \theta_1, \dots, \theta_N`$ inductively by:*
- *$`\theta_0 \in (\operatorname{atan2}(1, \rho_0), \pi)`$ (or $`\theta_0 = \operatorname{atan2}(1, \rho_0) \in (0,\pi)`$);*
- *for $`i = 0, \dots, N-1`$, let $`\Psi_i:[t_i, t_{i+1}] \to \mathbb{R}`$ be the unique solution of the constant-coefficient Prüfer ODE*

  ```math
  \dot{\Psi}_i(s) = \cos^2\Psi_i(s) - v_i \sin^2\Psi_i(s), \qquad \Psi_i(t_i) = \theta_i,
  ```

  *and choose any $`\theta_{i+1} \ge \Psi_i(t_{i+1})`$.*

*If $`\theta_N < (K + \frac{1}{2})\pi`$ for an integer $`K \ge 0`$, then $`\mathrm{ind}(\ell) \le K`$ on $`C_c^\infty(\mathbb{R})`$, where $`\ell[\eta] = \int_{\mathbb{R}} (\dot{\eta}^2 + V(s)\eta^2)\,ds`$.*

*Proof.* Observe that whenever $`\Psi_i(s) \in \pi\mathbb{Z}`$, we have $`\dot{\Psi}_i(s) = \cos^2(j\pi) = +1 > 0`$. Consequently, on each $`[t_i, t_{i+1}]`$ the smooth function $`\Psi_i`$ can cross any integer multiple $`j\pi`$ only in the strictly increasing direction, and at each knot $`t_i`$ the jump $`\theta_i \ge \Psi_{i-1}(t_i)`$ is also nondecreasing. Hence once the piecewise-continuous trajectory $`\Psi`$ reaches or jumps past $`j\pi`$, it remains strictly above $`j\pi`$ thereafter.

Let $`j_{\max} := \lfloor \theta_N / \pi \rfloor \ge 0`$. Since $`\theta_0 \in (0, \pi)`$, the integers $`j \ge 1`$ for which $`j\pi`$ is reached or jumped across on $`[s_0, s_{\mathrm{tail}}]`$ are precisely $`j = 1, \dots, j_{\max}`$. For each $`j \in \{1, \dots, j_{\max}\}`$, let $`z_j \in [s_0, s_{\mathrm{tail}}]`$ be the unique point where $`\Psi`$ either attains $`j\pi`$ inside some $`[t_i, t_{i+1}]`$ or jumps across $`j\pi`$ at some knot $`t_i`$. Set

```math
Z := \{z_1, \dots, z_{j_{\max}}\}, \qquad
Z' := \begin{cases}
Z & \text{if } \theta_N \le (j_{\max} + \frac{1}{2})\pi, \\
Z \cup \{s_{\mathrm{tail}}\} & \text{if } \theta_N > (j_{\max} + \frac{1}{2})\pi.
\end{cases}
```

We claim $`|Z'| \le K`$. Indeed, $`\theta_N < (K + \frac{1}{2})\pi`$ implies: if $`\theta_N \le (j_{\max} + \frac{1}{2})\pi`$ then $`j_{\max} \le K`$ and $`|Z'| = |Z| \le j_{\max} \le K`$; if instead $`\theta_N > (j_{\max} + \frac{1}{2})\pi`$, then $`j_{\max} + \frac{1}{2} < K + \frac{1}{2}`$ forces $`j_{\max} + 1 \le K`$, so $`|Z'| \le j_{\max} + 1 \le K`$.

We now prove that $`\ell[\eta] \ge 0`$ for every $`\eta \in C_c^\infty(\mathbb{R})`$ satisfying $`\eta(z) = 0`$ for all $`z \in Z'`$. Decompose $`\ell[\eta]`$ over $`(-\infty, s_0]`$, $`[t_i, t_{i+1}]`$ ($`i = 0, \dots, N-1`$), and $`[s_{\mathrm{tail}}, \infty)`$:

1. **Left tail $`(-\infty, s_0]`$**: Define $`h_{\mathrm{in}}(s) := e^{ks}\big(1 - \frac{n^2 e^{2s}}{4(k+1)}\big)`$. Because $`n^2 e^{2s} \le r_0^2 < 4(k+1)`$ on $`(-\infty, s_0]`$, $`h_{\mathrm{in}} > 0`$ on $`(-\infty, s_0]`$, and a direct computation (verified symbolically in Part 1d) gives

   ```math
   -\ddot{h}_{\mathrm{in}} + (k^2 - n^2 e^{2s}) h_{\mathrm{in}} = \frac{n^4 e^{(k+4)s}}{4(k+1)} > 0, \qquad \frac{\dot{h}_{\mathrm{in}}(s_0)}{h_{\mathrm{in}}(s_0)} = k - \frac{r_0^2}{2(k+1) - r_0^2/2} = \rho_0.
   ```

   Since $`\eta \in C_c^\infty(\mathbb{R})`$ vanishes identically for $`s \ll 0`$, integration by parts gives

   ```math
   \int_{-\infty}^{s_0} (\dot{\eta}^2 + V\eta^2)\,ds
   \ge \int_{-\infty}^{s_0} \left( h_{\mathrm{in}}^2 \left|\left(\frac{\eta}{h_{\mathrm{in}}}\right)\dot{}\right|^2 + \frac{-\ddot{h}_{\mathrm{in}} + (k^2 - n^2 e^{2s})h_{\mathrm{in}}}{h_{\mathrm{in}}}\eta^2 \right) ds + \rho_0 \eta(s_0)^2
   \ge (\cot\theta_0)\,\eta(s_0)^2,
   ```

   where we used $`\rho_0 = \cot(\operatorname{atan2}(1,\rho_0)) \ge \cot\theta_0`$ since $`\cot`$ is strictly decreasing on $`(0,\pi)`$.

2. **Right tail $`[s_{\mathrm{tail}}, \infty)`$**: Since $`V(s) \ge 0`$ on $`[s_{\mathrm{tail}}, \infty)`$, $`\int_{s_{\mathrm{tail}}}^\infty (\dot{\eta}^2 + V\eta^2)\,ds \ge 0`$.

3. **Each subinterval $`[t_i, t_{i+1}]`$**: Let $`h_i \in C^\infty([t_i, t_{i+1}])`$ be the unique solution of $`-\ddot{h}_i + v_i h_i = 0`$ with $`h_i(t_i) = \sin\theta_i`$, $`\dot{h}_i(t_i) = \cos\theta_i`$. Then $`\dot{h}_i(s)/h_i(s) = \cot\Psi_i(s)`$ wherever $`h_i(s) \ne 0`$, and every zero $`\zeta \in [t_i, t_{i+1}]`$ of $`h_i`$ is simple (as $`(h_i,\dot{h}_i) \ne (0,0)`$) and belongs to $`Z \subseteq Z'`$, where $`\eta(\zeta) = 0`$. Therefore $`w_i(s) := \eta(s)/h_i(s)`$ extends to a $`C^\infty`$ function on $`[t_i, t_{i+1}]`$! Direct differentiation yields the exact pointwise identity

   ```math
   \dot{\eta}^2 + v_i \eta^2 = (\dot{h}_i w_i + h_i \dot{w}_i)^2 + \ddot{h}_i h_i w_i^2 = h_i^2 \dot{w}_i^2 + \frac{d}{ds}\big(h_i \dot{h}_i w_i^2\big).
   ```

   Integrating over $`[t_i, t_{i+1}]`$ gives

   ```math
   \int_{t_i}^{t_{i+1}} (\dot{\eta}^2 + V\eta^2)\,ds \ge \int_{t_i}^{t_{i+1}} (\dot{\eta}^2 + v_i \eta^2)\,ds \ge \Big[h_i(s)\dot{h}_i(s) w_i(s)^2\Big]_{t_i}^{t_{i+1}}.
   ```

   At either endpoint $`s \in \{t_i, t_{i+1}\}`$, the boundary term equals $`(\cot\Psi_i(s))\,\eta(s)^2`$ if $`h_i(s) \ne 0`$, and equals $`0`$ if $`h_i(s) = 0`$ (since $`w_i(s)`$ is finite).

4. **Summation over all pieces**:
   - At $`t_0 = s_0`$, the left tail and first subinterval contribute $`(\cot\theta_0 - \cot\theta_0)\,\eta(s_0)^2 = 0`$.
   - At each interior knot $`t_i`$ ($`1 \le i \le N-1`$), if $`t_i \in Z'`$ then $`\eta(t_i) = 0`$ and both one-sided boundary terms vanish; if $`t_i \notin Z'`$, then $`\Psi_{i-1}(t_i) \le \theta_i`$ lie in the same open interval $`(j\pi, (j+1)\pi)`$, so $`(\cot\Psi_{i-1}(t_i) - \cot\theta_i)\,\eta(t_i)^2 \ge 0`$ by monotonicity of $`\cot`$.
   - At $`t_N = s_{\mathrm{tail}}`$, if $`t_N \in Z'`$ then $`\eta(t_N) = 0`$ and the boundary term vanishes; otherwise $`t_N \notin Z'`$, which forces $`\theta_N \in (j_{\max}\pi, (j_{\max}+\frac{1}{2})\pi]`$ and $`\Psi_{N-1}(t_N) \in (j_{\max}\pi, \theta_N]`$, hence $`\cot\Psi_{N-1}(t_N) \ge \cot\theta_N \ge 0`$.

Summing all pieces yields $`\ell[\eta] \ge 0`$ whenever $`\eta \in C_c^\infty(\mathbb{R})`$ vanishes on $`Z'`$. If $`W \subset C_c^\infty(\mathbb{R})`$ is any subspace with $`\ell < 0`$ on $`W \setminus \{0\}`$, the linear evaluation map $`\eta \mapsto (\eta(z))_{z \in Z'}`$ from $`W`$ to $`\mathbb{R}^{|Z'|}`$ must be injective, whence $`\dim W \le |Z'| \le K`$. $`\square`$

---

## 4. Unconditional Certification of All Finite Degrees $`2 \le n \le 63`$

### 4.1 Explicit Analytic Tail Barrier on $`[7/5, +\infty)`$

Set $`s_{\mathrm{tail}} := \frac{7}{5}`$ (so $`u = e^{2s} \ge e^{14/5} = 16.4446\dots > 16`$) and define on $`[7/5, \infty)`$:

```math
g_{\mathrm{tail}}(s) := \sqrt{1 - \frac{1}{u} - \frac{4}{n^2 u^2}}, \qquad u = e^{2s}.
```

**Proposition 4.1.** *For every integer $`n \ge 2`$, every integer $`m \ge 2`$, and every $`s \ge \frac{7}{5}`$ (equivalently $`u \ge e^{14/5} > 16`$):*
1. *$`g_{\mathrm{tail}}(s) \in (0.9, 1)`$ and $`\lim_{s\to\infty} g_{\mathrm{tail}}(s) = 1`$;*
2. *$`R_n[g_{\mathrm{tail}}](s) > 0`$;*
3. *$`A_m(s) = (n+m)^2 - n^2(1 + \frac{4}{n^2 u}) > 0`$ and $`V_{n,m}(s) > 0`$.*

*Proof.* Direct symbolic differentiation (verified exactly in `verify_all.py` Part 1e–1f) gives

```math
\frac{R_n[g_{\mathrm{tail}}](s)}{g_{\mathrm{tail}}(s)}
= \frac{2 n^4 u^4 - n^2(7 n^2 + 32) u^3 + 4 n^2(n^2 - 2) u^2 + 32(n^2 + 2) u + 64}{u\,(n^2 u^2 - n^2 u - 4)^2}.
```

For $`u \ge 16`$ and $`n \ge 2`$: $`n^2 u^2 - n^2 u - 4 = n^2 u(u - 1) - 4 \ge 4\cdot 16\cdot 15 - 4 = 956 > 0`$, $`2n^4 u - n^2(7n^2+32) = n^2[n^2(2u-7)-32] \ge n^2[4\cdot 25 - 32] = 68 n^2 > 0`$, and $`4n^2(n^2-2) \ge 8n^2 > 0`$, so every term is positive (indeed, shifting $`u = 16 + \delta_u`$, $`n = 2 + \delta_n`$ makes all polynomial coefficients strictly positive, verified in Part 1e). For $`V_{n,m}`$ on $`[7/5,\infty)`$, $`P = n^2 + 4/u`$ and $`W = n^2(u - 1) - 4/u`$, so $`A_m = 2mn + m^2 - 4/u > 0`$ and

```math
V_{n,m}(s) = \frac{2 m^2 n^2 u^3 + (m^4 - 6 m^2 n^2 - 8 n^2) u^2 - 8(2m^2 - n^2) u + 48}{u\big(n^2 u^2 + (m^2 + 2mn - n^2) u - 8\big)}.
```

For $`u \ge 16`$, $`n \ge 2`$, $`m \ge 2`$, the denominator satisfies $`n^2 u^2 - n^2 u - 8 > 0`$, and the numerator satisfies

```math
2 m^2 n^2 u^3 - (6 m^2 n^2 + 8 n^2) u^2 - 16 m^2 u + m^4 u^2 + 8 n^2 u + 48
> 2 m^2 n^2 u\left(u^2 - 3 u - \frac{4 u}{m^2} - \frac{8}{n^2}\right)
\ge 2 m^2 n^2 u (u^2 - 4u - 2) > 0,
```

and shifting $`u = 16 + \delta_u`$, $`n = 2 + \delta_n`$, $`m = 2 + \delta_m`$ makes every coefficient of both numerator and denominator strictly positive (verified in Part 1f). $`\square`$

### 4.2 Interval-Certified Quintic Hermite Subsolutions and Prüfer Bounds

For each integer $`n \in \{2, \dots, 63\}`$, our script `verify_all.py` performs a strict two-stage certification in 25-digit `mpmath.iv` interval arithmetic:

1. **Independent Subsolution Verification (`verify_subsolution_iv`)**: Given a rational start knot $`s_0 = s_{\mathrm{start}} \in \frac{1}{100}\mathbb{Z}`$, uniform rational knots $`s_j = s_0 + j(7/5 - s_0)/L`$ ($`j = 0, \dots, L`$), and exact dyadic knot data $`(y_j, d_j, a_j)`$ (with $`y_0 = 0`$ and $`y_L := g_{\mathrm{tail}}(7/5)`$), define $`g_n(s)`$ to be $`0`$ on $`(-\infty, s_0]`$, the unique quintic Hermite polynomial $`p_j(s)`$ matching $`(y_j, d_j, a_j)`$ and $`(y_{j+1}, d_{j+1}, a_{j+1})`$ on $`[s_j, s_{j+1}]`$, and $`g_{\mathrm{tail}}(s)`$ on $`[7/5, \infty)`$. Then $`g_n`$ is automatically $`C^2`$ across all interior knots $`s_1, \dots, s_{L-1}`$ and continuous at $`s_0`$ and $`s_L = 7/5`$. The verifier certifies in `mpmath.iv`:
   - upward kinks $`d_0 > 0`$ and $`d_L < g_{\mathrm{tail}}'(7/5)`$;
   - strict monotonicity $`p_j'(s) > 0`$ and $`0 \le p_j(s) < 1`$ on every $`[s_j, s_{j+1}]`$;
   - strict subsolution residual $`\Phi_j(s) := R_n[p_j](s) > 0`$ on every $`[s_j, s_{j+1}]`$ via the exact quadratic interpolation lower bound

     ```math
     \min_{s \in [s_j, s_{j+1}]} \Phi_j(s) \ge \min\big(\Phi_j(s_j), \Phi_j(s_{j+1})\big) - \frac{h^2}{8}\max\Big(0, \sup_{s \in [s_j, s_{j+1}]} \Phi_j''(s)\Big),
     ```

     where $`\Phi_j''(s) = p_j^{(4)}(s) + n^2[e^{2s}(4F + 4F' p_j' + F''(p_j')^2 + F' p_j'') - p_j'']`$ with $`F(p) = p - p^3`$ enclosed monotonically on $`[y_j, y_{j+1}]`$;
   - global positivity $`A_2(s) = (n+2)^2 - n^2 e^{2s}(1 - g_n(s)^2) > 0`$ on all of $`\mathbb{R}`$.

   By Lemma 3.1 and Proposition 4.1, this unconditionally proves $`0 \le g_n(s) \le f_n(n e^s)`$ on $`\mathbb{R}`$, hence Lemma 3.2 applies to every $`m \ge 2`$.

2. **Rigorous Piecewise-Constant Prüfer Certification (`certify_mode_iv`)**: Starting at $`s_{\mathrm{in}} \le \min(s_{\mathrm{start}}, -\log n)`$ (so $`r_0^2 = n^2 e^{2 s_{\mathrm{in}}} \le 1 < 4(k+1)`$ for all $`k = |n-m| \ge 0`$), we propagate an exact point upper bound $`\theta_i`$ across $`[s_{\mathrm{in}}, s_{\mathrm{start}}]`$ (where $`g_n = 0`$ so $`V_{n,m} = k^2 - n^2 e^{2s}`$) and across $`[s_{\mathrm{start}}, 7/5]`$ using the rigorous constant lower potential on each subinterval $`[a, b]`$:

   ```math
   v_{[a,b]} := (n - m)^2 - P_{\mathrm{hi}} + \frac{A_{\mathrm{lo}} W_{\mathrm{lo}}}{A_{\mathrm{lo}} + W_{\mathrm{lo}}} \le \inf_{s \in [a,b]} V_{n,m}(s),
   ```

   where $`P_{\mathrm{hi}} = n^2 e^{2b}(1 - g_n(a)^2)`$, $`A_{\mathrm{lo}} = (n+m)^2 - P_{\mathrm{hi}} > 0`$, and $`W_{\mathrm{lo}} = n^2 e^{2a} g_n(a)^2 \ge 0`$ (rigorous because $`V_{n,m}`$ is increasing in $`g_n^2`$, $`A_m`$, and $`W`$, while $`g_n`$ and $`e^{2s}`$ are increasing in $`s`$). On each step, the exact constant-coefficient solution $`(H, D) = (h(\Delta), \dot{h}(\Delta))`$ is evaluated in `mpmath.iv` (subdividing automatically whenever $`\sqrt{-v}\Delta \ge 1.2`$ or $`\sqrt{v}\Delta \ge 5`$), unwrapped via branch-cut-free `iv.atan2`, and rounded strictly upward to a point upper bound $`\theta_{i+1}`$. Finding $`K_{n,m}`$ with $`\theta_N < (K_{n,m} + \frac{1}{2})\pi`$ rigorously certifies $`\mathrm{ind}(Q_{n,m}) \le K_{n,m}`$ by Theorem 3.3.

3. **Result for All $`2 \le n \le 63`$**: For $`2 \le n \le 8`$ we certify every channel $`2 \le m \le 2n-2`$ directly; for $`9 \le n \le 63`$ we certify $`2 \le m \le n`$ and apply Lemma 3.2(2) ($`I_n \le 2 K_{n,n} + 4 \sum_{m=2}^{n-1} K_{n,m}`$). Executing `verify_all.py` (with 3 tampered-subsolution negative controls rejected and 8 exact constant-well Prüfer tests matched) yields:

| Degree $`n`$ | Certified UB on $`I_n`$ | $`n(n-1)`$ | Slack $`n(n-1) - \mathrm{UB}`$ | Channel bounds ($`2 \le m \le 2n-2`$) / Method |
|---:|---:|---:|---:|:---|
| $`1`$ | $`0`$ | $`0`$ | $`0`$ | Exact analytic ($`m=0, m=1, m \ge 1`$) |
| $`2`$ | $`2`$ | $`2`$ | $`0`$ | `[1]` |
| $`3`$ | $`6`$ | $`6`$ | $`0`$ | `[1, 1, 1]` |
| $`4`$ | $`12`$ | $`12`$ | $`0`$ | `[1, 1, 2, 1, 1]` |
| $`5`$ | $`20`$ | $`20`$ | $`0`$ | `[1, 1, 2, 2, 2, 1, 1]` |
| $`6`$ | $`30`$ | $`30`$ | $`0`$ | `[1, 1, 2, 2, 3, 2, 2, 1, 1]` |
| $`7`$ | $`40`$ | $`42`$ | $`2`$ | `[1, 1, 2, 2, 3, 3, 3, 2, 1, 1, 1]` |
| $`8`$ | $`50`$ | $`56`$ | $`6`$ | `[1, 1, 2, 2, 3, 3, 3, 3, 2, 2, 1, 1, 1]` |
| $`9`$ | $`68`$ | $`72`$ | $`4`$ | Reflection ($`2 \le m \le 9`$) |
| $`10`$ | $`84`$ | $`90`$ | $`6`$ | Reflection ($`2 \le m \le 10`$) |
| $`15`$ | $`200`$ | $`210`$ | $`10`$ | Reflection ($`2 \le m \le 15`$) |
| $`20`$ | $`346`$ | $`380`$ | $`34`$ | Reflection ($`2 \le m \le 20`$) |
| $`30`$ | $`810`$ | $`870`$ | $`60`$ | Reflection ($`2 \le m \le 30`$) |
| $`40`$ | $`1438`$ | $`1560`$ | $`122`$ | Reflection ($`2 \le m \le 40`$) |
| $`50`$ | $`2198`$ | $`2450`$ | $`252`$ | Reflection ($`2 \le m \le 50`$) |
| $`60`$ | $`3176`$ | $`3540`$ | $`364`$ | Reflection ($`2 \le m \le 60`$) |
| $`63`$ | $`3490`$ | $`3906`$ | $`416`$ | Reflection ($`2 \le m \le 63`$) |

(All 62 individual rows for $`2 \le n \le 63`$ appear in `verification_output.txt`; every degree satisfies $`\mathrm{UB}_n \le n(n-1)`$, and every $`7 \le n \le 63`$ satisfies $`\mathrm{UB}_n < n(n-1)`$ with minimum slack $`2`$ at $`n = 7`$.)

---

## 5. Unconditional Certification of All Large Degrees $`n \ge 64`$

For all $`n \ge 64`$, we give a complete, self-contained verification of the strict inequality $`I_n < n(n-1)`$, following the analytic barrier and three-region bracketing argument of Zhang and Cui [4] and re-verifying every algebraic, rational, and replay step independently inside `verify_all.py`.

### 5.1 Large-$`n`$ Analytic Profile Barrier

Set $`y := x^2 - 1 = e^{2s} - 1`$. Suppose $`0 < b \le \frac{1}{10}`$ and $`n^2 b^3 \ge 4`$. Define

```math
w(s) := \begin{cases} 0, & y \le b, \\ \dfrac{\sqrt{y}}{x}\left(1 - \dfrac{b^2}{y^2}\right)^2, & y > b. \end{cases}
```

Putting $`G := \sqrt{y}/x`$, $`q := b/y \in (0, 1)`$, and $`L := (1 - q^2)^2`$, exact differentiation (verified symbolically in Part 1g) gives

```math
\frac{q y^2}{G} R_n[w](s) = \left[ n^2 b^3 \sum_{j=0}^3 (1 - q^2)^j - 2b - q \right] L + 32 q (b + q)^2 (2q^2 - 1).
```

For $`q^2 \ge 1/2`$ both terms are nonnegative (since $`n^2 b^3 \ge 4 > 2b + q`$ for $`b \le 1/10`$, $`q \le 1`$). For $`q \in [0, 3/4] \supset [0, 1/\sqrt{2}]`$, replacing $`n^2 b^3`$ by $`4`$ and $`b`$ by $`1/10`$ lowers the right-hand side to the degree-10 polynomial $`P(q)`$ with $`25 P(q) = 395 - 33q - 1550 q^2 - 734 q^3 + 2315 q^4 + 1575 q^5 - 1500 q^6 + 600 q^8 - 100 q^{10}`$. Exact rational Bernstein expansion of $`(1+z)^{10}P\big(\frac{l + rz}{1+z}\big)`$ on both $`[l,r] = [0, 1/2]`$ and $`[1/2, 3/4]`$ has strictly positive coefficients, minimum $`18423/6400 > 0`$ (verified in Part 3a; SymPy Sturm root counting independently confirms zero roots on $`[0, 1]`$ in Part 1g). At $`y = b`$, $`w(s_b) = 0`$ and $`w'(s_b^+) = 0 = w'(s_b^-)`$; as $`s \to \infty`$, $`w(s) \to 1`$. Hence Lemma 3.1 proves $`f_n(n e^s) \ge w(s)`$ for all $`s \in \mathbb{R}`$. In particular, setting $`c := 2b`$ and $`e(y) := 4b^2/y`$, Bernoulli's inequality $`(1-q^2)^4 \ge 1 - 4q^2`$ gives

```math
x^2 g(s)^2 \ge y - e(y) =: F(y) \ge 0 \qquad \forall\, y \ge c.
```

### 5.2 Three-Region Bracketing

Recall from Section 1.3 and Section 2 that $`I_n = 2\sum_{m=2}^{2n-2} \mathrm{ind}(Q_{n,m}) \le 2\sum_{m=1}^{2n-1} \mathrm{ind}(Q_{n,m})`$. In the orthogonal variables $`U = (a+b)/\sqrt{2}`$, $`V = (a-b)/\sqrt{2}`$ with $`t = m/n`$, each real block is

```math
Q_{n,m}[a,b] = \int_{\mathbb{R}} \Big( |U'|^2 + |V'|^2 + n^2 (U,V) B(s,t) (U,V)^\top \Big) ds, \qquad
B = \begin{pmatrix} t^2 - y + 3x^2 g^2 & -2t \\ -2t & t^2 - y + x^2 g^2 \end{pmatrix}.
```

Dropping continuity of test functions at the cuts $`y = c`$ and $`y = 2+c`$ can only enlarge the space of admissible functions and hence increases the Morse index:

1. **Core ($`y \le c`$, i.e., $`r \le R_c := n\sqrt{1+c}`$)**: Drop the nonnegative term $`x^2 g^2 \begin{pmatrix}2 & 1\\ 1 & 2\end{pmatrix} \succeq 0`$ in the $`(a,b)`$ basis. Each scalar angular component $`j \in \{n-m, n+m\}`$ with $`j^2 \ge n^2(1+c)`$ has potential $`j^2/r^2 - 1 \ge 0`$ on $`(0, R_c]`$ and contributes $`0`$. For every $`j \in \{n-m, n+m\}`$ with $`j^2 < n^2(1+c)`$, imposing the scalar Dirichlet boundary condition at $`r = R_c`$ has codimension $`1`$ per real copy. Across all $`1 \le m \le 2n-1`$ and both real copies $`(c, s)`$, the angular momentum $`j = 0`$ (from $`m = n`$) appears twice, while every $`|j| \ge 1`$ appears at most four times (at most twice for $`+|j|`$ and twice for $`-|j|`$). Comparing against the scalar real Dirichlet Laplacian $`-\Delta_D`$ on the disk $`B_{R_c}`$ (where angular momentum $`0`$ has multiplicity $`1`$ and each $`k \ge 1`$ has multiplicity $`2`$), the total core Dirichlet count is at most $`2 N_{B_{R_c}}^D(1) = 2 N_{B_1}^D(R_c)`$. By **Filonov, Levitin, Polterovich, and Sher [3, Theorem 1.2]** (proved purely analytically for Dirichlet balls in all dimensions $`d \ge 2`$), $`N_{B_1}^D(R_c) < R_c^2 / 4 = n^2(1+c)/4`$, so the combined Dirichlet contribution (including the factor $`2`$ for the two real copies) is strictly less than $`\frac{1}{2} n^2 (1+c)`$.

2. **Middle ($`c \le y \le 2+c`$)**: Replacing $`x^2 g^2`$ by $`F(y) = y - e(y) \le x^2 g^2`$ lowers $`B`$ in Loewner order to

   ```math
   B_*(y, t) = \begin{pmatrix} t^2 + 2y - 3e(y) & -2t \\ -2t & t^2 - e(y) \end{pmatrix},
   ```

   which is strictly increasing in Loewner order with $`y > 0`$. On any subinterval $`[y_0, y_1]`$ of $`s`$-length $`h = \frac{1}{2}\log\frac{1+y_1}{1+y_0}`$, replacing $`B_*(y,t)`$ by the constant matrix $`B_*(y_0, t)`$ and imposing Neumann boundary conditions decouples via a constant orthogonal diagonalization into two scalar Neumann problems $`-d^2/ds^2 - n^2 z_\pm`$ with $`z_\pm = e - F - t^2 \pm \sqrt{F^2 + 4t^2}`$, whose negative eigenvalue counts are $`\lceil n h \sqrt{z_+}/\pi \rceil`$ (if $`z_+ > 0`$, else $`0`$) and $`\lceil n h \sqrt{z_-}/\pi \rceil`$ (if $`z_- > 0`$, else $`0`$). If $`B_*(y_0, t) \succeq 0`$, then $`B_*(y, t) \succeq 0`$ for all $`y \ge y_0`$ and the entire ray $`[y_0, \infty)`$ contributes $`0`$ negative directions with free boundary values.

3. **Exterior ($`y \ge 2 + c`$)**: If $`B_*`$ has not already become positive semidefinite before $`y = 2+c`$, impose the single scalar trace condition $`V(s_*) = 0`$ at $`y = 2+c`$ (cost $`1`$ per real copy). On $`[s_*, \infty)`$, apply the scalar ground-state identity $`\int_{s_*}^\infty (|V'|^2 + n^2(x^2 g^2 - y)V^2)\,ds = \int_{s_*}^\infty g^2 |(V/g)'|^2\,ds \ge 0`$ to $`V`$ alone (zero boundary term because $`V(s_*) = 0`$ and $`V`$ is compactly supported), drop $`|U'|^2 \ge 0`$, and bound $`3x^2 g^2 - y \ge 2y - 3e`$ on the $`U`$-diagonal. The remaining matrix $`\begin{pmatrix} t^2 + 2y - 3e & -2t \\ -2t & t^2 \end{pmatrix}`$ has determinant $`t^2(t^2 + 2y - 3e - 4) \ge 0`$ because for $`y \ge 2 + 2b`$ and $`0 < b \le 1/10`$, $`2y - 3e \ge 4 + 4b - \frac{12 b^2}{2 + 2b} > 4`$. Thus the exterior contributes $`0`$ further negative directions.

### 5.3 Exact Certification for $`64 \le n \le 319`$ and $`n \ge 320`$

- **Range $`64 \le n \le 319`$**: Taking $`b = 1/10`$ ($`64^2 b^3 = 4.096 > 4`$, $`1 + c = 6/5`$), Part 3c of `verify_all.py` constructs rational partitions for all $`97{,}792`$ blocks $`(n,m)`$ ($`1{,}359{,}614`$ finite intervals) and passes them to an independent exact integer replay verifier (`_replay_large_n_block`, also tested against $`8`$ invalid negative-control certificates). The replay rebuilds $`B_*(y, m/n)`$ in exact integer arithmetic, verifies negative inertia from trace and determinant, certifies $`n^2 B_* + (\pi/h)^2 I \succeq 0`$ via principal minors using $`\pi > 3.1415`$ and the exact geometric series upper bound $`h = \operatorname{atanh} d \le d + \frac{d^3}{3} + \frac{d^5}{5} + \frac{d^7}{7} + \frac{d^9}{9(1-d^2)}`$ ($`d = \frac{y_1 - y_0}{2 + y_0 + y_1}`$), and verifies $`\frac{3}{5}n^2 + 2 K_n < n(n-1)`$ for every $`64 \le n \le 319`$ (minimum gap $`82/5`$ at $`n = 64`$, where $`K_{64} = 779`$ and $`\frac{3}{5}\cdot 64^2 + 2\cdot 779 = \frac{20078}{5} = 4015.6 < 4032`$).
- **Range $`n \ge 320`$**: Taking $`b = 1/28`$ ($`320^2 b^3 = \frac{102400}{21952} > 4`$), $`c = 1/14`$, $`r = 1/320 \ge 1/n`$, six equal $`y`$-intervals of length $`1/3`$ covering $`[c, 2+c]`$ with $`h = \frac{1}{2}\log(1+v) \le \frac{1}{2}(v - v^2/2 + v^3/3)`$ ($`v = \frac{1}{3(1+y)}`$), and $`56`$ bins $`(i/28, (i+1)/28]`$ for $`t \in (0, 2]`$ (each containing at most $`n/28 + 1`$ integers $`m`$), exact rational arithmetic in Part 3d of `verify_all.py` proves

  ```math
  \frac{I_n}{n^2} + \frac{1}{n} \le 0.986662 < 1 \qquad \forall\, n \ge 320,
  ```

  which immediately yields $`I_n < n^2 - n = n(n-1)`$ for all $`n \ge 320`$. Part 3e independently confirms the same bound using 40-digit `mpmath.iv` interval arithmetic with $`b = 1/29`$, $`7`$ radial bins, and $`64`$ angular bins, yielding $`\frac{I_n}{n^2} + \frac{1}{n} \le 0.968515 < 1`$.

Combining Corollary 2.2 ($`n = 1`$), Section 4 ($`2 \le n \le 63`$), and Section 5 ($`n \ge 64`$) completes the unconditional proof of the Main Theorem for every integer $`n \ge 1`$. $`\blacksquare`$

---

## References (All Opened and Verified)

1. M. del Pino, Y. Liu, M. Musso, J. Wei, and W. Yang, *Nondegeneracy and Morse Index of Ginzburg–Landau Vortices*, arXiv:2608.04976v1 (5 Aug 2026), §§1–3 (especially Theorem 1.2 and the conjecture on p. 4, eq. (2.1), eqs. (3.1)–(3.17), Lemma 3.1, Proposition 3.2).
2. D. Rens, *Computer-assisted Morse indices of nonmagnetic Ginzburg–Landau vortices of degrees four through eight*, arXiv:2612.04434v1 (2 Dec 2026) (inspected for comparison with exact degree 4–8 indices $`12, 20, 30, 36, 48`$; none of its conditional conclusions are relied upon in our proof).
3. N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher, *Pólya's conjecture for Euclidean balls*, arXiv:2203.07696v4 (9 May 2023; to appear in *Invent. Math.*), Theorem 1.2, p. 4.
4. X. Zhang and Z. Cui, *Counting negative directions of a multiply wound vortex* (`statement.md`, `bound.md`, `limit.md`, `verify.py`, `replay.py`, `controls.py`), commit `868bf7c7d7bb0f980342d2c3a5ff2d36d0b1642f` at `https://github.com/DelicateNorman/pc-open-questions-20261216/tree/868bf7c7d7bb0f980342d2c3a5ff2d36d0b1642f/vortex`.
