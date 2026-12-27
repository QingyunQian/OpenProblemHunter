# PC-91107: Complete Proof (Answer: No under Near-Critical Negative-Spike Sparse PCA / Low-Degree Spiked Wishart Hardness)

## Problem Statement and Answer

Fix $\alpha = 1/10$, $\theta = 1/4$, and $s = s(d_Y) := \lfloor d_Y^{1/4} \rfloor$. Work in the standard Turing model on rational inputs $(\Sigma, r)$ with $\Sigma \in \mathbb{Q}^{d_Y \times d_Y}$ symmetric positive definite ($\Sigma \succ 0$) and $r \in \mathbb{Q}^{d_Y}$. Define the $s$-sparse Mahalanobis score
$$
s^{\mathrm{sparse}\text{-}s}_{\Sigma}(r) := \sup_{\substack{v \in \mathbb{R}^{d_Y} \setminus \{0\} \\ \|v\|_0 \le s}} \frac{|v^\top r|}{\sqrt{v^\top \Sigma v}} = \max_{\substack{S \subset \{1,\dots,d_Y\} \\ |S| = s}} \bigl\|\Sigma_{SS}^{-1/2} r_S\bigr\|_2.
$$

**Question (`PC-91107`):** Do there exist a deterministic polynomial-time algorithm $\mathcal{A}$ (running in time $\mathrm{poly}(d_Y, \mathrm{bit}(\Sigma), \mathrm{bit}(r))$) and constants $C > 0$, $p \ge 0$ (independent of $d_Y$ and $\Sigma$) such that for every integer $d_Y \ge 16$ and every rational positive-definite matrix $\Sigma \in \mathbb{Q}^{d_Y \times d_Y}$, there is a positively homogeneous convex score $s_{\mathrm{alg}}(\cdot; \Sigma) : \mathbb{R}^{d_Y} \to [0, \infty)$ satisfying:
1. *(Efficient certified evaluation)* for every $r \in \mathbb{Q}^{d_Y}$, $\mathcal{A}(\Sigma, r)$ outputs a rational number $\hat s$ with $s_{\mathrm{alg}}(r; \Sigma) \le \hat s \le 2\,s_{\mathrm{alg}}(r; \Sigma)$;
2. *(Deterministic pointwise domination)* $s_{\mathrm{alg}}(r; \Sigma) \ge s^{\mathrm{sparse}\text{-}s}_{\Sigma}(r)$ for all $r \in \mathbb{R}^{d_Y}$; and
3. *(Condition-number-free Gaussian quantile bound)* for $r \sim \mathcal{N}(0, \Sigma)$, $\mathrm{Quantile}_{0.90}\bigl(s_{\mathrm{alg}}(r; \Sigma)\bigr) \le C\,\sqrt{s}\,(\log d_Y)^p$?

**Answer:** **No**, under the standard average-case complexity assumption of the hardness of near-critical negative-spike sparse PCA / the Low-Degree Hypothesis for the spiked Wishart model (Assumption A below; Kelner, Koehler, Meka, and Rohatgi, COLT 2024, Conjecture 6.4; Buhai, Ding, and Tiegel, COLT 2024, Assumption 1.4; Ding, Kunisky, Wein, and Bandeira, *IEEE Trans. Inf. Theory* 2021, Conjecture 1.6).

Specifically, we prove:
- **Theorem 1 (Unconditional Polynomial-Time Reduction):** Any deterministic polynomial-time algorithm $\mathcal{A}$ answering **Yes** to `PC-91107` yields a deterministic polynomial-time Turing machine $\mathcal{T}$ (making $N = d_Y + 1$ oracle calls to $\mathcal{A}$ on exact rational matrices of bit-length $O(N^3)$) that solves strong detection for the near-critical negative-spike sparse Wishart model $(P_{N, k, \beta, m}, Q_{N, m})$ at $k = \lfloor (N-1)^{1/4} \rfloor + 1 = \Theta(N^{1/4})$, $m = \lfloor N^{3/8} \rfloor \ll k^2 = \Theta(N^{1/2})$, and $\beta = -1 + \frac{1}{2k} \in (-1, 0)$, with Type I error $O(1/N)$ and Type II error $O(e^{-m/75})$.
- **Theorem 2 (Self-Contained Non-Asymptotic Low-Degree Likelihood Ratio Bound):** For the exact parameter sequence of Theorem 1, the degree-$D(N)$ low-degree likelihood ratio satisfies $\|L^{\le D(N)}_{N, k, \beta, m}\|_{L^2(Q_{N, m})}^2 \le 1 + k^2/N = 1 + O(N^{-1/2}) \to 1$ all the way up to polynomial degree $D(N) = \min(\lfloor k^2 / (2m) \rfloor, m) = \Theta(N^{1/8}) \gg (\log N)^{1 + \Omega(1)}$.
- **Corollary 3 (Negative Resolution of `PC-91107`):** Under Assumption A, for every deterministic polynomial-time algorithm $\mathcal{A}$ and every pair of constants $C > 0, p \ge 0$, there exist an integer $d_Y \ge 16$ and a rational positive-definite matrix $\Sigma \in \mathbb{Q}^{d_Y \times d_Y}$ for which no positively homogeneous convex score $s_{\mathrm{alg}}(\cdot; \Sigma) : \mathbb{R}^{d_Y} \to [0, \infty)$ simultaneously satisfies (1), (2), and (3).
- **Corollary 4 (General Sparsity $\theta \in (0, 1/2)$ and Average-Case Lower-RIP Certification):** The exact same reduction settles the analogous question in the negative for every fixed $\theta \in (0, 1/2)$ with $s(d_Y) = \lfloor d_Y^\theta \rfloor$, and simultaneously implies that a **Yes** answer to `PC-91107` would yield a deterministic polynomial-time average-case certifier for $(s+1, 1 - \frac{1}{64(s+1)})$-lower-RIP (and $\mathrm{spark} > s + 1$) at $m = \Theta(s^{3/2}) \ll s^2$, breaking the square-root certification barrier of Koiran–Zouzias (2014) and Ding–Kunisky–Wein–Bandeira (2021).

---

## 1. Spiked Wishart Model, Complexity Assumption, and Main Results

### 1.1 The Near-Critical Negative-Spike Sparse Wishart Model

Following Kelner, Koehler, Meka, and Rohatgi (2024, Definitions 2.3–2.4 and Section 6.1), define:

**Definition 1.1 (Fixed-size sparse Rademacher prior).** For integers $1 \le k \le N$, let $W_{N, k}$ denote the distribution on unit vectors $w \in \mathbb{R}^N$ obtained by sampling a subset $S \subset [N] := \{1, \dots, N\}$ of cardinality $|S| = k$ uniformly at random, setting $w_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(\{-1/\sqrt{k}, +1/\sqrt{k}\})$ for $i \in S$, and setting $w_i = 0$ for $i \notin S$. Note that $\|w\|_0 = k$ and $\|w\|_2 = 1$ almost surely.

**Definition 1.2 (Negative-spike sparse Wishart detection problem).** Given integers $N \ge 17$, $1 \le k \le N$, $m \ge 1$, and spike strength $\beta \in (-1, 0)$, define two probability distributions on matrices $Z \in \mathbb{R}^{m \times N}$ (with rows $Z^{(1)}, \dots, Z^{(m)} \in \mathbb{R}^N$):
- **Null distribution $Q_{N, m}$:** rows $Z^{(1)}, \dots, Z^{(m)} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, I_N)$.
- **Planted distribution $P_{N, k, \beta, m}$:** sample $w \sim W_{N, k}$, and conditioned on $w$, draw rows $Z^{(1)}, \dots, Z^{(m)} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, I_N + \beta w w^\top)$.

Note that $I_N + \beta w w^\top \succ 0$ strictly because $\|w\|_2 = 1$ and $\beta > -1$, so $P_{N, k, \beta, m}$ is absolutely continuous with respect to $Q_{N, m}$ with likelihood ratio
$$
L_{N, k, \beta, m}(Z) := \frac{d P_{N, k, \beta, m}}{d Q_{N, m}}(Z) \in L^2(Q_{N, m}).
$$
For any integer $D \ge 0$, let $L^{\le D}_{N, k, \beta, m}$ denote the orthogonal projection of $L_{N, k, \beta, m}$ in $L^2(Q_{N, m})$ onto the subspace $\mathbb{R}[Z]_{\le D}$ of multivariate polynomials in the entries of $Z$ of total degree at most $D$.

An algorithm $\mathcal{T}$ (receiving $Z$ quantized to $\mathrm{poly}(N)$ binary fractional bits in the Turing model) **strongly distinguishes** $(P_{N, k(N), \beta(N), m(N)}, Q_{N, m(N)})$ if
$$
\lim_{N \to \infty} \Bigl|\mathbb{P}_{Z \sim P_{N, k(N), \beta(N), m(N)}}[\mathcal{T}(Z) = 1] - \mathbb{P}_{Z \sim Q_{N, m(N)}}[\mathcal{T}(Z) = 1]\Bigr| = 1.
$$

### 1.2 Standard Average-Case Complexity Assumption

Because $\mathrm{P} = \mathrm{NP}$ implies **Yes** for `PC-91107` (as shown in the problem statement via binary search on the NP-oracle decision problem $\exists |S|=s : r_S^\top \Sigma_{SS}^{-1} r_S \ge t^2$), any proof of **No** must rest on a complexity assumption. We state the exact assumption verbatim from Kelner, Koehler, Meka, and Rohatgi (2024, Conjecture 6.4) — equivalently Buhai, Ding, and Tiegel (2024, Assumption 1.4) and Ding, Kunisky, Wein, and Bandeira (2021, Conjecture 1.6):

> **Assumption A (Low-Degree Hardness of Near-Critical Negative-Spike Sparse PCA; KKMR24 Conjecture 6.4).**
> Fix parameter sequences $k, m : \mathbb{N} \to \mathbb{N}$ with $k(N) \le N$ and $\beta : \mathbb{N} \to (-1, 0)$ satisfying the non-degeneracy condition $1 + \beta(N) \ge 1/\mathrm{poly}(N)$. If there exists a degree sequence $D : \mathbb{N} \to \mathbb{N}$ with $D(N) = (\log N)^{1 + \Omega(1)}$ such that
> $$
> \bigl\|L^{\le D(N)}_{N, k(N), \beta(N), m(N)}\bigr\|_{L^2(Q_{N, m(N)})} = O(1) \qquad \text{as } N \to \infty,
> $$
> then no randomized polynomial-time Turing machine (taking $Z$ quantized to $\mathrm{poly}(N)$ fractional bits) strongly distinguishes $P_{N, k(N), \beta(N), m(N)}$ from $Q_{N, m(N)}$.

*Remark on why $1 + \beta(N) = \frac{1}{2k(N)} \ge 1/\mathrm{poly}(N)$ avoids algebraic/lattice breaks.* As emphasized in KKMR24 (Remark 6.5) and BDT24 (Section 1), when $\beta = -1$ identically (or $1 + \beta \le 2^{-\Omega(N)}$) and $w$ is discrete, lattice basis reduction (LLL) can exploit exponentially accurate integer relations among rows. By keeping $1 + \beta(N) = \frac{1}{2k(N)} = \Theta(N^{-1/4})$, the linear combination $\sum_{i \in S} \mathrm{sign}(w_i) Z^{(a)}_i = \sqrt{k}\langle w, Z^{(a)} \rangle \sim \mathcal{N}(0, 1/2)$ has $\Theta(1)$ noise variance per sample — polynomially separated from zero and completely inaccessible to LLL or Gaussian elimination. At the same time, in the regime $m \ll k^2$, $(P_{N, k, \beta, m}, Q_{N, m})$ provably fools all degree-$o(k^2/m)$ polynomials (Theorem 2 below), all Statistical Query algorithms (BDT24, Theorem C.4), and the standard $\ell_1$-SDP relaxation (KKMR24, Theorem 6.16).

### 1.3 Main Theorems

Throughout Sections 2–4, for every integer $N \ge 17$, set:
$$
d := N - 1 \ge 16, \qquad s := \lfloor d^{1/4} \rfloor \ge 2, \qquad k := s + 1 \ge 3, \qquad m := \lfloor N^{3/8} \rfloor \ge 2, \qquad \beta := -1 + \frac{1}{2k} \in (-1, -5/6].
$$
For any real number $x \in \mathbb{R}$ and integer $L \ge 1$, denote dyadic quantization to $L$ fractional bits by $\lfloor x \rfloor_L := 2^{-L} \lfloor 2^L x \rfloor \in 2^{-L}\mathbb{Z}$, applied entrywise to vectors and matrices, so that $0 \le x - \lfloor x \rfloor_L < 2^{-L}$.

**Theorem 1 (Unconditional Polynomial-Time Reduction).** *Suppose there exist a deterministic polynomial-time Turing machine $\mathcal{A}$ and constants $C > 0, p \ge 0$ such that for every integer $d \ge 16$ and every rational positive-definite matrix $\Sigma \in \mathbb{Q}^{d \times d}$, there exists a positively homogeneous convex function $s_{\mathrm{alg}}(\cdot; \Sigma) : \mathbb{R}^d \to [0, \infty)$ satisfying Conditions (1), (2), and (3) of `PC-91107`. Then there exists a deterministic polynomial-time Turing machine $\mathcal{T}$ (independent of $C$ and $p$) taking $\widehat{Z} = \lfloor Z \rfloor_N \in (2^{-N}\mathbb{Z})^{m \times N}$ as input, invoking $\mathcal{A}$ exactly $N$ times on rational instances of bit-length $O(N^3)$, and satisfying, for all $N \ge N_0(C, p)$:*
$$
\mathbb{P}_{Z \sim Q_{N, m}}\bigl[\mathcal{T}(\lfloor Z \rfloor_N) = 1\bigr] \le \frac{1}{N}, \qquad \mathbb{P}_{Z \sim P_{N, k, \beta, m}}\bigl[\mathcal{T}(\lfloor Z \rfloor_N) = 0\bigr] \le 6 e^{-m/75}.
$$
*In particular, $\mathcal{T}$ strongly distinguishes $(P_{N, k, \beta, m}, Q_{N, m})$ in deterministic polynomial time.*

**Theorem 2 (Self-Contained Non-Asymptotic Low-Degree Bound).** *For every integer $N \ge 17$, with $k = \lfloor (N-1)^{1/4} \rfloor + 1$, $m = \lfloor N^{3/8} \rfloor$, any $\beta \in (-1, 1)$, and $D(N) := \min\bigl(\lfloor k^2 / (2m) \rfloor,\, m\bigr)$:*
1. *$k^2 < N$, and $D(N) = \lfloor k^2 / (2m) \rfloor = \Theta(N^{1/8}) = \omega((\log N)^c)$ for every constant $c > 0$;*
2. *the degree-$D(N)$ low-degree likelihood ratio obeys the exact non-asymptotic bound*
$$
\bigl\|L^{\le D(N)}_{N, k, \beta, m}\bigr\|_{L^2(Q_{N, m})}^2 \le 1 + \frac{k^2}{N} = 1 + O(N^{-1/2}).
$$

**Corollary 3 (Answer to `PC-91107`: No).** *Under Assumption A, the answer to `PC-91107` is **No**.*

*Proof of Corollary 3 from Theorems 1 and 2.* Suppose for contradiction that the answer to `PC-91107` is **Yes**. By Theorem 1, there exists a deterministic polynomial-time Turing machine $\mathcal{T}$ that strongly distinguishes $P_{N, k, \beta, m}$ from $Q_{N, m}$ for $k = \lfloor (N-1)^{1/4} \rfloor + 1$, $m = \lfloor N^{3/8} \rfloor$, and $\beta = -1 + \frac{1}{2k}$ (which satisfies $1 + \beta = \frac{1}{2k} \ge \frac{1}{2N}$). By Theorem 2, $D(N) = \Theta(N^{1/8}) \ge (\log N)^2$ for all sufficiently large $N$ and $\|L^{\le D(N)}_{N, k, \beta, m}\|_{L^2(Q_{N, m})} \le \sqrt{1 + k^2/N} \le \sqrt{2} = O(1)$. This directly contradicts Assumption A. Therefore, no such $(\mathcal{A}, C, p)$ exists; that is, for every deterministic polynomial-time algorithm $\mathcal{A}$ and every $C > 0, p \ge 0$, there exist $d_Y \ge 16$ and rational $\Sigma \in \mathbb{Q}^{d_Y \times d_Y}$ ($\Sigma \succ 0$) for which no positively homogeneous convex $s_{\mathrm{alg}}(\cdot; \Sigma)$ satisfies (1)–(3). $\square$

---

## 2. Convex-Geometric Concentration, Convexity Averaging, and Spectral Contraction

Fix $d \ge 16$, a rational positive-definite matrix $\Sigma \in \mathbb{Q}^{d \times d}$, and a positively homogeneous convex function $s_{\mathrm{alg}}(\cdot; \Sigma) : \mathbb{R}^d \to [0, \infty)$ satisfying Conditions (2) and (3) with $W := C \sqrt{s}\, (\log d)^p$. Note that $s_{\mathrm{alg}}(\cdot; \Sigma)$ is **not** assumed to be symmetric ($s_{\mathrm{alg}}(-r; \Sigma)$ need not equal $s_{\mathrm{alg}}(r; \Sigma)$). Define the whitened function
$$
g(z) := s_{\mathrm{alg}}\bigl(\Sigma^{1/2} z; \Sigma\bigr), \qquad z \in \mathbb{R}^d.
$$
Because $\Sigma^{1/2}$ is linear and invertible, $g : \mathbb{R}^d \to [0, \infty)$ is finite-valued, convex, and positively homogeneous ($g(tz) = t g(z)$ for all $t \ge 0$), hence subadditive:
$$
g(z_1 + z_2) = 2\, g\!\left(\frac{z_1 + z_2}{2}\right) \le g(z_1) + g(z_2) \qquad \forall z_1, z_2 \in \mathbb{R}^d.
$$
Moreover, since $r \sim \mathcal{N}(0, \Sigma)$ has the same law as $\Sigma^{1/2} z$ with $z \sim \mathcal{N}(0, I_d)$, Condition (3) asserts that
$$
\mathbb{P}_{z \sim \mathcal{N}(0, I_d)}\bigl[g(z) \le W\bigr] \ge 0.90.
$$

**Lemma 2.1 (Global Lipschitz bound without symmetry).** *Let $L := \sup_{u \in \mathbb{S}^{d-1}} g(u)$. Then*
$$
L \le \frac{W}{\Phi^{-1}(0.90)} < W,
$$
*where $\Phi$ is the standard normal CDF ($\Phi^{-1}(0.90) = 1.28155\dots > 1$). Consequently, $g$ is $L$-Lipschitz on $(\mathbb{R}^d, \|\cdot\|_2)$:*
$$
|g(z) - g(z')| \le L \|z - z'\|_2 < W \|z - z'\|_2 \qquad \forall z, z' \in \mathbb{R}^d.
$$

*Proof.* Because $g : \mathbb{R}^d \to [0, \infty)$ is convex and finite on all of $\mathbb{R}^d$, it is continuous and has a nonempty subdifferential $\partial g(u)$ at every $u \in \mathbb{S}^{d-1}$. Fix any $u \in \mathbb{S}^{d-1}$ and choose $a \in \partial g(u)$, so that
$$
g(z) \ge g(u) + \langle a, z - u \rangle \qquad \forall z \in \mathbb{R}^d.
$$
Setting $z = t u$ ($t > 0$) and using positive homogeneity $g(t u) = t g(u)$ gives $(t - 1) g(u) \ge (t - 1) \langle a, u \rangle$ for all $t > 0$. Taking $t = 2$ yields $\langle a, u \rangle \le g(u)$, and taking $t = 1/2$ yields $\langle a, u \rangle \ge g(u)$; hence $\langle a, u \rangle = g(u)$. Substituting this back into the subgradient inequality yields
$$
g(z) \ge \langle a, z \rangle \qquad \forall z \in \mathbb{R}^d.
$$
If $g(u) = 0$, then $g(u) \le W / \Phi^{-1}(0.90)$ holds trivially. If $g(u) > 0$, Cauchy–Schwarz gives $\|a\|_2 = \|a\|_2 \|u\|_2 \ge \langle a, u \rangle = g(u) > 0$. For $z \sim \mathcal{N}(0, I_d)$, the inner product $\langle a, z \rangle$ is distributed as $\mathcal{N}(0, \|a\|_2^2)$, so
$$
0.90 \le \mathbb{P}\bigl[g(z) \le W\bigr] \le \mathbb{P}\bigl[\langle a, z \rangle \le W\bigr] = \Phi\!\left(\frac{W}{\|a\|_2}\right) \le \Phi\!\left(\frac{W}{g(u)}\right).
$$
Applying $\Phi^{-1}$ gives $W / g(u) \ge \Phi^{-1}(0.90) > 1$, so $g(u) \le W / \Phi^{-1}(0.90) < W$. Taking the supremum over $u \in \mathbb{S}^{d-1}$ gives $L \le W / \Phi^{-1}(0.90) < W$.

Finally, for any $z, z' \in \mathbb{R}^d$, subadditivity yields $g(z) - g(z') \le g(z - z') \le L \|z - z'\|_2$, and swapping $z$ and $z'$ yields $g(z') - g(z) \le g(z' - z) \le L \|z - z'\|_2$. Thus $|g(z) - g(z')| \le L \|z - z'\|_2$. $\square$

**Lemma 2.2 (High-probability Gaussian tail from the $0.90$-quantile).** *For every $N \ge 17$,*
$$
\mathbb{P}_{r \sim \mathcal{N}(0, \Sigma)}\!\left[s_{\mathrm{alg}}(r; \Sigma) > W\bigl(1 + 2\sqrt{\ln N}\bigr)\right] \le \frac{1}{2 N^2}.
$$

*Proof.* Let $A := \{z \in \mathbb{R}^d : g(z) \le W\}$. By continuity of $g$, $A$ is closed, and its standard Gaussian measure satisfies $\gamma_d(A) \ge 0.90 = \Phi(\Phi^{-1}(0.90)) > \Phi(0)$. For any $t > 0$, let $A_t := \{z \in \mathbb{R}^d : \inf_{z' \in A} \|z - z'\|_2 \le t\}$ be its Euclidean $t$-enlargement. By the Gaussian isoperimetric inequality (Borell 1975; Sudakov–Tsirelson 1974),
$$
\gamma_d(A_t) \ge \Phi\bigl(\Phi^{-1}(\gamma_d(A)) + t\bigr) > \Phi(t).
$$
On the other hand, if $z \in A_t$, then choosing $z' \in A$ with $\|z - z'\|_2 \le t$ and applying Lemma 2.1 yields
$$
g(z) \le g(z') + L \|z - z'\|_2 \le W + W t = W(1 + t).
$$
Taking $t := 2\sqrt{\ln N} > 0$ and using the standard Gaussian tail bound $1 - \Phi(t) \le \frac{1}{2} e^{-t^2/2}$ (valid for all $t \ge 0$, since for $x \ge 0$ and $t \ge 0$, $(x + t)^2 \ge x^2 + t^2$, so $\int_t^\infty e^{-u^2/2}\,du = \int_0^\infty e^{-(x+t)^2/2}\,dx \le e^{-t^2/2}\int_0^\infty e^{-x^2/2}\,dx = \sqrt{\pi/2}\, e^{-t^2/2}$), we obtain
$$
\mathbb{P}_{z \sim \mathcal{N}(0, I_d)}\!\left[g(z) > W(1 + 2\sqrt{\ln N})\right] \le 1 - \gamma_d(A_t) < 1 - \Phi(2\sqrt{\ln N}) \le \frac{1}{2} e^{-2 \ln N} = \frac{1}{2 N^2}.
$$
Since $g(z) = s_{\mathrm{alg}}(\Sigma^{1/2} z; \Sigma)$ and $\Sigma^{1/2} z \sim \mathcal{N}(0, \Sigma)$, this is the claimed bound. $\square$

**Lemma 2.3 (Convexity-averaging bound and spectral contraction for quantized projections).** *Let $\tilde{X} \in \mathbb{Q}^{m \times d}$ be any fixed rational matrix, let $\delta > 0$ be rational, and define $\Sigma := \tilde{X}^\top \tilde{X} + \delta^2 I_d \in \mathbb{Q}^{d \times d} \succ 0$.*
1. *(Convexity averaging)* *If $y \sim \mathcal{N}(0, I_m)$ and $r^{(0)} := \tilde{X}^\top y \in \mathbb{R}^d$, then for every threshold $T \ge 0$,*
$$
\mathbb{P}_{y \sim \mathcal{N}(0, I_m)}\bigl[s_{\mathrm{alg}}(r^{(0)}; \Sigma) > T\bigr] \le 2\,\mathbb{P}_{r \sim \mathcal{N}(0, \Sigma)}\bigl[s_{\mathrm{alg}}(r; \Sigma) > T\bigr].
$$
2. *(Spectral contraction & quantization Lipschitz bound)* *For every pair of vectors $y, \hat{y} \in \mathbb{R}^m$, setting $r^{(0)} := \tilde{X}^\top y$ and $\hat{r} := \tilde{X}^\top \hat{y}$,*
$$
\bigl\|\Sigma^{-1/2}(\hat{r} - r^{(0)})\bigr\|_2 \le \|\hat{y} - y\|_2, \qquad \text{and hence} \qquad \bigl|s_{\mathrm{alg}}(\hat{r}; \Sigma) - s_{\mathrm{alg}}(r^{(0)}; \Sigma)\bigr| \le W \|\hat{y} - y\|_2.
$$

*Proof.*
1. Introduce an auxiliary independent Gaussian vector $w' \sim \mathcal{N}(0, I_d)$ (independent of $y$) and set
$$
r^+ := \tilde{X}^\top y + \delta w', \qquad r^- := \tilde{X}^\top y - \delta w'.
$$
Both $r^+$ and $r^-$ are centered Gaussian vectors in $\mathbb{R}^d$ with identical covariance matrix $\tilde{X}^\top I_m \tilde{X} + \delta^2 I_d = \Sigma$; hence $r^+ \sim \mathcal{N}(0, \Sigma)$ and $r^- \sim \mathcal{N}(0, \Sigma)$. Moreover $r^{(0)} = \frac{1}{2}(r^+ + r^-)$. By convexity of $s_{\mathrm{alg}}(\cdot; \Sigma)$,
$$
s_{\mathrm{alg}}(r^{(0)}; \Sigma) \le \frac{1}{2} s_{\mathrm{alg}}(r^+; \Sigma) + \frac{1}{2} s_{\mathrm{alg}}(r^-; \Sigma).
$$
Therefore, the event $\{s_{\mathrm{alg}}(r^{(0)}; \Sigma) > T\}$ is contained in $\{s_{\mathrm{alg}}(r^+; \Sigma) > T\} \cup \{s_{\mathrm{alg}}(r^-; \Sigma) > T\}$, and the union bound yields
$$
\mathbb{P}\bigl[s_{\mathrm{alg}}(r^{(0)}; \Sigma) > T\bigr] \le \mathbb{P}\bigl[s_{\mathrm{alg}}(r^+; \Sigma) > T\bigr] + \mathbb{P}\bigl[s_{\mathrm{alg}}(r^-; \Sigma) > T\bigr] = 2\,\mathbb{P}_{r \sim \mathcal{N}(0, \Sigma)}\bigl[s_{\mathrm{alg}}(r; \Sigma) > T\bigr].
$$
2. Write the thin singular value decomposition $\tilde{X} = U S V^\top$, where $U \in \mathbb{R}^{m \times r_0}$ and $V \in \mathbb{R}^{d \times r_0}$ have orthonormal columns and $S = \mathrm{diag}(\sigma_1, \dots, \sigma_{r_0})$. Then
$$
\tilde{X} (\tilde{X}^\top \tilde{X} + \delta^2 I_d)^{-1} \tilde{X}^\top = U\,\mathrm{diag}\!\left(\frac{\sigma_1^2}{\sigma_1^2 + \delta^2},\, \dots,\, \frac{\sigma_{r_0}^2}{\sigma_{r_0}^2 + \delta^2}\right) U^\top \preceq U U^\top \preceq I_m.
$$
(Equivalently, by the Woodbury identity, $I_m - \tilde{X}\Sigma^{-1}\tilde{X}^\top = \delta^2(\tilde{X}\tilde{X}^\top + \delta^2 I_m)^{-1} \succ 0$.) Consequently,
$$
\bigl\|\Sigma^{-1/2}(\hat{r} - r^{(0)})\bigr\|_2^2 = (\hat{y} - y)^\top \tilde{X} \Sigma^{-1} \tilde{X}^\top (\hat{y} - y) \le \|\hat{y} - y\|_2^2.
$$
Combining this with Lemma 2.1 for $g(z) = s_{\mathrm{alg}}(\Sigma^{1/2} z; \Sigma)$ gives
$$
\bigl|s_{\mathrm{alg}}(\hat{r}; \Sigma) - s_{\mathrm{alg}}(r^{(0)}; \Sigma)\bigr| = \bigl|g(\Sigma^{-1/2}\hat{r}) - g(\Sigma^{-1/2}r^{(0)})\bigr| \le W \bigl\|\Sigma^{-1/2}(\hat{r} - r^{(0)})\bigr\|_2 \le W \|\hat{y} - y\|_2. \qquad \square
$$

Notice a key virtue of Lemma 2.3: the algorithm $\mathcal{T}$ never needs to sample $w'$, and the quantization error $W\|\hat{y} - y\|_2$ is **completely independent** of $\delta^{-1} = 2^N$!

---

## 3. Proof of Theorem 1: Exact Turing-Model Reduction

### 3.1 Specification and Polynomial Runtime of the Distinguisher $\mathcal{T}$

Assume $(\mathcal{A}, C, p)$ satisfies Conditions (1)–(3) of `PC-91107` for all $d \ge 16$ and rational $\Sigma \succ 0$. For any $N \ge 17$, recall $d = N - 1 \ge 16$, $s = \lfloor d^{1/4} \rfloor$, $k = s + 1$, $m = \lfloor N^{3/8} \rfloor$, and set $\delta := 2^{-N} \in \mathbb{Q}_{>0}$.

Define the deterministic Turing machine $\mathcal{T}$ on quantized input $\widehat{Z} := \lfloor Z \rfloor_N \in (2^{-N}\mathbb{Z})^{m \times N}$ as follows:

1. **Norm guard:** If $\|\widehat{Z}\|_\infty > N$ (checked in $O(m N^2)$ bit operations), output `0` and halt.
2. **Leave-one-column-out oracle loop:** For each $j \in \{1, \dots, N\}$:
   - Let $\tilde{X}_j := \widehat{Z}_{\cdot, -j} \in (2^{-N}\mathbb{Z})^{m \times d}$ be the $m \times d$ matrix formed by removing column $j$, and let $\hat{y}_j := \widehat{Z}_{\cdot, j} \in (2^{-N}\mathbb{Z})^m$ be column $j$.
   - Compute in exact rational arithmetic:
     $$
     \Sigma_j := \tilde{X}_j^\top \tilde{X}_j + 2^{-2N} I_d \in (2^{-2N}\mathbb{Z})^{d \times d}, \qquad \hat{r}_j := \tilde{X}_j^\top \hat{y}_j \in (2^{-2N}\mathbb{Z})^d.
     $$
     Clearly $\Sigma_j \succeq 2^{-2N} I_d \succ 0$ is symmetric, strictly positive definite, and rational.
   - Invoke $\hat{s}_j := \mathcal{A}(\Sigma_j, \hat{r}_j) \in \mathbb{Q}$.
   - Test in exact rational arithmetic whether $\hat{s}_j \ge 0$ and $25 \hat{s}_j^2 \ge m$ (equivalently $\hat{s}_j \ge \frac{1}{5}\sqrt{m}$). If so, output `1` and halt.
3. If no $j \in \{1, \dots, N\}$ triggers Step 2, output `0`.

**Runtime and bit-length verification.** When Step 1 does not halt, every entry of $\widehat{Z}$ has the form $a \cdot 2^{-N}$ with $|a| \le N \cdot 2^N$, so each entry takes $O(N)$ bits. Each entry of $\Sigma_j$ has denominator $2^{2N}$ and numerator bounded in magnitude by $m (N \cdot 2^N)^2 + 1 \le 2 N^3 \cdot 2^{2N}$, requiring $O(N)$ bits; hence $\mathrm{bit}(\Sigma_j) = O(d^2 N) = O(N^3)$ and $\mathrm{bit}(\hat{r}_j) = O(d N) = O(N^2)$. Forming $(\Sigma_j, \hat{r}_j)$ takes $O(d^2 m \cdot N^2) = O(N^{4.375})$ bit operations. Since $\mathcal{A}$ runs in time $\mathrm{poly}(d, \mathrm{bit}(\Sigma_j), \mathrm{bit}(\hat{r}_j)) = \mathrm{poly}(N)$, executing the loop over all $j = 1, \dots, N$ takes deterministic time $\mathrm{poly}(N)$. Crucially, $\mathcal{T}$ does not depend on the unknown constants $(C, p)$.

### 3.2 Null Analysis ($Z \sim Q_{N, m} = \mathcal{N}(0, I_N)^{\otimes m}$)

Let $Z \sim Q_{N, m}$ and $\widehat{Z} = \lfloor Z \rfloor_N$. Notice first that if $|Z_{a, b}| \le N$, then because $N \cdot 2^N$ is an exact integer, $-N \cdot 2^N \le \lfloor 2^N Z_{a, b} \rfloor \le N \cdot 2^N$ and hence $|\widehat{Z}_{a, b}| \le N$. Thus $\{\|Z\|_\infty \le N\} \subseteq \{\|\widehat{Z}\|_\infty \le N\}$, and by the Gaussian tail bound and union bound over all $m N$ entries,
$$
\mathbb{P}_{Q_{N, m}}\bigl[\|\widehat{Z}\|_\infty > N\bigr] \le \mathbb{P}_{Q_{N, m}}\bigl[\|Z\|_\infty > N\bigr] \le m N \cdot e^{-N^2/2} \le N^2 e^{-N^2/2}.
$$

Now fix any column index $j \in \{1, \dots, N\}$, and condition on the remaining columns $Z_{\cdot, -j} \in \mathbb{R}^{m \times d}$. This completely fixes the rational matrix $\tilde{X}_j = \lfloor Z_{\cdot, -j} \rfloor_N$ and hence fixes the rational positive-definite covariance matrix $\Sigma_j = \tilde{X}_j^\top \tilde{X}_j + 2^{-2N} I_d$. Because $Z \sim \mathcal{N}(0, I_N)^{\otimes m}$, the unquantized column $y_j := Z_{\cdot, j} \in \mathbb{R}^m$ is **independent** of $Z_{\cdot, -j}$ and has conditional distribution $y_j \mid Z_{\cdot, -j} \sim \mathcal{N}(0, I_m)$.

Let $r_j^{(0)} := \tilde{X}_j^\top y_j$, and let $s_{\mathrm{alg}}(\cdot; \Sigma_j)$ be the positively homogeneous convex score guaranteed by `PC-91107` for $\Sigma_j$, with $W := C \sqrt{s}\, (\log d)^p$. Combining Lemma 2.3(1) and Lemma 2.2 gives
$$
\mathbb{P}\!\left[s_{\mathrm{alg}}(r_j^{(0)}; \Sigma_j) > W\bigl(1 + 2\sqrt{\ln N}\bigr) \;\Big|\; Z_{\cdot, -j}\right] \le 2\,\mathbb{P}_{r \sim \mathcal{N}(0, \Sigma_j)}\!\left[s_{\mathrm{alg}}(r; \Sigma_j) > W\bigl(1 + 2\sqrt{\ln N}\bigr)\right] \le 2 \cdot \frac{1}{2 N^2} = \frac{1}{N^2}.
$$
Taking expectation over $Z_{\cdot, -j}$ yields the unconditional bound $\mathbb{P}[s_{\mathrm{alg}}(r_j^{(0)}; \Sigma_j) > W(1 + 2\sqrt{\ln N})] \le 1/N^2$.

Next, since $0 \le (y_j)_a - (\hat{y}_j)_a < 2^{-N}$ for every $a \in [m]$, we have $\|\hat{y}_j - y_j\|_2 \le \sqrt{m}\, 2^{-N}$. By Lemma 2.3(2),
$$
s_{\mathrm{alg}}(\hat{r}_j; \Sigma_j) \le s_{\mathrm{alg}}(r_j^{(0)}; \Sigma_j) + W \sqrt{m}\, 2^{-N}.
$$
By Condition (1), $\hat{s}_j = \mathcal{A}(\Sigma_j, \hat{r}_j) \le 2\, s_{\mathrm{alg}}(\hat{r}_j; \Sigma_j)$. Taking a union bound over all $j \in \{1, \dots, N\}$, we obtain
$$
\mathbb{P}_{Z \sim Q_{N, m}}\!\left[\max_{j \in [N]} \hat{s}_j > 2 W\bigl(1 + 2\sqrt{\ln N} + \sqrt{m}\, 2^{-N}\bigr)\right] \le N \cdot \frac{1}{N^2} = \frac{1}{N}.
$$
Recall $s \le d^{1/4} < N^{1/4}$, so $W = C \sqrt{s}\, (\log d)^p \le C N^{1/8} (\log N)^p$, whereas $\frac{1}{5}\sqrt{m} = \frac{1}{5}\sqrt{\lfloor N^{3/8} \rfloor} = \Theta(N^{3/16})$. Because $N^{1/8} (\log N)^{p + 1/2} / N^{3/16} = (\log N)^{p + 1/2} N^{-1/16} \to 0$ as $N \to \infty$, there exists a threshold $N_0(C, p) \ge 17$ such that for all $N \ge N_0(C, p)$,
$$
2 W\bigl(1 + 2\sqrt{\ln N} + \sqrt{m}\, 2^{-N}\bigr) < \frac{1}{5}\sqrt{m}.
$$
Note also that if $\|\widehat{Z}\|_\infty > N$, Step 1 immediately outputs `0` (contributing zero to Type I error). Thus for all $N \ge N_0(C, p)$,
$$
\mathbb{P}_{Z \sim Q_{N, m}}\bigl[\mathcal{T}(\lfloor Z \rfloor_N) = 1\bigr] \le \frac{1}{N}.
$$

### 3.3 Planted Analysis ($Z \sim P_{N, k, \beta, m}$)

Now suppose $Z \sim P_{N, k, \beta, m}$ with $\beta = -1 + \frac{1}{2k}$. Condition on any fixed realization of the spike $w \sim W_{N, k}$ (so $\|w\|_0 = k$, $\|w\|_2 = 1$, and $|w_i| = 1/\sqrt{k}$ for $i \in S := \mathrm{supp}(w)$). Pick any coordinate $j \in S$, and write $X_j := Z_{\cdot, -j} \in \mathbb{R}^{m \times d}$ and $y_j := Z_{\cdot, j} \in \mathbb{R}^m$ for the unquantized columns.

**Step 1: Exact conditional Gaussian regression parameters.** Each row $Z^{(a)} \sim \mathcal{N}(0, I_N + \beta w w^\top)$ is i.i.d. across $a = 1, \dots, m$. Splitting $Z^{(a)}$ into $Z^{(a)}_{-j} \in \mathbb{R}^d$ and $Z^{(a)}_j \in \mathbb{R}$ gives block covariance
$$
\Sigma_{-j, -j} = I_d + \beta w_{-j} w_{-j}^\top, \qquad \Sigma_{-j, j} = \beta w_j w_{-j}, \qquad \Sigma_{jj} = 1 + \beta w_j^2 = 1 + \frac{\beta}{k}.
$$
Since $\|w_{-j}\|_2^2 = 1 - w_j^2 = 1 - \frac{1}{k}$, the Sherman–Morrison formula yields
$$
\Sigma_{-j, -j}^{-1} w_{-j} = \frac{1}{1 + \beta(1 - 1/k)} w_{-j}.
$$
Hence the conditional distribution of $Z^{(a)}_j$ given $Z^{(a)}_{-j}$ is $\mathcal{N}(\langle Z^{(a)}_{-j}, \theta \rangle,\, \sigma^2)$, where
$$
\theta := \Sigma_{-j, -j}^{-1} \Sigma_{-j, j} = \frac{\beta w_j}{1 + \beta(1 - 1/k)} w_{-j} \in \mathbb{R}^d, \qquad \sigma^2 := \Sigma_{jj} - \Sigma_{j, -j} \theta = \frac{1 + \beta}{1 + \beta(1 - 1/k)}.
$$
Notice that $\mathrm{supp}(\theta) = \mathrm{supp}(w_{-j}) = S \setminus \{j\}$ has cardinality **exactly $k - 1 = s$**, so $\|\theta\|_0 = s$.

Substituting $\beta = -1 + \frac{1}{2k}$ (so $1 + \beta = \frac{1}{2k}$ and $1 + \beta(1 - \frac{1}{k}) = \frac{3k - 1}{2k^2}$) yields exact closed forms:
$$
\sigma^2 = \frac{k}{3k - 1}, \qquad \tau^2 := \mathrm{Var}\bigl(\langle Z^{(a)}_{-j}, \theta \rangle\bigr) = \Sigma_{jj} - \sigma^2 = 1 - \frac{1}{k} + \frac{1}{2k^2} - \frac{k}{3k - 1},
$$
$$
\|\theta\|_2 = \frac{|\beta|\, |w_j|\, \|w_{-j}\|_2}{1 + \beta(1 - 1/k)} = \frac{\bigl(1 - \frac{1}{2k}\bigr) \frac{1}{\sqrt{k}} \sqrt{1 - \frac{1}{k}}}{\frac{3k - 1}{2k^2}} = \frac{2k - 1}{3k - 1}\sqrt{k - 1}.
$$

We verify elementary uniform bounds for all $k \ge 3$ (i.e., all $d \ge 16$):
1. $\frac{1}{3} < \sigma^2 = \frac{k}{3k - 1} \le \frac{3}{8}$. (Indeed $\sigma^2$ decreases strictly with $k \ge 3$, equaling $3/8$ at $k = 3$ and approaching $1/3$ as $k \to \infty$.)
2. $\tau^2 \ge \frac{25}{72} > \frac{1}{3}$. (Indeed, $\tau^2 - \frac{1}{3} = \frac{2}{3} - \frac{1}{k} + \frac{1}{2k^2} - \frac{k}{3k - 1} = \frac{1}{3} - \frac{1}{k} + \frac{1}{2k^2} - \frac{1}{3(3k - 1)} = \frac{6k^3 - 22k^2 + 15k - 3}{6k^2(3k - 1)}$. For $k = 3$, the numerator is $162 - 198 + 45 - 3 = 6 > 0$, giving $\tau^2 = \frac{25}{72}$; for $k \ge 4$, $6k^3 - 22k^2 + 15k - 3 = k^2(6k - 22) + (15k - 3) \ge 16 \cdot 2 + 57 > 0$.)
3. $\|\theta\|_2 < \sqrt{k}$. (Indeed $\frac{2k-1}{3k-1} < 1$ and $\sqrt{k-1} < \sqrt{k}$.)

**Step 2: Concentration of the unquantized signal.** Write $u_j := X_j \theta \in \mathbb{R}^m$ and $\tilde{e}_j := y_j - X_j \theta \in \mathbb{R}^m$. By Gaussian conditioning across the $m$ i.i.d. rows, $u_j \sim \mathcal{N}(0, \tau^2 I_m)$ and $\tilde{e}_j \sim \mathcal{N}(0, \sigma^2 I_m)$ are **mutually independent**. Therefore, on the probability-1 event $u_j \neq 0$,
$$
\frac{u_j^\top y_j}{\|u_j\|_2} = \frac{u_j^\top (u_j + \tilde{e}_j)}{\|u_j\|_2} = \|u_j\|_2 + \xi_j, \qquad \text{where } \xi_j := \frac{u_j^\top \tilde{e}_j}{\|u_j\|_2} \sim \mathcal{N}(0, \sigma^2)
$$
is independent of $u_j$ (by rotational invariance of $\tilde{e}_j$).

Consider the five high-probability events:
- $\mathcal{E}_1 := \{\|Z\|_\infty \le N\}$. Since every entry $Z_{a, b}$ is centered Gaussian with variance $1 + \beta w_b^2 \le 1$, $\mathbb{P}[\mathcal{E}_1^c] \le m N e^{-N^2/2}$.
- $\mathcal{E}_2 := \{\|u_j\|_2 \ge \frac{1}{\sqrt{6}}\sqrt{m}\}$. Since $\|u_j\|_2^2 / \tau^2 \sim \chi^2_m$ and $\tau^2 > 1/3$, the Laurent–Massart lower tail bound $\mathbb{P}[\chi^2_m \le m - 2\sqrt{mt}] \le e^{-t}$ at $t = m/16$ gives $\mathbb{P}[\|u_j\|_2^2 \le \frac{1}{2}\tau^2 m] \le e^{-m/16}$; since $\frac{\tau}{\sqrt{2}} > \frac{1}{\sqrt{6}}$, we get $\mathbb{P}[\mathcal{E}_2^c] \le e^{-m/16}$.
- $\mathcal{E}_3 := \{\|u_j\|_2 \le 2\sqrt{m}\}$. Since $\tau^2 < 1$, Laurent–Massart upper tail $\mathbb{P}[\chi^2_m \ge m + 2\sqrt{mt} + 2t] \le e^{-t}$ at $t = m/2$ gives $m + \sqrt{2} m + m = (2 + \sqrt{2}) m < 4m$, so $\mathbb{P}[\mathcal{E}_3^c] \le e^{-m/2}$.
- $\mathcal{E}_4 := \{\|y_j\|_2 \le 2\sqrt{m}\}$. Since $\mathrm{Var}(y_{j, a}) = 1 + \beta/k < 1$, the exact same $\chi^2_m$ upper tail gives $\mathbb{P}[\mathcal{E}_4^c] \le e^{-m/2}$.
- $\mathcal{E}_5 := \{|\xi_j| \le 0.10 \sqrt{m}\}$. Since $\xi_j \sim \mathcal{N}(0, \sigma^2)$ with $\sigma^2 \le 3/8$, $\mathbb{P}[\mathcal{E}_5^c] \le 2 \exp\!\left(-\frac{0.01 m}{2 \cdot (3/8)}\right) = 2 e^{-m/75}$.

Let $\mathcal{E} := \mathcal{E}_1 \cap \mathcal{E}_2 \cap \mathcal{E}_3 \cap \mathcal{E}_4 \cap \mathcal{E}_5$. Since $m \le N^{3/8}$ and $N \ge 17$, we have $m N e^{-N^2/2} \le e^{-m/75}$ (at $N=17, m=2$: $34 e^{-144.5} \ll e^{-2/75}$), and therefore
$$
\mathbb{P}\bigl[\mathcal{E}^c\bigr] \le m N e^{-N^2/2} + e^{-m/16} + 2 e^{-m/2} + 2 e^{-m/75} \le 6 e^{-m/75}.
$$
On the event $\mathcal{E}$, we have $\|\widehat{Z}\|_\infty \le N$ (so Step 1 of $\mathcal{T}$ does not abort) and
$$
\frac{u_j^\top y_j}{\|u_j\|_2} = \|u_j\|_2 + \xi_j \ge \left(\frac{1}{\sqrt{6}} - 0.10\right)\sqrt{m} > 0.308 \sqrt{m}.
$$

**Step 3: Exact quantization and regularization perturbation bound.** On the event $\mathcal{E}$, set $\tilde{u}_j := \tilde{X}_j \theta \in \mathbb{R}^m$. Since every entry of $\tilde{X}_j - X_j$ and $\hat{y}_j - y_j$ lies in $(-2^{-N}, 0]$, we have:
$$
\|\tilde{u}_j - u_j\|_2 \le \|\tilde{X}_j - X_j\|_F \|\theta\|_2 \le \sqrt{m d}\, 2^{-N} \sqrt{k} \le N^{3/2} 2^{-N}, \qquad \|\hat{y}_j - y_j\|_2 \le \sqrt{m}\, 2^{-N} \le N^{1/2} 2^{-N},
$$
where we used $m d k \le N^{3/8} \cdot N \cdot N^{1/2} < N^3$ (in fact for $N \ge 17$, $m d k \le N^{3/8} (N-1) (N^{1/4} + 1) < N^{3}$). Hence on $\mathcal{E}$ (using $\|u_j\|_2 \le 2\sqrt{m}$, $\|y_j\|_2 \le 2\sqrt{m}$, and $N^{3/2} 2^{-N} < 1$ for $N \ge 17$):
$$
\bigl|\tilde{u}_j^\top \hat{y}_j - u_j^\top y_j\bigr| \le \|\tilde{u}_j - u_j\|_2 \|y_j\|_2 + \bigl(\|u_j\|_2 + \|\tilde{u}_j - u_j\|_2\bigr)\|\hat{y}_j - y_j\|_2 \le 2\sqrt{m} N^{3/2} 2^{-N} + (2\sqrt{m} + 1) N^{1/2} 2^{-N} \le 5 N^2 2^{-N},
$$
where we used $\sqrt{m} \le N^{1/2}$ so $2\sqrt{m} N^{3/2} + (2\sqrt{m}+1) N^{1/2} \le 2 N^2 + 3 N \le 5 N^2$. For the denominator, using $\sqrt{a^2 + b^2} \le a + b$ for $a, b \ge 0$ and $\delta = 2^{-N}$:
$$
\sqrt{\theta^\top \Sigma_j \theta} = \sqrt{\|\tilde{u}_j\|_2^2 + 2^{-2N}\|\theta\|_2^2} \le \|u_j\|_2 + \|\tilde{u}_j - u_j\|_2 + \sqrt{k}\, 2^{-N} \le \|u_j\|_2 + 2 N^{3/2} 2^{-N}.
$$
Because $\|u_j\|_2 \ge \frac{1}{\sqrt{6}}\sqrt{m} \ge \frac{1}{\sqrt{3}} > 0.577$ for all $N \ge 17$ ($m \ge 2$), while $5 N^2 2^{-N} \le 5 \cdot 17^2 \cdot 2^{-17} < 0.0111$ and $2 N^{3/2} 2^{-N} \le 2 \cdot 17^{3/2} \cdot 2^{-17} < 0.0011$ (both strictly decreasing for $N \ge 17$), dividing numerator and denominator by $\|u_j\|_2$ yields
$$
\frac{|\theta^\top \hat{r}_j|}{\sqrt{\theta^\top \Sigma_j \theta}} = \frac{|\tilde{u}_j^\top \hat{y}_j|}{\sqrt{\theta^\top \Sigma_j \theta}} \ge \frac{\frac{u_j^\top y_j}{\|u_j\|_2} - \frac{5 N^2 2^{-N}}{\|u_j\|_2}}{1 + \frac{2 N^{3/2} 2^{-N}}{\|u_j\|_2}} \ge \frac{0.308 \sqrt{m} - 0.020}{1.002} > 0.25 \sqrt{m} > \frac{1}{5}\sqrt{m}
$$
for **every** $N \ge 17$ (at $m = 2$, $\frac{0.308\sqrt{2} - 0.020}{1.002} > 0.414 > 0.354 = 0.25\sqrt{2}$).

Since $\|\theta\|_0 = s$, Conditions (1) and (2) of `PC-91107` guarantee that on the event $\mathcal{E}$,
$$
\hat{s}_j = \mathcal{A}(\Sigma_j, \hat{r}_j) \ge s_{\mathrm{alg}}(\hat{r}_j; \Sigma_j) \ge s^{\mathrm{sparse}\text{-}s}_{\Sigma_j}(\hat{r}_j) \ge \frac{|\theta^\top \hat{r}_j|}{\sqrt{\theta^\top \Sigma_j \theta}} > \frac{1}{5}\sqrt{m},
$$
so $25 \hat{s}_j^2 > m$ and Step 2 of $\mathcal{T}$ outputs `1`. Averaging over $w \sim W_{N, k}$,
$$
\mathbb{P}_{Z \sim P_{N, k, \beta, m}}\bigl[\mathcal{T}(\lfloor Z \rfloor_N) = 0\bigr] \le 6 e^{-m/75}.
$$
This completes the proof of Theorem 1. $\square$

---

## 4. Self-Contained Proof of Theorem 2: Non-Asymptotic Low-Degree Bound

We prove Theorem 2 from first principles with no external technical lemmas.

**Lemma 4.1 (Exact Hermite expansion of the low-degree likelihood ratio).** *For any integers $N \ge k \ge 1$, $m \ge 1$, $D \ge 0$, and any $\beta \in (-1, 1)$,*
$$
\bigl\|L^{\le D}_{N, k, \beta, m}\bigr\|_{L^2(Q_{N, m})}^2 = \sum_{q = 0}^{\lfloor D/2 \rfloor} \left(\frac{\beta^2}{4}\right)^q \left(\sum_{\substack{q_1 + \dots + q_m = q \\ q_i \ge 0}} \prod_{a=1}^m \binom{2q_a}{q_a}\right) \mathbb{E}_{w^{(1)}, w^{(2)} \sim W_{N, k}}\!\left[\bigl\langle w^{(1)}, w^{(2)} \bigr\rangle^{2q}\right],
$$
*where $w^{(1)}, w^{(2)}$ are independent draws from $W_{N, k}$.*

*Proof.* Let $h_r(x) := \frac{1}{\sqrt{r!}} \mathrm{He}_r(x)$ ($r \ge 0$) be the orthonormal probabilists' Hermite polynomials under $\mathcal{N}(0, 1)$, satisfying the generating function $\sum_{r=0}^\infty \frac{t^r}{r!} \mathrm{He}_r(x) = \exp(tx - t^2/2)$ and Mehler's correlation identity $\mathbb{E}_{z \sim \mathcal{N}(0, I_N)}[h_r(\langle u, z \rangle) h_{r'}(\langle v, z \rangle)] = \delta_{r, r'} \langle u, v \rangle^r$ for all unit vectors $u, v \in \mathbb{S}^{N-1}$.

For a fixed unit vector $w \in \mathbb{S}^{N-1}$ and a single row $z \sim \mathcal{N}(0, I_N)$, the likelihood ratio $\ell_w(z) := \frac{d\mathcal{N}(0, I_N + \beta w w^\top)}{d\mathcal{N}(0, I_N)}(z)$ depends only on the scalar projection $\langle w, z \rangle$ (by orthogonal invariance perpendicular to $w$). For any $r \ge 0$, its $r$-th Hermite coefficient along $w$ is
$$
c_r := \mathbb{E}_{z \sim \mathcal{N}(0, I_N)}\bigl[\ell_w(z)\, h_r(\langle w, z \rangle)\bigr] = \mathbb{E}_{x \sim \mathcal{N}(0, 1 + \beta)}\bigl[h_r(x)\bigr].
$$
Taking expectation over $x \sim \mathcal{N}(0, 1 + \beta)$ in the Hermite generating function yields
$$
\sum_{r=0}^\infty \frac{t^r}{r!} \mathbb{E}[\mathrm{He}_r(x)] = \mathbb{E}\!\left[e^{tx - t^2/2}\right] = e^{\frac{1+\beta}{2} t^2 - \frac{1}{2} t^2} = e^{\frac{\beta}{2} t^2} = \sum_{q=0}^\infty \frac{(\beta/2)^q}{q!} t^{2q}.
$$
Matching coefficients gives $c_r = 0$ for odd $r$, and for even $r = 2q$,
$$
c_{2q} = \frac{\sqrt{(2q)!}}{q!} \left(\frac{\beta}{2}\right)^q = \sqrt{\binom{2q}{q}} \left(\frac{\beta}{2}\right)^q.
$$
Because $\ell_w(z)$ depends only on $\langle w, z \rangle$, its orthogonal projection onto $\mathbb{R}[z]$ is $\sum_{q=0}^\infty c_{2q} h_{2q}(\langle w, z \rangle)$ (converging in $L^2(\mathcal{N}(0, I_N))$ whenever $|\beta| < 1$, since $\sum_{q=0}^\infty \binom{2q}{q} (\beta^2/4)^q = (1 - \beta^2)^{-1/2} < \infty$). Taking the $m$-fold product over independent rows $Z^{(1)}, \dots, Z^{(m)}$ and truncating to total degree $\le D$ gives
$$
L_w^{\le D}(Z) = \sum_{q=0}^{\lfloor D/2 \rfloor} \sum_{\substack{q_1 + \dots + q_m = q \\ q_a \ge 0}} \prod_{a=1}^m c_{2q_a}\, h_{2q_a}\bigl(\langle w, Z^{(a)} \rangle\bigr).
$$
By linearity of orthogonal projection, $L^{\le D}_{N, k, \beta, m} = \mathbb{E}_{w \sim W_{N, k}}[L_w^{\le D}]$. Expanding $\|L^{\le D}_{N, k, \beta, m}\|_{L^2(Q_{N, m})}^2 = \mathbb{E}_{w^{(1)}, w^{(2)}}[\langle L_{w^{(1)}}^{\le D}, L_{w^{(2)}}^{\le D} \rangle_{L^2(Q_{N, m})}]$ and applying Mehler's identity independently across the $m$ rows yields
$$
\bigl\langle L_{w^{(1)}}^{\le D}, L_{w^{(2)}}^{\le D} \bigr\rangle_{L^2(Q_{N, m})} = \sum_{q=0}^{\lfloor D/2 \rfloor} \sum_{\substack{q_1 + \dots + q_m = q \\ q_a \ge 0}} \prod_{a=1}^m c_{2q_a}^2\, \bigl\langle w^{(1)}, w^{(2)} \bigr\rangle^{2q_a} = \sum_{q=0}^{\lfloor D/2 \rfloor} \left(\frac{\beta^2}{4}\right)^q \left(\sum_{q_1 + \dots + q_m = q} \prod_{a=1}^m \binom{2q_a}{q_a}\right) \bigl\langle w^{(1)}, w^{(2)} \bigr\rangle^{2q}.
$$
Taking expectation over independent $w^{(1)}, w^{(2)} \sim W_{N, k}$ yields the lemma. $\square$

**Lemma 4.2 (Exact central-binomial convolution identity and bound).** *For every $m \ge 1$ and $q \ge 0$,*
$$
\sum_{\substack{q_1 + \dots + q_m = q \\ q_a \ge 0}} \prod_{a=1}^m \binom{2q_a}{q_a} = \frac{1}{q!} \prod_{a=0}^{q-1} (2m + 4a).
$$
*In particular, whenever $1 \le q \le m/2$, this quantity is at most $\frac{(4m)^q}{q!}$.*

*Proof.* Using the binomial series $\sum_{r=0}^\infty \binom{2r}{r} x^r = (1 - 4x)^{-1/2}$ (valid for $|x| < 1/4$), raising to the $m$-th power gives
$$
\sum_{q=0}^\infty \left(\sum_{q_1 + \dots + q_m = q} \prod_{a=1}^m \binom{2q_a}{q_a}\right) x^q = (1 - 4x)^{-m/2} = \sum_{q=0}^\infty \binom{-m/2}{q} (-4x)^q = \sum_{q=0}^\infty \frac{1}{q!} \left(\prod_{a=0}^{q-1} (2m + 4a)\right) x^q.
$$
Matching coefficients of $x^q$ gives the exact identity. If $1 \le q \le m/2$, then every factor satisfies $2m + 4a \le 2m + 4(q - 1) < 2m + 2m = 4m$, yielding the upper bound $(4m)^q / q!$. $\square$

**Lemma 4.3 (Rademacher even-moment domination).** *Let $\sigma_1, \dots, \sigma_\ell \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(\{-1, +1\})$ ($\ell \ge 0$). Then for every integer $q \ge 0$,*
$$
\mathbb{E}\!\left[\left(\sum_{i=1}^\ell \sigma_i\right)^{2q}\right] \le (2q - 1)!!\, \ell^q,
$$
*where $(2q - 1)!! := \prod_{j=1}^q (2j - 1)$ (with $(-1)!! := 1$).*

*Proof.* For every $r \ge 0$, $(2r)! = \prod_{j=1}^r (2j)(2j - 1) \ge \prod_{j=1}^r (2j) = 2^r r!$, so $0 \le \frac{1}{(2r)!} \le \frac{1}{2^r r!}$. Comparing the two power series with nonnegative coefficients $\cosh(t) = \sum_{r=0}^\infty \frac{t^{2r}}{(2r)!}$ and $e^{t^2/2} = \sum_{r=0}^\infty \frac{t^{2r}}{2^r r!}$, raising both to the $\ell$-th power preserves coefficientwise domination. Thus, matching the coefficient of $t^{2q}$ in $\mathbb{E}[\cosh(t \sum_{i=1}^\ell \sigma_i)] = (\cosh t)^\ell$ and $\mathbb{E}[e^{t \sqrt{\ell} g}] = e^{\ell t^2/2}$ (for $g \sim \mathcal{N}(0, 1)$) gives
$$
\frac{1}{(2q)!}\,\mathbb{E}\!\left[\left(\sum_{i=1}^\ell \sigma_i\right)^{2q}\right] \le \frac{1}{(2q)!}\,\mathbb{E}\bigl[(\sqrt{\ell} g)^{2q}\bigr] = \frac{(2q - 1)!!\, \ell^q}{(2q)!}. \qquad \square
$$

**Lemma 4.4 (Hypergeometric overlap moment bound).** *Let $S_1, S_2$ be independent uniformly random $k$-element subsets of $[N]$ with $k^2 \le N$, and let $\ell := |S_1 \cap S_2|$. Then for every integer $q \ge 1$,*
$$
\mathbb{E}[\ell^q] \le \frac{k^2}{N}\, q^q.
$$

*Proof.* Recall the identity $x^q = \sum_{r=1}^q S(q, r) x^{\underline{r}}$ for all $x \in \mathbb{Z}_{\ge 0}$, where $x^{\underline{r}} := x(x-1)\cdots(x-r+1)$ is the falling factorial and $S(q, r) \ge 0$ is the Stirling number of the second kind (counting set partitions of $[q]$ into $r$ nonempty blocks). For every $1 \le r \le k$,
$$
\mathbb{E}[\ell^{\underline{r}}] = \sum_{\substack{(i_1,\dots,i_r) \in [N]^r \\ \text{distinct}}} \mathbb{P}[i_1,\dots,i_r \in S_1]\,\mathbb{P}[i_1,\dots,i_r \in S_2] = N^{\underline{r}} \left(\frac{k^{\underline{r}}}{N^{\underline{r}}}\right)^2 = \frac{(k^{\underline{r}})^2}{N^{\underline{r}}} = \prod_{j=0}^{r-1} \frac{(k - j)^2}{N - j}.
$$
For $0 \le j \le k - 1$ and $k \le N$, we have $\frac{k - j}{N - j} \le \frac{k}{N}$ and $k - j \le k$, so $\frac{(k-j)^2}{N-j} \le \frac{k^2}{N}$. Therefore $\mathbb{E}[\ell^{\underline{r}}] \le (k^2/N)^r$ for all $1 \le r \le k$, and trivially $\mathbb{E}[\ell^{\underline{r}}] = 0 \le (k^2/N)^r$ for $r > k$. Since $\mu := k^2 / N \le 1$,
$$
\mathbb{E}[\ell^q] = \sum_{r=1}^q S(q, r)\,\mathbb{E}[\ell^{\underline{r}}] \le \sum_{r=1}^q S(q, r)\, \mu^r \le \mu \sum_{r=1}^q S(q, r) = \mu\, B_q \le \mu\, q^q,
$$
where $B_q := \sum_{r=1}^q S(q, r)$ is the $q$-th Bell number (bounded by $q^q$, since assigning each element of $[q]$ the minimum element of its block injects set partitions of $[q]$ into functions $[q] \to [q]$). $\square$

*Proof of Theorem 2.* First check $k^2 < N$ for every $N \ge 17$: since $s = \lfloor (N-1)^{1/4} \rfloor \le (N-1)^{1/4}$, we have $k^2 = (s + 1)^2 \le (N-1)^{1/2} + 2(N-1)^{1/4} + 1$. Setting $t := (N-1)^{1/4} \ge 2$, we have $N - k^2 \ge t^4 - t^2 - 2t = t(t^3 - t - 2) \ge 2(8 - 2 - 2) = 8 > 0$, so $k^2 < N$ for every $N \ge 17$. Moreover, as $N \to \infty$, $k = \Theta(N^{1/4})$ and $m = \Theta(N^{3/8})$, so $k^2 / (2m) = \Theta(N^{1/8}) \ll m$; thus $D(N) = \min(\lfloor k^2 / (2m) \rfloor, m)$ equals $\lfloor k^2 / (2m) \rfloor = \Theta(N^{1/8})$ for all $N \ge 19$ (at $N = 17, 18$, $D(N) = 2 \le m$).

Now let $w^{(1)}, w^{(2)} \stackrel{\text{i.i.d.}}{\sim} W_{N, k}$ with supports $S_1, S_2$ and overlap $\ell = |S_1 \cap S_2|$. Conditioned on $(S_1, S_2)$, the inner product $k \langle w^{(1)}, w^{(2)} \rangle$ has the distribution of $\sum_{i=1}^\ell \sigma_i$ for i.i.d. Rademacher signs $\sigma_i$. Combining Lemmas 4.3 and 4.4 gives, for every $q \ge 1$,
$$
\mathbb{E}\!\left[\bigl\langle w^{(1)}, w^{(2)} \bigr\rangle^{2q}\right] \le k^{-2q} (2q - 1)!!\, \mathbb{E}[\ell^q] \le k^{-2q} (2q - 1)!!\, \frac{k^2}{N}\, q^q.
$$
For every $1 \le q \le \lfloor D(N)/2 \rfloor$, we have $q \le D(N)/2 \le m/2$, so Lemma 4.2 applies. Substituting into Lemma 4.1 and using $|\beta| < 1$ and the elementary inequality $\frac{(2q - 1)!!}{q!} = \prod_{j=1}^q \frac{2j - 1}{j} < 2^q$ gives
$$
\begin{aligned}
\bigl\|L^{\le D(N)}_{N, k, \beta, m}\bigr\|_{L^2(Q_{N, m})}^2
&\le 1 + \sum_{q = 1}^{\lfloor D(N)/2 \rfloor} \left(\frac{1}{4}\right)^q \frac{(4m)^q}{q!} \cdot k^{-2q} (2q - 1)!!\, \frac{k^2}{N}\, q^q \\
&= 1 + \frac{k^2}{N} \sum_{q = 1}^{\lfloor D(N)/2 \rfloor} \frac{(2q - 1)!!}{q!} \left(\frac{m q}{k^2}\right)^q \\
&\le 1 + \frac{k^2}{N} \sum_{q = 1}^{\lfloor D(N)/2 \rfloor} \left(\frac{2 m q}{k^2}\right)^q \\
&\le 1 + \frac{k^2}{N} \sum_{q = 1}^{\lfloor D(N)/2 \rfloor} \left(\frac{m D(N)}{k^2}\right)^q.
\end{aligned}
$$
Because $D(N) \le \lfloor k^2 / (2m) \rfloor \le \frac{k^2}{2m}$, we have $\frac{m D(N)}{k^2} \le \frac{1}{2}$, and hence
$$
\bigl\|L^{\le D(N)}_{N, k, \beta, m}\bigr\|_{L^2(Q_{N, m})}^2 \le 1 + \frac{k^2}{N} \sum_{q = 1}^\infty 2^{-q} = 1 + \frac{k^2}{N}. \qquad \square
$$

---

## 5. Extensions and Structural Remarks

### 5.1 Proof of Corollary 4(a): Every Sparsity Exponent $\theta \in (0, 1/2)$

Fix any $\theta \in (0, 1/2)$ and set $s(d) := \lfloor d^\theta \rfloor$, $k(N) := s(N-1) + 1 = \Theta(N^\theta)$, $m(N) := \lfloor N^{3\theta/2} \rfloor$, $\beta(N) := -1 + \frac{1}{2k(N)}$, and $D(N) := \min(\lfloor k(N)^2 / (2 m(N)) \rfloor, m(N))$. Then:
- Since $2\theta < 1$, we have $k(N)^2 / N = \Theta(N^{2\theta - 1}) \to 0$, so $k(N)^2 \le N$ for all sufficiently large $N$.
- Since $3\theta/2 < 2\theta$, we have $D(N) = \Theta(N^{\theta/2}) = \omega((\log N)^c)$ for every $c > 0$, while Theorem 2 verbatim yields $\|L^{\le D(N)}_{N, k, \beta, m}\|_{L^2(Q_{N, m})}^2 \le 1 + k(N)^2 / N = 1 + o(1)$.
- In Theorem 1, the null bound scales as $O(\sqrt{s(d)} (\log N)^{p + 1/2}) = O(N^{\theta/2} (\log N)^{p + 1/2})$, while the planted lower bound scales as $\Omega(\sqrt{m(N)}) = \Omega(N^{3\theta/4})$, separating by a polynomial factor $N^{\theta/4} / (\log N)^{p + 1/2} \to \infty$.

Hence under Assumption A, the answer to the generalized `PC-91107` question is **No** for every fixed $\theta \in (0, 1/2)$.

### 5.2 Proof of Corollary 4(b): Deterministic Lower-RIP Certification

Suppose $(\mathcal{A}, C, p)$ answers **Yes** to `PC-91107`, and consider any rational matrix $A \in \mathbb{Q}^{m \times N}$ ($m = \lfloor N^{3/8} \rfloor$, $N = d + 1$, $s = \lfloor d^{1/4} \rfloor$) whose columns satisfy $\|A_{\cdot, j}\|_2 \ge \sqrt{m/2}$ for every $j \in [N]$. Suppose $A$ violates $(s + 1, 1 - \frac{1}{64(s+1)})$-lower-RIP, i.e., there exists a unit vector $u \in \mathbb{R}^N$ with $\|u\|_0 \le s + 1$ and $\|A u\|_2^2 \le \frac{m}{64(s+1)}$ (in particular, any matrix with $\mathrm{spark}(A) \le s + 1$, where $A u = 0$). Let $j := \arg\max_{i \in [N]} |u_i|$; since $\|u\|_0 \le s + 1$ and $\|u\|_2 = 1$, we have $|u_j| \ge 1/\sqrt{s+1}$. Set $y_j := A_{\cdot, j}$, $X_j := A_{\cdot, -j}$, and define the $s$-sparse vector $v^* := -u_{-j} / u_j \in \mathbb{R}^d$. Then $\|v^*\|_2 \le \sqrt{s}$ and
$$
\|y_j - X_j v^*\|_2 = \frac{\|A u\|_2}{|u_j|} \le \sqrt{(s+1) \cdot \frac{m}{64(s+1)}} = \frac{1}{8}\sqrt{m}.
$$
Let $P$ denote the orthogonal projection onto the one-dimensional subspace $\mathrm{span}(X_j v^*) \subset \mathbb{R}^m$ (note $X_j v^* \neq 0$ since $\|X_j v^*\|_2 \ge \|y_j\|_2 - \|y_j - X_j v^*\|_2 \ge (\frac{1}{\sqrt{2}} - \frac{1}{8})\sqrt{m} > 0$). Because $P y_j$ minimizes Euclidean distance from $y_j$ to $\mathrm{span}(X_j v^*)$, we have $\|y_j - P y_j\|_2 \le \|y_j - X_j v^*\|_2 \le \frac{1}{8}\sqrt{m}$, and the triangle inequality gives
$$
\frac{|(X_j v^*)^\top y_j|}{\|X_j v^*\|_2} = \|P y_j\|_2 \ge \|y_j\|_2 - \|y_j - P y_j\|_2 \ge \left(\frac{1}{\sqrt{2}} - \frac{1}{8}\right)\sqrt{m} > 0.5821\sqrt{m}.
$$
Choosing $\delta := 2^{-N - \mathrm{bit}(A)}$ so that $\delta \|v^*\|_2 \le 0.01\sqrt{m}$ makes $s^{\mathrm{sparse}\text{-}s}_{\Sigma_j}(X_j^\top y_j) > 0.57 \sqrt{m} > \frac{1}{5}\sqrt{m}$ **deterministically**. Thus testing whether $\|A_{\cdot, j}\|_2^2 \ge m/2$ for all $j$ and $\max_j \mathcal{A}(X_j^\top X_j + \delta^2 I_d, X_j^\top y_j) < \frac{1}{5}\sqrt{m}$ yields a deterministic polynomial-time average-case certifier that makes **zero false positives** on matrices violating $(s+1, 1 - \frac{1}{64(s+1)})$-lower-RIP (including all matrices of $\mathrm{spark} \le s+1$) while certifying quantized i.i.d. $\mathcal{N}(0, 1)$ matrices with probability $1 - O(1/N)$ at $m = \Theta(s^{3/2}) \ll s^2$.

### 5.3 Structural Connection to Improper Sparse Regression and Complexity Barriers

Our proof reveals why `PC-91107` sits precisely at the boundary of modern computational-statistical complexity:
1. **Why proper-SLR NP-hardness (`ZWJ14`, `GVV24`) does not directly apply:** Zhang, Wainwright, and Jordan (2014) and Gupte, Vafa, and Vaikuntanathan (2024) establish hardness (under $\mathrm{NP} \not\subseteq \mathrm{P/poly}$ or worst-case lattice problems) for *proper* sparse linear regression, where the estimator must output an $s$-sparse vector $\hat{\theta} \in B_0(s)$. By contrast, a convex relaxation $s_{\mathrm{alg}}(\cdot; \Sigma)$ dominating $s^{\mathrm{sparse}\text{-}s}_{\Sigma}$ with Gaussian width $W = O(\sqrt{s}\,\mathrm{polylog}(d_Y))$ induces a dual norm $\phi(v) := \sup_{r \neq 0} \frac{|v^\top r|}{\tilde{s}(r)}$ that yields an *improper* convex predictor (and, even more directly, our one-pass leave-one-column-out distinguisher $\mathcal{T}$). As highlighted by Applebaum, Barak, and Xiao (2008), Buhai, Ding, and Tiegel (2024), and Kelner, Koehler, Meka, and Rohatgi (2024), basing average-case improper learning lower bounds directly on worst-case $\mathrm{P} \neq \mathrm{NP}$ faces deep structural barriers.
2. **Why positive-spike Sparse PCA / Planted Clique does not directly substitute:** In positive-spike Sparse PCA $\mathcal{N}(0, I_N + \beta w w^\top)$ ($\beta > 0$) or Planted Clique reductions with $\beta = o(1)$, the leave-one-column-out conditional regression variance satisfies $\tau^2 = \frac{\beta^2 (1 - 1/k)}{k(1 + \beta(1 - 1/k))} \le \min(\beta^2/k, \beta/k)$, so the $s$-sparse signal $\tau\sqrt{m}$ only exceeds $\sqrt{s}$ when $m \gg k^2 / \beta^2$ — above the $m = \Theta(k^2)$ diagonal-thresholding barrier (KKMR24, Remark 2.6; BDT24, Footnote 3). In sharp contrast, near-critical *negative-spike* Sparse PCA ($\beta = -1 + \frac{1}{2k}$) achieves $\tau^2 = \Theta(1)$ while keeping marginal column variances within $O(1/k)$ of $1$, creating a full polynomial gap between $\Theta(\sqrt{m}) = \Theta(N^{3/16})$ and $O(\sqrt{s}\,\mathrm{polylog}(N)) = \tilde{O}(N^{1/8})$ deep inside the $m \ll k^2$ computationally hard regime.

---

## References

1. K. Fisher, M. Herbst, J. Kermode, and Y. Marzouk, *Multivariate conformal uncertainty propagation in multitask atomistic simulation: Successes and pitfalls*, arXiv:2609.31384v1 (2026) — cited via Physics Commons proposal `PC-91107` (`#9334`).
2. J. A. Kelner, F. Koehler, R. Meka, and D. Rohatgi, *Lasso with Latents: Efficient Estimation, Covariate Rescaling, and Computational-Statistical Gaps*, COLT 2024, arXiv:2402.15409 (2024).
3. R.-D. Buhai, J. Ding, and S. Tiegel, *Computational-Statistical Gaps for Improper Learning in Sparse Linear Regression*, COLT 2024, arXiv:2402.14103 (2024).
4. Y. Ding, D. Kunisky, A. S. Wein, and A. S. Bandeira, *The Average-Case Time Complexity of Certifying the Restricted Isometry Property*, IEEE Trans. Inf. Theory **67**(11), 7355–7361 (2021), arXiv:2005.11270.
5. Y. Zhang, M. J. Wainwright, and M. I. Jordan, *Lower Bounds on the Performance of Polynomial-Time Algorithms for Sparse Linear Regression*, COLT 2014, arXiv:1402.1918 (2014).
6. A. Gupte, N. Vafa, and V. Vaikuntanathan, *Sparse Linear Regression and Lattice Problems*, arXiv:2402.14645 (2024/2025).
7. T. Wang, Q. Berthet, and Y. Plan, *Average-Case Hardness of RIP Certification*, NeurIPS 2016, arXiv:1605.09646 (2016).
8. B. Laurent and P. Massart, *Adaptive estimation of a quadratic functional by model selection*, Ann. Statist. **28**(5), 1302–1338 (2000) — standard $\chi^2$ tail bounds (also cited in `PC-91107` `#9334` and `arXiv:2402.14645`).
9. C. Borell, *The Brunn–Minkowski inequality in Gauss space*, Invent. Math. **30**, 207–216 (1975); V. N. Sudakov and B. S. Tsirelson, *Extremal properties of half-spaces for spherically invariant measures*, Zap. Nauchn. Sem. LOMI **41**, 14–24 (1974) — Gaussian isoperimetric inequality.
