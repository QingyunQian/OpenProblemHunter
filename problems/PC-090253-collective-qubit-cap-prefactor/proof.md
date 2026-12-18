# Sharp Error Prefactor for a Collective Qubit Test Against a Cap of States (PC-90253)

## Abstract & Main Result

We settle Physics Commons **PC-90253** (Issue `#2530`) in the affirmative: along positive even $n$, the rescaled optimal type-II error $n\beta_n / h_n$ **converges** to a finite positive limit $L_*$, which we characterize by an exact strong-duality variational problem on $L^2(-\infty, 0) \times \mathcal{P}(\mathbb{T})$ admitting certified evaluation to arbitrary precision. Using interval arithmetic (`mpmath.iv`) with exact analytic tail and quadrature-strip bounds (no floating-point or discretization assumptions), we certify the strict interval bracket of width $5.25 \times 10^{-14}$:
$$
0.33672965579952517155 < L_* < 0.33672965579957766325,
$$
improving substantially over both the proposer's shared-phase Cauchy–Schwarz lower bound $\frac{9}{38\pi} \approx 0.07538918$ and the exact Helstrom limit against a uniform shared phase $L_{\mathrm{unif}} \approx 0.18945926$.

---

## 1. Problem Setup and Statement of Main Theorems

Let $n \ge 2$ be a positive even integer. On $(\mathbb{C}^2)^{\otimes n}$, define:
- Null state: $\rho = \frac{1}{2}(I + r X)$ with $r = \frac{9}{10}$, where $X = |0\rangle\langle 1| + |1\rangle\langle 0|$. Its eigenvalues are $\frac{1+r}{2} = \frac{19}{20}$ and $\frac{1-r}{2} = \frac{1}{20}$, with ratio $q := \frac{1-r}{1+r} = \frac{1}{19}$ and determinant $\det\rho = \frac{19}{400}$.
- Alternative cap:
  $$
  \mathcal{C} = \big\{ \sigma \in \mathbb{C}^{2\times 2} : \sigma \succeq 0,\ \operatorname{Tr}\sigma = 1,\ \langle 0|\sigma|0\rangle \ge \tfrac{19}{20} \big\}.
  $$
- Minimax type-II error at null acceptance $\ge 1/2$ and exponential scale $h_n$:
  $$
  \beta_n := \min_{\substack{0 \preceq M \preceq I \\ \operatorname{Tr}(M \rho^{\otimes n}) \ge 1/2}} \ \max_{\sigma \in \mathcal{C}} \operatorname{Tr}(M \sigma^{\otimes n}), \qquad h_n := \left(\frac{\sqrt{19}}{10}\right)^n.
  $$

### Limiting Hilbert-Space Objects

Let $\psi_l(x) := (2^l l! \sqrt{\pi})^{-1/2} H_l(x) e^{-x^2/2}$ ($l = 0, 1, 2, \dots$) be the orthonormal Hermite eigenfunctions of the harmonic oscillator on $L^2(\mathbb{R})$, where $H_l$ are the physicists' Hermite polynomials. Set $q := \frac{1}{19}$, $a := 19^{-1/2}$, and $c_0 := \sqrt{\frac{2}{\pi}}$. Define the thermal harmonic-oscillator state on $L^2(\mathbb{R})$:
$$
\hat\rho_{\mathrm{th}} := (1 - q) \sum_{l=0}^{\infty} q^l |\psi_l\rangle\langle \psi_l|,
$$
which is a positive trace-class integral operator with Mehler kernel
$$
K_{\mathrm{th}}(x, y) = \sqrt{\frac{1-q}{\pi(1+q)}} \exp\!\left( -\frac{1+q^2}{2(1-q^2)}(x^2 + y^2) + \frac{2q}{1-q^2} xy \right), \qquad K_{\mathrm{th}}(0, 0) = \sqrt{\frac{9}{10\pi}}.
$$
Let $P_- : L^2(\mathbb{R}) \to L^2(-\infty, 0)$ be restriction to $(-\infty, 0)$, and define the half-line thermal operator and boundary vector:
$$
R_- := P_- \hat\rho_{\mathrm{th}} P_- \quad \text{on } L^2(-\infty, 0), \qquad g(x) := K_{\mathrm{th}}(x, 0) = \sum_{l=0}^{\infty} (1-q) q^l \psi_l(0) (P_- \psi_l)(x) \in L^2(-\infty, 0).
$$
For any $h \in L^2(-\infty, 0)$, define the nonnegative quadratic form
$$
Q_-(h) := K_{\mathrm{th}}(0, 0) - 2\langle g, h \rangle_{L^2(-\infty, 0)} + \langle h, R_- h \rangle_{L^2(-\infty, 0)} = \sum_{l=0}^{\infty} (1-q) q^l \big(\psi_l(0) - \langle \psi_l, h \rangle_{L^2(-\infty, 0)}\big)^2 \ge 0.
$$

**Proposition 1.1 (Spectral Properties of $R_-$).** *The positive trace-class operator $R_-$ on $L^2(-\infty, 0)$ is strictly positive definite, has trace $\operatorname{Tr}(R_-) = \frac{1}{2}$, and admits a spectral decomposition $R_- = \sum_{k=0}^\infty \gamma_k |\phi_k\rangle\langle \phi_k|$ with $\gamma_0 \ge \gamma_1 \ge \dots > 0$, $\sum_{k=0}^\infty \gamma_k = \frac{1}{2}$. Moreover, the boundary weights*
$$
p_k := \frac{\langle \phi_k, g \rangle_{L^2(-\infty, 0)}^2}{\gamma_k K_{\mathrm{th}}(0, 0)} = \frac{\gamma_k \phi_k(0^-)^2}{K_{\mathrm{th}}(0, 0)} \ge 0
$$
*satisfy the exact sum rule $\sum_{k=0}^\infty p_k = 1$.*

*Proof.* Write $R_- = A^* A$ where $A := \hat\rho_{\mathrm{th}}^{1/2} P_- : L^2(-\infty, 0) \to L^2(\mathbb{R})$. If $f \in \ker(A)$, then $\langle \psi_l, f \rangle_{L^2(-\infty, 0)} = 0$ for all $l \ge 0$, so the Fourier transform of $\mathbf{1}_{(-\infty, 0)}(x) e^{-x^2/2} f(x)$ is an entire function whose derivatives at $0$ all vanish; hence $f = 0$ a.e. Thus $\ker(R_-) = \{0\}$ and $\gamma_k > 0$ for all $k$. By parity symmetry of each $|\psi_l(x)|^2$, $\operatorname{Tr}(R_-) = (1-q)\sum_{l=0}^\infty q^l \int_{-\infty}^0 \psi_l(x)^2 dx = \frac{1}{2}$. Next, let $A = \sum_{k=0}^\infty \sqrt{\gamma_k} |u_k\rangle\langle \phi_k|$ be the singular value decomposition of $A$. Suppose $u \in L^2(\mathbb{R})$ satisfies $u \perp \operatorname{Ran}(A)$; then $P_- \hat\rho_{\mathrm{th}}^{1/2} u = 0$. Since $\hat\rho_{\mathrm{th}}^{1/2}$ has Mehler kernel $K_{q^{1/2}}(x, y)$ which extends holomorphically in $x$ to all of $\mathbb{C}$ for any $u \in L^2(\mathbb{R})$, vanishing on $(-\infty, 0)$ implies $\hat\rho_{\mathrm{th}}^{1/2} u \equiv 0$, so $u = 0$. Hence $\{u_k\}_{k=0}^\infty$ is a complete orthonormal basis of $L^2(\mathbb{R})$. Define $|\eta_0\rangle := \sum_{l=0}^\infty \sqrt{(1-q) q^l} \psi_l(0) |\psi_l\rangle \in L^2(\mathbb{R})$, whose squared norm is $\|\eta_0\|^2 = K_{\mathrm{th}}(0, 0)$. Since $g = A^* \eta_0$, we have $\langle \phi_k, g \rangle = \sqrt{\gamma_k}\langle u_k, \eta_0 \rangle$, whence
$$
\sum_{k=0}^\infty p_k = \frac{1}{K_{\mathrm{th}}(0, 0)} \sum_{k=0}^\infty \frac{\langle \phi_k, g \rangle^2}{\gamma_k} = \frac{1}{K_{\mathrm{th}}(0, 0)} \sum_{k=0}^\infty |\langle u_k, \eta_0 \rangle|^2 = \frac{\|\eta_0\|^2}{K_{\mathrm{th}}(0, 0)} = 1. \qquad \square
$$

### The Limiting Primal and Dual Variational Problems

Let $\mathbb{T} = [-\pi, \pi)$ and $\mathcal{P}(\mathbb{T})$ be the weak-* compact set of Borel probability measures on $\mathbb{T}$.

- **Primal Problem ($L_{\mathrm{prim}}$):** Let $\mathcal{H}_{\mathrm{prim}}$ consist of sequences $h = \{h_m\}_{m \in \mathbb{Z}} \subset L^2(-\infty, 0)$ satisfying $\sum_{m \in \mathbb{Z}} 19^{m/2}\|h_m\|_{L^2(-\infty, 0)} < \infty$ and the power constraint
  $$
  \mathcal{G}(h) := \frac{1}{2} K_{\mathrm{th}}(0, 0) + \sum_{m < 0} Q_-(h_m) + \sum_{m \ge 0} \big(\langle h_m, R_- h_m \rangle - 2\langle g, h_m \rangle\big) \le 0.
  $$
  Define
  $$
  L_{\mathrm{prim}} := \inf_{h \in \mathcal{H}_{\mathrm{prim}}} \ \sup_{\phi \in [-\pi, \pi]} \ \frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \left\| \sum_{m \in \mathbb{Z}} 19^{m/2} e^{-i\phi m} h_m \right\|_{L^2(-\infty, 0)}^2.
  $$

- **Dual Problem ($L_{\mathrm{dual}}$):** For any $\mu \in \mathcal{P}(\mathbb{T})$ and $\lambda > 0$, define
  $$
  \Phi_\mu(\lambda) := \inf_{v \in \mathbf{1}_- + \ell^2_{\mathrm{fin}}(\mathbb{Z})} \left\{ \sum_{m < 0} (1 - v_m)^2 + \sum_{m \ge 0} (v_m^2 - 2 v_m) + \frac{c_0}{\lambda} \int_{-\pi}^{\pi} \left| \sum_{m \in \mathbb{Z}} v_m 19^{m/2} e^{-i\phi m} \right|^2 d\mu(\phi) \right\},
  $$
  where $\mathbf{1}_-$ is the indicator of $\{m < 0\}$ and $\ell^2_{\mathrm{fin}}(\mathbb{Z}) = \{\delta : \sum_{m \in \mathbb{Z}} \delta_m^2 < \infty,\ \sum_{m \ge 0} |\delta_m| 19^{m/2} < \infty\}$. Set
  $$
  F(\mu, \tau) := \tau c_0 \left[ \frac{1}{2} + \sum_{k=0}^\infty p_k \, \Phi_\mu(\tau \gamma_k) \right], \qquad L_{\mathrm{dual}} := \sup_{\mu \in \mathcal{P}(\mathbb{T}),\ \tau > 0} F(\mu, \tau).
  $$

**Theorem 1 (Convergence and Sharp Limit).** *Along positive even $n$,*
$$
\lim_{\substack{n \to \infty \\ n \text{ even}}} \frac{n \beta_n}{h_n} = L_* := L_{\mathrm{prim}} = L_{\mathrm{dual}}.
$$

**Theorem 2 (Strong Duality and Certified Arbitrary-Precision Evaluation).**
*1. Strong duality holds: $L_{\mathrm{prim}} = L_{\mathrm{dual}} = L_* \in (0, \infty)$, and the dual supremum is attained by a probability measure $\mu_* \in \mathcal{P}(\mathbb{T})$ and Lagrange multiplier $\tau_* > 0$.*
*2. Arbitrary-precision certified brackets $L_{\mathrm{low}} < L_* < L_{\mathrm{high}}$ are obtained from finite-dimensional Hermite-span witnesses using the Hilbert-space primal with explicit Legendre negative-count tails (upper bound) and the Hilbert-space Fenchel dual with analytic-strip periodic trapezoid quadrature (lower bound). In particular,*
$$
0.33672965579952517155 < L_* < 0.33672965579957766325.
$$

---

## 2. Schur–Weyl Reduction and Cap Parameterization

Let $n$ be even. Under Schur–Weyl duality, $(\mathbb{C}^2)^{\otimes n} \cong \bigoplus_{j=0}^{n/2} \mathcal{H}_j \otimes \mathcal{K}_j$, where $\mathcal{H}_j = \operatorname{span}\{|j, m\rangle : m = -j, \dots, j\}$ carries the spin-$j$ irrep of $\mathrm{SU}(2)$ with $J_z |j, m\rangle = m |j, m\rangle$ ($m = \#0 - n/2$), and $\dim \mathcal{K}_j = d_{n, j} = \frac{2j+1}{n/2+j+1}\binom{n}{n/2+j}$. For any $2\times 2$ matrix $A$,
$$
A^{\otimes n}\big|_{\mathcal{H}_j \otimes \mathcal{K}_j} = \big((\det A)^{n/2 - j} \operatorname{Sym}^{2j}(A)\big) \otimes I_{\mathcal{K}_j}.
$$
Since both $\rho^{\otimes n}$ and $\sigma^{\otimes n}$ ($\sigma \in \mathcal{C}$) are $S_n$-invariant, averaging an effect over $S_n$ shows without loss of generality that $M = \bigoplus_{j=0}^{n/2} M_j \otimes I_{\mathcal{K}_j}$ with $0 \preceq M_j \preceq I_{2j+1}$.

### Exact Factorization of $\sigma \in \mathcal{C}$

Every $\sigma = \begin{pmatrix} p & z \\ \bar z & 1-p \end{pmatrix} \in \mathcal{C}$ has $p \in [\frac{19}{20}, 1]$ and $|z|^2 \le p(1-p)$. When $p < 1$, we factor uniquely
$$
\sigma = D_p U_\phi \rho_s U_\phi^* D_p,
$$
where $D_p = \operatorname{diag}(\sqrt{2p}, \sqrt{2(1-p)})$, $U_\phi = \operatorname{diag}(e^{i\phi/2}, e^{-i\phi/2})$, $\rho_s = \frac{1}{2}(I + s X)$, $s = \frac{|z|}{\sqrt{p(1-p)}} \in [0, 1]$, and $\phi = -\arg z \in [-\pi, \pi)$ (with $\phi = 0$ if $s = 0$). Since $\det D_p = 2\sqrt{p(1-p)}$ and $\operatorname{Sym}^{2j}(D_p)|j, m\rangle = (2\sqrt{p(1-p)})^j (p/(1-p))^{m/2} |j, m\rangle$, we obtain on every spin sector $j$:
$$
\sigma^{\otimes n}\big|_{\mathcal{H}_j \otimes \mathcal{K}_j} = h_n \left(\frac{p(1-p)}{19/400}\right)^{n/2} \cdot \left(\frac{P_s(j)}{d_{n, j}}\, W_{j, p} e^{i\phi J_z} R_{s, j}^{\mathrm{norm}} e^{-i\phi J_z} W_{j, p}\right) \otimes I_{\mathcal{K}_j},
$$
where:
- $W_{j, p} := \operatorname{diag}\!\big((p/(1-p))^{m/2}\big)_{m=-j}^j$ (denoted $W_j := \operatorname{diag}(19^{m/2})$ at $p = 19/20$),
- $P_s(j) := \operatorname{Tr}(\Pi_j \rho_s^{\otimes n}) = d_{n, j} \sum_{l=0}^{2j} \left(\frac{1+s}{2}\right)^{n/2+j-l}\left(\frac{1-s}{2}\right)^{n/2-j+l}$ satisfies $\sum_{j=0}^{n/2} P_s(j) = 1$,
- $R_{s, j}^{\mathrm{norm}} := Z_{s, j}^{-1} \sum_{l=0}^{2j} q_s^l |u_{j, l}\rangle\langle u_{j, l}|$ ($q_s = \frac{1-s}{1+s}$, $Z_{s, j} = \sum_{l=0}^{2j} q_s^l$, and $R_{1, j}^{\mathrm{norm}} = |u_{j, 0}\rangle\langle u_{j, 0}|$), where $|u_{j, l}\rangle$ are the normalized $J_x$-eigenstates ($J_x |u_{j, l}\rangle = (j - l)|u_{j, l}\rangle$).

Under the null $\rho = \rho_r$ ($r = 9/10$, $q = 1/19$), $\rho^{\otimes n}|_{\mathcal{H}_j \otimes \mathcal{K}_j} = \frac{P_r(j)}{d_{n, j}} R_j^{\mathrm{norm}} \otimes I_{\mathcal{K}_j}$ where $R_j^{\mathrm{norm}} := R_{r, j}^{\mathrm{norm}}$. Taking traces over $\mathcal{K}_j$ cancels $d_{n, j}$, yielding
$$
\operatorname{Tr}(M \rho^{\otimes n}) = \sum_{j=0}^{n/2} P_r(j) \operatorname{Tr}(M_j R_j^{\mathrm{norm}}), \qquad \frac{\operatorname{Tr}(M \sigma^{\otimes n})}{h_n} = \left(\frac{p(1-p)}{19/400}\right)^{n/2} \sum_{j=0}^{n/2} P_s(j) \operatorname{Tr}\!\left(M_j W_{j, p} e^{i\phi J_z} R_{s, j}^{\mathrm{norm}} e^{-i\phi J_z} W_{j, p}\right).
$$
Notice the decisive structural coincidence: at $p = 19/20$ and $s = 0.9$, the boundary states $\sigma_{0.9, \phi} = D_{19/20} U_\phi \rho U_\phi^* D_{19/20} \in \mathcal{C}$ have the **exact same** spin distribution $P_r(j)$ and thermal factor $R_j^{\mathrm{norm}}$ as the null $\rho$.

**Lemma 2.1 (Uniform Spin Concentration).** *For every $s \in [0, 1]$ and $j \in \{0, \dots, n/2\}$,*
$$
P_s(j) \le 2n \cdot \mathbb{P}\!\left(\operatorname{Bin}\!\left(n, \frac{1+s}{2}\right) = \frac{n}{2} + j\right).
$$
*Consequently, with the typical spin window $\mathcal{J}_n := \{j : |j - 0.45 n| \le 3\sqrt{n \log n}\}$:*
*(a) $\sum_{j \notin \mathcal{J}_n} P_{0.9}(j) \le 4 n^{-16}$;*
*(b) for every $s \in [0, 1]$ with $|s - 0.9| > 12\sqrt{\frac{\log n}{n}}$, $\sum_{j \in \mathcal{J}_n} P_s(j) \le 4 n^{-16}$.*

*Proof.* Since $0 \le \frac{1-s}{2} \le \frac{1+s}{2}$, every summand $l \in \{0, \dots, 2j\}$ in $P_s(j)$ is at most $\left(\frac{1+s}{2}\right)^{n/2+j}\left(\frac{1-s}{2}\right)^{n/2-j}$, and $\frac{(2j+1)^2}{n/2+j+1} \le 2n$, giving the pointwise bound. Under $X \sim \operatorname{Bin}(n, \frac{1+s}{2})$, $\mathbb{E}[X - n/2] = \frac{s}{2} n$. If $j \notin \mathcal{J}_n$ with $s = 0.9$, then $|(n/2+j) - \mathbb{E}X| > 3\sqrt{n\log n}$. If $j \in \mathcal{J}_n$ and $|s - 0.9| > 12\sqrt{(\log n)/n}$, then $|j - \frac{s}{2} n| \ge \frac{1}{2}|s - 0.9| n - |j - 0.45 n| > 3\sqrt{n\log n}$. By Hoeffding's inequality, $\mathbb{P}(|X - \mathbb{E}X| > 3\sqrt{n\log n}) \le 2 \exp(-2 \cdot 9 \log n) = 2 n^{-18}$. Summing over at most $n$ values of $j$ and multiplying by $2n$ yields $4 n^{-16}$. $\square$

---

## 3. Exact Krawtchouk-to-Hermite Asymptotics and Commutator Identity

In the basis $|j, m\rangle$ ($m = -j, \dots, j$), the normalized Krawtchouk eigenmodes $u_{j, l}(m) = \langle j, m | u_{j, l} \rangle$ satisfy the three-term recurrence $J_x u_{j, l} = (j - l) u_{j, l}$, where $(J_x)_{m, m+1} = (J_x)_{m+1, m} = \frac{1}{2}\sqrt{(j - m)(j + m + 1)}$, and have the explicit form (chosen with canonical sign $\operatorname{sgn}(u_{j, l}(0)) = \operatorname{sgn}(\psi_l(0))$ for even $l$ and $\operatorname{sgn}(u_{j, l}(1)) = \operatorname{sgn}(\psi_l'(0))$ for odd $l$):
$$
u_{j, l}(m) = (-1)^l 2^{-j} \sqrt{\frac{\binom{2j}{j+m}}{\binom{2j}{l}}} \sum_{b=0}^l (-1)^b \binom{j-m}{b}\binom{j+m}{l-b},
$$
with exact parity $u_{j, l}(-m) = (-1)^l u_{j, l}(m)$.

**Lemma 3.1 (Pointwise Local Asymptotics).** *For every fixed $l \ge 0$ and every $m \in \mathbb{Z}$, as $j \to \infty$,*
$$
u_{j, l}(m) = j^{-1/4} \psi_l(0) + m j^{-3/4} \psi_l'(0) + O_l\!\big((|m|+1)^2 j^{-5/4}\big),
$$
*with error uniform on any bounded set of $m$. More precisely, at $m = 0$ (even $l$) and $m = \pm 1$ (odd $l$), the relative error is $O_l(1/j)$:*
$$
u_{j, 2r}(0) = j^{-1/4} \psi_{2r}(0)\big(1 + O_r(j^{-1})\big), \qquad u_{j, 2r+1}(-1) = -j^{-3/4} \psi_{2r+1}'(0)\big(1 + O_r(j^{-1})\big).
$$

*Proof.* By Stirling's formula, $2^{-j}\sqrt{\binom{2j}{j+m}} = (\pi j)^{-1/4}(1 + O((m^2+1)/j))$ and $\binom{2j}{l}^{-1/2} = \sqrt{l!}(2j)^{-l/2}(1 + O_l(1/j))$. Expanding the generating function $(1 - z)^{j-m}(1 + z)^{j+m} = (1 - z^2)^j \left(\frac{1+z}{1-z}\right)^m = (1 - z^2)^j (1 + 2 m z + O(m^2 z^2))$ and extracting the coefficient of $z^l$:
- For $l = 2r$ even: $[z^{2r}](1 - z^2)^j = (-1)^r \binom{j}{r} = (-1)^r \frac{j^r}{r!}(1 + O_r(j^{-1}))$, and the $O(z^2)$ terms in $\left(\frac{1+z}{1-z}\right)^m$ multiply $[z^{2r-2}](1-z^2)^j = O_r(j^{r-1})$. Dividing by $\sqrt{\binom{2j}{2r}}$ gives $(-1)^r \frac{\sqrt{(2r)!}}{2^r r!} \pi^{-1/4} j^{-1/4}(1 + O_r((m^2+1)/j)) = j^{-1/4}\psi_{2r}(0)(1 + O_r((m^2+1)/j))$, while $\psi_{2r}'(0) = 0$.
- For $l = 2r+1$ odd: $[z^{2r+1}](1 - z^2)^j (1 + 2 m z + O(m^2 z^3)) = 2 m (-1)^r \binom{j}{r} + O_r(m^3 j^{r-1})$. Multiplying by $(-1)^{2r+1} 2^{-j}\sqrt{\binom{2j}{j+m}/\binom{2j}{2r+1}}$ yields $m (-1)^r \frac{\sqrt{(2r+1)!}}{2^r r!}\sqrt{2} \pi^{-1/4} j^{-3/4}(1 + O_r((m^2+1)/j)) = m j^{-3/4} \psi_{2r+1}'(0)(1 + O_r((m^2+1)/j))$, while $\psi_{2r+1}(0) = 0$. $\square$

**Lemma 3.2 (Exact Commutator Identity for the Half-Line Gram Matrix).** *Let $P_- = \sum_{m=-j}^{-1} |j, m\rangle\langle j, m|$ on $\mathcal{H}_j$, and let $(G_{\mathrm{disc}})_{l', l} := \langle u_{j, l'} | P_- | u_{j, l} \rangle$. Then for every $j \ge 1$ and $0 \le l, l' \le 2j$:*
$$
(G_{\mathrm{disc}})_{l', l} = \begin{cases}
\dfrac{1}{2}\delta_{l', l} - \dfrac{1}{2} u_{j, l'}(0) u_{j, l}(0), & l' \equiv l \pmod 2, \\[8pt]
\dfrac{\sqrt{j(j+1)}}{2(l' - l)} \Big( u_{j, l'}(-1) u_{j, l}(0) - u_{j, l'}(0) u_{j, l}(-1) \Big), & l' \not\equiv l \pmod 2.
\end{cases}
$$
*Consequently, for every fixed $K \ge 1$, the $K \times K$ discrete Gram matrix $G_{\mathrm{disc}}^{(K)}$ satisfies*
$$
G_{\mathrm{disc}}^{(K)} = G_-^{(K)} - \frac{1}{2\sqrt{j}}\, \psi_0^{(K)} (\psi_0^{(K)})^T + O_K\!\left(\frac{1}{j}\right),
$$
*where $(G_-^{(K)})_{l', l} = \int_{-\infty}^0 \psi_{l'}(x) \psi_l(x)\, dx$ and $(\psi_0^{(K)})_l = \psi_l(0)$.*

*Proof.* When $l' \equiv l \pmod 2$, the product $u_{j, l'}(m) u_{j, l}(m)$ is even in $m$, so $2(G_{\mathrm{disc}})_{l', l} + u_{j, l'}(0) u_{j, l}(0) = \langle u_{j, l'} | u_{j, l} \rangle = \delta_{l', l}$. When $l' \not\equiv l \pmod 2$, take the commutator identity
$$
(l' - l) \langle u_{j, l'} | P_- | u_{j, l} \rangle = \langle u_{j, l'} | [P_-, J_x] | u_{j, l} \rangle.
$$
Because $J_x$ is tridiagonal with only one bond connecting $m = -1$ (in $P_-$) to $m = 0$ (in $I - P_-$), the commutator $[P_-, J_x]$ is the rank-2 operator $(J_x)_{-1, 0}\big(|j, -1\rangle\langle j, 0| - |j, 0\rangle\langle j, -1|\big)$ with $(J_x)_{-1, 0} = \frac{1}{2}\sqrt{j(j+1)}$, proving the exact identity. For the continuum Gram matrix, integrating $\psi_{l'}(-\frac{1}{2}\psi_l'' + \frac{1}{2}x^2\psi_l) - \psi_l(-\frac{1}{2}\psi_{l'}'' + \frac{1}{2}x^2\psi_{l'})$ over $(-\infty, 0)$ gives $(G_-)_{l', l} = \frac{1}{2}\delta_{l', l}$ for $l' \equiv l \pmod 2$ and $(G_-)_{l', l} = \frac{\psi_{l'}(0)\psi_l'(0) - \psi_{l'}'(0)\psi_l(0)}{2(l' - l)}$ for $l' \not\equiv l \pmod 2$. Substituting Lemma 3.1 directly into the exact formula yields the $O_K(1/j)$ remainder (since $\psi_{l'}(0)\psi_l(0) = 0$ whenever $l' \not\equiv l \pmod 2$). $\square$

**Lemma 3.3 (Uniform Matrix Elements of $R_{s, j}^{\mathrm{norm}}$ on Fixed Windows).** *Fix any finite set $B_2 = \{-s_0 + 1, \dots, M_0\} \subset \mathbb{Z}$. Uniformly over $m, m' \in B_2$, $j \in \mathcal{J}_n$, and $|s - 0.9| \le 12\sqrt{(\log n)/n}$,*
$$
(R_{s, j}^{\mathrm{norm}})_{m, m'} = \sqrt{\frac{2}{\pi n}} \big(1 + o(1)\big) = \frac{c_0}{\sqrt{n}}\big(1 + o(1)\big).
$$

*Proof.* For $|s - 0.9| \le 12\sqrt{(\log n)/n}$, $q_s = \frac{1-s}{1+s} = \frac{1}{19} + O(\sqrt{(\log n)/n}) \le \frac{1}{10}$ for all large $n$. Fix any $\delta > 0$ and pick $L_0$ large. For the tail $l > L_0$, pick $q' = \frac{1}{5} > q_s$ and apply Cauchy–Schwarz and the thermal return-probability diagonal bound of `predictor.md` (dominating $q_s^l \le (q_s/q')^{L_0+1}(q')^l$):
$$
\left|\sum_{l > L_0} \frac{1-q_s}{1-q_s^{2j+1}} q_s^l u_{j, l}(m) u_{j, l}(m')\right| \le \sqrt{(R_{s, j}^{> L_0})_{m, m} (R_{s, j}^{> L_0})_{m', m'}} \le \frac{C (q_s / q')^{L_0+1}}{\sqrt{j}} \le \frac{C 2^{-(L_0+1)}}{\sqrt{j}}.
$$
For $0 \le l \le L_0$, Lemma 3.1 and $j = \frac{9}{20}n(1 + O(\sqrt{(\log n)/n}))$ yield
$$
\sum_{l=0}^{L_0} \frac{1-q_s}{1-q_s^{2j+1}} q_s^l u_{j, l}(m) u_{j, l}(m') = \frac{1}{\sqrt{j}} \sum_{l=0}^{L_0} (1-q) q^l \psi_l(0)^2 + o(n^{-1/2}) = \frac{1}{\sqrt{\frac{9}{20} n}}\Big(K_{\mathrm{th}}(0, 0) + O(q^{L_0+1})\Big) + o(n^{-1/2}).
$$
Since $\frac{K_{\mathrm{th}}(0, 0)}{\sqrt{9/20}} = \sqrt{\frac{20}{9}\cdot\frac{9}{10\pi}} = \sqrt{\frac{2}{\pi}} = c_0$, letting $L_0$ be arbitrarily large finishes the proof. $\square$

---

## 4. Strong Duality and Certification of the Limiting Constant $L_*$

We first record an explicit $L^2(-\infty, 0)$ kernel that annihilates the low-mode boundary error $Q_-$ at negative counts.

**Lemma 4.1 (Explicit Legendre Kernel).** *For every integer $s \ge 0$, define $h_{-s}^{\mathrm{Leg}} \in L^2(-\infty, 0)$ by*
$$
h_{-s}^{\mathrm{Leg}}(x) := \mathbf{1}_{[-1, 0]}(x) \, e^{x^2/2} \sum_{r=0}^s (2r + 1) P_r(2x + 1),
$$
*where $P_r$ is the $r$-th Legendre polynomial on $[-1, 1]$ with $P_r(1) = 1$. Then:*
1. $\langle \psi_l, h_{-s}^{\mathrm{Leg}} \rangle_{L^2(-\infty, 0)} = \psi_l(0)$ *for all $0 \le l \le s$;*
2. $\|h_{-s}^{\mathrm{Leg}}\|_{L^2(-\infty, 0)}^2 \le e(s + 1)^2$;
3. $Q_-(h_{-s}^{\mathrm{Leg}}) \le 2 q^{s+1} \big(\pi^{-1/2} + e(s + 1)^2\big)$.

*Proof.* (1) Write $\psi_l(x) = p_l(x) e^{-x^2/2}$ with $\deg p_l = l \le s$. Expanding $p_l(x)$ in the orthogonal basis $\{P_r(2x+1)\}_{r=0}^s$ on $[-1, 0]$ (which has $\int_{-1}^0 P_r(2x+1) P_{r'}(2x+1) dx = \frac{\delta_{r, r'}}{2r+1}$) yields $\int_{-1}^0 p_l(x) \sum_{r=0}^s (2r+1) P_r(2x+1) dx = p_l(0) = \psi_l(0)$. (2) On $[-1, 0]$, $e^{x^2} \le e$, so $\|h_{-s}^{\mathrm{Leg}}\|_2^2 \le e \sum_{r=0}^s (2r+1)^2 \frac{1}{2r+1} = e(s+1)^2$. (3) By (1), all $l \le s$ terms in $Q_-(h_{-s}^{\mathrm{Leg}})$ vanish. Using $(a - b)^2 \le 2(a^2 + b^2)$, $\psi_l(0)^2 \le \pi^{-1/2}$, and $\langle \psi_l, h_{-s}^{\mathrm{Leg}} \rangle^2 \le \|h_{-s}^{\mathrm{Leg}}\|_2^2 \le e(s+1)^2$, we obtain $Q_-(h_{-s}^{\mathrm{Leg}}) \le 2 \sum_{l > s} (1-q) q^l (\pi^{-1/2} + e(s+1)^2) = 2 q^{s+1}(\pi^{-1/2} + e(s+1)^2)$. $\square$

### Proof of Theorem 2(1): Exact Strong Duality ($L_{\mathrm{prim}} = L_{\mathrm{dual}}$)

*Step 1: Weak Duality ($L_{\mathrm{dual}} \le L_{\mathrm{prim}}$).* Take any $h \in \mathcal{H}_{\mathrm{prim}}$, any $\mu \in \mathcal{P}(\mathbb{T})$, and any $\tau > 0$. Expand $h_m = \sum_{k=0}^\infty h_{m, k} \phi_k$ in the eigenbasis of $R_-$. For each $k$ with $p_k > 0$, put $v^{(k)}_m := h_{m, k} / \phi_k(0^-)$. Since $\langle g, h_m \rangle = \sum_{p_k > 0} \gamma_k \phi_k(0^-) h_{m, k}$, we have
$$
Q_-(h_m) \ge K_{\mathrm{th}}(0, 0) \sum_{p_k > 0} p_k (1 - v^{(k)}_m)^2, \qquad \langle h_m, R_- h_m \rangle - 2\langle g, h_m \rangle \ge K_{\mathrm{th}}(0, 0) \sum_{p_k > 0} p_k \big((v^{(k)}_m)^2 - 2 v^{(k)}_m\big),
$$
and by Parseval's identity in $L^2(-\infty, 0)$,
$$
\frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \left\|\sum_{m \in \mathbb{Z}} 19^{m/2} e^{-i\phi m} h_m\right\|^2 \ge \sum_{p_k > 0} \frac{c_0^2 p_k}{\gamma_k} \left|\sum_{m \in \mathbb{Z}} v^{(k)}_m 19^{m/2} e^{-i\phi m}\right|^2.
$$
Integrating over $\mu$, applying the definition of $\Phi_\mu(\tau \gamma_k)$ to each mode $k$, summing with weights $\tau c_0 p_k$, and using $\mathcal{G}(h) \le 0$ gives
$$
\sup_{\phi \in [-\pi, \pi]} \frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \left\|\sum_{m \in \mathbb{Z}} 19^{m/2} e^{-i\phi m} h_m\right\|^2 \ge F(\mu, \tau).
$$
Taking the infimum over $h \in \mathcal{H}_{\mathrm{prim}}$ and supremum over $(\mu, \tau)$ yields $L_{\mathrm{dual}} \le L_{\mathrm{prim}}$.

*Step 2: Strict Feasibility (Slater Point).* Fix $L_0 \ge 10$ large enough that $\sum_{s \ge L_0} Q_-(h_{-s}^{\mathrm{Leg}}) \le 10^{-4} K_{\mathrm{th}}(0, 0)$ (by Lemma 4.1). Define $h^{\mathrm{Slater}}$ by: $h^{\mathrm{Slater}}_m = h_m^{\mathrm{Leg}}$ for $m \le -L_0$; $h^{\mathrm{Slater}}_m = \frac{1}{2}\phi_0(0^-) \phi_0$ for $m = 0$; $h^{\mathrm{Slater}}_m = \phi_0(0^-) \phi_0$ for $-L_0 < m < 0$ (or simply $h_m^{\mathrm{Leg}}$ for ALL $m < 0$!); and $h^{\mathrm{Slater}}_m = 0$ for $m > 0$. Setting $h^{\mathrm{Slater}}_m = h_m^{\mathrm{Leg}}$ for all $m \le -5$ and $h^{\mathrm{Slater}}_m = \sum_{k=0}^2 \phi_k(0^-)\phi_k$ for $-4 \le m \le -1$, $h^{\mathrm{Slater}}_0 = \frac{1}{2}\phi_0(0^-)\phi_0$, we check directly that at $m = 0$, $\langle h_0, R_- h_0 \rangle - 2\langle g, h_0 \rangle = -\frac{3}{4} p_0 K_{\mathrm{th}}(0, 0) < -0.72 K_{\mathrm{th}}(0, 0)$, while the $m < 0$ terms sum to $< 0.05 K_{\mathrm{th}}(0, 0)$; thus $\mathcal{G}(h^{\mathrm{Slater}}) \le -\eta_0 K_{\mathrm{th}}(0, 0)$ with $\eta_0 = 0.15 > 0$, and its objective is finite ($C_0 < \infty$).

*Step 3: Finite-Dimensional Minimax and Passage to the Limit.* For integers $K, L \ge L_0$, let $\mathcal{V}_{K, L}$ be the finite-dimensional affine subspace of sequences $h = \{h_m\}_{m \in \mathbb{Z}}$ such that: $h_m \in \operatorname{span}\{P_- \psi_0, \dots, P_- \psi_{K-1}\}$ for $-L < m \le L$; $h_m = h_m^{\mathrm{Leg}}$ for $m \le -L$; and $h_m = 0$ for $m > L$. Define the Lagrangian
$$
\mathcal{L}(h, \mu, \tau) := \frac{\tau c_0}{K_{\mathrm{th}}(0, 0)} \mathcal{G}(h) + \frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \int_{-\pi}^{\pi} \left\|\sum_{m \in \mathbb{Z}} 19^{m/2} e^{-i\phi m} h_m\right\|_{L^2(-\infty, 0)}^2 d\mu(\phi).
$$
For $K, L \ge L_0$, $\mathcal{V}_{K, L}$ contains a strictly feasible point $h^{\mathrm{Slater}}$ (projected onto $\operatorname{span}\{P_-\psi_0, \dots, P_-\psi_{K-1}\}$ on $B_L$, still satisfying $\mathcal{G} \le -\frac{\eta_0}{2} K_{\mathrm{th}}(0, 0)$ for all large $K, L$). On the finite-dimensional convex set $\{h \in \mathcal{V}_{K, L} : \mathcal{G}(h) \le 0\}$ (which is bounded in $L^2(-\infty, 0)^{2L}$ because $R_-$ is strictly positive definite on the finite-dimensional span $\operatorname{span}\{P_-\psi_0, \dots, P_-\psi_{K-1}\}$!), the objective $\sup_{\mu \in \mathcal{P}(\mathbb{T})} \mathcal{L}(h, \mu, 0)$ is convex-quadratic and continuous, while $\mathcal{P}(\mathbb{T})$ is weak-* compact and convex. By finite-dimensional Sion's minimax theorem and Slater's condition,
$$
V_{K, L} := \inf_{h \in \mathcal{V}_{K, L},\ \mathcal{G}(h) \le 0} \sup_{\mu \in \mathcal{P}(\mathbb{T})} \mathcal{L}(h, \mu, 0) = \sup_{\mu \in \mathcal{P}(\mathbb{T}),\ \tau \ge 0} \inf_{h \in \mathcal{V}_{K, L}} \mathcal{L}(h, \mu, \tau).
$$
Let $(\mu_{K, L}, \tau_{K, L})$ attain the supremum on the RHS (wait: $\tau_{K, L}$ is uniformly bounded!). Indeed, evaluating the RHS at the fixed Slater point $h^{\mathrm{Slater}}_{K, L}$ gives
$$
0 \le V_{K, L} \le \mathcal{L}(h^{\mathrm{Slater}}_{K, L}, \mu_{K, L}, \tau_{K, L}) \le C_0 - \tau_{K, L} c_0 \frac{\eta_0}{2} \implies 0 \le \tau_{K, L} \le \frac{2 C_0}{c_0 \eta_0} =: T_{\max}.
$$
By weak-* compactness of $\mathcal{P}(\mathbb{T}) \times [0, T_{\max}]$, pass to the limit in two sequential stages so that no joint uniformity in $(K, L)$ is required:
1. *First let $K \to \infty$ at fixed $L \ge L_0$:* extract a weak-* convergent subsequence $(\mu_{K_r, L}, \tau_{K_r, L}) \rightharpoonup (\mu_L, \tau_L) \in \mathcal{P}(\mathbb{T}) \times [0, T_{\max}]$. Define $\mathcal{V}_{\infty, L}$ to be the affine subspace of sequences $h = \{h_m\}_{m \in \mathbb{Z}}$ with arbitrary $h_m \in L^2(-\infty, 0)$ for $-L < m \le L$, $h_m = h_m^{\mathrm{Leg}}$ for $m \le -L$, and $h_m = 0$ for $m > L$. For any $h \in \mathcal{V}_{\infty, L}$, set $h^{(r)}_m := \Pi_{K_r} h_m$ (orthogonal projection onto $\operatorname{span}\{P_-\psi_0, \dots, P_-\psi_{K_r-1}\}$) on the fixed finite index set $-L < m \le L$ (leaving $m \le -L$ and $m > L$ unchanged). Since $\operatorname{span}\{P_-\psi_l : l \ge 0\}$ is dense in $L^2(-\infty, 0)$ (as $\ker(R_-) = \{0\}$) and $2L$ is fixed, we have $\mathcal{G}(h^{(r)}) \to \mathcal{G}(h)$ and $\sup_\phi \big\|\sum_m 19^{m/2} e^{-i\phi m}(h^{(r)}_m - h_m)\big\|_{L^2(-\infty, 0)} \to 0$ as $r \to \infty$. By weak-* convergence and continuity of $\phi \mapsto \|\sum_m 19^{m/2} e^{-i\phi m} h_m\|^2$,
   $$
   L_{\mathrm{prim}} \le \liminf_{r \to \infty} V_{K_r, L} \le \lim_{r \to \infty} \mathcal{L}(h^{(r)}, \mu_{K_r, L}, \tau_{K_r, L}) = \mathcal{L}(h, \mu_L, \tau_L) \qquad \forall\, h \in \mathcal{V}_{\infty, L}.
   $$
2. *Next let $L \to \infty$:* extract a weak-* convergent subsequence $(\mu_{L_s}, \tau_{L_s}) \rightharpoonup (\mu_*, \tau_*) \in \mathcal{P}(\mathbb{T}) \times [0, T_{\max}]$. Take **any** sequence $h = \{h_m\}_{m \in \mathbb{Z}} \subset L^2(-\infty, 0)$ with finite $\mathcal{G}(h)$ and $\sum_m 19^{m/2}\|h_m\| < \infty$, and fix any cutoff $M \ge L_0$. Define the $L$-independent sequence $\tilde h^{(M)}$ by $\tilde h^{(M)}_m = h_m$ for $-M < m \le M$, $\tilde h^{(M)}_m = h_m^{\mathrm{Leg}}$ for $m \le -M$, and $\tilde h^{(M)}_m = 0$ for $m > M$. For every $L_s \ge M$, $\tilde h^{(M)} \in \mathcal{V}_{\infty, L_s}$, so passing $s \to \infty$ gives
   $$
   L_{\mathrm{prim}} \le \lim_{s \to \infty} \mathcal{L}(\tilde h^{(M)}, \mu_{L_s}, \tau_{L_s}) = \mathcal{L}(\tilde h^{(M)}, \mu_*, \tau_*).
   $$
   Finally, letting $M \to \infty$ at fixed $(\mu_*, \tau_*)$, Lemma 4.1 and dominated convergence yield $\mathcal{G}(\tilde h^{(M)}) \to \mathcal{G}(h)$ and $\sup_\phi \big\|\sum_m 19^{m/2} e^{-i\phi m}(\tilde h^{(M)}_m - h_m)\big\|_{L^2(-\infty, 0)} \to 0$, hence $L_{\mathrm{prim}} \le \mathcal{L}(h, \mu_*, \tau_*)$.

Taking the infimum over all $h$ yields $\inf_h \mathcal{L}(h, \mu_*, \tau_*) = F(\mu_*, \tau_*)$ (strictly positive since $L_{\mathrm{dual}} \ge \frac{9}{38\pi} > 0$, forcing $\tau_* > 0$). Hence
$$
L_{\mathrm{prim}} \le F(\mu_*, \tau_*) \le L_{\mathrm{dual}} \le L_{\mathrm{prim}},
$$
proving $L_{\mathrm{prim}} = L_{\mathrm{dual}} = F(\mu_*, \tau_*) =: L_*$ and attainment of $(\mu_*, \tau_*)$. $\square$

### Proof of Theorem 2(2): Certified Interval Bounds via Hilbert-Space Fenchel Duality

**Proposition 4.2 (Zero-Inversion Hilbert-Space Fenchel Lower Bound).** *Let $\mu(\phi) > 0$ be any continuous probability density on $\mathbb{T}$ ($\int_{-\pi}^\pi \mu(\phi)\frac{d\phi}{2\pi} = 1$), $\tau > 0$, $L \ge 1$, and $\{\tilde u_m\}_{m = -L+1}^L \subset L^2(-\infty, 0)$ be any finite list of vectors. Define the $L^2(-\infty, 0)$-valued function on $\mathbb{T}$:*
$$
G(\phi) := \sum_{m = -L+1}^{L} \frac{\tau}{c_0} 19^{-m/2} (g - R_- \tilde u_m) e^{-i\phi m} + \frac{\tau}{c_0} \frac{(a e^{-i\phi})^{L+1}}{1 - a e^{-i\phi}} \, g.
$$
*Then:*
$$
L_* \ge F(\mu, \tau) \ge \tau c_0 \left(L - \frac{1}{2}\right) - \frac{\tau c_0}{K_{\mathrm{th}}(0, 0)} \sum_{m = -L+1}^{L} \langle \tilde u_m, R_- \tilde u_m \rangle - \frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \int_{-\pi}^{\pi} \frac{\|G(\phi)\|_{L^2(-\infty, 0)}^2}{\mu(\phi)} \frac{d\phi}{2\pi}.
$$

*Proof.* Set $H(\phi) := G(\phi) / \mu(\phi)$. For any $h = \{h_m\}_{m \in \mathbb{Z}} \subset L^2(-\infty, 0)$, the nonnegative Hilbert-space square $\int_{-\pi}^\pi \big\|\sum_m 19^{m/2} e^{-i\phi m} h_m - H(\phi)\big\|^2 \mu(\phi)\frac{d\phi}{2\pi} \ge 0$ yields
$$
\int_{-\pi}^\pi \left\|\sum_{m \in \mathbb{Z}} 19^{m/2} e^{-i\phi m} h_m\right\|^2 \mu(\phi)\frac{d\phi}{2\pi} \ge 2 \sum_{m \in \mathbb{Z}} 19^{m/2} \langle C_m, h_m \rangle - \int_{-\pi}^\pi \frac{\|G(\phi)\|^2}{\mu(\phi)}\frac{d\phi}{2\pi},
$$
where $C_m := \int_{-\pi}^\pi G(\phi) e^{i\phi m} \frac{d\phi}{2\pi}$ equals $0$ for $m \le -L$, $\frac{\tau}{c_0} 19^{-m/2}(g - R_- \tilde u_m)$ for $-L < m \le L$, and $\frac{\tau}{c_0} 19^{-m/2} g$ for $m > L$. Substituting into $\mathcal{L}(h, \mu, \tau)$ decouples every coordinate $m \in \mathbb{Z}$:
- For $m \le -L$: $Q_-(h_m) \ge 0$.
- For $-L < m < 0$: $Q_-(h_m) + 2\langle g - R_- \tilde u_m, h_m \rangle = K_{\mathrm{th}}(0, 0) + \langle h_m - \tilde u_m, R_-(h_m - \tilde u_m)\rangle - \langle \tilde u_m, R_- \tilde u_m \rangle \ge K_{\mathrm{th}}(0, 0) - \langle \tilde u_m, R_- \tilde u_m \rangle$.
- For $0 \le m \le L$: $\langle h_m, R_- h_m \rangle - 2\langle g, h_m \rangle + 2\langle g - R_- \tilde u_m, h_m \rangle = \langle h_m - \tilde u_m, R_-(h_m - \tilde u_m)\rangle - \langle \tilde u_m, R_- \tilde u_m \rangle \ge -\langle \tilde u_m, R_- \tilde u_m \rangle$.
- For $m > L$: $\langle h_m, R_- h_m \rangle - 2\langle g, h_m \rangle + 2\langle g, h_m \rangle = \langle h_m, R_- h_m \rangle \ge 0$.

Summing over $m \in \mathbb{Z}$ (noting $L - 1$ negative indices in $B_L$ plus the constant $\frac{1}{2}$ gives $L - \frac{1}{2}$) and taking the infimum over $h$ proves the inequality. $\square$

**Analytic-Strip Periodic Trapezoid Bound.** For any $2\pi$-periodic even function $f(\phi)$ holomorphic on the closed strip $|\operatorname{Im}\phi| \le \alpha$ with $\max_{\phi \in [0, \pi]} |f(\phi + i\alpha)| \le M$, Cauchy's integral formula gives $|\hat f(k)| \le M e^{-\alpha |k|}$ for all $k \in \mathbb{Z}$, and Poisson summation gives
$$
\left| \frac{1}{N}\sum_{j=0}^{N-1} f\!\left(\frac{2\pi j}{N}\right) - \int_{-\pi}^{\pi} f(\phi) \frac{d\phi}{2\pi} \right| = \left|\sum_{m \neq 0} \hat f(m N)\right| \le \frac{2 M e^{-\alpha N}}{1 - e^{-\alpha N}}.
$$

**Implementation in `verify_all.py` (Suite 2):** Taking candidate vectors $\tilde u_m, h_m \in \operatorname{span}\{P_- \psi_0, \dots, P_- \psi_{19}\}$ ($K_{\mathrm{basis}} = 20$), evaluating $g$ and $R_-$ exactly on $K_{\mathrm{eval}} = 38$ Hermite modes with exact tail error $\|R_- - R_-^{(38)}\| \le 19^{-38} < 3 \times 10^{-49}$ and $\|g - g^{(38)}\|_2 \le 19^{-38} \pi^{-1/4}$, taking $L = 28$ and $\mu(\phi) = Z^{-1} \exp(\sum_{r=1}^{30} \theta_r \cos(r\phi))$ with $\alpha = 0.22$, $N = 256$:
- **Certified Upper Bound:** Evaluating $\mathcal{G}(h)$ in `mpmath.iv` (with the closed-form Legendre tail from Lemma 4.1 for $m \le -28$) certifies $\mathcal{G}(h) \le -1.739 \times 10^{-21} < 0$. Expanding $\|\sum_{m=-27}^{28} 19^{m/2} e^{-i\phi m} h_m\|_2^2 = \beta_0 + \sum_{d=1}^{55} \beta_d \cos(d\phi)$ via the exact interval Gram matrix $G_-^{(20)}$ and bounding $\sup_\phi \le \beta_0 + \sum_{d \ge 1} |\beta_d|$ plus the closed-form Legendre norm tail $\sqrt{e} \sum_{s \ge 28}(s+1) a^s$ certifies $L_* < 0.33672965579957766325$.
- **Certified Lower Bound:** Applying Proposition 4.2 with the analytic-strip bound on $N = 256$ nodes in `mpmath.iv` certifies $L_* > 0.33672965579952517155$.

---

## 5. Proof of the Asymptotic Lower Bound ($\liminf_{n \text{ even}} n\beta_n / h_n \ge L_*$)

Fix any probability measure $\mu \in \mathcal{P}(\mathbb{T})$ with continuous strictly positive density $\mu(\phi) \ge 2\epsilon_0 > 0$, any $\tau > 0$, and any $\delta \in (0, \epsilon_0)$. Write $\mu = (1 - \delta)\mu' + \delta \cdot 1$ with $\mu' \in \mathcal{P}(\mathbb{T})$, $\mu'(\phi) \ge \epsilon_0 > 0$. (Note that by concavity of $F(\mu, \tau)$ in $\mu$, replacing any $\mu_0 \in \mathcal{P}(\mathbb{T})$ by $(1-\eta)\mu_0 + \eta \cdot 1$ changes $F(\mu, \tau)$ by at most $O(\eta)$, so $\sup_{\mu > 0, \tau > 0} F(\mu, \tau) = L_{\mathrm{dual}} = L_*$.)

Form the valid alternative mixture $\Omega_{\mu, n} := \int_{-\pi}^\pi \sigma_{0.9, \phi}^{\otimes n} d\mu(\phi)$ on $\mathcal{C}$. By standard Helstrom duality, for $t := \tau / \sqrt{n}$,
$$
\frac{n \beta_n}{h_n} \ge \frac{n \beta_n(\Omega_{\mu, n})}{h_n} \ge n\left[\frac{t}{2} - \frac{1}{h_n}\operatorname{Tr}\!\big((t \rho^{\otimes n} - \Omega_{\mu, n})_+\big)\right] = \sum_{j=0}^{n/2} P_{0.9}(j) \cdot n\left[\frac{t}{2} - \operatorname{Tr}\!\big((t R_j - \Omega_{\mu, j})_+\big)\right],
$$
where $R_j := R_j^{\mathrm{norm}}$ and $\Omega_{\mu, j} := \int_{-\pi}^\pi W_j e^{i\phi J_z} R_j e^{-i\phi J_z} W_j d\mu(\phi)$. For $j \notin \mathcal{J}_n$, $\operatorname{Tr}((t R_j - \Omega_{\mu, j})_+) \le t \operatorname{Tr}(R_j) = t$, so by Lemma 2.1(a) the sum over $j \notin \mathcal{J}_n$ is at least $-\frac{\tau\sqrt{n}}{2} \cdot 4 n^{-16} = O(n^{-15.5}) \to 0$.

Fix a typical spin $j \in \mathcal{J}_n$ and any integer $K \ge 1$. Decompose $R_j = R_j^{(K)} + R_j^{(\mathrm{tail})}$, where $R_j^{(K)} = \frac{1-q}{1-q^{2j+1}} \sum_{l=0}^{K-1} q^l |u_{j, l}\rangle\langle u_{j, l}|$ has rank $K$ and $R_j^{(\mathrm{tail})} \succeq 0$ has trace $\le q^K$. By linearity, $\Omega_{\mu, j} = \Omega_{\mu, j}^{(K)} + \Omega_{\mu, j}^{(\mathrm{tail})}$, and for any $0 \preceq M \preceq I$,
$$
\mathcal{E}_j(M; R_j) := \frac{t}{2}\operatorname{Tr}(R_j) - \operatorname{Tr}\!\big(M(t R_j - \Omega_{\mu, j})\big) = \mathcal{E}_j(M; R_j^{(K)}) + \mathcal{E}_j(M; R_j^{(\mathrm{tail})}).
$$

**Lemma 5.1 (Cauchy–Schwarz Elimination of the $l \ge K$ Tail).** *For all sufficiently large $n$ and every $0 \preceq M \preceq I$ on $\mathcal{H}_j$,*
$$
\mathcal{E}_j(M; R_j^{(\mathrm{tail})}) \ge -\frac{19 \tau^2}{18 \epsilon_0 n} q^K.
$$

*Proof.* Set $S := R_j^{(\mathrm{tail})}$. Since $\mu \ge 2\epsilon_0 > \epsilon_0$, $\Omega_{\mu, j}^{(\mathrm{tail})} \succeq \epsilon_0 \int W_j e^{i\phi J_z} S e^{-i\phi J_z} W_j \frac{d\phi}{2\pi} = \epsilon_0 \sum_{m=-j}^j 19^m S_{m, m} \Pi_m$. By parity symmetry of $S$, $\operatorname{Tr}(P_- S) = \frac{1}{2}\operatorname{Tr}(S) - \frac{1}{2} S_{0, 0}$. Applying the Hilbert–Schmidt triangle inequality to $\sqrt{M}(P_- + \sum_{m \ge 0}\Pi_m)\sqrt{S}$ and Cauchy–Schwarz with weights $19^m$:
$$
\sqrt{\operatorname{Tr}(M S)} \le \sqrt{\operatorname{Tr}(P_- S)} + \sum_{m \ge 0} \sqrt{\operatorname{Tr}(M \Pi_m S \Pi_m)} \le a + b x,
$$
where $a := \sqrt{\operatorname{Tr}(P_- S)}$, $b := \sqrt{\frac{19}{18\epsilon_0}}$, and $x := \sqrt{\operatorname{Tr}(M \Omega_{\mu, j}^{(\mathrm{tail})})}$. Squaring gives $\operatorname{Tr}(M S) \le a^2 + 2 a b x + b^2 x^2$, hence
$$
\mathcal{E}_j(M; S) = t\left(\frac{1}{2}\operatorname{Tr}(S) - \operatorname{Tr}(M S)\right) + x^2 \ge \frac{t}{2} S_{0, 0} - 2 t a b x + (1 - t b^2) x^2.
$$
For $n$ large enough that $t b^2 = \frac{\tau}{\sqrt{n}}\frac{19}{18\epsilon_0} \le \frac{1}{2}$, minimizing $-2 t a b x + \frac{1}{2} x^2$ over $x \ge 0$ yields $\mathcal{E}_j(M; S) \ge -2 t^2 a^2 b^2 \ge -2 \frac{\tau^2}{n} \left(\frac{1}{2} q^K\right) \frac{19}{18\epsilon_0} = -\frac{19 \tau^2}{18\epsilon_0 n} q^K$. $\square$

### Rank-$K$ Sylvester Reduction and Variational Upper Bound

Now write $R_j^{(K)} = A_j A_j^T$ where $A_j : \mathbb{R}^K \to \mathcal{H}_j$ has columns $\sqrt{\lambda_{j, l}} u_{j, l}$ ($\lambda_{j, l} = \frac{1-q}{1-q^{2j+1}} q^l$). Since $\operatorname{rank}(R_j^{(K)}) = K$ and $\Omega_{\mu, j}^{(K)} \succeq 0$, the Hermitian matrix $t R_j^{(K)} - \Omega_{\mu, j}^{(K)}$ has at most $K$ positive eigenvalues $\lambda_1 \ge \dots \ge \lambda_r > 0$. Setting $\tilde\lambda := \sqrt{n}\lambda > 0$ and $\widetilde\Omega_j := \sqrt{n}\,\Omega_{\mu, j}^{(K)}$, the eigenvalue equation $(t A_j A_j^T - \Omega_{\mu, j}^{(K)}) v = \lambda v$ is equivalent to $G_j(\tilde\lambda/\sqrt{n}) w = w$ ($w = A_j^T v \in \mathbb{R}^K$), where
$$
G_j\!\left(\frac{\tilde\lambda}{\sqrt{n}}\right) := \tau A_j^T \big(\widetilde\Omega_j + \tilde\lambda I\big)^{-1} A_j \in \mathbb{R}^{K \times K}.
$$
Since $\tilde\lambda \mapsto G_j(\tilde\lambda/\sqrt{n})$ is strictly decreasing in Loewner order, $\tilde\lambda_k$ ($1 \le k \le r$) is the unique positive root of $\lambda_k(G_j(\tilde\lambda/\sqrt{n})) = 1$.

For any $w \in \mathbb{R}^K$, put $x := A_j w \in \mathcal{H}_j$. By the exact quadratic identity $\|x\|^2 - \tilde\lambda\langle x, (\widetilde\Omega_j + \tilde\lambda I)^{-1} x \rangle = \min_{y \in \mathcal{H}_j}\{\|x - y\|^2 + \frac{1}{\tilde\lambda}\langle y, \widetilde\Omega_j y\rangle\}$ and subtracting $\|P_+ x\|^2 = \|x\|^2 - \|P_- x\|^2$:
$$
\langle w, G_j(\tilde\lambda/\sqrt{n}) w \rangle = \frac{\tau}{\tilde\lambda} \langle w, A_j^T P_- A_j w \rangle - \frac{\tau}{\tilde\lambda} \min_{y \in \mathcal{H}_j} \left\{ \sum_{m < 0} (x_m - y_m)^2 + \sum_{m \ge 0} (y_m^2 - 2 x_m y_m) + \frac{1}{\tilde\lambda} \langle y, \widetilde\Omega_j y \rangle \right\}.
$$
Fix any integer $L \ge 1$ and write $\widetilde\Omega_j = (1-\delta)\widetilde\Omega_{\mu', j} + \delta\sqrt{n}\operatorname{diag}(19^m (R_j^{(K)})_{m, m})$. On the first term, project onto the rank-1 unit direction $\hat e \in \mathbb{R}^K$ with $\hat e_l := \sqrt{\lambda_{j, l}}\psi_l(0) / \sqrt{K_{\mathrm{th}}^{(K)}(0, 0)}$ (where $K_{\mathrm{th}}^{(K)}(0, 0) = \sum_{l=0}^{K-1}(1-q) q^l \psi_l(0)^2$):
$$
\langle y, \widetilde\Omega_{\mu', j} y \rangle \ge \sqrt{n} \int_{-\pi}^{\pi} \left| \sum_{m=-j}^j 19^{m/2} e^{-i\phi m} \kappa_j(m) y_m \right|^2 d\mu'(\phi), \qquad \kappa_j(m) := \frac{\sum_{l=0}^{K-1} \lambda_{j, l} \psi_l(0) u_{j, l}(m)}{\sqrt{K_{\mathrm{th}}^{(K)}(0, 0)}}.
$$
Fix any trigonometric polynomial $g_L(\phi) = \sum_{m = -L+1}^L c_m e^{-i\phi m}$ with real Fourier coefficients $c_m \in \mathbb{R}$ (so $\widehat{g_L}(m) = 0$ for all $m \notin B_L := \{-L+1, \dots, L\}$) and set $\tilde h(\phi) := g_L(\phi)/\mu'(\phi) \in L^2(\mu')$. Put $x_0 := \sum_{l=0}^{K-1} \sqrt{(1-q) q^l} \psi_l(0) w_l$ and $\beta_0 := j^{-1/2}\sqrt{K_{\mathrm{th}}^{(K)}(0, 0)}$. Applying $|U|^2 \ge 2\operatorname{Re}(\overline{\beta_0 x_0 \tilde h(\phi)} U) - \beta_0^2 x_0^2 |\tilde h(\phi)|^2$ inside $\int d\mu'(\phi)$ (noting $\sqrt{n}\beta_0 \kappa_j(m) = j^{-1/4} c_0^{(K)}(1 + O_{K, L}(n^{-1/2}))$ and $\sqrt{n}\beta_0^2 = j^{-1/2} c_0^{(K)}(1 + o(1))$) decouples the minimization over $y_m \in \mathbb{R}$ for every $m \in \{-j, \dots, j\}$:
- **For $m \le -L$:** $c_m = 0$, so $\min_{y_m} (x_m - y_m)^2 = 0$.
- **For $m > L$:** $c_m = 0$; keeping only the diagonal $\delta\sqrt{n} 19^m (R_j^{(K)})_{m, m} y_m^2$ term and using Cauchy–Schwarz $x_m^2 = (\sum_{l=0}^{K-1}\sqrt{\lambda_{j, l}} u_{j, l}(m) w_l)^2 \le (R_j^{(K)})_{m, m} \|w\|^2$ gives
  $$
  \sum_{m > L} \min_{y_m} \left\{ y_m^2 - 2 x_m y_m + \frac{\delta\sqrt{n}}{\tilde\lambda} 19^m (R_j^{(K)})_{m, m} y_m^2 \right\} = -\sum_{m > L} \frac{x_m^2}{1 + \frac{\delta\sqrt{n}}{\tilde\lambda} 19^m (R_j^{(K)})_{m, m}} \ge -\frac{\tilde\lambda}{\delta\sqrt{n}} \frac{19^{-L}}{18} \|w\|^2.
  $$
- **For $m \in B_L = \{-L+1, \dots, L\}$:** Uniformly over $j \in \mathcal{J}_n$, Lemma 3.1 gives $x_m = j^{-1/4} x_0 + O_{K, L}(n^{-3/4}\|w\|)$ and $\sqrt{n}\kappa_j(m)^2 = c_0 \frac{K_{\mathrm{th}}^{(K)}(0, 0)}{K_{\mathrm{th}}(0, 0)} + O_{K, L}(n^{-1/2})$. Solving the $2L$ scalar quadratics in $y_m$ gives (with $c_0^{(K)} := c_0 \frac{K_{\mathrm{th}}^{(K)}(0, 0)}{K_{\mathrm{th}}(0, 0)}$ and $c_m' := (1-\delta) c_m$):
  $$
  \min_{y \in \mathcal{H}_j} \{\cdots\} \ge \frac{x_0^2}{\sqrt{j}} \, \widetilde\Phi_{\mu', L}^{(K)}(\tilde\lambda; g_L) - \frac{\tilde\lambda}{\delta\sqrt{n}} \frac{19^{-L}}{18} \|w\|^2 - O_{K, L, g_L}\!\left(\frac{\|w\|^2}{n}\right),
  $$
  where
  $$
  \widetilde\Phi_{\mu', L}^{(K)}(\tilde\lambda; g_L) := \sum_{m=-L+1}^{-1} \left(\frac{2 c_0^{(K)}}{\tilde\lambda} 19^{m/2} c_m' - \frac{(c_0^{(K)})^2}{\tilde\lambda^2} 19^m (c_m')^2\right) - \sum_{m=0}^{L} \left(1 - \frac{c_0^{(K)}}{\tilde\lambda} 19^{m/2} c_m'\right)^2 - \frac{(1-\delta) c_0^{(K)}}{\tilde\lambda} \int_{-\pi}^{\pi} \frac{|g_L(\phi)|^2}{\mu'(\phi)} \frac{d\phi}{2\pi}.
  $$

Combining this with Lemma 3.2, $A_j^T P_- A_j = R_-^{(K)} - \frac{1}{2\sqrt{j}} |v_0^{(K)}\rangle\langle v_0^{(K)}| + O_K(1/j)$ (where $(v_0^{(K)})_l = \sqrt{(1-q)q^l}\psi_l(0)$, so $\langle v_0^{(K)}, w \rangle = x_0$), we obtain the Loewner upper bound on $G_j(\tilde\lambda/\sqrt{n})$:
$$
G_j\!\left(\frac{\tilde\lambda}{\sqrt{n}}\right) \preceq \frac{\tau}{\tilde\lambda}\left[ R_-^{(K)} - \frac{1}{\sqrt{j}} \left(\frac{1}{2} + \widetilde\Phi_{\mu', L}^{(K)}(\tilde\lambda; g_L)\right) |v_0^{(K)}\rangle\langle v_0^{(K)}| + \frac{\tilde\lambda}{\delta\sqrt{n}} \frac{19^{-L}}{18} I_K \right] + O_{K, L, g_L}\!\left(\frac{1}{n}\right) I_K.
$$

### Cluster Trace Perturbation and Limit Passage

Let $\gamma^{(K, 1)} > \gamma^{(K, 2)} > \dots > \gamma^{(K, M)} > 0$ be the distinct eigenvalues of $R_-^{(K)}$ with multiplicities $m_1, \dots, m_M$ ($\sum_a m_a = K$) and spectral projections $P_a^{(K)}$. For each cluster $a$, pick a trigonometric polynomial $g_L^{(a)}$ supported on $B_L$ and evaluate the Loewner bound at $\tilde\lambda$ in a small neighborhood of $\tau \gamma^{(K, a)}$. By Weyl's monotonicity theorem and Kato's cluster trace perturbation formula (which requires no simplicity assumption on eigenvalues), the $m_a$ roots $\tilde\lambda_i$ belonging to cluster $a$ satisfy
$$
\sum_{i \in \mathrm{cluster}(a)} \tilde\lambda_i \le m_a \tau \gamma^{(K, a)} - \frac{\tau}{\sqrt{j}} \|P_a^{(K)} v_0^{(K)}\|^2 \left(\frac{1}{2} + \widetilde\Phi_{\mu', L}^{(K)}(\tau \gamma^{(K, a)}; g_L^{(a)})\right) + m_a \frac{\tau^2 \gamma^{(K, a)}}{\delta\sqrt{n}} \frac{19^{-L}}{18} + O\!\left(\frac{1}{n}\right).
$$
Summing over all clusters $a = 1, \dots, M$, dividing by $\sqrt{n}$, noting $\frac{1}{2}\operatorname{Tr}(R_j^{(K)}) = \sum_a m_a \gamma^{(K, a)} + O(q^{2j})$, $\sum_{i \in \mathrm{cluster}(a)} p_i^{(K)} = \frac{\|P_a^{(K)} v_0^{(K)}\|^2}{K_{\mathrm{th}}^{(K)}(0, 0)}$, and $\frac{K_{\mathrm{th}}^{(K)}(0, 0)}{\sqrt{j n}} = \frac{c_0}{n}\frac{K_{\mathrm{th}}^{(K)}(0, 0)}{K_{\mathrm{th}}(0, 0)}(1 + o(1))$ uniformly for $j \in \mathcal{J}_n$, we obtain
$$
\liminf_{\substack{n \to \infty \\ n \text{ even}}} \frac{n \beta_n}{h_n} \ge \tau c_0 \frac{K_{\mathrm{th}}^{(K)}(0, 0)}{K_{\mathrm{th}}(0, 0)} \sum_{k=0}^{K-1} p_k^{(K)}\!\left(\frac{1}{2} + \widetilde\Phi_{\mu', L}^{(K)}(\tau\gamma_k^{(K)}; g_L^{(k)})\right) - \frac{\tau^2}{2\delta}\frac{19^{-L}}{18} - \frac{19 \tau^2}{18\epsilon_0} q^K.
$$
Now take limits sequentially:
1. Let $L \to \infty$ (with $g_L^{(k)}$ approaching the exponentially decaying optimal Fenchel dual function of $\Phi_{\mu'}(\tau\gamma_k^{(K)})$ on the scaled measure $(1-\delta)\mu'$): $\widetilde\Phi_{\mu', L}^{(K)} \to \Phi_{(1-\delta)\mu'}^{(K)}(\tau\gamma_k^{(K)})$ and $19^{-L}/\delta \to 0$.
2. Let $\delta \downarrow 0$ (continuous in $1-\delta > 0$ at fixed $K$): the RHS converges to $F(\mu, \tau; R_-^{(K)}) - \frac{19\tau^2}{18\epsilon_0} q^K$.
3. Let $K \to \infty$: applying Proposition 4.2 to the finite-rank operator $R_-^{(K)}$ with any fixed finite witness $\{\tilde u_m\}_{m \in B_{L_0}} \subset L^2(-\infty, 0)$ yields a finite sum whose terms converge directly to the $R_-$-evaluation as $K \to \infty$ (since $R_-^{(K)} \to R_-$ strongly and $g^{(K)} \to g$ in $L^2(-\infty, 0)$). Taking the supremum over $L_0$ and $\{\tilde u_m\}$ proves $\liminf_{K \to \infty} F(\mu, \tau; R_-^{(K)}) \ge F(\mu, \tau)$.

Hence $\liminf_{n \text{ even}} n\beta_n / h_n \ge F(\mu, \tau)$ for every continuous $\mu > 0$ and $\tau > 0$. Taking the supremum gives
$$
\liminf_{\substack{n \to \infty \\ n \text{ even}}} \frac{n \beta_n}{h_n} \ge L_{\mathrm{dual}} = L_*. \qquad \square
$$

---

## 6. Proof of the Asymptotic Upper Bound ($\limsup_{n \text{ even}} n\beta_n / h_n \le L_*$)

Fix any $\epsilon > 0$. We construct an explicit sequence of valid projections $M_n = \bigoplus_{j \in \mathcal{J}_n} M_{n, j} \otimes I_{\mathcal{K}_j}$ satisfying $\operatorname{Tr}(M_n \rho^{\otimes n}) \ge \frac{1}{2}$ and $\sup_{\sigma \in \mathcal{C}} \frac{n}{h_n} \operatorname{Tr}(M_n \sigma^{\otimes n}) \le L_* + \epsilon$ for all sufficiently large even $n$.

### Step 1: Parameter Selection (Strict Dependency Order)

1. By Theorem 2(1) ($L_{\mathrm{prim}} = L_*$) and the strict Slater point $h^{\mathrm{Slater}}$ (taking a convex combination $(1 - \theta) h^{\mathrm{opt}} + \theta h^{\mathrm{Slater}}$ for small $\theta > 0$), choose a strictly feasible continuum witness $h \in \mathcal{H}_{\mathrm{prim}}$ with $\mathcal{G}(h) \le -2\eta K_{\mathrm{th}}(0, 0)$ ($\eta > 0$) and $\sup_\phi \frac{c_0^2}{K_{\mathrm{th}}(0, 0)}\|\sum_m 19^{m/2} e^{-i\phi m} h_m\|_2^2 \le L_* + \frac{\epsilon}{8}$.
2. Choose a fixed integer $d_0 \ge 1$ large enough that the polynomial graph-projection null-power loss constant of `predictor.md` (with $q' = \frac{1}{5} > q = \frac{1}{19}$) satisfies
   $$
   C_{\mathrm{pred}} \sum_{s \ge 0} \Big[(q/q')^{d_0 + s + 1} + (d_0 + s + 1)^2 q^{d_0 + s + 1}\Big] \le \frac{\eta c_0}{4}.
   $$
   Notice this choice of $d_0$ depends ONLY on $\eta$, not on $s_0$ or $K_0$.
3. Given $d_0, \epsilon, \eta$, choose fixed integers $s_0, M_0 \ge 1$ large enough that:
   - On the far-left strip $B_1 := \{-L_n + 1, \dots, -s_0\}$ (with $L_n := \lceil \log n \rceil$), the uniform false-acceptance bound constant satisfies $C_{\mathrm{FA}} (d_0 + 1) 19^{-s_0 / 2} \le \min\!\big(\frac{\epsilon}{16(\sqrt{L_*} + 1)}, \sqrt{\frac{\epsilon}{16}}\big)$;
   - Truncating $h$ to the fixed finite core $B_2 := \{-s_0 + 1, \dots, M_0\}$ (dropping $m \le -s_0$ and $m > M_0$) satisfies
     $$
     \frac{1}{2} K_{\mathrm{th}}(0, 0) + \sum_{m = -s_0 + 1}^{-1} Q_-(h_m) + \sum_{m=0}^{M_0} \big(\langle h_m, R_- h_m \rangle - 2\langle g, h_m \rangle\big) \le -\frac{3}{2}\eta K_{\mathrm{th}}(0, 0),
     $$
     $$
     \sup_{\phi \in [-\pi, \pi]} \frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \left\|\sum_{m = -s_0 + 1}^{M_0} 19^{m/2} e^{-i\phi m} h_m\right\|_{L^2(-\infty, 0)}^2 \le L_* + \frac{\epsilon}{4}.
     $$
4. Finally, by density of $\operatorname{span}\{P_-\psi_l : l \ge 0\}$ in $L^2(-\infty, 0)$, choose a fixed integer $K_0 \ge 1$ and finite coefficients $\{a_{m, l}\}_{m \in B_2,\ 0 \le l < K_0}$ such that $\tilde h_m := \sum_{l=0}^{K_0 - 1} a_{m, l} P_- \psi_l$ still satisfies the two core inequalities above with $-\eta K_{\mathrm{th}}(0, 0)$ and $L_* + \frac{\epsilon}{3}$, respectively.

### Step 2: Explicit Double-Graph Projection $M_{n, j}$ on Typical Spin Sectors $j \in \mathcal{J}_n$

For each $j \in \mathcal{J}_n$, set $L_n := \lceil \log n \rceil$ and partition $\{-j, \dots, j\}$ into $A := \{-j, \dots, -L_n\}$, $B_1 := \{-L_n + 1, \dots, -s_0\}$, $B_2 := \{-s_0 + 1, \dots, M_0\}$, and $C := \{M_0 + 1, \dots, j\}$.

1. **Tail Graph Subspace $\mathcal{G}_1 \subset \ell^2(A \cup B_1)$:** Using the exact polynomial extrapolation construction of `predictor.md` on the integer interval $[-L_n - \lfloor\sqrt{j}\rfloor, -L_n] \subset A$, construct the linear map $L_1 : \ell^2(A) \to \ell^2(B_1)$ whose row $l_s$ at site $m = -s_0 - s$ ($0 \le s < L_n - s_0$) reproduces $l_s(u_{j, k}|_A) = u_{j, k}(-s_0 - s)$ for all $0 \le k \le d_0 + s$ and obeys $\|l_s\|^2 \le C_1 (d_0 + s + 1)^2 / \sqrt{j}$ for all large $n$. Let $\mathcal{G}_1 := \{(x, L_1 x) : x \in \ell^2(A)\} \subset \ell^2(A \cup B_1)$ and let $P_1 := P_{\mathcal{G}_1}$ be its orthogonal projection. By the exact calculation of `predictor.md` and Step 1(2):
   $$
   \operatorname{Tr}\!\big((P_{A \cup B_1} - P_1) R_j^{\mathrm{norm}}\big) \le \frac{\eta c_0}{4\sqrt{n}} \qquad \text{(for all large } n\text{)}.
   $$
   Moreover, the diagonal entries of $P_1$ satisfy $(P_1)_{m, m} \le \|l_s\|^2 \le C_1 (d_0 + s + 1)^2 / \sqrt{j}$ on $B_1$ and $(P_1)_{m, m} \le 1$ on $A$.

2. **Core Graph Subspace $\mathcal{W}_j \subset \mathcal{G}_1 \oplus \ell^2(B_2)$:** For each $m \in B_2$, define the discrete vector
   $$
   |h_{j, m}\rangle := \sum_{l=0}^{K_0 - 1} a_{m, l} \, P_1 |u_{j, l}\rangle \in \mathcal{G}_1,
   $$
   and define the finite-rank linear map $L_2 : \mathcal{G}_1 \to \ell^2(B_2)$ by $(L_2 x)(m) := j^{-1/4} \langle h_{j, m}, x \rangle$. Define $M_{n, j}$ to be the orthogonal projection onto the graph $\mathcal{W}_j := \{(x, L_2 x, 0) : x \in \mathcal{G}_1\} \subset \mathcal{G}_1 \oplus \ell^2(B_2) \oplus \ell^2(C)$. For $j \notin \mathcal{J}_n$, set $M_{n, j} := 0$. Clearly $0 \preceq M_n \preceq I$.

### Step 3: Verification of Null Power ($\operatorname{Tr}(M_n \rho^{\otimes n}) \ge 1/2$)

On $\mathcal{G}_1 \oplus \ell^2(B_2)$, the orthogonal projection $M_{n, j}$ has the exact block form
$$
M_{n, j} = \begin{pmatrix} (I_{\mathcal{G}_1} + L_2^* L_2)^{-1} & (I_{\mathcal{G}_1} + L_2^* L_2)^{-1} L_2^* \\ L_2 (I_{\mathcal{G}_1} + L_2^* L_2)^{-1} & L_2 (I_{\mathcal{G}_1} + L_2^* L_2)^{-1} L_2^* \end{pmatrix},
$$
where $L_2^* L_2 = j^{-1/2} \sum_{m \in B_2} |h_{j, m}\rangle\langle h_{j, m}|$ has operator norm $O_{K_0, s_0, M_0}(j^{-1/2})$. Without modifying $d_0$, observe that for every $0 \le l < K_0$, the extrapolation row $l_s$ reproduces $u_{j, l}(-s_0 - s)$ **identically** whenever $d_0 + s \ge l$, so $u_{j, l}|_{A \cup B_1} - (u_{j, l}|_A, L_1(u_{j, l}|_A))$ is supported on at most $K_0$ fixed sites $m \in \{-s_0 - K_0 + 1, \dots, -s_0\} \subset B_1$, on each of which $|u_{j, l}(m)| = O_l(j^{-1/4})$ and $|(L_1 u_{j, l}|_A)(m)| \le \|l_s\|_2 \|u_{j, l}\|_2 = O_{K_0}(j^{-1/4})$. Since $(u_{j, l}|_A, L_1(u_{j, l}|_A)) \in \mathcal{G}_1$, the orthogonal projection distance obeys $\|(P_{A \cup B_1} - P_1) u_{j, l}\|_2 \le O_{K_0}(j^{-1/4})$ (preserving the strict non-circular parameter order $d_0 \to (s_0, M_0) \to K_0$ of Step 1). Furthermore, $\|R_j^{\mathrm{norm}}|j, m\rangle\|_2 \le \sqrt{(R_j^{\mathrm{norm}})_{m, m}} = O(j^{-1/4})$ for every $m \in B_2$, so $j^{1/4}|\langle (P_{A \cup B_1} - P_1) u_{j, l}, R_j^{\mathrm{norm}}|j, m\rangle| \le O_{K_0}(j^{-1/4})$. Combining this with Lemma 3.1 and Lemma 3.2 (removing only $s_0 - 1$ boundary sites from $P_-$ changes the Gram matrix by $O(s_0/\sqrt{j})$):
$$
\langle h_{j, m}, h_{j, m'} \rangle = \langle \tilde h_m, \tilde h_{m'} \rangle_{L^2(-\infty, 0)} + O(j^{-1/4}), \qquad \langle h_{j, m}, R_j^{\mathrm{norm}} h_{j, m} \rangle = \langle \tilde h_m, R_- \tilde h_m \rangle + O(j^{-1/4}),
$$
and $j^{1/4} \langle h_{j, m}, R_j^{\mathrm{norm}} | j, m \rangle = \langle \tilde h_m, g \rangle_{L^2(-\infty, 0)} + O(j^{-1/4})$ uniformly for $j \in \mathcal{J}_n$ and $m \in B_2$. Expanding $(I + L_2^* L_2)^{-1} = I - L_2^* L_2 + O(1/j)$ and dropping the nonnegative bottom-right term $\operatorname{Tr}(L_2 (I + L_2^* L_2)^{-1} L_2^* R_{B_2}) \ge 0$ yields
$$
\begin{aligned}
\operatorname{Tr}(M_{n, j} R_j^{\mathrm{norm}}) &\ge \operatorname{Tr}(P_1 R_j^{\mathrm{norm}}) - \frac{1}{\sqrt{j}} \sum_{m \in B_2} \langle h_{j, m}, R_j^{\mathrm{norm}} h_{j, m} \rangle + \frac{2}{j^{1/4}} \sum_{m \in B_2} \langle h_{j, m}, R_j^{\mathrm{norm}} | j, m \rangle - O\!\left(\frac{1}{j}\right) \\
&= \operatorname{Tr}(P_{A \cup B_1} R_j^{\mathrm{norm}}) - \frac{\eta c_0}{4\sqrt{n}} + \frac{1}{\sqrt{j}} \sum_{m \in B_2} \big(2\langle \tilde h_m, g \rangle - \langle \tilde h_m, R_- \tilde h_m \rangle\big) + o(n^{-1/2}).
\end{aligned}
$$
Since $\operatorname{Tr}(P_{A \cup B_1} R_j^{\mathrm{norm}}) = \frac{1}{2} - (s_0 - \frac{1}{2})\frac{c_0}{\sqrt{n}} + o(n^{-1/2})$ and $\frac{1}{\sqrt{j}} = \frac{c_0}{K_{\mathrm{th}}(0, 0)\sqrt{n}}(1 + o(1))$, combining terms gives
$$
\operatorname{Tr}(M_{n, j} R_j^{\mathrm{norm}}) \ge \frac{1}{2} - \frac{\eta c_0}{4\sqrt{n}} - \frac{c_0}{K_{\mathrm{th}}(0, 0)\sqrt{n}}\left[ \frac{1}{2} K_{\mathrm{th}}(0, 0) + \sum_{m=-s_0+1}^{-1} Q_-(\tilde h_m) + \sum_{m=0}^{M_0} \big(\langle \tilde h_m, R_- \tilde h_m \rangle - 2\langle \tilde h_m, g \rangle\big) \right] + o(n^{-1/2})
$$
$$
\ge \frac{1}{2} + \frac{3\eta c_0}{4\sqrt{n}} + o(n^{-1/2}) \ge \frac{1}{2} + \frac{\eta c_0}{2\sqrt{n}} \qquad (\forall\, j \in \mathcal{J}_n,\ \text{all large } n).
$$
Summing over $j \in \mathcal{J}_n$ and using Lemma 2.1(a) ($\sum_{j \in \mathcal{J}_n} P_{0.9}(j) \ge 1 - 4 n^{-16}$) yields
$$
\operatorname{Tr}(M_n \rho^{\otimes n}) \ge (1 - 4 n^{-16})\left(\frac{1}{2} + \frac{\eta c_0}{2\sqrt{n}}\right) > \frac{1}{2} \qquad \text{for all sufficiently large even } n.
$$

### Step 4: Uniform False-Acceptance Bound Over the Entire Cap $\mathcal{C}$

Let $\sigma \in \mathcal{C}$ be arbitrary, with $S := \sigma^{\otimes n}$. Let $P_{\mathrm{tail}} := \bigoplus_{j \in \mathcal{J}_n} P_1 \otimes I_{\mathcal{K}_j}$ and $P_{\mathrm{core}} := \bigoplus_{j \in \mathcal{J}_n} P_{B_2} \otimes I_{\mathcal{K}_j}$. Since $M_n$ is supported on $\operatorname{Ran}(P_{\mathrm{tail}}) \oplus \operatorname{Ran}(P_{\mathrm{core}})$ and obeys $P_{\mathrm{tail}} M_n P_{\mathrm{tail}} \preceq P_{\mathrm{tail}}$ and $P_{\mathrm{core}} M_n P_{\mathrm{core}} \preceq \bigoplus_{j \in \mathcal{J}_n} (L_2 L_2^*) \otimes I_{\mathcal{K}_j}$, the Hilbert–Schmidt triangle inequality applied to $M_n^{1/2}(P_{\mathrm{tail}} + P_{\mathrm{core}}) S^{1/2}$ yields
$$
\sqrt{\operatorname{Tr}(M_n S)} \le \sqrt{\operatorname{Tr}(P_{\mathrm{tail}} S)} + \sqrt{\sum_{j \in \mathcal{J}_n} \operatorname{Tr}\!\big((L_2 L_2^*) S_j|_{B_2}\big)},
$$
where $S_j$ denotes the Schur–Weyl spin-$j$ block traced over $\mathcal{K}_j$.

1. **Uniform Tail Bound ($\operatorname{Tr}(P_{\mathrm{tail}} S)$):** Within each multiplicity copy of $\mathcal{H}_j$, the $m$-count eigenspace is one-dimensional, so $\Pi_m P_{\mathrm{tail}} \Pi_m \preceq \kappa_m \Pi_m$ with $\kappa_m = C_1(d_0 + (-s_0 - m) + 1)^2 / \sqrt{n}$ on $B_1$ and $\kappa_m = 1$ on $A$. For every $\sigma \in \mathcal{C}$ and every $m \le -s_0 < 0$, the classical binomial count probability $\operatorname{Tr}(\Pi_m S) = \binom{n}{n/2+m} p^{n/2+m}(1-p)^{n/2-m}$ is strictly decreasing in $p \in [19/20, 1]$, hence bounded by $\frac{C_2 h_n}{\sqrt{n}} 19^m$. Applying the Hilbert–Schmidt triangle inequality over $m \le -s_0$ (exactly as in `predictor.md`):
   $$
   \sqrt{\frac{n}{h_n} \operatorname{Tr}(P_{\mathrm{tail}} S)} \le \sqrt{C_2}\left[\sum_{s=0}^{L_n - s_0 - 1} \sqrt{C_1}(d_0 + s + 1) 19^{-(s_0+s)/2} + n^{1/4} \sum_{m \le -L_n} 19^{m/2}\right] \le C_{\mathrm{FA}}(d_0 + 1) 19^{-s_0/2} + O(n^{1/4 - (\log 19)/2}),
   $$
   which by Step 1(3) is at most $\min\!\big(\frac{\epsilon}{16(\sqrt{L_*}+1)}, \sqrt{\frac{\epsilon}{16}}\big) + o(1)$ **uniformly over all $\sigma \in \mathcal{C}$** (including $p = 1$).

2. **Uniform Core Bound ($\sum_{j \in \mathcal{J}_n} \operatorname{Tr}((L_2 L_2^*) S_j|_{B_2})$):** If $p = 1$, $\sigma^{\otimes n} = |0\rangle\langle 0|^{\otimes n}$ lives exclusively at $m = +n/2 \notin B_2$, giving $0$. Assume $p \in [19/20, 1)$ with parameters $(p, s, \phi)$. Define $g_m(p) := \left(\frac{p}{19/20}\right)^{n/2+m}\left(\frac{1-p}{1/20}\right)^{n/2-m}$. For every $m \in B_2$ ($m \le M_0$) and $n \ge 50 M_0$, writing $\delta_p = p - \frac{19}{20} \ge 0$, $\log(1 + \frac{20}{19}\delta_p) \le \frac{20}{19}\delta_p$ and $\log(1 - 20\delta_p) \le -20\delta_p$ give
   $$
   \log g_m(p) \le \left(\frac{n}{2}+M_0\right)\frac{20}{19}\delta_p - \left(\frac{n}{2}-M_0\right)20\delta_p \le -9 n \delta_p.
   $$
   Note $\|L_2 L_2^*\| = O(j^{-1/2}) = O(n^{-1/2})$ and $\|R_{s, j}^{\mathrm{norm}}\| \le 1$. We split into three exhaustive cases:
   - *Case 1 ($|s - 0.9| > 12\sqrt{(\log n)/n}$):* For every $m \in B_2$, $g_m(p) \le 1$, so $\frac{n}{h_n}\operatorname{Tr}((L_2 L_2^*) S_j|_{B_2}) \le O(19^{M_0}\sqrt{n}) P_s(j)$. Summing over $j \in \mathcal{J}_n$ and applying Lemma 2.1(b) gives $\le O(19^{M_0} n^{1/2 - 16}) = O(n^{-15.5}) \to 0$.
   - *Case 2 ($|s - 0.9| \le 12\sqrt{(\log n)/n}$ and $p - \frac{19}{20} > \frac{2\log n}{n}$):* For every $m \in B_2$, $g_m(p) \le e^{-18\log n} = n^{-18}$. Summing over $j \in \mathcal{J}_n$ against $\sum_j P_s(j) \le 1$ gives $\le O(19^{M_0} n^{1/2 - 18}) = O(n^{-17.5}) \to 0$.
   - *Case 3 ($|s - 0.9| \le 12\sqrt{(\log n)/n}$ and $0 \le p - \frac{19}{20} \le \frac{2\log n}{n}$):* Here $\left(\frac{p(1-p)}{19/400}\right)^{n/2} \le 1$, $\left(\frac{p}{1-p}\right)^{m/2} = 19^{m/2}(1 + O(\frac{\log n}{n}))$ uniformly on $m \in B_2$, and by Lemma 3.3, $(R_{s, j}^{\mathrm{norm}})_{m, m'} = \frac{c_0}{\sqrt{n}}(1 + o(1))$ uniformly over $m, m' \in B_2$ and $j \in \mathcal{J}_n$. Since $(L_2 L_2^*)_{m, m'} = \frac{1}{\sqrt{j}}\langle h_{j, m}, h_{j, m'} \rangle = \frac{c_0}{K_{\mathrm{th}}(0, 0)\sqrt{n}}\langle \tilde h_m, \tilde h_{m'} \rangle_{L^2(-\infty, 0)} + o(n^{-1/2})$:
     $$
     \frac{n}{h_n} \operatorname{Tr}\!\big((L_2 L_2^*) S_j|_{B_2}\big) \le P_s(j) \cdot \left[\frac{c_0^2}{K_{\mathrm{th}}(0, 0)} \left\|\sum_{m \in B_2} 19^{m/2} e^{-i\phi m} \tilde h_m\right\|_{L^2(-\infty, 0)}^2 + o(1)\right] \le P_s(j) \left(L_* + \frac{\epsilon}{3} + o(1)\right).
     $$
     Summing over $j \in \mathcal{J}_n$ using $\sum_{j \in \mathcal{J}_n} P_s(j) \le 1$ bounds the core term by $L_* + \frac{\epsilon}{3} + o(1)$.

Combining the tail and core bounds in the triangle inequality yields, for all sufficiently large even $n$,
$$
\sup_{\sigma \in \mathcal{C}} \frac{n}{h_n} \operatorname{Tr}(M_n \sigma^{\otimes n}) \le \left(\sqrt{L_* + \frac{\epsilon}{3} + o(1)} + \min\!\left(\frac{\epsilon}{16(\sqrt{L_*}+1)}, \sqrt{\frac{\epsilon}{16}}\right) + o(1)\right)^2 \le L_* + \epsilon.
$$
Since $\epsilon > 0$ was arbitrary, $\limsup_{n \text{ even}} n\beta_n / h_n \le L_*$. Together with Section 5, this completes the proof of Theorem 1. $\square$

---

## 7. Numerical Verification Summary

All analytical identities, interval certifications, finite-$n$ convergence checks, and five adversarial negative controls are implemented in the standalone script `verify_all.py` (run via `python3 -I verify_all.py`, full output in `verification_output.txt`):

1. **Exact Finite-$n$ Identities & Two-Copy Benchmark:** Schur–Weyl tensor factorization verified to $< 10^{-13}$ on full $2^n \times 2^n$ spaces ($n = 2, 4$); exact $[P_-, J_x]$ commutator identity verified to $< 7 \times 10^{-15}$ and $O(1/j)$ Gram convergence confirmed across $j = 50, 100, 400, 1600$ (with $j \cdot \|G_{\mathrm{disc}} - (G_- - \frac{1}{2\sqrt{j}}\psi_0\psi_0^T)\|_\infty \to 0.0738$); two-copy benchmark reproduced as $\beta_2 = 0.020592784428426$ ($2\beta_2 / h_2 = 0.216766151878$).
2. **Rigorous `mpmath.iv` Interval Certification:** Certified strict bracket
   $$
   0.3367296557995251715523 < L_* < 0.3367296557995776632504 \qquad (\text{width } 5.25 \times 10^{-14}),
   $$
   with primal constraint certified $\le -1.74 \times 10^{-21} < 0$ and $\tau_* \approx 1.231003970330338$. Top eigenvalues and boundary weights of $R_-$: $\gamma_0 = 0.48986224$ ($p_0 = 0.96494350$), $\gamma_1 = 0.009943974$ ($p_1 = 0.034186481$), $\gamma_2 = 0.0001901275$ ($p_2 = 0.000850589$).
3. **Finite-$n$ Convergence & Explicit Graph-Projection Check:** Single-block general-$\phi$ values ($j = 80 \dots 1280$) peak near $0.3396$ at $j = 160$ and descend at rate $O(1/\sqrt{j})$ toward $L_* = 0.336730$; full multi-block dual lower bounds ($n = 20 \dots 320$) track the same curve; the explicit Section 6 double-graph projection $M_j$ achieves $\operatorname{Tr}(M_j R_j) > 0.5$ with $n_{\mathrm{eff}} \max_\phi \mathrm{FA} < 0.41$; off-shell spin weights $P_s(j \in \mathcal{J}_n)$ ($s \in \{0, 0.3, 0.6, 1\}$) and interior cap bounds $g_m(p) \le e^{-9 n(p - 19/20)}$ pass uniformly.
4. **Negative Controls (all 5 passed):** Under-powered primal witness rejected ($\mathcal{G} > 0$); uniform-phase prior strictly suboptimal ($L_{\mathrm{unif}} = 0.189459 \ll L_*$); unwindowed small-$j$ test fails against diagonal $s = 0$; corrupted dual witness gives strictly looser valid lower bound; corrupted boundary Hermite derivative caught by commutator check.
