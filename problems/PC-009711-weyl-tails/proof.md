# A logarithmic integral criterion for the planar Weyl coefficient (Partial Result)

Qingyun Qian · PC-9711

## Statement and Scope

We work within the nonpositive $L^1$ alternative in PC-9711: all potentials $V = -W$ with $0 \le W \in L^1(\mathbb{R}^2)$, setting $\mu = W\,dx$ and $\nu_R := \mathbf{1}_{\{|x|>R\}\cup\{W>R\}}\mu$. Define the anchored logarithmic kernel
$$
G(x,y)=\frac{\log_+|x|+\log_+|y|-\log|x-y|}{2\pi},
$$
whose values on null sets are immaterial, and define for $0 \le \nu \le \mu$ the extended nonnegative multiple integrals
$$
d_n(\nu)=\frac1{(n!)^2}\int
\left|\det[G(x_i,y_j)]_{i,j=1}^n\right|^2\,
d\nu^{\otimes n}(x)\,d\nu^{\otimes n}(y).
$$

**Theorem (Tail Determinant Equivalence).** *For every $0 \le W \in L^1(\mathbb{R}^2)$, the planar strong-coupling Weyl limit $s\,n(s; A_\mu) \to c := \mu(\mathbb{R}^2)/(4\pi)$ ($s = 1/\alpha \downarrow 0$) holds if and only if*
$$
\boxed{\displaystyle\lim_{R\to\infty}
\sup_{n=1,2,4,8,\ldots} n\,d_n(\nu_R)^{1/(2n)}=0.}
$$

**Scope and interpretation as a partial result.** As proved in Section 4, when finite, $d_n(\nu_R) = e_n(\lambda_1(C_R)^2, \lambda_2(C_R)^2, \dots)$ are the elementary symmetric functions of the squared eigenvalues of the tail Birman–Schwinger operator $C_R = A_{\nu_R}$, so $n\,d_n(\nu_R)^{1/(2n)}$ over $n = 2^k$ is quantitatively equivalent (within factor $2 e^{\pi/2}$) to the spectral weak-$\ell^1$ quasinorm $M(C_R) = \sup_{j \ge 1} j\,\lambda_j(C_R)$. Thus the theorem translates the Birman–Solomyak weak-$\ell^1$ tail vanishing condition $\lim_{R\to\infty}\sup_j j\lambda_j(C_R) = 0$ (whose necessity without angular regularity is established in Section 3) into a family of explicit $2n$-fold logarithmic integrals of $W$ without requiring any prior angular regularity or form closedness, **rather than** reducing it to an elementary single-variable function-space condition on $V$ (which remains open).

Comparison with **Theorem 1.1 of Laptev–Solomyak (`arXiv:1201.3074`)**: Laptev and Solomyak assume the nonradial mixed-norm hypothesis $V_{\mathrm{nrad}} \in L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))$ for some $p > 1$, under which the radial sequence space condition $\widehat{\mathfrak{z}}(G_V) \in \ell_{1,\infty}^\circ$ is both necessary and sufficient for Weyl's law (with excess controlled independently by the one-dimensional radial operator $M_{\alpha G_V}$). Here we drop $V_{\mathrm{nrad}} \in L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))$ completely at the price of unbounded-order multiple determinants $d_n(\nu_R)$ equivalence to $\sup_j j\lambda_j(C_R) \to 0$, while **Section 5** constructs a concrete nonradial family of potentials violating $V_{\mathrm{nrad}} \in L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))$ for **every** $p > 1$ (and violating local $L\log L$) on which Weyl's law is nevertheless characterized by the explicit sequence condition $j a_j \to 0$ with exact excess coefficient $c + L/(2\pi)$ when $j a_j \to L$.

## 1. Anchoring and finite counts

Write $\sigma$ for probability arclength on the unit circle. Take $D=\{u\in C_c^\infty:\int u\,d\sigma=0\}$ and its Hilbert completion $H$ for the norm $\|\nabla u\|_2$. On each disk of radius $L>1$ the local $H^1$ norm is bounded by a constant depending on $L$ times this norm. Indeed subtract the disk mean, use Poincaré and the interior trace bound on the circle, then recover the constant by the zero circle average. Thus elements have consistent local representatives. Restricting the problem's test space to $D$ costs at most one dimension.

For any $0\le\nu\le\mu$, evaluation $J_\nu:D\to L^2(\nu)$ is closable. Convergence to zero in energy yields a subsequence converging almost everywhere locally and then on the plane by diagonal selection. Absolute continuity forces any $L^2(\nu)$ limit to vanish.

Suppose the positive index of $\|J_\nu u\|^2-s\|u\|_H^2$ on $D$ is finite for each $s>0$. For each such $s$, take a maximal positive subspace and its orthogonal complement in $D$ for this difference form. The complement has finite codimension and on it $\|J_\nu u\|\le\sqrt{s}\|u\|_H$. Its closure in $H$ still has finite codimension and lies in the domain of the closed extension by the bound. This domain contains $D$, so its image in the finite-dimensional quotient is dense and hence full. The closed extension is therefore everywhere defined and bounded. For arbitrarily small $s$ the complement bound now approximates it in operator norm by finite-rank maps, by projecting away the closed complement. Thus $J_\nu$ is compact.

Whenever $J_\nu$ extends compactly put $A_\nu=J_\nu^*J_\nu$ and $n(s;A)=\#\{\lambda_j(A)>s\}$. The positive index on $D$ is then $n(s;A_\nu)$ by density, since strict positivity persists under small perturbations of a finite basis. In particular a finite Weyl limit gives compactness for $\mu$ by monotonicity of the count and
$s\,n(s;A_\mu)\to c=\mu(\mathbb R^2)/(4\pi)$ as $s=1/\alpha\downarrow0$. This argument uses only the stated variational definition.

## 2. Bounded cores

For a bounded density $F\ge0$ supported on a square $Q$, compactness follows by local compact Sobolev embedding. The index on $D$ lies between the Dirichlet index on $Q$ minus one and the Neumann index on $Q$ for the form $\int F|u|^2-s\int|\nabla u|^2$. Use compactly supported approximation and the circle constraint for the lower bound. For the upper bound restriction is injective on a positive space and discards only gradient cost. Both square indices have leading term $\int F/(4\pi s)$ with error $o(1/s)$.

Here are details for measurable $F$. Square step densities have this formula by Dirichlet and Neumann bracketing on a uniform partition and the elementary quadrant lattice count for each square (including the Neumann constant). For any $E\ge0$ in $L^2(Q)$ the Neumann index is bounded by
$1+C|Q|^{1/2}\|E\|_2/s$. Subdivide a square $S$ into four while $C_0 |S|^{1/2}\|E\|_{2,S}>s$. Each leaf needs only one zero-mean constraint by the rescaled two-dimensional inequality
$\|u\|_{4,S}^2\le C_0 |S|^{1/2}\int_S|\nabla u|^2$ for zero-mean functions. With $a=C_0|Q|^{1/2}\|E\|_2/s$, the number of splits at level $k$ is at most $\min(4^k,4^{-k}a^2)$ by summing the squares of the splitting tests. These bounds sum to $O(a)$, and the subdivision stops. Now approximate $F$ in $L^2$ by nonnegative mesh averages $F_0$. Bound the index for $F$ at $s$ by those for $F_0$ at $(1-\delta)s$ and $|F-F_0|$ at $\delta s$ added together, by intersecting nonpositive subspaces. Interchange $F,F_0$ for the reverse comparison at $(1+\delta)s$. Send the approximation error to zero then $\delta$ to zero. This proves the formula.

In particular for $B_R=A_{\mu-\nu_R}$ we have $s\,n(s;B_R)\to b_R=(\mu-\nu_R)(\mathbb R^2)/(4\pi)$ and $b_R\uparrow c$.

## 3. Why the tail must disappear, including noncommuting tails

Write $M(T)=\sup_{s>0}s\,n(s;T)=\sup_j j\lambda_j(T)$ for positive compact operators. We first show the equivalent condition that for all large $R$ the tail embeddings extend compactly and $M(C_R)\to0$ for $C_R=A_{\nu_R}$. Sufficiency follows from $A=A_\mu=B_R+C_R$ (compact by combining the disjoint embeddings) and

$$
n(s;B_R)\le n(s;A)\le n((1-\delta)s;B_R)+n(\delta s;C_R).
$$

Take the small-$s$ limits, then $R\to\infty$, then $\delta\downarrow0$.

Conversely the Weyl limit implies compactness as in Section 1 and $M(A)<\infty$. Restriction gives compact tail embeddings. Fix $R$, write $B=B_R,C=C_R$ and $T_t=B+tC$. All are Hilbert–Schmidt since $0\le T_t,C\le A$ for $0\le t\le1$. Set $f(u)=u^2/(1+u)^2$, $f_s(x)=f(x/s)$. Layer integration gives

$$
s\,\mathrm{Tr}\, f_s(A)=\int_0^\infty f'(u)s\,n(su;A)\,du\longrightarrow c
$$

by domination with $M(A) f'(u)/u$ and $\int f'(u)/u\,du=1$ on the positive half-line. Likewise for $B$ with limit $b_R$. Moreover

$$
\frac{d}{dt}\mathrm{Tr}\, f_s(T_t)=\mathrm{Tr}\big(f_s'(T_t) C\big)\ge0 .
$$

Indeed differentiate $T_t(T_t+sI)^{-1}$ in Hilbert–Schmidt norm by the resolvent identity. Its derivative is $s(T_t+sI)^{-1}C(T_t+sI)^{-1}$. Differentiate its squared norm and cycle the trace. Positivity follows in the eigenbasis of $T_t$.

For $1/2\le t\le1$, put $P=1_{(s,\infty)}(C)$, $Q=1_{[0,s/4)}(T_t)$. Since $T_t\ge(s/2)P$, we have $QPQ\le Q/2$ and $\mathrm{Tr}(PQ)\le\mathrm{rank}(P)/2$ by rank. The space above $Ks$ for $T_t$, with $K>1$, has dimension at most $n(Ks;A)$. On the remaining window $[s/4,Ks]$, $f_s'\ge m_K/s$ with $m_K=\min_{[1/4,K]}f'>0$. Using $C\ge sP$, the derivative is at least

$$
m_K\big(n(s;C)/2-n(Ks;A)\big).
$$

Integrate over the last half of the path, multiply by $s$, and take upper limits. Hence

$$
\limsup_{s\downarrow0}s\,n(s;C_R)
\le 4(c-b_R)/m_K+2c/K .
$$

First take $R\to\infty$, then $K\to\infty$. This controls all small $s$ uniformly beyond a fixed large $R_0$ because $C_R\le C_{R_0}$. For the remaining $s$ use $\|C_R\|\to0$ since tail restriction tends strongly to zero on $L^2(\mu)$ and $J_\mu$ is compact. This proves the required uniform assertion.

## 4. Rewriting the weak-$\ell^1$ tail test as multiple logarithmic determinants

First let $\nu$ be a bounded compactly supported measure ($\operatorname{supp}\nu \subset B(0, R_0)$, density $\le M_0$). Because the circle mean of $\log|x-y|$ for $x \in \mathbb{S}^1$ is $\log_+|y|$, we have $\int_{\mathbb{S}^1} G(x, y)\,d\sigma(x) = 0$ identically, and $-\Delta_x G(x, y) = \delta_y - \sigma$ in $\mathcal{D}'(\mathbb{R}^2)$. Fix any bounded measurable function $h \in L^\infty(\nu)$ and set $v(x) := \int G(x, y) h(y)\,d\nu(y)$. Locally, $|x-y|^{-1} * |h\nu| \in L^2_{\mathrm{loc}}(\mathbb{R}^2)$ (Young's inequality against compactly supported $L^\infty$), so $v \in H^1_{\mathrm{loc}}(\mathbb{R}^2)$ with $\int_{\mathbb{S}^1} v\,d\sigma = 0$. For $|x| \ge \max(2 R_0, 1)$ and $|y| \le R_0$, the circle-mean anchor cancels the logarithmic growth of the fundamental solution: $2\pi G(x, y) = \log_+|y| + \log\frac{|x|}{|x - y|}$, where $|\log\frac{|x|}{|x-y|}| \le \log\frac{1}{1 - |y|/|x|} \le \frac{2|y|}{|x|} = O(|y|/|x|)$ and $|\log_+|y|| \le \log_+ R_0$, while $2\pi |\nabla_x G(x, y)| = \bigl|\frac{x}{|x|^2} - \frac{x-y}{|x-y|^2}\bigr| = O(|y|/|x|^2)$. Hence $v \in L^\infty(\mathbb{R}^2)$ unconditionally with $|\nabla v(x)| = O(|x|^{-2}) \in L^2(\mathbb{R}^2)$. Define the logarithmic cutoff $\chi_L(x) := \min\bigl(1, \max(0, 2 - \frac{\log_+|x|}{\log L})\bigr)$ for $L > e$, supported in $B(0, L^2)$ and equal to $1$ on $B(0, L)$: then $\|\nabla \chi_L\|_2^2 = 2\pi \int_L^{L^2} (r\log L)^{-2} r\,dr = \frac{2\pi}{\log L} \to 0$, so $\|\nabla(\chi_L v) - \nabla v\|_2 \le \|(1-\chi_L)\nabla v\|_2 + \|v\|_\infty\|\nabla\chi_L\|_2 \to 0$. Subtracting $\bigl(\int_{\mathbb{S}^1}\chi_L v\,d\sigma\bigr)\varphi_0$ (for a fixed $\varphi_0 \in C_c^\infty(\mathbb{R}^2)$ with $\int_{\mathbb{S}^1}\varphi_0\,d\sigma = 1$, noting $\int_{\mathbb{S}^1}\chi_L v\,d\sigma = 0$ once $L > 1$) and mollifying produces a sequence $u_m \in D$ converging to $v$ in $H$, so $v \in H$ with $\langle u, v \rangle_H = \int \nabla u \cdot \nabla v\,dx = \int u\,h\,d\nu = \langle J_\nu u, h \rangle_{L^2(\nu)}$ for all $u \in D$, hence all $u \in H$ by density. Consequently $J_\nu^* h = v$, and since $J_\nu$ on $H^1_{\mathrm{loc}}$-continuous elements is point-evaluation on bounded $\nu$, $(J_\nu J_\nu^* h)(x) = \int G(x, y)h(y)\,d\nu(y)$ for $\nu$-a.e. $x$.

Now let $\nu = \mathbf{1}_E \mu$ be an **arbitrary (possibly unbounded, non-compactly supported)** submeasure of $\mu = W\,dx$ ($W \in L^1(\mathbb{R}^2)$). Exhaust $\mathbb{R}^2$ by the bounded cores $E_k := \{x \in \mathbb{R}^2 : |x| \le k,\, W(x) \le k\}$ ($k \in \mathbb{N}$), write $\nu_k := \mathbf{1}_{E_k}\nu$ and $P_k f := \mathbf{1}_{E_k} f$ for the orthogonal projections on $L^2(\nu)$ satisfying $P_k \uparrow \mathbf{1}_{L^2(\nu)}$ strongly. For every $u \in D$, $P_k J_\nu u = J_{\nu_k} u$ (identifying $L^2(\nu_k) = \operatorname{Ran} P_k \subseteq L^2(\nu)$), and the bounded-core identity above gives $J_{\nu_k} J_{\nu_k}^* f(x) = \mathbf{1}_{E_k}(x)\int_{E_k} G(x, y)f(y)\,d\nu(y)$ for all $f \in L^2(\nu_k)$.

We verify both directions needed to identify $J_\nu J_\nu^*$ with the integral operator $K_G$ of kernel $G$ on $L^2(\nu)$:

1. **($J_\nu$ compact with $M(A_\nu) < \infty \implies d_1(\nu) < \infty$ and $J_\nu J_\nu^* = K_G$):** Because $J_\nu : H \to L^2(\nu)$ is bounded and compact, $P_k J_\nu : H \to L^2(\nu_k)$ extends $J_{\nu_k}$ boundedly by $H$-continuity (`P_k J_\nu = J_{\nu_k}` on $H$ since it holds on the dense subspace $D$), so $J_{\nu_k}^* = J_\nu^* P_k$ on $L^2(\nu_k)$ and therefore
   $$
   P_k (J_\nu J_\nu^*) P_k = J_{\nu_k} J_{\nu_k}^* \qquad \text{on } L^2(\nu).
   $$
   Since $T := J_\nu J_\nu^*$ and $A_\nu = J_\nu^* J_\nu$ share identical nonzero eigenvalues $\lambda_j$, the assumption $M(A_\nu) < \infty$ implies $\lambda_j \le M/j$, hence $\|T\|_{\mathrm{HS}}^2 = \sum_{j \ge 1}\lambda_j^2 \le \frac{\pi^2}{6} M^2 < \infty$. Thus $T$ is a Hilbert–Schmidt operator on $L^2(\nu)$ represented by a unique kernel $K_T \in L^2(\nu \otimes \nu)$. Compression $P_k T P_k = J_{\nu_k} J_{\nu_k}^*$ means $\mathbf{1}_{E_k}(x)\mathbf{1}_{E_k}(y) K_T(x, y) = \mathbf{1}_{E_k}(x)\mathbf{1}_{E_k}(y) G(x, y)$ $(\nu\otimes\nu)$-a.e. for every $k \in \mathbb{N}$. Since $E_k \times E_k \uparrow \mathbb{R}^2 \times \mathbb{R}^2$, we obtain $K_T = G$ $(\nu\otimes\nu)$-a.e., hence $G \in L^2(\nu \otimes \nu)$ with $d_1(\nu) = \iint |G|^2\,d\nu\,d\nu = \|T\|_{\mathrm{HS}}^2 < \infty$ and $J_\nu J_\nu^* = K_G$.

2. **($d_1(\nu) < \infty \implies J_\nu$ extends compactly and $J_\nu J_\nu^* = K_G$):** When $d_1(\nu) = \iint |G(x,y)|^2\,d\nu(x)\,d\nu(y) < \infty$, $G$ defines a self-adjoint Hilbert–Schmidt operator $K_G : L^2(\nu) \to L^2(\nu)$ whose restriction to $L^2(\nu_k)$ is $P_k K_G P_k = J_{\nu_k} J_{\nu_k}^*$. Therefore, for every $u \in D$ and every $k \in \mathbb{N}$, duality with $\mathbf{1}_{E_k} u$ gives
   $$
   \int_{E_k} |u|^2\,d\nu = \|J_{\nu_k} u\|_{L^2(\nu_k)}^2 \le \|J_{\nu_k}\|_{\mathrm{op}}^2 \|u\|_H^2 = \|J_{\nu_k} J_{\nu_k}^*\|_{\mathrm{op}}\|u\|_H^2 = \|P_k K_G P_k\|_{\mathrm{op}}\|u\|_H^2 \le \|K_G\|_{\mathrm{op}}\|u\|_H^2.
   $$
   Letting $k \to \infty$ by monotone convergence yields $\|J_\nu u\|_{L^2(\nu)}^2 \le \|K_G\|_{\mathrm{op}}\|u\|_H^2$ for all $u \in D$, so $J_\nu$ extends uniquely to a bounded operator $J_\nu : H \to L^2(\nu)$ satisfying $P_k J_\nu = J_{\nu_k}$ on $H$ (by density of $D$). For every $f, g \in L^2(\nu)$, strong convergence $P_k \to \mathbf{1}$ gives
   $$
   \langle J_\nu J_\nu^* f, g \rangle_{L^2(\nu)} = \lim_{k\to\infty} \langle P_k J_\nu J_\nu^* P_k f, g \rangle = \lim_{k\to\infty} \langle J_{\nu_k} J_{\nu_k}^* f, g \rangle = \lim_{k\to\infty} \langle P_k K_G P_k f, g \rangle = \langle K_G f, g \rangle_{L^2(\nu)},
   $$
   so $J_\nu J_\nu^* = K_G$ identically on $L^2(\nu)$. Because $K_G$ is Hilbert–Schmidt (hence compact), $J_\nu$ itself is compact.

In either case the nonzero eigenvalues $\lambda_j$ of the positive Hilbert–Schmidt operator $K_G = J_\nu J_\nu^*$ coincide with those of $A_\nu = J_\nu^* J_\nu$, and $d_n(\nu) = e_n(\lambda_1^2, \lambda_2^2, \ldots)$ is the $n$-th elementary symmetric function of their squares. Indeed, expanding $G$ in the orthonormal $L^2(\nu)$-eigenbasis $\{\psi_j\}$ of $K_G$, $G^{(N)}(x,y) = \sum_{j=1}^N \lambda_j \psi_j(x)\overline{\psi_j(y)}$ converges to $G$ in $L^2(\nu \otimes \nu)$; by Cauchy–Binet, $\frac{1}{n!}\det[G^{(N)}(x_a,y_b)] = \sum_{1 \le j_1 < \cdots < j_n \le N} \lambda_{j_1}\cdots\lambda_{j_n}\,\Psi_{\mathbf{j}}(x)\overline{\Psi_{\mathbf{j}}(y)}$ with orthonormal $L^2(\nu^{\otimes n})$ Slater determinants $\Psi_{\mathbf{j}}$, whose squared $L^2(\nu^{\otimes n}\otimes\nu^{\otimes n})$ norm equals $\sum_{1 \le j_1 < \cdots < j_n \le N}\lambda_{j_1}^2\cdots\lambda_{j_n}^2$, and passing $N \to \infty$ in $L^2$ by multilinearity (since permutation terms split into products of independent $2$-variable $L^2(\nu\otimes\nu)$ factors converging to $G$) proves $d_n(\nu) = e_n(\lambda_1^2, \lambda_2^2, \ldots)$ cleanly.

With $M=M(A_\nu)$ finite, $\lambda_j\le M/j$. For $M>0$ use the coefficient of degree $n$ in the product with these squared bounds. At argument $(n/M)^2$ its log is at most
$\sum_{j\ge1}\log(1+n^2/j^2)\le\int_0^\infty\log(1+n^2/x^2)\,dx=\pi n$
by integration by parts. Therefore $n d_n^{1/(2n)}\le e^{\pi/2}M$, also true for $M=0$. Conversely $d_n\ge\lambda_n^{2n}$, and the preceding dyadic index for any $j$ is greater than $j/2$. Hence the supremum in the theorem controls $M$ to factor two. Applying both implications to the tails $\nu_R$ proves the theorem.

## 5. A sharp family of singular nonradial examples

For $j\ge3$ put $m_j=e^{-j^2}$, $z_j=(1+2^{-j},0)$, $r_j=\exp(-a_j/m_j)$ where $a_j>0$ decreases to zero and $r_j\le 2^{-j-6}$. On the disk of center $z_j$ and radius $r_j$ use constant density $m_j/(\pi r_j^2)$ and use zero elsewhere. Then

* the Weyl formula holds **exactly when** $j a_j\to0$,
* if $j a_j\to L<\infty$, the limiting coefficient is $c+L/(2\pi)$.

To see this, use the unitary rescaling $U_{\mathrm{res}} : \bigoplus_{j \ge 3} L^2(\mathbb{D}, d\lambda_1) \to L^2(\nu)$ (where $\mathbb{D} = \{u \in \mathbb{C} : |u| < 1\}$ and $d\lambda_1(u) = d^2 u / \pi$ is normalized Lebesgue measure on $\mathbb{D}$) given on block $j$ by $(U_{\mathrm{res}} f)(z_j + r_j u) := m_j^{-1/2} f_j(u)$. Since $\operatorname{supp}(\nu) \subset B(0, 2)$, subtracting the two anchor terms $(x,y) \mapsto \frac{1}{2\pi}(\log_+|x| + \log_+|y|)$ removes a bounded rank-$2$ perturbation (having trace norm, hence no effect on boundedness, compactness, or the Weyl/excess coefficients). On the remaining kernel $-\frac{1}{2\pi}\log|x-y|$, the unitary conjugate $T := U_{\mathrm{res}}^* K_{-\frac{1}{2\pi}\log} U_{\mathrm{res}}$ has block entries $T_{ij} : L^2(\mathbb{D}, d\lambda_1) \to L^2(\mathbb{D}, d\lambda_1)$ with kernels ($i, j \ge 3$):
$$
k_{ij}(u, v) = -\frac{\sqrt{m_i m_j}}{2\pi}\log\bigl|(z_i - z_j) + r_i u - r_j v\bigr|.
$$
On the diagonal ($i = j$), $-\log|r_j(u-v)| = a_j/m_j - \log|u-v|$ multiplies out to $T_{jj} = \frac{a_j}{2\pi} P_0 + m_j U$, where $P_0 = |\mathbf{1}\rangle\langle\mathbf{1}|$ projects onto constants ($\|\mathbf{1}\|_{L^2(\mathbb{D}, d\lambda_1)} = 1$) and $U$ has kernel $-\frac{1}{2\pi}\log|u-v|$ on the unit disk. Applying Sections 2 and 4 on the bounded disk $\mathbb{D}$ (against the unchanged unit-circle anchor) shows $U \ge 0$ with $M(U) < \infty$.

For every off-diagonal pair $i \ne j$ ($i, j \ge 3$), write $w_{ij} := z_i - z_j = 2^{-i} - 2^{-j} \in \mathbb{R} \setminus \{0\}$. Then $|w_{ij}| \ge 2^{-\min(i,j)} - 2^{-\min(i,j)-1} = 2^{-\min(i,j)-1}$ and $|w_{ij}| < 1$, so
$$
0 < -\log|w_{ij}| \le \bigl(\min(i,j) + 1\bigr)\log 2 \le (1 + i + j)\log 2, \qquad \rho_{ij} := \frac{r_i + r_j}{|w_{ij}|} \le \frac{2^{-i-6} + 2^{-j-6}}{2^{-\min(i,j)-1}} \le \frac{1}{16} < \frac{1}{2}.
$$
Expanding $-\log|w_{ij} + r_i u - r_j v| = -\log|w_{ij}| + \operatorname{Re}\sum_{k=1}^\infty \frac{(-1)^k}{k}\bigl(\frac{r_i u - r_j v}{w_{ij}}\bigr)^k$ uniformly for $(u,v) \in \mathbb{D}\times\mathbb{D}$ splits $T_{ij} = T_{ij}^{(0)} + \sum_{k=1}^\infty T_{ij}^{(k)}$:
- **Constant term ($k = 0$):** $T_{ij}^{(0)} = \frac{-\log|w_{ij}|}{2\pi}\sqrt{m_i m_j}\, P_0$ is a rank-one operator of norm $\frac{-\log|w_{ij}|}{2\pi}\sqrt{m_i m_j}$, so its trace norm satisfies
  $$
  \|T_{ij}^{(0)}\|_{S_1} \le C_0 (1 + i + j)\sqrt{m_i m_j}, \qquad C_0 := \frac{\log 2}{2\pi}.
  $$
- **Higher-order terms ($k \ge 1$):** Using $(r_i u - r_j v)^k = \sum_{\ell=0}^k \binom{k}{\ell} r_i^\ell (-r_j)^{k-\ell} u^\ell v^{k-\ell}$ and noting that the monomials $\phi_\ell(u) := u^\ell$ satisfy $\|\phi_\ell\|_{L^2(\mathbb{D}, d\lambda_1)} = \bigl(\int_0^1 2 r^{2\ell + 1}\,dr\bigr)^{1/2} = (\ell + 1)^{-1/2} \le 1$, each rank-one operator $f \mapsto \langle \overline{\phi_{k-\ell}}, f\rangle \phi_\ell$ (and its $\operatorname{Re}$ conjugate $f \mapsto \langle \phi_{k-\ell}, f\rangle \overline{\phi_\ell}$) has trace norm $\le 1$. By the triangle inequality in $S_1$,
  $$
  \|T_{ij}^{(k)}\|_{S_1} \le \frac{\sqrt{m_i m_j}}{2\pi k\,|w_{ij}|^k} \sum_{\ell=0}^k \binom{k}{\ell} r_i^\ell r_j^{k-\ell} = \frac{\sqrt{m_i m_j}}{2\pi k}\left(\frac{r_i + r_j}{|w_{ij}|}\right)^k = \frac{\sqrt{m_i m_j}}{2\pi k}\,\rho_{ij}^k \le \frac{\sqrt{m_i m_j}}{2\pi k}\left(\frac{1}{16}\right)^k.
  $$
Summing over $k \ge 1$ gives $\sum_{k=1}^\infty \|T_{ij}^{(k)}\|_{S_1} \le \frac{\log(16/15)}{2\pi}\sqrt{m_i m_j}$. Combining $k = 0$ and $k \ge 1$ and noting that the orthogonal block embedding preserves trace norm gives, across **all** off-diagonal pairs $i \ne j \ge 3$ (with $m_j = e^{-j^2}$, so $\sum_{j\ge 3}\sqrt{m_j} < \infty$ and $\sum_{j\ge 3} j\sqrt{m_j} < \infty$),
$$
\sum_{i \ne j \ge 3} \|T_{ij}\|_{S_1} \le \frac{\log 2 + \log(16/15)}{2\pi}\Bigl(\sum_{i=3}^\infty e^{-i^2/2}\Bigr)^2 + \frac{\log 2}{\pi}\Bigl(\sum_{i=3}^\infty i\, e^{-i^2/2}\Bigr)\Bigl(\sum_{j=3}^\infty e^{-j^2/2}\Bigr) < \infty.
$$
Thus the full off-diagonal operator $T_{\mathrm{off}} := \sum_{i \ne j} \iota_i T_{ij}\iota_j^*$ is trace class (in particular compact). Because the diagonal blocks $T_{jj} = \frac{a_j}{2\pi}P_0 + m_j U$ are bounded with $\|T_{jj}\|_{\mathrm{op}} \to 0$, the sum $T_{\mathrm{diag}} + T_{\mathrm{off}}$ plus the bounded rank-$2$ anchor operator defines a compact self-adjoint operator $K_{\mathrm{full}}$ on $L^2(\nu)$ whose compression to any finite union of the first $J$ disks equals $J_{\nu_{\le J}} J_{\nu_{\le J}}^*$ (since on finitely many disks the measure is bounded and compactly supported). By the monotone convergence argument of Section 4 ($u \in D \implies \|J_{\nu_{\le J}} u\|^2 \le \|K_{\mathrm{full}}\|_{\mathrm{op}}\|u\|_H^2 \implies \|J_\nu u\|^2 \le \|K_{\mathrm{full}}\|_{\mathrm{op}}\|u\|_H^2$), $J_\nu$ is bounded and compact and $J_\nu J_\nu^* = K_{\mathrm{full}}$ (even before testing whether $d_1(\nu) < \infty$).

For the coefficient calculation keep the full diagonal blocks through $J$, and beyond $J$ keep only the orthogonal rank-one terms. This positive direct sum has coefficient $\sum_{j\le J}m_j/(4\pi)+L/(2\pi)$ by Section 2, finite-rank invariance and inversion of the decreasing sequence. The discarded $m_j U$ have combined $M$ bounded by $M(U)\sum_{j>J}m_j$ by adding counts. A trace-class perturbation has $s\,n(s;|\cdot|)\to0$ by summability. Applying the two-sided counting comparison of Section 2 with the absolute values of the errors (splitting the error threshold in two), then $J\to\infty$ and $\delta\downarrow0$, proves the formula.

If the ordinary Weyl limit holds, Section 3 applies also to exhaustion by the first $J$ disks, since it needs only bounded cores with masses increasing to full mass and nested tails. On the remaining disks the compressed log operator dominates the rank-one direct sum up to a trace-class perturbation. For each fixed $J$ the upper small-$s$ coefficient of that direct sum is $\limsup_j j a_j/(2\pi)$, by monotonicity and deleting finitely many terms. By the counting comparison it is at most twice the tail $M$ (use threshold $s/2$ for each term). Sending $J\to\infty$ gives necessity without assuming that $j a_j$ has a limit.

For instance $a_j=1/(j\log j)$ works and $a_j=1/j$ fails. Both have finite $d_1$ by the block decomposition, yet infinite local $\int W\log(1+W)$ as the contribution of disk $j$ is asymptotic to $2a_j$. Both violate every mixed angular $L^p$ condition $\int r\,dr\,\|W(r,\cdot)\|_p<\infty$ for $p>1$. On the middle radial interval of each disk, of length $r_j$, the intercepted angle is at least a constant times $r_j$, giving a lower bound of order $m_j r_j^{-1+1/p}$ there.

## Context, comparison with Laptev–Solomyak Theorem 1.1, and scope

Theorem 1.1 of [Laptev and Solomyak (`arXiv:1201.3074`)](https://arxiv.org/abs/1201.3074) establishes that if $V \ge 0$ satisfies the nonradial mixed-norm integrability condition $V_{\mathrm{nrad}} \in L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))$ for some $p > 1$, then the radial weak-$\ell^1$ sequence condition $\widehat{\mathfrak{z}}(G_V) \in \ell_{1,\infty}^\circ$ is both necessary and sufficient for Weyl's law $\alpha^{-1} N_-(H_{\alpha V}) \to \frac{1}{4\pi}\int V\,dx$ (with excess determined by $\limsup_{\alpha\to\infty}\alpha^{-1} N_-(M_{\alpha G_V})$). In full generality without $V_{\mathrm{nrad}} \in L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))$, our main theorem shows necessity and sufficiency of $\lim_{R\to\infty}\sup_{n=2^k} n\, d_n(\nu_R)^{1/(2n)} = 0$, which expresses the Birman–Solomyak weak-$\ell^1$ tail condition $\lim_{R\to\infty}\sup_j j\lambda_j(C_R) = 0$ via explicit multiple logarithmic integrals of $W$ rather than solving the open problem of finding a purely single-variable function-space norm equivalent to $\sup_j j\lambda_j(C_R) \to 0$. At the same time, Section 5 exhibits an explicit nonradial family outside every $L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))$ ($p > 1$) and outside local $L\log L$ where Weyl's law reduces completely to $j a_j \to 0$ with exact excess $c + L/(2\pi)$. The [radial result (`arXiv:1108.1002`)](https://arxiv.org/abs/1108.1002), the [survey by Frank (`arXiv:2007.09326`)](https://arxiv.org/abs/2007.09326), and [Weyl estimates of Frank (`arXiv:2202.00323`)](https://arxiv.org/abs/2202.00323) provide the broader endpoint context. The signed-potential alternative beyond $V \le 0$ is left open.
