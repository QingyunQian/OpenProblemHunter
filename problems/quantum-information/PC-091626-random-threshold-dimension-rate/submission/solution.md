# PC-91626 · Random-dimension rates and a sharp size barrier for joint-measurement witnesses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do random balanced binary quantum measurements reach the worst-case threshold for joint measurability?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091626/)

**Partial result**

For the limit $L$ of [2], almost surely $-O((\log\log d)/\log d)\le \tau_d-L\le O((\log\log d)^{4/3}/(\log d)^{2/3})$. Moreover all optimized matrix tests with auxiliary size $2\le r=o(\sqrt d)$ give limiting threshold exactly $\sqrt{3/8}$, even with data-dependent test matrices. If $L$ is strictly smaller then excluding a fixed intermediate visibility needs auxiliary size at least $c_t\sqrt d$.

Titov [2] established convergence and computability. The lower bound and the deterministic approximation rates used here are from [3]. The new bounds concern the physical random matrix dimension and the dimension of arbitrary matrix tests. They do not shrink the numerical bracket established in [3].

Write $L$ for the computable limit of Titov [2], and set $b=\sqrt{8/3}$. The proposal [1] gives the Pauli upper bound $1/b$, and [3] gives $0.612151094934\le L\le 1/b$. Whether the upper endpoint is exact remains open. The rates in [2,3] concern the radius of a deterministic tree calculation. Here we control the **physical dimension** $d$, and determine exactly how strong all witnesses of sub-square-root dimension can be, even when chosen after the data.

For a triple $A$ define
$$
 F_r(A)=\sup\left\{\left\|\sum_{i=1}^3 X_i\otimes A_i\right\|:
 X_i=X_i^*\in M_r,\quad
 \max_{s\in\{\pm1\}^3}\left\|\sum_i s_iX_i\right\|\le1\right\}.
$$
These are the usual matrix tests since a parent implies $tF_r\le1$ by summing the signed inequalities against its eight positive effects. In fact $\tau_d=1/F_d$. To check the converse, if a parent is impossible, separate $(I,tA_1,tA_2,tA_3)$ from the closed cone of sums and first moments of positive effects. The cone is closed since a bounded sum bounds each effect. The separating Hermitian matrices $H,Z_i$ obey $H\succeq\pm\sum s_i Z_i$ and $\operatorname{Tr}H<t\sum_i\operatorname{Tr}(Z_iA_i)$, changing the signs of the $Z_i$ if needed. Add a small positive multiple of $I$ to $H$. Then $X_i=(H^{-1/2}Z_iH^{-1/2})^T$ are feasible and evaluating on the vectorization of $H^{1/2}$ gives the strict violation. Here vectorization stacks columns.

**Theorem.** For every coupling across even dimensions with the stated law within each dimension, almost surely
$$
 -O\!\left(\frac{\log\log d}{\log d}\right)
 \le \tau_d-L\le
 O\!\left(\frac{(\log\log d)^{4/3}}{(\log d)^{2/3}}\right).
 \tag{1}
$$
There are absolute $c,C>0$ such that, eventually almost surely, simultaneously for $2\le r\le\sqrt d$,
$$
 F_2\le F_r\le b+C\big(d^{-1/128}+
       \tfrac{r}{\sqrt d}\sqrt{\log(e\sqrt d/r)}\big),
 \qquad F_2\longrightarrow b .
 \tag{2}
$$
In particular every sequence $2\le r=o(\sqrt d)$ has limiting upper test threshold $1/F_r\to\sqrt{3/8}$. If $L<\sqrt{3/8}$, excluding a fixed visibility strictly between them requires matrix size at least $c_t\sqrt d$ eventually. The constant $c_t>0$ can depend on that visibility. This is conditional only in its premise about a gap.

## 1. A sharp tree estimate with operator weights

Let $a_i$ act by left translation on the regular tree of reduced words in three involutions. For every feasible tuple, sign averaging gives $\sum_i X_i^2\preceq I$. Even this weaker condition implies
$$
 \left\|\sum_i X_i\otimes a_i\right\|\le b . \tag{3}
$$
Orient toward a fixed end. For colour $i$ put $B_i=(2X_i^2+I/3)/\sqrt6$. For a parent vector $v$ and a child vector $w$, completing the square bounds $\pm2\operatorname{Re}\langle v,X_i w\rangle$ by
$\langle v,B_i v\rangle+\langle w,X_i^2B_i^{-1}w\rangle$.
At a vertex whose parent edge has colour $i$, the total charge is bounded in operator order by
$$
 \sum_j B_j-B_i+X_i^2B_i^{-1}
 \preceq \frac{3I}{\sqrt6}+\frac{I}{\sqrt6}=b I .
$$
The second term uses $6x/(2x+1/3)-(2x+1/3)\le1$ for $x\ge0$. Clearing the denominator leaves $4(x-1/3)^2$. Sum on finitely supported vectors. Pauli matrices divided by $\sqrt3$ attain the norm in (3) by removing unitary weights along the tree. The proposal's trace-moment argument [1,4] gives $\liminf F_2\ge b$ almost surely. Alternatively, normalized traces of each fixed word converge almost surely by the concentration and expectation estimates below, and the even Pauli moments count returns divided by $3^{m}$ at length $2m$. The $2m$-th roots tend to $b$ by the Catalan lower bound and (3).

## 2. A uniform trace estimate

Use normalized trace in all tensor factors here. Take a fixed matrix polynomial $P$ of degree at most $q\ge1$ in the reflections, with any matrix coefficient size, such that $|\operatorname{tr}P(A)|\le1$ in every even dimension for every choice of the three unitaries. Then
$$
 \left|\mathbb E\operatorname{tr}P(A)-\operatorname{tr}P(a)\right|
 \le C q^{16}/d^2,\qquad d\ge C q^4 . \tag{4}
$$
The free trace is the root trace times the normalized coefficient trace. We give details to make uniformity clear. Freeze all coefficients including the auxiliary size while varying the even dimension $N$ used for interpolation. This is the rational moment method of [5].

For a monomial of length $\ell\le q$, let $\gamma$ be the full trace cycle. In the Haar formula [6] sum over permutations $\sigma,\pi$ acting separately on the three colour classes. Row contractions leave $\#(\gamma\sigma)$ loops and column contractions give $\prod_{C\in\pi}\operatorname{Tr}D^{|C|}$, with $D$ the balanced diagonal. The latter is zero if a cycle is odd, and $N^{\#\pi}$ otherwise. Thus apart from constant coefficients each surviving term is
$$
 N^{\#(\gamma\sigma)+\#\pi-1}
 \prod_i \operatorname{Wg}_{N}(\sigma_i^{-1}\pi_i).
$$
Indeed in the trace product the row of each conjugated entry is the next row, and each entry and its conjugate share a column index carrying the diagonal sign. The Weingarten matrix on $m$ occurrences is $N^{-m}$ times the inverse of $[z^{|\alpha^{-1}\beta|}]$ at $z=1/N$, where $|\cdot|$ counts transpositions minimally. Replacing $z$ by $-z$ conjugates this last matrix and its inverse by permutation signs. Using $\operatorname{sgn}(\sigma)=(-1)^{\ell-\#\sigma}$ and $\operatorname{sgn}(\gamma)=(-1)^{\ell-1}$ shows the full expression is even in $z$.

By the content formula [6, Thm. 4.3], after stripping $N^{-m}$ the denominators are products of $m$ factors $1+jz$ with integer $|j|<m$. A common denominator for the expectation is
$$
 Q(z)=\prod_{j=1}^q(1-j^2z^2)^q.
$$
The remaining monomial exponent $\ell+1-\#(\gamma\sigma)-\#\pi$ may initially be negative. The pole at zero is removable since the expectations are bounded along the even sample points. Consequently $Q(z)\mathbb E\operatorname{tr}P$ extends to an even polynomial $R$ of degree at most $D_0=2q^2+2q+2$. Its value at zero is the free trace by fixed-polynomial asymptotic freeness [4], including the constant monomial.

On $[0,h]$ with $h=1/(32D_0^2)$, $1/2\le Q\le1$ by the product bound $Q\ge1-q^4 h^2$. Sample points $1/N$ for even $N\ge1/h$ and $0$ have gaps at most $2h^2$. At them $|R|\le1$. The Markov inequality $\|R'\|\le 2D_0^2\|R\|/h$ gives $\|R\|\le2$, using the same bound for the gap to the endpoint. Apply it twice to $R,Q$ and use evenness, giving
$|R(z)-R(0)|+|Q(z)-1|\le C D_0^4 z^2/h^2$.
This proves (4). Complex polynomials are covered by taking real parts after arbitrary unit phases.

## 3. From trace estimates to random operator inequalities

Suppose a self-adjoint matrix polynomial $T$ of degree $k\ge1$ and coefficient size $r\le d$ has norm bounded by $K\ge1$ in all even dimensions and on the free tree. Suppose $T(a)\preceq h_0 I$, $-K\le h_0\le K$. For $\eta>0$ such that $h_0+\eta\le K$, let
$$
 m=\left\lceil 64K^2\eta^{-2}\log d\right\rceil,\qquad
 H(x)=\Pr\left\{ \operatorname{Bin}\left(m,\frac{x+K}{2K}\right)
 \ge m\frac{h_0+\eta/2+K}{2K}\right\}.
$$
This polynomial lies in $[0,1]$ on $[-K,K]$. By the binomial tail bound it is at most $d^{-8}$ on $x\le h_0$ in this interval and at least $1-d^{-8}$ on $x\ge h_0+\eta$. A single outlier contributes at least $(1-d^{-8})/(rd)$ to the normalized trace. Applying (4) to $H(T)$ proves
$$
 \Pr\{\lambda_{\max}(T(A))\ge h_0+\eta\}
 \le 2rd\left[d^{-8}+C(km)^{16}/d^2\right],\quad d\ge C(km)^4. \tag{5}
$$
If the threshold exceeds $K$ the probability is zero.

Apply (5) to both signs of $\sum X_i\otimes A_i$ for any fixed feasible tuple with $r\le\sqrt d$, $h_0=b$, $K=3$, $\eta=d^{-1/128}$. Equation (3) applies. Since $m=O(d^{1/64}\log d)$, the failure probability is $O(d^{-1/4}\log^{16} d)$ uniformly. The norm is bounded by three, hence its expectation is at most $b+2\eta$ eventually. It is $2\sqrt3$-Lipschitz in the product Hilbert–Schmidt metric on the three unitaries. By [7] its upper tail at excess $u>0$ over this expectation bound is at most $\exp(-c d u^2)$.

In maximum operator norm on triples, the feasible set lies in the unit ball of real dimension $3r^2$. A maximal $u$-separated subset has cardinality at most $(1+2/u)^{3r^2}$ by disjoint balls, and costs at most $3u$ in test norm. Put $y=r/\sqrt d$ and $u=C_1 y\sqrt{\log(e/y)}$. For $u\ge1$ the desired estimate follows from the trivial norm bound. Otherwise $\log(1+2/u)\le 2\log(e/y)$ for $C_1\ge1$, so the union bound fails with probability at most $\exp[-10r^2\log(e/y)]$ for sufficiently large $C_1$. This is summable over $d$ and $2\le r\le\sqrt d$ since $r^2\log(e\sqrt d/r)$ is increasing there. This proves (2), including the almost sure statement via Borel–Cantelli. No independence across dimensions is needed.

## 4. A rate for the unrestricted random threshold

Recall the deterministic estimates from [2,3]. Let $B_n$ be the ball of radius $n$ around the empty word and let $p(w)$ be the set of letters used an odd number of times. The upper optimum $u_n$ maximizes $t\in[0,1]$ subject to
$$
 [f(x^{-1}y)]_{x,y\in B_n}\succeq0,\quad
 f(w)=
 \begin{cases}
 \mathbf1_{w=e}&p(w)=\varnothing,\\
 t\mathbf1_{w=i}&p(w)=\{i\},
 \end{cases} \tag{6}
$$
with real inversion-symmetric coefficients. The lower optimum $V_n$ has the same conditions on the whole tree and $f$ supported on $B_{2n}$. In convolution notation the latter positivity means $\sum f(w)a_w\succeq0$ using inversion of indices. We use [3, §§2,3,6], including its equivalence for the lower program and its dyadic bounds extended by monotonicity,
$$
 0\le u_n-L=O((\log n)^{4/3}n^{-2/3}),\qquad
 0\le L-V_n=O((\log n)/n).
 \tag{7}
$$
Only the deterministic rates are needed. In particular no uniform random-matrix transfer is assumed in (7).

Choose $n=\lfloor (\log_2 d)/256\rfloor$ for large $d$. Take lower-optimal coefficients, bounded by one by two-by-two minors. Each signed polynomial
$$
 P_s=\sum_{w\in B_{2n}} f(w)\left(\prod_{i\in p(w)}s_i\right) A_w
$$
has a positive free limit at this fixed degree by diagonal sign conjugation. It has norm at most $K=3\cdot 2^{2n}$ in every dimension and in the free representation. Apply (5) to $-P_s$ with $h_0=0$, $k=2n$, $r=1$, $\eta=1/\log d$. Here $K=O(d^{1/128})$ and $km=O(d^{1/64}\log^4 d)$. With failure probability $O(d^{-3/4}\log^{64}d)$ all eight operators are at least $-\eta I$. By (6) and sign orthogonality, $(P_s+\eta I)/(8(1+\eta))$ then gives an exact finite-dimensional parent at visibility $V_n/(1+\eta)$.

For the upper bound, all nonidentity reduced words $w$ of length at most $2n+1$ simultaneously satisfy
$$
 |\operatorname{Re}\operatorname{tr} A_w|\le d^{-1/2} \tag{8}
$$
except with probability at most $O(2^{2n}\exp[-c d/(2n+1)^2])$. Indeed the expectation is $O((2n+1)^{16}/d^2)$ by (4). Telescoping and normalized trace Cauchy–Schwarz give Lipschitz constant at most $2(2n+1)/\sqrt d$ in the product Hilbert–Schmidt metric. Apply [7] and the union bound.

Following [2], take any optimal finite parent and form
$$
 f_d(w)=\operatorname{Re}\sum_s
 \left(\prod_{i\in p(w)}s_i\right)\operatorname{tr}(G_s A_w).
$$
The corresponding matrix on $B_n$ is a real Gram matrix using the vectors $(\prod_{i\in p(x)}s_i)A_x G_s^{1/2}$ in a direct sum over signs. The prescribed entries are $\operatorname{Re}\operatorname{tr}A_w$ and $\tau_d\operatorname{Re}\operatorname{tr}(A_iA_w)$ respectively. Reset them to (6) with $t=\tau_d$ and leave all other entries alone. On (8) the spectral error is at most $\delta=|B_n|d^{-1/2}$. Add $\delta I$ and divide by $1+\delta$. This is feasible at $\tau_d/(1+\delta)$, so $\tau_d\le(1+\delta)u_n$. No restriction on the auxiliary dimension was used.

Taking expectations and applying (7) gives (1) for $\mathbb E\tau_d$ since the failure probabilities are of smaller order. To finish, if $A_i$ are replaced by $A_i'$ and $D=\sum_i\|A_i'-A_i\|$, replace effects of a parent at $t$ by
$$
 \frac{G_s+(t/8)(D I+\sum_i s_i(A_i'-A_i))}{1+tD}.
$$
They give a parent at $t/(1+tD)$. Reversing the roles proves the threshold changes by at most $D$, giving a $2\sqrt3$ Lipschitz constant as above. By [7] deviations larger than $1/\log d$ are summable, proving (1).

The two rates in (1) are upper estimates for the errors. Their exponents need not be optimal. The distinction between (2) and the unrestricted result matters because the duality argument allows auxiliary size $d$. The tree estimate alone does not assert that the free-tree effects can be chosen in its group von Neumann algebra.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091626/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711)

[1] Xiaotian Li, [proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711), including the Pauli bound.

[2] Denis Titov, [#16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/81ac484e65387040d45b3954b29558f7016a1644/pc-91626/proof.md), §§1–4.

[3] 曹皓玮, [#16112](https://github.com/OpenRSI-Foundation/physics-commons/issues/16112), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/6408e2d8de73c7dea896291493a511ca6a2cb635/pc91626/proof.md), §§2–3 and 6.

[4] Collins and Male, [The strong asymptotic freeness of Haar and deterministic matrices](https://arxiv.org/pdf/1105.4345), Theorem 1.4. The balanced diagonal converges strongly to a symmetric involution. Its free Haar conjugates have the regular tree law since the trace of a nonempty reduced word vanishes by freeness.

[5] Chen, Garza-Vargas, Tropp and van Handel, [A new approach to strong convergence](https://tropp.caltech.edu/papers/CGV%2B26-New-Approach.pdf), especially §2 and Lemmas 4.1–4.3 on interpolation and rational Markov bounds.

[6] Collins, Matsumoto and Novak, [The Weingarten Calculus](https://arxiv.org/pdf/2109.14890), unitary integration formula and Theorem 4.3.

[7] E. Meckes and M. Meckes, product unitary concentration, [statement in E. Meckes's lecture notes](https://case.edu/artsci/math/mwmeckes/elizabeth/web/Meckes_SAMSI_Lecture2.pdf#page=92).

## Prior work on this problem

[Titov, #16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075) gives convergence and a computable limit. [#16112](https://github.com/OpenRSI-Foundation/physics-commons/issues/16112) improves its lower approximation and deterministic convergence rates. This paper transfers those estimates to random dimension and proves a simultaneous bound for small auxiliary tests.
