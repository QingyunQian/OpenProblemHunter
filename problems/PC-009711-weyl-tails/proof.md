# A logarithmic integral criterion for the planar Weyl coefficient

Qingyun Qian · PC-9711

## Statement

We take the alternative explicitly offered in the question, **all** $V=-W$ with $0\le W\in L^1(\mathbb R^2)$. Set $\mu=W\,dx$, let $\nu_R$ be its restriction to $\{|x|>R\}\cup\{W>R\}$, and write

$$
G(x,y)=(\log_+|x|+\log_+|y|-\log|x-y|)/(2\pi).
$$

Values on null sets are immaterial. For a measure $\nu$ as above define extended nonnegative numbers

$$
d_n(\nu)=\frac1{(n!)^2}\int
\left|\det[G(x_i,y_j)]_{i,j=1}^n\right|^2\,
d\nu^{\otimes n}(x)\,d\nu^{\otimes n}(y).
$$

**Theorem.** The asserted Weyl limit holds if and only if

$$
\boxed{\displaystyle\lim_{R\to\infty}
\sup_{n=1,2,4,8,\ldots} n\,d_n(\nu_R)^{1/(2n)}=0.}
$$

The test uses only the potential on high or distant sets. No spectral input, optimization over trial functions, coupling parameter or prior form regularity enters it. The order of the supremum and limit matters. The price of this generality is integrals of unbounded order. Section 5 gives a family on which the test reduces to a sequence condition, with an explicit formula for an excess Weyl coefficient.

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

## 4. Eliminating every operator from the test

For bounded compactly supported density $\nu$, the kernel of $J_\nu J_\nu^*$ on $L^2(\nu)$ is $G$. Indeed the circle average of $\log|x-y|$ in $x$ is $\log_+|y|$ by the elementary circle mean formula. Thus $G$ is anchored and $-\Delta_xG=\delta_y-\sigma$. For bounded $h$ the integral against $h\,d\nu$ has locally square-integrable gradient by local integrability of $1/|x|$ and the bounded density. It is bounded at infinity with gradient $O(|x|^{-2})$ by cancellation. It belongs to $H$ by cutting off between radii $L$ and $L^2$ linearly in log radius (cutoff energy $2\pi/\log L$), smoothing, and correcting the vanishing circle-mean error with a fixed smooth bump equal to one there. Testing against $D$ now gives the adjoint identity. Extend by density.

For general $\nu$ the following two implications suffice.

* If $J_\nu$ extends compactly with $M(A_\nu)<\infty$, then $J_\nu J_\nu^*$ is Hilbert–Schmidt. Its square-integrable kernel agrees with $G$ by compressing to the increasing bounded cores of $\nu$ and using the preceding identity.
* If $d_1(\nu)<\infty$, the kernel defines a Hilbert–Schmidt operator $K$. On the same bounded cores the squared embedding norms are bounded by $\|K\|$ by compression. Monotone convergence gives a bounded full embedding on $D$, hence on $H$. Equality $J_\nu J_\nu^*=K$ follows on all core compressions and then by density. This implies compactness of $J_\nu$.

In either case the eigenvalues $\lambda_j$ of this positive kernel operator coincide with those of $A_\nu$ away from zero. Then
$d_n=e_n(\lambda_1^2,\lambda_2^2,\ldots)$, the elementary symmetric sum. In a finite eigenfunction expansion apply Cauchy–Binet and integrate the two alternating determinants, each orthogonality integral giving $n!$. Pass to the limit in $L^2$ of the determinant by multilinearity, since in each permutation term the pairs of variables are independent and the kernels converge in $L^2$.

With $M=M(A_\nu)$ finite, $\lambda_j\le M/j$. For $M>0$ use the coefficient of degree $n$ in the product with these squared bounds. At argument $(n/M)^2$ its log is at most
$\sum_{j\ge1}\log(1+n^2/j^2)\le\int_0^\infty\log(1+n^2/x^2)\,dx=\pi n$
by integration by parts. Therefore $n d_n^{1/(2n)}\le e^{\pi/2}M$, also true for $M=0$. Conversely $d_n\ge\lambda_n^{2n}$, and the preceding dyadic index for any $j$ is greater than $j/2$. Hence the supremum in the theorem controls $M$ to factor two. Applying both implications to the tails proves the theorem.

## 5. A sharp family of singular nonradial examples

For $j\ge3$ put $m_j=e^{-j^2}$, $z_j=(1+2^{-j},0)$, $r_j=\exp(-a_j/m_j)$ where $a_j>0$ decreases to zero and $r_j\le 2^{-j-6}$. On the disk of center $z_j$ and radius $r_j$ use constant density $m_j/(\pi r_j^2)$ and use zero elsewhere. Then

* the Weyl formula holds **exactly when** $j a_j\to0$,
* if $j a_j\to L<\infty$, the limiting coefficient is $c+L/(2\pi)$.

To see this, identify the target $L^2$ as a direct sum of spaces on the unit disk with uniform probability measure, including the unitary mass rescaling. Remove the two anchor terms of $G$, a global finite-rank bounded perturbation since support is bounded. The remaining diagonal blocks are
$a_j P_0/(2\pi)+m_j U$, where $P_0$ projects onto constants and $U$ has kernel $-\log|x-y|/(2\pi)$ on the unit disk. Here $U$ is positive with $M(U)<\infty$ by Sections 2 and 4 on the disk with its unchanged unit-circle anchor.

All off-diagonal blocks together are trace class. In complex coordinates expand the log about $z_i-z_j$ for $i\ne j$. The constant term has trace norm at most $C(1+i+j)\sqrt{m_i m_j}$. The order $k\ge1$ term has trace norm at most
$C\sqrt{m_i m_j}((r_i+r_j)/|z_i-z_j|)^k/k$ by binomial expansion into separated factors of norm at most one after removing the radii. The ratio is below $1/2$, so all norms sum. Thus the displayed blocks and remainders define a compact operator. Its compressions to the first finitely many disks give the embedding identity of Section 4, so boundedness and compactness of the full embedding follow by that same compression argument even before knowing $d_1$ finite.

For the coefficient calculation keep the full diagonal blocks through $J$, and beyond $J$ keep only the orthogonal rank-one terms. This positive direct sum has coefficient $\sum_{j\le J}m_j/(4\pi)+L/(2\pi)$ by Section 2, finite-rank invariance and inversion of the decreasing sequence. The discarded $m_j U$ have combined $M$ bounded by $M(U)\sum_{j>J}m_j$ by adding counts. A trace-class perturbation has $s\,n(s;|\cdot|)\to0$ by summability. Applying the two-sided counting comparison of Section 2 with the absolute values of the errors (splitting the error threshold in two), then $J\to\infty$ and $\delta\downarrow0$, proves the formula.

If the ordinary Weyl limit holds, Section 3 applies also to exhaustion by the first $J$ disks, since it needs only bounded cores with masses increasing to full mass and nested tails. On the remaining disks the compressed log operator dominates the rank-one direct sum up to a trace-class perturbation. For each fixed $J$ the upper small-$s$ coefficient of that direct sum is $\limsup_j j a_j/(2\pi)$, by monotonicity and deleting finitely many terms. By the counting comparison it is at most twice the tail $M$ (use threshold $s/2$ for each term). Sending $J\to\infty$ gives necessity without assuming that $j a_j$ has a limit.

For instance $a_j=1/(j\log j)$ works and $a_j=1/j$ fails. Both have finite $d_1$ by the block decomposition, yet infinite local $\int W\log(1+W)$ as the contribution of disk $j$ is asymptotic to $2a_j$. Both violate every mixed angular $L^p$ condition $\int r\,dr\,\|W(r,\cdot)\|_p<\infty$ for $p>1$. On the middle radial interval of each disk, of length $r_j$, the intercepted angle is at least a constant times $r_j$, giving a lower bound of order $m_j r_j^{-1+1/p}$ there.

## Context and scope

The [Laptev–Solomyak mixed-norm criterion](https://arxiv.org/abs/1201.3074) and [their radial result](https://arxiv.org/abs/1108.1002) motivate comparison with angular and sequence tests. The anchored energy space and compact embedding perspective are classical. The [survey by Frank](https://arxiv.org/abs/2007.09326) and [Weyl estimates of Frank](https://arxiv.org/abs/2202.00323) provide background on the endpoint issue. Here the decisive steps are the necessity of uniform disappearance of tails, the explicit multiple-integral test, and its application above. The signed-potential alternative beyond $V\le0$ is left aside.
