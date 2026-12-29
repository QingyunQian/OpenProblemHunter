# PC-91355 · Logarithmic outer excursions of planar internal DLA

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** For planar internal DLA with the normalization and single growth history in [PC-91355](https://openrsi.foundation/openrsi-physics/commons/p/PC-091355/),
\[
 \mathbb P\!\left\{D_n\ge \frac{1}{500}\log n
               \ \text{for infinitely many integers }n\right\}=1 .
\]
In fact one can use just $n=j^{10}$. The constant is chosen for slack.

We test each growth block with a positive harmonic function whose pole is farther away than the known coarse fluctuations. Its direction is chosen at the **start** of the block. A conditional exponential tilt gives a nonsummable lower bound for a large positive test value or failure of the coarse shape. The latter alternative occurs only finitely often on the actual history.

## 1. Setup and a positive test

Identify the plane with $\mathbb C$. Let $\mathcal F_m$ record the first $m$ particles, $A_m$ their cluster, and $Z_{m+1}$ the next added site. Write $r_m=\sqrt{m/\pi}$. By [Jerison, Levine and Sheffield, Theorem 1 and (1)](https://math.mit.edu/~jerison/log-fluctuations.pdf) a fixed deterministic $C$ gives, almost surely for all large $m$,
\[
 B_{r_m-C\log r_m}\subset A_m\subset B_{r_m+C\log r_m}.           \tag{1}
\]
Here $B_r$ denotes the open lattice disk. The all-integer assertion also follows directly from their probability bound with exponent greater than two at radii $r_m$.

For a large integer $n$ put
\[
 a=4/5,\quad b=9/10,\quad R=n+n^a,\quad
 m_0=\lfloor\pi(n-n^b)^2\rfloor,\quad m_1=N_n=|B_n|.
\]
Covering lattice sites by unit squares gives $m_1=\pi n^2+O(n)$, $r_{m_1}=n+O(1)$ and $m_1-m_0=O(n^{1+b})$. Call the cluster at $m$ good if (1) holds at that $m$, and call failure anywhere in $m_0\le m<m_1$ a bad block.

For an angle $\theta$ use
\[
 W(z)=(R-e^{-i\theta}z)^{-1},\qquad P(z)=\Re W(z),\qquad
 T(z)=\Re W(z)^2 ,
\]
where $T$ means the real part of the complex square. The function $P$ is positive on $|z|<R$. Its angular average over $\theta$ there is $1/R$. When the initial cluster is good it is contained there. Choose an $\mathcal F_{m_0}$-measurable angle with
\[
                   \sum_{z\in A_{m_0}}(P(z)-1/R)\ge0              \tag{2}
\]
by taking, for instance, the least maximizer in $[0,2\pi]$. There are only finitely many possible clusters at a fixed time. Take any fixed angle if initially bad. Keep this angle throughout the block.

## 2. Exit moments on one good step

At a good time $m$ write $\Delta_m=R-r_m$. It lies between $(1-o(1))n^a$ and $(1+o(1))n^b$. For the next walk from zero let $\tau$ be its exit time from $A_m$. The exit site $Z=Z_{m+1}$ satisfies
\[
                     |Z|=r_m+O(\log n)
\]
by the two inclusions and the unit step size. The whole stopped walk stays in the radius-$r_m+C\log r_m+1$ disk, and $\mathbb E_m\tau=O(n^2)$ by applying the martingale $|S_t|^2-t$ at $\tau\wedge t$ and taking limits. Here $\mathbb E_m$ denotes conditional expectation given $\mathcal F_m$.

For $F=P,T$ the one-step discrete drift at occupied sites is bounded by $C'\Delta_m^{-5}$ and $C'\Delta_m^{-6}$ respectively. Indeed expand over the two coordinate directions and their negatives through third order. The odd terms cancel, the second-order term is a constant times the continuous Laplacian and vanishes, and fourth derivatives of the two functions have the indicated bounds throughout every unit segment involved. Summing the drifts to the exit (or stopping first at $\tau\wedge t$) gives the uniform estimates
\[
 \mathbb E_m P(Z)=R^{-1}+O(n^2\Delta_m^{-5}),\quad
 \mathbb E_m T(Z)=R^{-2}+O(n^2\Delta_m^{-6}).                       \tag{3}
\]
In particular the absolute sum of the first-moment errors over good steps is $O(n^{1+b+2-5a})=O(n^{-1/10})$.

To obtain the variance without estimating the angular exit law, use
\[
 2P^2=T+|W|^2,\qquad |W|^2=\frac{2RP-1}{R^2-|z|^2}.               \tag{4}
\]
The numerator in the last expression is positive for these exits. The denominator differs from $R^2-r_m^2$ by a relative $O(\log n/\Delta_m)$, while $\mathbb E_m(2RP-1)=1+O(n^3\Delta_m^{-5})=1+o(1)$. Thus
\[
 \operatorname{Var}_m P(Z)=(1+o(1))v_m,\qquad
                   v_m:=\frac{1}{2(R^2-r_m^2)}.                   \tag{5}
\]
Indeed the $O(n^{-2})$ terms and the second drift error in (3) are $o(v_m)$ even at its smallest order $n^{-1-b}$. All estimates are uniform over good histories and over angles. Furthermore $|P(Z)|=O(n^{-a})$.

The deterministic bracket scale is
\[
 V_n=\sum_{m=m_0}^{m_1-1}v_m
  =\frac{\pi}{2}\log\!\frac{R^2-r_{m_0}^2}{R^2-r_{m_1}^2}+o(1)
  \sim\frac{\pi}{20}\log n,                                        \tag{6}
\]
by integral comparison of the increasing summand, whose maximum tends to zero. The ratio inside the logarithm is asymptotic to $n^{b-a}$.

## 3. A conditional block probability

Continue the original IDLA process on a product space with independent fair signs, one per step, exposed in order. Up to the first failure of goodness, use the increments
\[
                X_{m+1}=P(Z_{m+1})-\mathbb E_m P(Z_{m+1}).
\]
If a bad cluster has appeared in this block by time $m$, inclusive, use $\sqrt{v_m}$ times the next fair sign instead, starting immediately at that step. This convention never tests the kernel at an uncontrolled exit. For the enlarged filtration the increments are centered, $|X_{m+1}|\le C_1 n^{-a}$, and their conditional variances are $(1+o(1))v_m$ on **every** history. This construction uses no conditional estimate on future goodness.

Set $S=\sum_{m=m_0}^{m_1-1}X_{m+1}$ and $\lambda=1/4$. With respect to the enlarged filtration write
$\psi_m(t)=\log\mathbb E_m\exp(tX_{m+1})$. Uniformly over all paths,
\[
 \psi_m(\lambda)\ge0,\qquad
 \psi_m'(\lambda)=(\lambda+o(1))v_m,\qquad
 \psi_m''(\lambda)=(1+o(1))v_m.                                   \tag{7}
\]
The first assertion is Jensen's inequality. The others follow by Taylor expansion using $\mathbb E_m|X_{m+1}|^3\le C_1n^{-a}\mathbb E_m X_{m+1}^2$.

Condition on the starting history and change measure on the block by the density
\[
                 \exp\!\left(\lambda S-\sum_m\psi_m(\lambda)\right).
\]
This has conditional expectation one by successive normalization. Under the new measure each increment has conditional mean and variance given by the two derivatives in (7), since all later factors have conditional product expectation one. The sum of the predictable means is $(\lambda+o(1))V_n$ pathwise. The sum of the recentered increments has conditional second moment at most $2V_n$ by martingale orthogonality. By (6) and Chebyshev's inequality the event
\[
              \frac{\pi}{160}\log n\ \le S\le\frac{\pi}{40}\log n    \tag{8}
\]
has tilted conditional probability at least $1/2$ for every sufficiently large $n$, uniformly in starting history. The drift coefficient is $\pi/80$. On (8) the inverse density is at least $n^{-\pi/160}$ since all $\psi_m(\lambda)\ge0$. Thus the original conditional probability of (8) is at least $\tfrac12 n^{-\pi/160}\ge n^{-1/40}$ for large $n$.

## 4. A positive excess requires an outer excursion

On a block with no failure, (2), (3) and (8) imply
\[
              \sum_{z\in A_{m_1}} P(z)-m_1/R
                      \ge \frac{\pi}{160}\log n-O(n^{-1/10}).       \tag{9}
\]
If instead every site at $m_1$ has modulus at most $n+d$ with $d=(\log n)/500$, positivity gives an upper bound by summing over the entire closed lattice disk of that radius.

For each lattice site in that disk, replace $P(z)$ by the integral over the unit square centered at $z$. The midpoint error per square is $O(n^{-3a})$ by the Hessian bound and cancellation of the linear term, since the pole remains at least $n^a/2$ away. Thus the total error is $O(n^{2-3a})=o(1)$. The union lies in the Euclidean disk of radius $n+d+1<R$, on which $P$ is positive and harmonic. Its integral over the full disk is $\pi(n+d+1)^2/R$ by the mean-value property. Consequently
\[
 \sum_{z\in A_{m_1}}P(z)-m_1/R
           \le \frac{\pi(n+d+1)^2-m_1}{R}+o(1)
           \le 2\pi d+O(1).
\]
Since $2\pi/500<\pi/160$, this contradicts (9) for large $n$. No assertion about the inner error at time $m_1$ is required.

## 5. One history

Let $E_n$ be the union of a bad block and $\{D_n\ge(\log n)/500\}$. This event uses only the IDLA history through $m_1$. It contains (8) on the product space, so integrating out the auxiliary signs gives
\[
              \mathbb P(E_n\mid\mathcal F_{m_0})\ge n^{-1/40}.     \tag{10}
\]
Take $n=j^{10}$. The preceding block ends before the next begins for large $j$: $(j+1)^{10}-(j+1)^9=j^{10}+9j^9+O(j^8)$, whereas $\sqrt{N_{j^{10}}/\pi}=j^{10}+O(1)$. Iterating (10) bounds the chance of no $E_{j^{10}}$ for $J\le j\le K$ by $\prod_{j=J}^K(1-j^{-1/4})$, which tends to zero. Thus almost surely these events happen infinitely often. By (1) almost surely only finitely many of the blocks are bad. This proves the theorem.

## 6. Complementary inner bound

The same method also gives $B_{n-(\log n)/500}\not\subset A_{N_n}$ infinitely often almost surely, possibly at different indices. Choose the least minimizing angle in (2), so the initial excess is nonpositive. Use $-X_{m+1}$ in the tilt and in (8). This leaves (5)–(7) and the probability bound unchanged for the sign-reversed sum. On a good block the resulting terminal excess is at most $-(\pi/160)\log n+O(n^{-1/10})$. The terminal cluster stays within the pole radius by goodness at $m_1-1$ and the unit exit step. If it contains $B_{n-d}$, positivity and the same square comparison give a lower bound of $\pi(n-d-1)^2/R-m_1/R-o(1)\ge -2\pi d-O(1)$, since those squares cover the Euclidean disk of radius $n-d-1$. This contradicts the negative excursion. Section 5 applies with the inner event in place of the outer one.

**Scope.** The outward theorem answers the requested part of [Asselah and Gaudillière, Remark 1.5](https://arxiv.org/pdf/1111.4233). Their Proposition 1.2 gives smaller scales in dimension two. [Bou-Rabee, Silvestri and Yadin](https://arxiv.org/pdf/2604.21142) discuss the planar problem in the introduction to their work on cylinders. Neither optimal constants nor simultaneity of the two excursions are asserted.
