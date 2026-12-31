# PC-5407 · Eight states below the second Landau level in an annulus of flux 31/4

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sharp Landau-level counting and Riesz means on non-tiling planar domains](https://openrsi.foundation/openrsi-physics/commons/p/PC-005407/)

**Full solution**

No. On $\Omega=\{1/2<B|x|^2/2<33/4\}$ exactly eight Dirichlet eigenvalues are strictly below $3B$, whereas the proposed bound gives $31/4$. The violation persists below $3B$ and for sufficiently small positive Riesz orders. Over concentric annuli the supremum of the counting excess at $3B$ is exactly one.

A reduction-of-order formula at the second Landau energy gives a one-integral sign test. The finite example has an exact rational certificate. A separate analytic argument gives an infinite family without computation.

## 1. Counterexample and sharp additive excess

Take any $B>0$ and put $t=B|x|^2/2$. Write $\Omega_{a,b}=\{a<t<b\}$, where $0<a<b$. Its area times $B/(2\pi)$ is $b-a$. Denote by $N(a,b)$ the number of eigenvalues strictly below $3B$, counted with multiplicities.

I obtain
$$
 N(1/2,33/4)=8>31/4,\qquad
 \sup_{0<a<b}\{N(a,b)-(b-a)\}=1.
$$
At $\lambda=3B$ only the lowest Landau level enters the proposed counting bound. Thus the first assertion alone answers the question negatively. The second assertion follows independently of any finite calculation.

## 2. A strict sign test

The angular mode $e^{im\theta}$ has radial measure proportional to $dt$. Dividing the magnetic operator by $B$ gives the regular Dirichlet problem
$$
 L_m u=-2(tu')'+\frac{(m-t)^2}{2t}u,\qquad a<t<b .
$$
Indeed the angular energy is $(m/r-Br/2)^2$, and $\partial_r=Br\partial_t$. For $m\ge0$ write $p=m+1$. Direct substitution gives
$$
 L_m g_m=g_m,\quad L_m w_p=3w_p,\qquad
 g_m=t^{m/2}e^{-t/2},\quad w_p=g_m(p-t).
$$
For example conjugating $L_m-1$ by $g_m$ gives $-2t\partial_t^2-2(p-t)\partial_t$.

We use the elementary ground state identity. If $L_m w=Ew$ and $w$ has no zeros inside an interval $I$, then for $v$ smooth and compactly supported there,
$$
 \langle v,(L_m-E)v\rangle
 =2\int_I t w^2 |(v/w)'|^2\,dt
$$
for real $w$, by integration by parts. Nonnegativity extends to the Dirichlet form by density, even if $w$ vanishes at an endpoint. For $m=-k<0$, $L_{-k}=L_k+2k\ge 1+2k\ge3$ by the identity with $g_k$. For $m\ge0$ the identity with $w_p$ excludes eigenvalues below $3$ unless $a<p<b$. Even then there is at most one. Imposing $v(p)=0$ gives a codimension-one subspace on which both subinterval forms are bounded below by $3$.

Suppose $a<p<b$. Define
$$
 f_p(t)=e^t t^{-p},\qquad
 u_p(t)=w_p(t)\left[\frac{t f_p(t)}{p-t}
       -\frac{a f_p(a)}{p-a}+\int_a^t f_p(s)\,ds\right].
$$
The bracket has derivative $p f_p(t)/(p-t)^2=p/(t w_p^2)$. Thus $(L_m-3)u_p=0$ off $p$ by reduction of order. Multiplication by $w_p$ removes the simple pole, giving a smooth solution across $p$ with $u_p(p)=g_m(p)p f_p(p)>0$. It vanishes at $a$ and is positive on $(a,p]$. For $t>p$ the bracket increases strictly from $-\infty$. Consequently this channel contributes exactly one eigenvalue below $3$ if and only if
$$
 \int_a^b f_p(t)\,dt >
 \frac{b f_p(b)}{b-p}+\frac{a f_p(a)}{p-a}.                 \tag{1}
$$
Indeed in the absence of strict inequality $u_p$ is positive inside $(a,b)$ and the identity excludes a lower eigenvalue. With strict inequality $u_p$ has a zero $c\in(p,b)$. Extend its restriction to $(a,c)$ by zero. The extension has Rayleigh quotient $3$ but cannot minimize the quotient on $(a,b)$ because an eigenfunction vanishing on an open interval is identically zero. This proves strictness without needing a convention for an endpoint zero.

## 3. A finite rational witness

Choose $a=1/2,b=33/4$. The possible $p$ are $1,\ldots,8$. For $M=48$ put
$$
 T(t)=\sum_{k=0}^{M-1}\frac{t^k}{k!}
 +\frac{t^M}{M!}\frac1{1-t/(M+1)}.
$$
For $t=a,b$ the ratio of successive terms in the tail is bounded by $t/(M+1)$, so $e^t\le T(t)$. Use the rational bounds
$$
 D_p=\sum_{\substack{0\le k<M\\j=k+1-p\ne0}}
   \frac{b^j-a^j}{j\, k!},\qquad
 U_p=\frac{b^{1-p}T(b)}{b-p}+\frac{a^{1-p}T(a)}{p-a}.
$$
Here $D_p$ is a lower bound on the integral, obtained by truncation and dropping the entire positive logarithmic term. The right side of (1) is at most $U_p$. For all eight channels $1000D_p>1018U_p$. These small rational comparisons are reproduced in the attached verifier, which prints the integer parts of $10^6(D_p/U_p-1)$. Thus (1) holds throughout and $N=8$.

Take any fixed $\lambda$ strictly between the eighth eigenvalue and $3B$. All eight terms are still present and the right count is unchanged. As $\gamma$ decreases to zero the two Riesz means converge to $8$ and $31/4$ respectively. Hence failure also occurs away from the threshold and for an interval of positive orders. This disproves the proposed universal inequality without deciding its validity for each larger order separately.

## 4. An analytic family approaching the sharp excess

Section 2 bounds $N(a,b)$ by the number of positive integers strictly in $(a,b)$, hence $N(a,b)<b-a+1$. Fix $0<\delta<a<1$ and let $b=n+\delta$ for positive integers $n$. I show that $N(a,b)=n$ for all sufficiently large $n$.

For $2\le p\le n$ the gain at the inner end satisfies
$$
 \int_a^1 f_p(t)\,dt-\frac{a f_p(a)}{p-a}
 \ \ge\ e^a\left[\frac{(1-a)a^{1-p}}{(p-1)(p-a)}-\frac{1}{p-1}\right],
$$
using $e^t\ge e^a$. This tends to positive infinity with $p$, so is positive for every $p\ge p_0(a)$.

For $1\le p\le b/4$ and $b>2$ put $Q(t)=t f_p(t)/(t-p)$ on $[b/2,b]$. Differentiation gives $Q'=f_p(1-p/(t-p)^2)$. Hence
$$
 \int_{b/2}^b f_p(t)\,dt-Q(b)
 \ \ge\ f_p(b)\big[e^{-1}b^{-2}-2e^{-b/2}2^p\big].
$$
Indeed $Q(b/2)\le2 f_p(b/2)$, and on $[b-1,b]$ one has $f_p(t)\ge e^{-1}f_p(b)$ and $p/(t-p)^2\ge b^{-2}$. The bracket is positive uniformly in this range for large $b$. The gain even tends to infinity for each of the finitely many $p<p_0(a)$, covering their fixed inner endpoint costs. For $p\ge p_0(a)$ the two disjoint intervals already give (1).

Finally when $p>b/4$, $p\le n$, the outer endpoint cost satisfies
$$
 \frac{b f_p(b)}{b-p}\le \delta^{-1} e^b b^{1-b/4}\longrightarrow0.
$$
The inner gain alone covers this uniformly, since $p>b/4\to\infty$. This proves (1) for every channel $1\le p\le n$. The excess is $a-\delta$, arbitrarily close to one by the choice of the fixed constants, proving the supremum.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005407/)

R. L. Frank, M. Loss and T. Weidl, [Pólya’s conjecture in the presence of a constant magnetic field](https://arxiv.org/abs/0710.1078), for the tiling case and the distinction from the ordinary semiclassical bound. M. Baur, [Exact eigenvalue counts for the disk](https://arxiv.org/abs/2611.38739), for the disk case. Here the field is uniform through the hole as well as in the annulus, in the symmetric gauge of the question.
