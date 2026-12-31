# PC-91585 · Linear mean growth and the two-thirds variance law for the two-dimensional hierarchical mirror model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does mean conductance in the two-dimensional hierarchical Lorentz mirror model grow by one twelfth per generation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/)

**Full solution**

Yes. For every positive even start I obtain $\mathbb E C_{n+1}-\mathbb E C_n\to1/12$, hence $\mathbb E C_n/n\to1/12$, and $\operatorname{Var}(C_n)/\mathbb E C_n\to2/3$. The main step proves divergence of the mean in the marginal dimension. A finite stochastic lower comparison gets the mean above 44. Explicit moment inequalities then keep its increment positive after at most three more steps.

This is a computer-assisted proof for the stated hierarchical recursion. Its only finite bootstrap from small conductance uses a 33-state rational lower comparison with all discarded mass sent to zero. No simulation or Gaussian closure enters the result. It does not address the nonhierarchical lattice.

## 1. Strategy

Let $m=\mathbb E C_n$, $v=\operatorname{Var}C_n$, and $W=\mathbb E(C_n-m)^4$. Use primes for the next step. The large-mean argument of Lefevere and Madrid needs $m\to\infty$. To establish this for the marginal recursion, I show that once $m>44$, the ratio $v/m$ enters the invariant interval $[0,0.85]$ in at most three steps and the mean then grows by a uniformly positive amount. An integer lower comparison proves entry even for $A=2$.

Write $S=L+R$, $D=L-R$ and
$$
 T=\frac{D^2-1}{S-1}.
$$
There is no pole since $S$ is even, and $T=1$ at zero. The conditional mean and variance of the crossing count are
$$
 f=\frac{S+1-T}{4},\qquad
 w=\frac{2LR(L-1)(R-1)}{(S-3)(S-1)^2}.
$$
These follow by summing indicator variables for left-right pairs. A specified pair occurs with probability $1/(S-1)$ and two disjoint specified pairs with probability $1/((S-1)(S-3))$ when available. Both moments vanish for empty pools. We use
$$
 w\le S/8+1/2 .
$$
Indeed at $S\ge4$ use $LR\le S^2/4$ and $(L-1)(R-1)\le(S-2)^2/4$ for positive pools. The resulting polynomial difference $(S+4)(S-3)(S-1)^2-S^2(S-2)^2$ equals $3z^3+19z^2+33z+8$ at $z=S-4$.

## 2. Finite-generation bounds

Use the Lefevere–Madrid size-bias coupling $C_n\le C_n^s\le C_n+2$, where $\mathbb E C_n g(C_n)=m\mathbb E g(C_n^s)$. Here are details of why it applies. It holds initially and carries over to the independent two-copy pools by size biasing one uniform summand. The size-biased output can be sampled by reweighting the input pools by $LR/(S-1)$, marking a crossing and matching the remaining $L-1,R-1$ endpoints uniformly. The reweighted pools are a mixture over $0<t<1$ of independent size-biased pools tilted by the decreasing factor $t^{L-1}$ or $t^{R-1}$, since $\int_0^1 t^{S-2}dt=1/(S-1)$ on their positive support. By common quantiles each tilted pool is at most the corresponding original pool plus two. Add one endpoint on each side of an original matching, then delete same-side pairs until the two remaining sizes for the marked experiment are reached. A uniform insertion chooses the first new endpoint's partner uniformly. If that partner is old, its former partner is matched to the other new endpoint. This is uniform by the unique reverse deletion. Adding opposite colors gains at most one crossing. Deleting a same-color pair and reconnecting its former partners preserves uniformity and never increases crossings. The marked crossing gains one more. This proves the upper stochastic domination, and ordinary size bias gives the lower one. Common quantiles give the sandwich.

It follows that $v\le2m$, and with $Z=C_n-m$,
$$
 W=m\mathbb E[(C_n^s-m)^3-Z^3]\le m\mathbb E[6Z^2+12Z+8]=6mv+8m.
$$
Also $\mathbb E e^{s C_n}\le\exp(m(e^{2s}-1)/2)$ for $s<0$ by integrating the logarithmic derivative from $s$ to zero using the same coupling. Applying this to four copies with $s=-(\log 2)/2$ yields
$$
 \Pr(S<2m)\le e^{-(1-\log 2)m}\le e^{-0.3m}.
$$
Independence gives, for $Y=S-4m$,
$$
 \mathbb E D^2=4v,\quad
 \mathbb E D^4=4W+36v^2,\quad
 \mathbb E[D^2Y^2]=4W+4v^2,\quad
 \mathbb E[D^2Y]=4\mathbb E Z^3.
$$

## 3. An invariant region

Suppose $m\ge40$ and $v\le xm$, with $0.85\le x\le2$. Exact division gives
$$
 \mathbb E T=\frac{4v-1}{4m-1}+e,\qquad
 e=\frac{-4\mathbb E Z^3+\mathbb E[TY^2]}{(4m-1)^2}.        \tag{1}
$$
The covariance identity $\operatorname{Cov}(S,T)=-(4m-1)e$ now avoids a large cross-term estimate.

With terminating decimals denoting rationals define
$$
 a(x)=\frac{10x}{3.975^2\cdot6.3}
       +\frac{24x+0.8+4x^2}{3.975^2\cdot79}+0.001,\qquad
 b(x)=\frac{24x+0.8+36x^2}{1.975^2}+0.05 .
$$
Then $|e|\le a(x)$ and $\mathbb E T^2\le b(x)$. To check these bounds, $W\le(6x+0.2)m^2$ and $|\mathbb E Z^3|\le\sqrt{vW}\le2.5xm^{3/2}$. On $S\ge2m$, bound the absolute numerator $|D^2-1|$ by $D^2+1$. This adds $4v$ to the mixed fourth moment bound and at most one to the bound for $\mathbb E(D^2-1)^2$ after expansion. More precisely on this event one may bound the positive term of $\mathbb E[TY^2]$ by $\mathbb E[D^2Y^2]/(2m-1)$ and the negative part by $\mathbb E Y^2/(2m-1)$, which is smaller. For the square use the full nonnegative numerator with expectation $\mathbb E D^4-8v+1$. The possible extra one is handled below. On $S<2m$ use $|T|\le S+1\le2m+1$, $|Y|\le4m$. Thus the low-event contribution to (1) is at most $(2m+1)(4m/(4m-1))^2 e^{-0.3m}<0.001$. Its contribution to the second moment, together with $1/(2m-1)^2$, is below $0.05$. The bounds decrease for $m\ge40$ and the verifier uses a rational lower bound on $e^{12}$.

Set $d(x)=(1-x-0.007-a(x))/4$. Since $(4v-1)/(4m-1)\le x+1/159$, (1) and total variance give
$$
 m'-m\ge d(x),\qquad
 v'=\mathbb E w+\frac v4+\frac{4m-1}{8}e+\frac{\operatorname{Var}T}{16},
$$
$$
 \frac{v'}{m'}\le
 \frac{0.5+0.5/40+x/4+a(x)/2+b(x)/640}
 {1+\min(0,d(x)/40)} .
$$
These inequalities give the following outward bounds, checked as exact fractions in verify.py.

| $x$ | lower bound on $m'-m$ | upper bound on $v'/m'$ |
|---:|---:|---:|
| 2 | $-0.32$ | 1.25 |
| 1.25 | $-0.11$ | 0.95 |
| 0.95 | $-0.02$ | 0.85 |
| 0.85 | $0.009$ | 0.85 |

Starting above 44 therefore suffices for divergence.

## 4. Certified entry

The matching output is stochastically increasing under insertion of two endpoints of one color, by reversing the same-color deletion in §2. The recursion preserves stochastic order on even counts. Start a lower process at 2, storing the distribution of *half* the count on indices $0,\ldots,32$ in integer units of $1/U$, $U=2^{40}$. Given stored masses $p_i$ (summing to $U$), put $a_j=\sum_{i+l=j}p_i p_l$. For pool sizes $2i,2j$, the probability of $2k$ crossings is
$$
 P_{ijk}=\frac{(2i)!(2j)!(i+j)!\,4^k}
 {(2i+2j)!(2k)!(i-k)!(j-k)!},
 \qquad 0\le k\le\min(i,j).
$$
This counts chosen crossing endpoints, their bijection and the two residual matchings. For each $1\le k\le32$ set
$$
 p'_k=\left\lfloor U^{-4}\sum_{i,j}a_i a_j
                       \lfloor U P_{ijk}\rfloor\right\rfloor,
$$
taking missing entries to be zero. Set $p'_0=U-\sum_{k=1}^{32}p'_k$. Every positive retained mass is rounded down. All other mass goes to zero, so every step gives a stochastic lower bound, independent of the accumulation of rounding errors. The supplied short integer computation gives $44<\sum_k 2k p_k/U<45$ at step 500. Consequently every permitted start enters §3.

## 5. The limiting coefficient

As $m\to\infty$, the same estimates with $x=2$ and the actual $m$ in the denominators give $e=O(m^{-1/2})$, $\mathbb E T^2=O(1)$. Also $L/m,R/m\to2$ in probability by $v\le2m$. The conditional variance formula then gives $w/m\to1/2$ in probability and in mean by $w\le S/8+1/2$ and bounded second moments of $S/m$. Hence $m'=m+O(1)$ and
$$
 \frac{v'}{m'}=\frac12+\frac14\frac vm+o(1).
$$
The contraction gives $v/m\to2/3$. Finally (1) yields $\mathbb E T\to2/3$, so $m'-m=(1-\mathbb E T)/4\to1/12$. Cesàro averaging proves the requested statement.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763)

R. Lefevere and H. Tasaki, [Hierarchical Lorentz Mirror Model](https://arxiv.org/abs/2602.07988), for the recursion, conditional moments and prediction. R. Lefevere and I. Madrid, [Large deviations for the hierarchical Lorentz mirror model](https://arxiv.org/abs/2612.17868v1), especially Theorem 4.5, the marginal-dimension discussion and §7. I use their size-biased coupling and the large-mean contraction from §7. The new step is an explicit entry and invariant region for the marginal case, where geometric growth is unavailable.
