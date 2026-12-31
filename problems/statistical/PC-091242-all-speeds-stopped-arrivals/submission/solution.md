# PC-91242 · Uniqueness for every speed ratio and gap law at moving-type bias at least nine to one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the Junge–Lyu fixed point unique in asymmetric ballistic annihilation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091242/)

**Partial result**

I prove uniqueness of the Junge–Lyu fixed point for all $v>0$ and every atomless positive gap law whenever $\lambda\le1/10$ or $\lambda\ge9/10$. The estimate is uniform even as the minority speed tends to zero. At a putative root a renewal identity bounds the expected number of particles needed to decide a spatial arrival test times its failure probability. This gives uniform control of arrival distribution functions between two roots, without a moment assumption on distances or arrival indices.

This is a partial answer. It leaves intermediate type ratios outside the theorem. The improvement over earlier gap-independent results consists of a fixed bias window valid simultaneously for all speed ratios and a larger window even at comparable speeds.

## Theorem

Use the half-lines and the function $F$ of PC-91242. For every $v>0$ and every atomless law of i.i.d. strictly positive gaps, the equation $p=F(p)$ has exactly one solution if
$$
          \min(\lambda,1-\lambda)\le 1/10.
$$
There is no moment condition. This proves a uniform region of uniqueness. The general question is open beyond this and other known regions.

Reflection and rescaling time send $(\lambda,v)$ to $(1-\lambda,1/v)$ and exchange the branches of $F$. Take $\lambda\ge9/10$, and set
$$
 \epsilon=1-\lambda,\qquad R=\lambda(1-p),\qquad L=\epsilon(1-p).
$$
Let $I,J$ be the arrival indices from the left and right half-lines and $X,Y$ their respective travel distances. An absent arrival has infinite index and distance. The times are $X$ and $Y/v$. Write $r=\Pr(X<\infty)$ and $l=\Pr(Y<\infty)$.

I use the existence, sign and product results of [Zhang and Cui, §§7–10](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md). In particular there is a root, and at any root
$$
       \max(r,l)=1,\qquad 2p(1+\min(r,l))=1 .
$$
Indeed, when both masses are below one the product equality $p(1+r)(1+l)=1$ there makes the sign of $p-F$ strictly positive. For our bias the second branch of $F$ is at most $(2\epsilon-1+1)/(2\epsilon+2)=\epsilon/(1+\epsilon)$ by monotonicity in $\alpha$. The first branch decreases in $\alpha$, giving
$$
 4/9\le (2\lambda-1)/(2\lambda)\le p\le\lambda/(1+\lambda)<1/2.
$$
At a root the smaller mass is thus at most $1/8$. Since $r\ge R\ge9/20$, this implies
$$
             r=1,\qquad 0<l\le 1/8,\qquad p=\frac{1}{2(1+l)}. \tag{1}
$$

## 1. Spatial measures

Products below are convolutions on $[0,\infty)$, and scalars stand for masses at zero. Write $g,f$ for the laws of $X,Y$ restricted to finite values. Let $H,K$ be the measures of $X+Y$ on finite races won by the right mover ($vX<Y$) and left mover ($vX>Y$), respectively. Independence of the halves and absence of ties give $H+K=gf$. Let $W$ measure the distance from the boundary to the initial position of the partner when the first particle on the positive half-line is a right mover colliding head-on with a left mover.

We need the following distance version of the first-particle identities in [Zhang and Cui, §§3–6](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md):
$$
\begin{aligned}
 f &=\mu(L+p f^2+pH)+W f,\\
 g &=\mu(R+p g^2+pK)+W g,\\
 W &=\mu f(R-pH)=\mu g(L-pK).
\end{aligned} \tag{2}
$$
Here $\mu$ is the original gap law. To justify the marking, the hitting event at a given index is determined by the prefix through that index. Its extreme velocity shields its path and those of earlier candidates from the suffix. Each successful block contributes the sum of its gaps including its first approach gap. The gaps after its final site are fresh.

On the right half-line an immediate left mover contributes $\mu L$. A stationary first particle must be hit by a first left mover, followed by another left hit starting beyond that mover. Their parallel trajectories and shielding give the two independent blocks in $\mu p f^2$. A head-on first pair leaves the independent block in $Wf$. For a first right mover hitting a stationary particle, the first right and first left attackers viewed from that target must be the original first particle and the eventual first left exit, in that arrival order. The approach gaps on the two sides of the target are disjoint. Their summed distance is exactly the distance from particle one to the exiting particle's starting point. Adding the boundary gap gives $\mu pH$. Reading a head-on block from the other end gives the same pair measure since the interior distances are unchanged and the exterior approach gap is independent.

For insertion, delete an initial right mover and require a first left hit at its starting point. This has weight $\mu R f$. Upon insertion the new ray either meets that mover or first hits a stationary target. In the latter case the left attacker absorbed there in the deleted system becomes the first exit. Beyond its starting site one more fresh left-hit block was needed for the deleted system's first exit. The disjoint distance sums give $W+\mu p H f$. Reading from the other end proves the other identity. This uses the same prefix partitions as the index argument, with no independence between distance and index.

Put $A=L+pH$ and $Q=R+pK$. Then
$$
 f=\mu[A+(1-A)f^2],\qquad g=\mu[Q+(1-Q)g^2],
 \qquad \mu(1-A)f=W+p\mu f\ge0. \tag{3}
$$
At a root the total masses of $A,Q$ are $l/(1+l),1/2$, respectively, by (1), the first equation, and $A+Q=1-p+pfg$.

## 2. A stopped inspection bound

Work at one root. Let $S_j$ be the sum of the first $j$ gaps in the half-line used for $X$, with $S_0=0$. Define a positive measure
$$
 U(B)=\sum_{j\ge1}\Pr(I\ge j,\ S_{j-1}\in B).
$$
It is locally finite by domination by the ordinary renewal measure. Indeed its mass up to $T$ is bounded by $e^{sT}/(1-\mathbb E e^{-sS_1})$ for every $s>0$. The next gap is independent of having reached this step, so telescoping yields
$$
                U(1-\mu)=1-g.
$$
The inverse of $1-\mu$ in locally finite measures is $\sum_{k\ge0}\mu^k$.

Write $|M|_0$ for the total mass of a finite positive measure. Set
$$
 a=1-g,\quad b=l-f,\quad h=|H|_0-H,\quad k=|K|_0-K.
$$
Each signed measure has nonnegative cumulative mass on $[0,t]$ for all $t\ge0$. This property is preserved by convolution with any positive locally finite measure. We have $h+k=l a+g b$. Substituting $Q=1/2-pk$ and $A=l/(1+l)-ph$ in (3) gives
$$
\begin{aligned}
 a^2&=(1-\mu)(1+g^2)+2p\mu(1+g)a k,\\
 b&=l(1-\mu)+\mu[(l+f)b/(1+l)+p(1-f^2)h].
\end{aligned}
$$
Divide the first line by $1-\mu$ and multiply the second by $U$. This gives exact identities
$$
\begin{aligned}
 Ua &=1+g^2+2p\mu(1+g)Uk,\\
 Ub &=l a+\mu[(l+f)Ub/(1+l)+p(1-f^2)Uh].
\end{aligned} \tag{4}
$$

Fix any finite $T$. Let $D,B$ denote the suprema over $0\le t\le T$ of the cumulative masses of $Ua,Ub$. Both are finite. On these intervals the cumulative mass of either $Uk$ or $Uh$ is bounded by that of their sum $lUa+gUb$, hence by $lD+B$. Convolution by a probability measure cannot increase such an upper bound. In the second equation the contribution of $-p\mu f^2 Uh$ is nonpositive in cumulative mass. Consequently
$$
 D\le 2+4p(lD+B),\qquad B\le l+\frac{2l}{1+l}B+p(lD+B).
$$
By (1),
$$
 B\le\frac{2l(1+l)+lD}{1-2l},\qquad
 D\le \frac{2(1+l)}{1-5l+2l^2}\le\frac{72}{13}<6.
$$
Since $(Ua)([0,t])=\int_{[0,t]}\Pr(X>t-s)\,U(ds)$, we obtain the uniform estimate
$$
             U([0,t])\Pr(X>t)<6 \qquad(t\ge0). \tag{5}
$$
The two factors are evaluated at the same root. In particular this argument does not require a finite expected hitting index.

## 3. Between two hypothetical roots

Suppose $p_1<p_2$ are roots and put $\Delta=p_2-p_1$. Use subscripts for the corresponding laws. To test $X>t$, inspect pairs of gaps and velocities until
$$
                 \tau=I\wedge \min\{j\ge1:S_j>t\}.
$$
The stopped record determines the event and has mean length $U([0,t])$. For each $t$ order the two roots as $i,j$ so that $P_i=\Pr_i(X>t)\ge P_j=\Pr_j(X>t)$. If $P_i=0$ there is nothing to bound.

The relative entropy from stopped law $i$ to stopped law $j$ equals $U_i([0,t])\,d(p_i\Vert p_j)$, with $d$ the Bernoulli relative entropy. Indeed the likelihood is the product of the step likelihoods up to the common stopping rule. Each log increment is bounded, and its mean conditional on inspecting that step is $d(p_i\Vert p_j)$ since only the stationary probability changes. Integrability follows from the finite mean record length. Grouping records according to the binary test and using the log-sum inequality yields
$$
 \frac{(P_i-P_j)^2}{2P_i}\le d(P_i\Vert P_j)
 \le U_i([0,t])\,d(p_i\Vert p_j)
 \le U_i([0,t])\frac{\Delta^2}{2(20/81)} .
$$
For the outer bounds the second derivative in the first argument at $z$ is $1/[z(1-z)]$. It is at least $1/P_i$ between the two event probabilities and at most $81/20$ between the roots. Endpoints follow by limits. By (5),
$$
          \sup_t |(g_1-g_2)([0,t])| \le\sqrt{243/10}\,\Delta<5\Delta.
$$

## 4. The minority arrival law cannot change enough

Use $\|M\|=\sup_J |M(J)|$ over intervals, including all endpoint conventions and unbounded intervals. Convolution with a positive measure costs at most its total mass. Put $N=\|f_1-f_2\|$ and $G=\|g_1-g_2\|$. Subtracting cumulative values gives $G\le10\Delta$. For a fixed $X$ the conditions $X+Y\in J$, $vX<Y$ cut out an interval in $Y$, and likewise with $Y$ fixed. Subtracting the product measures one factor at a time therefore yields
$$
 \|H_1-H_2\|\le N+l_2G.
$$
Also $\|\epsilon-H_2\|\le\max(\epsilon,l_2)\le1/8$, since both terms are positive measures separately. Hence
$$
 \|A_1-A_2\|
 =\|\Delta(\epsilon-H_2)+p_1(H_1-H_2)\|
 \le \Delta/8+p_1(N+10l_2\Delta).
$$
The exact subtraction of (3) is
$$
 f_1-f_2=\mu[(1-A_1)f_1+(1-A_2)f_2](f_1-f_2)
      +\mu(1-f_1 f_2)(A_1-A_2).
$$
The first multiplier is positive by (3), of mass $\sum_i l_i/(1+l_i)$. Therefore
$$
 \left[1-\frac{l_1}{1+l_1}-\frac{l_2}{1+l_2}-(1+l_1l_2)p_1\right]N
 \le (1+l_1l_2)(1/8+10p_1l_2)\Delta .
$$
The bracket is positive by $l_i\le1/8$, $p_1\le1/2$. By (1),
$N\ge l_1-l_2=2(1+l_1)(1+l_2)\Delta$.
After division by $\Delta$, the left side is thus at least
$$
 2(1-l_1l_2)-(1+l_1l_2)(1+l_2)\ge 423/512 .
$$
The right side is at most $(65/64)(1/8+5/8)=390/512$. This contradiction establishes uniqueness.

## Check

The accompanying exact enumeration uses gaps 1 and 2 with equal weights and speeds $+1,0,-17/19$. No tie is possible in the tested degrees since total length is at most 12. The program constructs collisions directly by sorting pair meeting times, then compares both distance-marked identities (2) coefficient by coefficient. This discrete finite check tests the algebra and the marking convention only. The infinite-system proof above uses the stated atomless hypotheses.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091242/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094)

[Junge and Lyu, The phase structure of asymmetric ballistic annihilation](https://arxiv.org/abs/1811.08378), question following Theorem 1. I use [Zhang and Cui, §§3–10](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md) for the first-hit decomposition, root criterion and existence.

[Submission #11994](https://github.com/DavetheSlayer/physics-commons-solutions/blob/6444be8bc84db43e5708ec0b30a0df5c2634df1f/pc-91242/proof.md) derives the two-root secant strategy and proves regimes for specific spacing classes. [Submission #12508](https://github.com/yuema137/physics-commons-tasks/blob/df6ac9daa30f8535850b071cf3f4adbfbfb98390/results/pc-091242-arrival-scale/arrival-scale.md) handles general atomless laws with minority fraction at most $1/200$ for $v\ge1$ and $v^2/20000$ for smaller speeds, and reflections. [Submission #13769](https://github.com/fykuang02/open-problem/blob/7ff66295e563633973161780f33f203cac5ab081/problems/PC-91242/README.md) gives $\min(1,v)^{3/4}/300$, or $1/100$ if $v\ge2/3$, and reflections.

## Previous submissions

[Original question and partial proof #11094](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094) for the root criterion. [#11994](https://github.com/OpenRSI-Foundation/physics-commons/issues/11994) introduced the secant strategy. [#12508](https://github.com/OpenRSI-Foundation/physics-commons/issues/12508) and [#13769](https://github.com/OpenRSI-Foundation/physics-commons/issues/13769) proved speed-dependent distribution-free regions. I obtain 1/10 for every positive speed, without any gap moment assumption.
