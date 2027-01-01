# PC-91384 · The sharp charging cost at depth four for thirteen to fifteen cells

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can changing the entangled groups during charging reduce the energy-uncertainty cost of a qubit battery?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091384/)

**Partial result**

Every admissible path for k = 4 and N = 13, 14, 15 has integrated energy standard deviation at least π. This is sharp and equality requires a synchronous path in a fixed partition. A four-variable rounded variance inequality handles arbitrary independent laws. The bound also holds for 3k < N < 4k when some fixed 3k+1 observed sites admit four independent groups of size at most k at each time, with the grouping free to change.

The proof permits arbitrarily frequent switches. For general k the packing assumption can fail, and the unrestricted ceiling conjecture outside the stated cases is left open.

## The result

For $k=4$ and $N=13,14,15$, the infimum is $\pi$ and is attained. The lower bound holds without any regularity condition on the changes of partition. At equality there is one fixed partition into four groups and a common nondecreasing angle from $0$ to $\pi/2$ for their all-zero to all-one rotations, with fixed relative phases.

More generally take $3k<N<4k$. Fix a set of $M=3k+1$ observed cells. Suppose at each time some admissible partition has the following property. After intersecting its blocks with the observed set and dropping empty fragments, the fragments can be combined into four groups of size at most $k$. The grouping may depend on time. The same conclusions hold. In the lower-bound argument only independence of computational outcomes between the four groups is needed.

The observable and the integration and equality arguments come from [3]. The new issue is a variance inequality for **four** groups, for which the two endpoint probabilities no longer determine the relevant quadratic moment. The five-pair example in [3] rules out this bound without some control on grouping.

## Four independent groups

Let $W_i$ be independent integer-valued variables in $[0,b_i]$ with $1\le b_i\le k$ and $\sum_{i=1}^4 b_i=3k+1$. Set
$$
 J=\left\lceil\frac{\sum_i W_i}k\right\rceil,\qquad \mu=\mathbb E J.
$$
I claim
$$
 \operatorname{Var}J\le \mu(1-\mu/4). \tag{1}
$$

Maximize $\mathbb E J^2-\mu-3\mu^2/4$ over the compact product of the four probability simplices. Holding the other three laws fixed, one can preserve $\mu$ and maximize the linear functional $\mathbb E J^2$ at an extreme law supported on at most two points. Indeed normalization and the mean constraint give at most two independent equalities. Do this successively, retaining a global maximum. Thus take each $W_i$ to equal its lower or upper value according to an independent Bernoulli bit $B_i$ with parameter $p_i$. For a constant one may append a distinct unused value with probability zero. Order the two values increasingly.

As a function on the entire four-cube, $J$ is increasing and every edge increment is zero or one. Replacing $W_i$ by $b_i-W_i$ replaces $J$ by $4-J$ since $M=3k+1$. If its entire range is in $[1,3]$, then
$$
 \operatorname{Var}J\le (3-\mu)(\mu-1)=1-(\mu-2)^2\le\mu(1-\mu/4).
$$
Otherwise we can therefore assume the minimum is zero, forcing all lower values to vanish. Put $Y=\sum_i B_i$. Every singleton has $J=1$, and $J\le Y$. If the maximum is four, every monotone path from bottom to top must increase by one on every step, so $J=Y$. In this case (1) is Cauchy–Schwarz on the $p_i$.

### Maximum three

Here $D=Y-J$ is an increasing Boolean function, zero for $Y<2$. Write
$$
 \lambda=\sum_i p_i,\quad r=\lambda/4,\quad
 V=\sum_i(p_i-r)^2,\quad d=\mathbb E D .
$$
The tensorization of variance gives
$$
 \operatorname{Var}D\le\sum_i p_i(1-p_i)\mathbb E(\partial_iD)^2
 =\sum_i\operatorname{Cov}(B_i,D)=\operatorname{Cov}(Y,D).
$$
Indeed $\partial_iD$ is the value at bit one minus that at bit zero and belongs to $\{0,1\}$. The variance bound follows by exposing the independent bits successively, summing the squared martingale increments and applying conditional Jensen to each remaining average. Consequently
$$
 \operatorname{Var}J\le\lambda-\lambda^2/4-V-d(1-d).
$$
Since $\mu=\lambda-d$, the excess over the right side of (1) is at most
$$
 -V+d(5d/4-\lambda/2). \tag{2}
$$

To control $d\le\Pr(Y\ge2)$, replace the largest and smallest parameters by their common average, repeatedly. For a pair $p_i,p_j$, the part of this probability depending on their product at fixed sum has coefficient $\Pr(Y_{\rm rest}=0)-\Pr(Y_{\rm rest}=1)$, of modulus at most one. Averaging increases their product by $(p_i-p_j)^2/4$ and decreases $V$ by twice that. The parameters tend to $r$ since the squared range must tend to zero. Telescoping gives
$$
 d\le 6r^2-8r^3+3r^4+V/2\le 8r/5+V/2 .
$$
For $0\le r\le2/3$, $6r-8r^2+3r^3\le6r-6r^2\le3/2$. On $[2/3,1]$ the cubic is decreasing, since its derivative is convex and negative at both ends. Hence $5d/4-\lambda/2\le5V/8$, which proves (1) by (2).

### Maximum at most two

Write $a=\Pr(Y\ge1)=\Pr(J\ge1)$ and $b=\Pr(J=2)$. It suffices to show
$$
 2b\le\tfrac34(a+b)^2.
$$
For $a>0$ the ratio $b/(a+b)^2$ is increasing for $0\le b\le a$. Use $b\le\Pr(Y\ge2)$. At fixed $a=1-s^4$, $0\le s\le1$, AM–GM on the four products $\prod_{j\ne i}(1-p_j)$ gives
$$
 \Pr(Y=1)=\sum_i\prod_{j\ne i}(1-p_j)-4s^4\ge4s^3-4s^4.
$$
Thus we may take $b=1-4s^3+3s^4$ in the comparison. The right side minus the left becomes
$$
 (1-s)^3(1+3s+6s^2+6s^3+3s^4-3s^5)\ge0 .
$$
The case $a=0$ is immediate. This proves (1).

## Packing and the charging path

For $k=4$, observe any thirteen cells. Merge the independent fragments as long as two have total size at most four. If five or more remain, the smallest five have sum at least fourteen. Indeed, if the minimum is one the other four are at least four, if it is two they are at least three, and otherwise all are at least three. Thus four always suffice and fewer cannot hold thirteen cells.

Let $J$ now be the fixed diagonal observable that rounds up the observed excitation count divided by $k$. At every time its distribution satisfies (1) by the product assumption. With a horizontal lift of the ray, $s(t)=\|\dot\psi(t)\|=\Delta H(t)$ almost everywhere. For $\mu=\langle J\rangle$,
$$
 |\dot\mu|\le 2s(t)\sqrt{\mu(1-\mu/4)} .
$$
Thus $\theta=\arcsin\sqrt{\mu/4}$ satisfies $|\dot\theta|\le s(t)/2$. To justify integration through either endpoint, first clip $\mu$ into $[\epsilon,4-\epsilon]$, integrate on any subinterval, then let $\epsilon\downarrow0$. This proves absolute continuity as well. The change in angle is $\pi/2$, so $L\ge\pi$.

For clarity, equality follows by the projection argument of [3] without needing all equality cases of (1). Equality makes $\theta$ nondecreasing, and in the interior equality in the speed estimate gives
$$
 \dot\psi=\frac{\dot\theta}{\sin\theta\cos\theta}(J-4\sin^2\theta)\psi .
$$
For zero speed both sides vanish. With $\Pi_j$ the spectral projections of $J$, integration on the connected interior gives
$\Pi_j\psi=\cos^{4-j}\theta\sin^j\theta\,v_j$ for constant vectors $v_j$. The two extreme vectors are the all-zero and all-one strings on **all** cells up to phases, by continuity and stationarity on endpoint plateaus.

At any one interior time take a packing into four observed groups and include the unobserved cells of the original blocks with them, assigning any wholly unobserved blocks arbitrarily. This produces four independent pure factors. If $a_i,d_i$ are their observed all-zero and all-one probabilities, then $\prod a_i=\cos^8\theta$ and $\prod d_i=\sin^8\theta$. Since $a_i+d_i\le1$, AM–GM forces $a_i=\cos^2\theta,\ d_i=\sin^2\theta$ for all four. The extreme vectors $v_0,v_4$ then force every unobserved cell to have the same branch value as its observed group. Each physical factor is a two-branch rotation and cannot split across any nontrivial partition, so it must already be a single original block of size at most $k$.

With $j$ such groups in the one branch the observed count lies between $M-(4-j)k$ and $jk$, hence has label $j$. The constant vectors $v_j$ fixed by the expansion at this time propagate the same four groups and phases throughout. Conversely rotating four fixed groups synchronously attains $\pi$. The proof leaves unrestricted larger packings open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091384/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560)

[1] [PC-91384 proposal #13560](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560) and Sun, Lu and Jin, [Exact Entanglement-Depth Speed Frontier for Complete Quantum Charging](https://arxiv.org/abs/2605.16935).

[2] [Submission #14625](https://github.com/OpenRSI-Foundation/physics-commons/issues/14625) and [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/d5d5d6f9f1214d0278c29fa7695001c445e71b30/pc91384/proof.md).

[3] [Submission #15520](https://github.com/OpenRSI-Foundation/physics-commons/issues/15520), [rounded variance proof](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/proof.md) and [chain proof](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/chains.md).

## Prior work on this problem

The earlier contributions [#14625](https://github.com/OpenRSI-Foundation/physics-commons/issues/14625) and [#15520](https://github.com/OpenRSI-Foundation/physics-commons/issues/15520) treated pairs, depth three, two or three required groups, and restricted families of partitions. The five-pair obstruction in #15520 explains why a new four-group argument needs control of the number of independent parts.
