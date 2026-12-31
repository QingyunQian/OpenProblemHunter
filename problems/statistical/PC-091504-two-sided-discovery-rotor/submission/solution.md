# PC-91504 · Two-sided discovery times give an inradius above 1.95 for the square-lattice rotor shape

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does a clockwise rotor walk on the square lattice grow a disk?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/)

**Partial result**

In the $4n$-return normalization I obtain centered inradius strictly greater than $39/20$ and support greater than $200/97$ at any regular boundary point with a coordinate normal. The compatible-input entropy budget drops to $0.882$ bits per site, improving the $0.947$ used for the $1.88$ bound in #16339.

The common-circuit flux transfer and cycle frequency estimates are attributed to earlier work. The changes are the two-ended ordering constraints for discovery times and a negative-dependence estimate for marked matchings. The axial estimate assumes a regular point with that normal.

## Result and earlier work

Let $B$ be the deterministic convex limit of the range through the $4n$-th positive return divided by $n$. In that normalization I obtain
$$
r_{\rm in}(B)>39/20,\qquad h_B(\nu)>200/97
$$
for the centered inradius and, in the second inequality, a coordinate normal $\nu$ at a regular boundary point. The first inequality needs no regularity. Neither proves roundness.

Use the circuit and passage results of [Bou-Rabee and Peres](https://arxiv.org/pdf/2608.23545v1), the flux and signed-cut arguments of [Kuang #16090](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504/README.md), and the marked-cycle method of [Cao #16339](https://github.com/gitchw/physics-commons-contributions/blob/2776a29e7b0db70119514fdf7a1d5556deac409e/pc91504/proof.md). Cao proves inradius greater than 1.88 with an entropy budget of 0.947 bits per site. I reduce the budget to 0.882. The two changes are to use the direction of time ordering at **both** marked ends of a path, and to charge collisions at the second color of the matching using negative dependence.

## 1. The discovery constraint

Work in a lattice rectangle $Q$ obtained by dilating a fixed rational rectangle of positive area away from zero by $n$. Write $N=|Q|$. Follow through a deterministic $k=O(n)$ circuits exceeding the maximum distance to $Q$ and its neighbors. Write $\tau_v$ for discovery circuit, $a_v$ for initial rotor, $b_v$ for its direction at the end of discovery. Lemma 2.1 of Bou-Rabee and Peres gives at most one use per directed edge in a circuit and exactly four departures from every previously visited vertex in the next circuit. Thus $\tau$ is 1-Lipschitz, $b_v$ remains fixed at circuit ends, and the discovery departures at $v$ are the nonempty clockwise interval after $a_v$ through $b_v$, including a full turn if labels agree. For a neighbor $w$ let $I_v(w)$ indicate membership of the direction to $w$ in this interval.

The following two-sided consequence is useful when $a_v,b_v$ are both recorded,
$$
-I_v(w)\le \tau_w-\tau_v\le 1-I_v(w). \tag{1}
$$
Indeed a discovery departure reaches $w$ by that circuit. If $w$ is older, in the circuit discovering $v$ it makes four departures. By balance it receives four arrivals, hence exactly one from each neighbor, including $v$. This also proves the required implication when $I_v(w)=0$.

For two marked vertices $v,z$ at distance $D\ge2$, take any fixed shortest path between them. Its first step has time increment in a known interval of integer width one by (1), and its last step has the same width by using (1) backwards from $z$. The $D-2$ other steps each have width two. Thus $\tau_z-\tau_v$ belongs to a known interval of at most $2D-1$ integers. This reduces the earlier $2D+1$ alphabet even when both endpoint discovery rows are partial turns.

## 2. Encoding and the counting inputs

For clarity I recall Cao's injection. Fix the last-exit field $b$ on $Q$ and record the exterior arrival counts through boundary edges at cost $O(n\log n)$. Mark each initial directed two-cycle inside $Q$ by its undirected edge (a pair), and each longer directed cycle by one deterministically selected east step (a long mark). All marks form a matching. The initial labels are fixed at both endpoints of each pair and at the left endpoint of each long mark.

If two realizations have common records, compare their departure totals $m_v^i=4(k-\tau_v^i)+q_v^i$, with $q_v^i$ the discovery count from one to four. For $m_v^1>m_v^2$ every directional difference is nonnegative, and that for $a_v^2$ is strictly positive, by looking backwards in the common cyclic stack ending at $b_v$. Summing balance over the positive set shows each strictly positive difference leads back into the positive set, since differences directed into the set from outside are nonpositive. The analogous property holds for negative differences. At any site with the same initial label, a nonzero difference is a multiple of four and propagates to all neighbors. Hence agreement of times at one endpoint of a pair forces agreement at its other endpoint, and then at endpoints of adjacent pairs. If times agree at a recorded vertex on every cycle, the positive set would be closed under $a^2$ and contain no cycle, so is empty. The negative set is empty by the symmetric argument. Equal totals force equal inputs.

Use the same grid of spacing 256 from one corner, recording times by differences on its grid tree with at most 1025 choices per step and one absolute time. Order pairs by midpoint in $(y,x)$ order. If the distance $D$ to the nearest earlier pair, minimized over endpoints, is one, nothing more is needed. At distances two through six record the time difference between realizing endpoints in the alphabet of §1, and otherwise record the time at one endpoint relative to a nearest grid site with 1025 choices. Break all ties deterministically. Induction therefore gives agreement at both endpoints of every pair. Record each long mark's left endpoint time relative to the nearest pair endpoint for distances through six, and relative to the grid otherwise. For distances through four allow seven choices, including distance one by ordinary Lipschitz continuity. At distances five and six allow nine and eleven. The injection above now applies.

I use the following frequency estimates from Cao §§4–5 in exactly their original ordering. All bounds allow arbitrarily small fixed additive slack for all sufficiently large dilates, almost surely. Per site the densities of pairs and long marks are bounded by $a=1/8$ and $d=0.0092$. Pairs whose distance from earlier pairs exceeds $j$ have density at most $a p_j$, with
$$
p_1=2339/4096,\qquad p_j=(15/16)^{2j(j+3)}\quad(2\le j\le6).
$$
Sites farther than $j$ from all pairs have density at most $l_j=(15/16)^{4(j+1)^2}$ for $j=4,5,6$. These are inputs about the independent initial field. They use local pair avoidance, the explicit matching counts at distance one, and the rooted-cycle count for long marks. No probabilistic assumption on the conditional distribution given $b$ is made.

## 3. Cost of the matching and its times

Put weights $u=0.10$ per pair and $v=0.015$ per long mark and let $A=1+4u+2v$. Independently at each black vertex choose no edge with weight one or one incident edge with its marked type and corresponding weight. The long type is restricted to horizontal edges. Normalize by $A$, permitting choices going outside the rectangle for an upper bound. At an interior white vertex the incident choices have independent hit probabilities $p_h=(u+v)/A$ twice and $p_v=u/A$ twice. Thus the probability of at most one hit there is
$$
r=(1-p_h)^2(1-p_v)^2\left(1+\frac{2p_h}{1-p_h}+\frac{2p_v}{1-p_v}\right).
$$

The probability that every interior white vertex has at most one hit is at most the product of these probabilities. At one black vertex the vector of indicators for its possible white destinations has at most one entry equal to one. For two increasing functions of disjoint coordinate sets their covariance is nonpositive. Indeed subtract their values at the zero vector and the two resulting nonnegative functions have zero product. This property is preserved by independent concatenation, by conditioning on the first vector, using the covariance inequality for the second and applying it to the two conditional expectations on the first. It also applies to two decreasing functions by negation. The event of at most one hit at a white vertex is decreasing, and distinct white vertices use disjoint coordinates. Iterating the inequality with products of their indicators proves the claim.

The matching weight sum is therefore at most $(Ar)^{N/2}\exp(O(n))$. With base-two logs the limiting upper cost per site as the typicality slack goes to zero is
$$
C_M=\tfrac12\log_2(Ar)-a\log_2u-d\log_2v.
$$
For $j=2,\ldots,5$ put $R_j=(2j+1)/(2j-1)$ and $R_6=1025/11$. Telescoping the alphabet sizes from §2 gives
$$
C_P=a\left(p_1\log_2 3+\sum_{j=2}^6p_j\log_2 R_j\right),
\quad C_L=d\log_2 7+\sum_{j=4}^6 l_j\log_2 R_j,
\quad C_G=256^{-2}\log_2 1025.
$$
There is no per-mark rounding since the numbers of possible records multiply.

Here are manual bounds. Substituting $p_h=23/286$, $p_v=20/286$ gives $Ar<1.387$. Use $\log_2 1.387<0.473$, $\log_2 10<3.322$ and $\log_2(200/3)<6.060$. This gives $C_M<0.7076$. For the other costs the following are termwise upper bounds, with $\log_2 3$ in the first row of the last column.

| $j$ | $p_j$ | $l_j$ when used | log increment |
|---:|---:|---:|---:|
|1|0.5711| |1.5850|
|2|0.2751| |0.7370|
|3|0.0980| |0.4855|
|4|0.0270|0.00158|0.3626|
|5|0.00573|0.000093|0.2896|
|6|0.00095|0.0000033|6.544|

The powers can be checked by repeated squaring. For logs reduce by powers of two to $1\le t\le2$ and put $z=(t-1)/(t+1)$. Use $2\sum_{i=0}^{7} z^{2i+1}/(2i+1)$ for a lower bound on $\log t$ and add $2z^{17}/[17(1-z^2)]$ for an upper bound. With $\log_2 7<2.808$ and $\log_2 1025<10.002$, substitution yields
$$
C_P<0.147,\quad C_L<0.0267,\quad C_G<0.00016,\quad C_M+C_P+C_L+C_G<c=0.882.
$$
Thus for some $\delta>0$ typical inputs compatible with any prescribed $b$ number at most $2^{(c-\delta)N}$ for large $n$. Take the typicality slack sufficiently small first.

## 4. Transfer to the shape

Here is the transfer using Cao §§6–7 and Kuang's flux identity. Put
$$
w(N)=(-1,1)/2,\quad w(E)=(1,1)/2,\quad
w(S)=(1,-1)/2,\quad w(W)=(-1,-1)/2.
$$
Use natural logs below and write
$$
f(t)=\sum_{j\ge1}\frac{(4t)^j}{2j(2j-1)},\qquad
F(z)=f(z_1^2)+f(z_2^2)+2(1/4-z_1^2)(1/4-z_2^2).
$$
For a fixed exact mean $z$ of $w(b)$, tilt to independent signs of means $2z_i$, independently at each site. Each pattern of this mean has probability $\exp\{-N[\log4-f(z_1^2)-f(z_2^2)]\}$ by Bernoulli entropy. Mutual arrows are forbidden in $b$ since last departures strictly increase along its arrows inside $Q$. Mutual-pair probability on each edge under this tilt equals $(1/4-z_1^2)(1/4-z_2^2)$. The probability of avoiding all pairs is at most the product of the individual avoidance probabilities. Indeed each pair precludes earlier incident pairs and is independent of all earlier nonincident events, so conditioning on earlier avoidance only raises its probability. Thus the number of possible $b$ at this mean is bounded by $\exp(N[\log4-F(z)]+O(n))$.

There are polynomially many means and each initial pattern has probability $4^{-N}$. The bound of §3 makes the probability of $F(z)>c\log2$ with a typical input summable. By eventual typicality and Borel–Cantelli, empirical means on every such rational rectangle eventually lie in the closed set
$$
K=\{z\in[-1/2,1/2]^2:F(z)\le c\log2\}.
$$

Take any local weak-star subsequential limit $E$ of the rescaled frozen difference field $w(b)-w(a)$. Rectangle differentiation and the initial law of large numbers give $E\in K$ almost everywhere. For each positive rational $s$ the flux calculation gives
$$
\int_{\mu<s}(E+\nabla\mu)\cdot\nabla\varphi=0
$$
for the gauge $\mu$ of $B$ and compactly supported smooth tests. In brief, telescope $\varphi(v/n)$ along the closed walk through $\lfloor ns\rfloor$ circuits and divide by $n$. First differences sum via the potential $w$, since every update changes it by the step vector. Each complete rotor turn contributes $n^{-3}\Delta\varphi$ to the quadratic term, giving $\int(s-\mu)_+\Delta\varphi$ by passage convergence. Partial turns and the cubic remainder cost $O(1/n)$ on bounded scaled sets. Integration by parts gives the display. The same field works for all $s$ by continuity. Taking $s$ above the test support in gauge, and integrating over smaller $s$, gives zero divergence of both $J=E+\nabla\mu$ and $\mu J$. Using Lipschitz test approximation yields $J\cdot\nabla\mu=0$ almost everywhere.

Consequently $|\nabla\mu|\le\max_K |z|$ almost everywhere and $\mu$ has this Lipschitz bound by mollification. At regular boundary points with normal $\nu$, $\nabla\mu=\nu/h_B(\nu)$ and $1/h_B(\nu)\le\max_K|\nu\cdot z|$ by taking limits from differentiability points where the flux identity holds, using convexity. At $t=|z|^2$ the minimum of $F$ occurs at an equal split of the two squares. Writing them as $t/2\pm h$, the quadratic terms of $f$ gain $(8/3)h^2$, the product loses $2h^2$ and all higher terms gain by convexity. The equal-split expression increases with $t$, and $F$ also increases in each square separately since $f'\ge2$ while the product costs at most $1/2$ in derivative.

At $t=(20/39)^2$, $2t>0.5259$ and $1/4-t/2>0.118$. Thus the first five terms alone give
$$
2 f(t/2)+2(1/4-t/2)^2
\ge2\sum_{j=1}^5\frac{0.5259^j}{2j(2j-1)}+2(0.118)^2>0.612>c\log2 .
$$
Also $f(0.485^2)=\log2+0.985\log(0.985)+0.015\log(0.015)>\log 2-0.015(1+4.21)>c\log 2$, using $-x\log x\le1-x$ and $\log(200/3)<4.21$. Compactness now gives both asserted strict bounds.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682)

[Proposal #14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682), [Bou-Rabee and Peres](https://arxiv.org/abs/2608.23545), Lemma 2.1 and passage convergence, [Kuang #16090](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504/README.md) for the cut and flux arguments, [Cao #16339](https://github.com/gitchw/physics-commons-contributions/blob/2776a29e7b0db70119514fdf7a1d5556deac409e/pc91504/proof.md) for the marked-cycle injection, frequency bounds in §4 and entropy-to-support argument in §§6–7.

## Prior work on this problem

[Kuang #16090](https://github.com/OpenRSI-Foundation/physics-commons/issues/16090) gave the flux and cut method. [Cao #16339](https://github.com/OpenRSI-Foundation/physics-commons/issues/16339) used last exits to obtain 1.88. Two refinements of the entropy estimate now yield a strict lower bound of 1.95.
