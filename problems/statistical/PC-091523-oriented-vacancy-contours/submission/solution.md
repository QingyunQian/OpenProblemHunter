# PC-91523 · Vacancy percolation for critical inverse temperature at least 2.73, including crystal fields at most −6.16

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must vacancies percolate with diagonal connections in the free state at every first-order planar Blume–Capel critical point?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091523/)

**Partial result**

If $\beta_c(\Delta)\ge2.73$, occupied nearest-neighbor arms in the critical free state have an exponential tail. An infinite eight-neighbor vacancy cluster exists almost surely, and the critical point is first order. A separate comparison covers every $\Delta<-5.46-\log 2$, in particular $\Delta\le-6.16$. The proof bounds oriented boundaries of finite unions of dilute FK clusters using a 30-state rational certificate.

The remaining first-order points below the new inverse-temperature threshold are open. Pei's earlier range gives the stronger nearest-neighbor vacancy connectivity. The enlarged range here uses precisely the eight neighbors asked for.

## Statement and comparison

Use the Hamiltonian convention of the problem, with the crystal field outside the factor $\beta$. For $\beta_c(\Delta)\ge 273/100$ there are $C<\infty$, $b>0$ such that at criticality
$$
 \mu^0(0\longleftrightarrow\partial[-R,R]^2\text{ by nonzero nearest neighbors})\le C e^{-bR}.
$$
The free state almost surely has an infinite eight-neighbor vacancy component. The point must be first order by Pei's Theorem 1.1 on continuous points. The sufficient half-line in the field follows separately below.

Pei's Theorem 1.2 gives nearest-neighbor vacancy percolation when the critical inverse temperature is at least 5.79, in particular on $\Delta\le-14.36$. His Remark 6.6 describes a numerical threshold near 4.887 for bad plaquettes. The present argument controls a different event. It sums boundaries of unions of whole bond clusters with **occupied inner endpoints and failed bonds**, allowing low cost only when the outer endpoint is a vacancy. This gives the connectivity requested in the question. I make no claim of nearest-neighbor vacancy percolation in the extended range.

## Subcritical contour extraction

Work first at $\beta<\beta_c$ with $\Delta$ fixed. We give the inputs precisely, following Gunaratnam, Krachun and Panagiotis and Pei §§2,6.

* The plus and minus spin Gibbs states agree, since they are ordered and have the same zero magnetization. Thus periodic limits and the free measure agree. Pei's Lemma 6.1 on tori of side a power of two passes to this limit. For any finite set of distinct unit squares with specified corner patterns the probability is at most
$$
 \prod_{\text{squares}}\ \prod_{\text{four edges }ij} w(i,j),
 \qquad w(i,j)=x^{(i-j)^2},\quad x=e^{-\beta/4}.
$$
Here $i,j\in\{-1,0,1\}$ denote spins. Inconsistent prescriptions have probability zero. The field disappears because the partition function dominates both constant configurations of spin zero and spin one.
* Given the spins, open a bond independently with probability $1-e^{-2\beta}$ between equal nonzero neighbors, leaving all other bonds closed. The free dilute random-cluster measure is dominated by the wired one, whose probability of connection to infinity is the plus magnetization. In particular almost surely every bond cluster is finite. We use this fact only strictly below criticality.

Take any finite occupied path from zero to distance $R$ in maximum norm. Adjoin every bond cluster it meets. The resulting vertex set is finite, connected by lattice steps, and contains only occupied sites. Fill all finite complementary components. The cut between the filled set and its infinite complement is a bond in the graph-theoretic sense of a minimal nonempty edge cut, because both sides are connected. It dualizes to a **simple** lattice polygon. Indeed all dual degrees are even, any simple cycle in it already separates primal vertices, and a proper such subset contradicts minimality. Each inner endpoint is in the original union, as a filled hole has no edge to the infinite complement. Every cut edge is closed by construction. The polygon surrounds zero and spans at least $R$. This device avoids assuming anything about the finiteness of the original occupied component.

## A transfer bound that retains turns

Orient the dual polygon with the inside on the left. A directed dual edge has state $(i,j)$ for the inner and outer spins, $i=\pm1$, $j\in\{-1,0,1\}$. Consecutive edges visit a plaquette at their common endpoint. Apply the pattern inequality there. The crossed primal edge occurs once at each of its two ends. Split its conditional closed probability equally between the two. Its factor **per end** becomes
$$
 r(j)=\begin{cases}x&j=0,\\x^4&j=\pm1.\end{cases}
$$
Indeed opposite nonzero spins already cost $x^4$ in $w$ and equal nonzero spins require a square root of $e^{-2\beta}$. All other plaquette edges retain their $w$ factors.

Write $C(i,k)=\sum_{u=-1}^1 w(i,u)w(u,k)$. For input $(i,j)$ and output $(k,l)$ the costs at a vertex, divided by $r(j)r(l)$, are

| motion | remaining weight |
|---|---|
| straight | $w(i,k)w(j,l)$ |
| left | $\mathbf1_{i=k} C(j,l)$ |
| right | $\mathbf1_{j=l} C(i,k)$ |

A left turn shares the inside corner. The unspecified fourth corner has been summed out. A right turn shares the outside one. Dropping any further agreements among spins only increases the bound. Simplicity ensures each plaquette in the product is distinct.

For perimeter $h>4$ the walk cannot turn the same way three times in succession, which would close four steps. Append a state $a\in\{-2,-1,0,1,2\}$ recording the signed current run of turns, positive for left. Straight resets to zero, left updates to $\max(a,0)+1$, right to $\min(a,0)-1$. Discard any update outside the range. Let $M$ be the resulting nonnegative 30 by 30 matrix, including the two factors $r$. With starting directed edge fixed, the total over polygons of length $h$ and all their compatible patterns is bounded by $\operatorname{tr}(M^h)$. A polygon gives a closed state walk. The trace additionally admits walks without spatial closure or self-avoidance. The initial direction and turn word determine every step.

The attached rational certificate proves $Mv\le(9999/10000)v$ with $v>0$ at $\beta=2.73$. It replaces $x$ by the reciprocal of the degree-15 Taylor sum for $\exp(2.73/4)$, an upper bound. The entries are nondecreasing in $x$. Iteration with rounding merely chooses a vector. The last check uses exact rational row ratios. Consequently the trace is bounded by $30\theta^h$ for some $\theta<1$, by diagonal scaling. By strictness and continuity this works uniformly even on $[2.73-\epsilon,\infty)$ for some $\epsilon>0$.

There are at most $O((h+1)^2)$ possible directed initial edges for a length-$h$ polygon surrounding zero. Summing the resulting exponential tail for $h\ge R$ proves the arm bound with uniform constants below the critical point in this range. Small $R$ can be absorbed into the prefactor.

## Passing to the free critical state

For fixed $R$ the occupied arm is a local increasing event in the site indicators. Its probability in any large finite box with free boundary is bounded by its free infinite-volume probability by the volume comparison for the dilute random-cluster model (the same comparison used in Pei §6.4). First send $\beta$ up to $\beta_c$ in the finite box, then send the box to infinity. This proves the stated critical estimate without assuming uniqueness there.

If the square $[-R,R]^2$ misses every infinite vacancy star cluster, the union of that square and all vacancy star clusters touching it or star-adjacent to it is finite. The outer star boundary gives a nearest-neighbor occupied circuit surrounding the square, by square-lattice matching duality. Equivalently apply the site annulus crossing duality to the absence of a vacant star path from the inner square to a sufficiently distant boundary. A surrounding occupied circuit of radius between $2^jR$ and $2^{j+1}R$ contains a site joined by an occupied path to maximum-norm distance at least $2^jR$ from itself. The sum of the translated arm bounds over the $O((2^jR+1)^2)$ possible sites and all $j\ge0$ tends to zero exponentially in $R$. This gives almost sure existence, hence positive probability at the origin by countability and translation invariance.

## Translating to the field

Here is a separate comparison which loses just $\log 2$ in the bulk exponent. Fix $\beta_0=2.73$ and $\Delta<-2\beta_0-\log 2$. For any $\beta\le\beta_0$ the conditional odds of occupation given the other spins, with $d$ occupied neighbors, are
$$
 2e^\Delta\cosh(\beta\sum_{y\sim x}\sigma_y)\ \le\ 2e^\Delta e^{\beta_0 d}.
$$
Dominate the site field, even with plus boundary, by a binary lattice gas with all-one boundary, interaction $\beta_0 n_i n_j$ and site exponent $(\Delta+\log 2)n_i$. The bound persists upon conditioning on the exterior occupations alone. Ordered heat-bath updates give the comparison since the upper odds increase with $d$.

With $n_i=(1+s_i)/2$ this gas is Ising with coupling $\beta_0/4$ and strictly negative field $H=(\Delta+\log 2+2\beta_0)/2$. Its plus limit is dominated by the **minus** state at zero field. For a short proof choose $H'\in(H,0)$ where the limiting Ising pressure is differentiable. The pressure exists independently of boundary by tiling squares and bounding the discarded edge energy by a constant times the cut length, and is convex. At a differentiability point finite-box derivatives for either boundary converge to its derivative by the secant inequalities. These derivatives are spatially averaged magnetizations. For plus boundary they are at least the infinite plus magnetization by domain monotonicity, and for minus boundary at most the infinite minus magnetization. Thus both infinite states agree by ordering. Field monotonicity on either side gives the domination.

In zero field with minus boundary, a plus component reaching distance $R$ has a surrounding contour of length at least $R$ with probability at most $e^{-\beta_0 h/2}$ per specified contour of length $h$, by flipping the interior. The same filling argument gives a simple dual polygon. Counting at most three nonbacktracking choices per step gives exponential decay since $3e^{-\beta_0/2}<1$. The estimate holds uniformly for finite boxes, hence in the minus limit. The dominating gas has no infinite occupied component. In the Blume–Capel plus limit an infinite open bond component would require an infinite occupied component, so the plus magnetization vanishes. This proves $\beta_c\ge\beta_0$ whenever $\Delta<-5.46-\log 2$, which includes $\Delta\le-6.16$.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091523/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15287)

[Gunaratnam, Krachun and Panagiotis](https://arxiv.org/pdf/2210.13394) for the dilute random-cluster formulation and comparisons. [Yan Ru Pei, Theorems 1.1–1.2, Lemmas 6.1 and 6.4 and Remark 6.6](https://peabrane.github.io/files/papers/24792388.pdf) for the continuous case, the prior range, the chessboard input and the bad-plaquette comparison.
