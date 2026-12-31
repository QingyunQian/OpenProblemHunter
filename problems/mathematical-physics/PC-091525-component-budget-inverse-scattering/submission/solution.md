# PC-91525 · A polynomial multiplicity bound for fixed component count and a size obstruction to large families

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a single acoustic far field have arbitrarily many two-component obstacle reconstructions?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091525/)

**Partial result**

For planar $C^2$ targets inside radius $R$ put $h=\lfloor (kR)^2/(2j_{0,1}^2)\rfloor$. At most $1+h(h+1)/2$ distinct two-component targets can have one prescribed pattern. With a common reflector the bound is $1+h$. More generally at most $b$ variable components give $\sum_{j=0}^b\binom hj$ candidates. A smaller difference region and its Dirichlet count can replace the disk budget.

The required size grows at least as the fourth root of family size at fixed frequency, or its square root with a common reflector. This does not rule out arbitrarily many reconstructions when the size can grow.

## Statement

Let $j_{0,1}$ be the first positive zero of $J_0$. Let $\mathcal T$ be a finite nonempty family with the same single-plane-wave complex far field at frequency $k$ as in the question. Each obstacle is a union of finitely many bounded $C^2$ Jordan domains with disjoint closures and connected exterior. Suppose each member has at most $b$ components besides those common to the entire family. For each nonempty subfamily $S$ define
$$
 G_S=\text{unbounded component of }\mathbb R^2\setminus\bigcup_{D\in S}\bar D,\quad
 X_S=\operatorname{int}(\mathbb R^2\setminus G_S),\quad
 Y_S=X_S\setminus\bigcap_{D\in S}\bar D .
$$
Let $N(Y)$ count Dirichlet eigenvalues at most $k^2$ with multiplicity. Define
$$
 h=\min\left(\left\lfloor N(Y_{\mathcal T})/3\right\rfloor,
 \left\lfloor k^2 |Y_{\mathcal T}|/(2\pi j_{0,1}^2)\right\rfloor\right).
$$
Then $|\mathcal T|\le \sum_{j=0}^{b}\binom hj$, where binomials above the upper index are zero. In particular this is polynomial in the spectral count at fixed component budget. Yin's Proposition 2 gives an exponential count for analytic targets allowing arbitrary component number. I use that proof's subdivision and add the component constraint, an area payment and an argument permitting the $C^2$ class in the question.

## Exposed components for smooth walls

By exterior uniqueness and unique continuation all members of $S$ have one common total field on $G_S$. It extends by zero in trace on the boundary there, since at each boundary point at least one member has a wall. If two member components share a relatively open arc exposed on its same side to $G_S$, those two components coincide. In detail, the local argument of Wu and Yang, Lemma 7.1, uses only the two agreeing exterior fields adjacent to the arc. Follow the coincidence set on the two chosen Jordan curves in the unbounded exterior for **that pair**. At any limit point all their other components are a positive distance away. Both curves have the same exterior normal. In graph coordinates the region above the two graphs belongs locally to the same exterior. The normal-derivative expansion (7.1) for the real part on each side gives constant nonzero derivative sign along a vertical segment between unequal graph heights for every sufficiently small nonzero horizontal displacement. The lower wall's field vanishes on both ends by agreement from above. Thus the graphs cannot separate. This gives closedness as well as openness along the component, exactly as in the cited proof. The real field is nontrivial since it agrees at infinity with the incident cosine up to a decaying error. No conclusion about hidden walls of unrelated components is needed.

At a nonsingleton node $S$ an exposed arc of a noncommon component exists. Remove the closures of all components common to $S$ from the plane. The remainder is connected by the disjoint Jordan property. Join a distant point through it to a point in the interior of a noncommon component. The first meeting with the closed obstacles gives a point of $\partial G_S$ away from the common components. On a relatively open patch there, the finitely many closed component boundaries cover the patch. One contains a nonempty relatively open subset by Baire's theorem. Locally this gives a full exposed smooth arc: in a small chart where the boundary of $G_S$ lies on the chosen curve, each connected open side is entirely in $G_S$ or entirely out, and one is in. The interior side is excluded. By the preceding continuation argument no different component covers a subarc of this exposed arc. Its intersection with each different closed component has empty relative interior (interior points of obstacles cannot be on $\partial G_S$). Shrinking again gives a small ball meeting just this one component $C$, possibly repeated as a whole.

## Two payments along each branch

Split $S$ into those with $C$ and those without, denoted $S_+$ and $S_-$. The exposed ball shows that $G_{S_-}$ increases, since the ball connects through $G_S$ to infinity. For either child $A$, $Y_A\subseteq Y_S$. If $G_A$ increases, choose a connected component $Q$ of $G_A\cap X_S$. This intersection is nonempty because the complement of $G_S$ is the closure of its interior. Then $Q$ lies in $Y_S$ and is disjoint from $Y_A$. On $Q$ the common total field for $A$ has zero boundary values. Indeed the boundary lies on $\partial G_A$ or $\partial G_S$, and agreement with the field of $S$ from $G_S$ gives zero on the latter wherever it lies inside $G_A$.

The only other possibility is $G_{S_+}=G_S$. A thin connected exterior collar of $C$ misses all other components of members of $S_+$, and meets $G_S$, hence lies in $G_S$. Use instead the component $Q$ of $G_{S_-}\cap X_S$ meeting the interior side of the exposed ball. It is trapped inside $C$ by that collar, so it lies outside $Y_{S_+}$. The field of $S_-$ supplies the same zero boundary values.

In both cases the real and imaginary parts are independent real Dirichlet eigenfunctions on $Q$. A real linear dependence would continue to the corresponding unbounded exterior and contradict the incident cosine and sine at infinity. They have locally finite energy up to each smooth obstacle. On the bounded open set $Q$ they belong to $H^1_0$ by truncating towards zero, as in Yin's proof, so no smooth intersection assumption enters. The connected ground state is simple, hence $N(Q)\ge3$. Also either such eigenfunction changes sign by orthogonality to the first. Its positive and negative parts have Rayleigh quotient $k^2$ on their respective open sign sets by truncation and the weak equation. Each set has area at least $\pi j_{0,1}^2/k^2$ by Faber–Krahn. Thus each step spends at least three eigenvalues and area at least $2\pi j_{0,1}^2/k^2$ on disjoint open subsets of the parent. For the spectral count use zero extension and the min-max principle. This proves the depth bound $h$.

## Counting decisions

Every plus branch fixes a previously unfixed whole component for all descendants. Thus a root-to-leaf word has at most $b$ plus signs. The words are prefix-free, so padding them on the right by minus signs to length $h$ remains injective. Counting by plus positions proves the bound, including when the first split creates additional common components. For a containing disk, $Y_{\mathcal T}$ has area at most $\pi R^2$, giving the stated numbers for $b=2,1$.

The same estimate holds for infinite candidate lists by applying it to arbitrary finite sublists. For fixed realizable data, the common scattered field near infinity has modulus strictly less than one outside a sufficiently large disk containing a reference target. Any other target protruding farther would have an outermost point approached on an outward ray in the common exterior. The field there cannot vanish, a contradiction. This recovers finiteness for the given class even when no radius is supplied, while permitting the radius to depend on the data.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091525/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15289)

[Yin, §8.1 and Proposition 2](https://arxiv.org/pdf/2612.35174) gives the spectral subdivision for analytic components. [Wu and Yang, Lemma 7.1 and §7](https://arxiv.org/pdf/2612.38266) supplies planar arc continuation and the component question. [Faber–Krahn inequality](https://arxiv.org/abs/2504.13053) is used on the two sign sets. I also checked [Diao, Liu and Tao](https://arxiv.org/pdf/2612.39303) for related rigidity and flexibility.
