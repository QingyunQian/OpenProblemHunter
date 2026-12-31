# PC-91350 · A 1.93 upper coefficient for the high-dimensional contact-process threshold gap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are the survival and percolation thresholds of the nearest-neighbor contact process distinct on every lattice Z^d for d ≥ 2?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/)

**Partial result**

With $D=2d$ and the rate per ordered edge, for all sufficiently large dimensions $\lambda_p\le D^{-1}+2.93D^{-2}$ and $0\le\lambda_p-\lambda_1\le1.93D^{-2}$. The exploration credits whole connected families alive at one time, via a squared component-size moment on a marked Poisson tree.

This improves Kuang's upper gap coefficient 2.70. It uses Cao's product domination theorem as an input and gives no explicit onset dimension. It concerns the original lattice and ordinary nearest-neighbor spatial connectivity.

## 1. Bound and input

Let $D=2d$. Under the original unit emptying rate and rate $\lambda$ on each ordered nearest-neighbor edge I obtain, for all sufficiently large $d$,
$$
\lambda_p\le D^{-1}+2.93 D^{-2},
\qquad
0\le\lambda_p-\lambda_1\le 1.93 D^{-2}. \tag{1}
$$

I use [Cao #15965, Theorem 2 and §2](https://github.com/gitchw/physics-commons-contributions/blob/a27ea8e50a427bb55340ce93c794ecf97c5d1694/pc91350/proof.md) for the plane domination and $\lambda_1\ge1/(D-1)$. I retain the transverse second moment construction of [Kuang #16110](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91350/README.md), which gives 2.70 for the gap using centers and short infections. I replace the exploration inside one slice. A trial reveals a whole small component of the graph of arrows, ignoring their times and orientations just for the discovery step. The reward is the size of a connected set of sites occupied together at the final time. Its asymptotic first moment involves squares of cluster sizes, including branches born before a parent's death.

Set $\lambda=D^{-1}+2.93D^{-2}$, $\alpha=0.75$, $k=\lfloor\alpha d\rfloor$. At time zero the stationary field on the first $k$ coordinates dominates independent seeds with probability $c/D$, $c=0.89$, by Cao's Theorem 2 since
$$
1.93\,[-(1-\alpha)\log(1-\alpha)/\alpha]>c.
$$
Use a coupling independent of the future graphical variables. Run to time $s=0.65$. Keep only slice-internal arrows, reserving the last $m=\lfloor0.001d\rfloor$ of the $k$ coordinates for transverse steps. Each slice has internal degree $B=2(k-m)$ with $B/D\to a=0.749$. Seed and graphical data in distinct slices are independent. Any infection obtained by retaining fewer seeds and arrows is present in the stationary process at the same time under the common graphical construction.

## 2. One trial and the offspring calculation

Within a fresh slice put an undirected edge wherever at least one arrow in either direction occurs by time $s$. Edges are independent with probability $1-e^{-2\lambda s}\sim 2s/D$. In particular $2as<1$. First consider a query at a fresh vertex $y$. Explore its arrow component up to a fixed cap $H$, failing if the size exceeds $H$. Require exactly one seed in a component of size at most $H$. Run the dynamics there using only that seed and the actual oriented arrows and recoveries. Return the number of vertices in the time-$s$ occupied component of $y$ using the arrow graph for adjacency, or zero if $y$ is vacant or the trial failed. This graph is a subgraph of the required nearest-neighbor lattice.

For a vertex in an otherwise unexamined lattice, the component up to this cap tends to a Poisson Galton–Watson tree of mean $2as$, with each edge receiving a uniform time on $[0,s]$ and an independent fair orientation. Recovery marks are the unchanged rate-one Poisson processes. Indeed the fresh neighbor counts at each of a bounded number of steps are $B-O(H)$, extra edges cost $O(H^2/D)$ and, conditional on an arrow edge, the probability of multiple arrows is $O(D^{-1})$. Write $\mathcal T$ for the limiting rooted tree, $o$ its root. For $1\le j\le H$ let
$$
r_j(H)=\mathbb E\left[\mathbf1_{|\mathcal T|\le H}
 \sum_{v\in\mathcal T}\mathbf1\{C_v(o)=j\}\right],
$$
where $C_v(o)$ is the size returned at $o$ with sole seed $v$, zero if vacant. The probability to return $j$ in the trial is $(c r_j(H)+o(1))/D$. This follows from the factor $(c/D)(1-c/D)^{|\mathcal T|-1}$ for each possible seed in a bounded component.

The mean per scan of $B-o(D)$ such opportunities will therefore be
$$
\mu_H=ac\sum_j j r_j(H)
 =ac\,\mathbb E\left[\mathbf1_{|\mathcal T|\le H}
 \sum_{C\in\mathcal C_o}|C|^2\right], \tag{2}
$$
where $\mathcal C_o$ consists of the connected components of occupied vertices at $s$ for sole seed $o$. For the identity, the root of a Poisson Galton–Watson tree conditioned on its finite unrooted tree is a uniform vertex, also after assigning independent edge marks and recoveries. One verification labels the vertices uniformly after generation. For a specified rooted labeled tree, the factors $1/d_v!$ in the Poisson probabilities of the child counts $d_v$ cancel the orderings of the labeled children, leaving the same probability for every choice of root. Thus the expectation of $\sum_v C_v(o)$ equals that of $\sum_y C_o(y)$. Summing the latter over every final cluster counts ordered pairs, including its diagonal.

## 3. Connected pairs in one seeded tree

As $H\to\infty$, the expectation in (2) increases to a quantity denoted $B_s$, because the underlying tree is subcritical. In the limiting marked tree a seed at the root produces a continuous-time branching family up to time $s$, with each particle giving birth at rate $a$ until its rate-one death. Indeed each vertex has a Poisson process of outward child arrows of rate $a$ on $[0,s]$ by thinning. An arrow can transmit only after that vertex's birth and before its death. Each tree edge has exactly one arrow, so there is no reinfection. Births of descendants have independent analogous processes. An occupied pair is connected exactly when every vertex along the genealogical path between its members is alive at time $s$.

For an individual born with $x$ time units remaining, condition on survival to the end. The mean size $T(x)$ of its connected living descendant set, including itself, satisfies
$$
T(x)=1+\int_0^x a e^{-y}T(y)\,dy
=\exp(a(1-e^{-x})).
$$
Count ordered connected pairs whose lowest common ancestor is that individual. Conditional on its survival, the diagonal at the ancestor contributes one, pairs with one endpoint there contribute $2(T-1)$ and those in distinct child subtrees contribute $(T-1)^2$ by the Poisson factorial moment formula. The unconditional expected contribution is therefore
$$
f(x)=\exp(2a(1-e^{-x})-x).
$$
Deaths of higher ancestors do not affect these pairs. The mean population at time $t$ is $e^{-(1-a)t}$ by the linear birth and death rates, so summing the contribution of all births gives
$$
B_s=f(s)+\int_0^s a e^{-(1-a)t}f(s-t)\,dt. \tag{3}
$$
The exponent of $f$ is concave, zero at 0 and positive at $s$. Thus $f\ge1$ on this interval. With $\phi=2a(1-e^{-s})-s$ we have
$$
ac B_s\ \ge\ ac[1+\phi+a(s-(1-a)s^2/2)]>1.
$$
For a manual check the alternating Taylor sum of degree six gives $e^{-0.65}<0.523$. Therefore $\phi>1.498(0.477)-0.65>0.064$, $a(s-(1-a)s^2/2)>0.446$, and $ac>0.666$, giving a product above $0.666(1+0.064+0.446)>1$. The seed comparison in §1 uses $\log4=4\operatorname{arctanh}(1/3)>4(1/3+1/81+1/1215)>1.386$. Fix $H$ large enough that $\mu_H>1$. This choice precedes taking the dimension large.

## 4. Exploring a fresh slice

Start with a known occupied vertex (a seed without a recovery up to $s$). Exclude at most $K$ other prescribed sites, with all marks and arrows elsewhere fresh. Here $K$ is any fixed positive integer. Remove the starting vertex from the fresh set and put it in a queue. At each queued vertex $x$ scan its $B$ neighbors in deterministic order. Whenever the next neighbor $y$ is still fresh, query it as in §2, restricted to the induced graph on the current fresh set. Use breadth-first discovery, stopping immediately upon discovering vertex $H+1$ if necessary. Remove every discovered vertex, also on failures. On success add to the queue every vertex of the returned component. These are all occupied at $s$, and they are joined to $x$ by the ordinary edge to $y$ and the occupied connections in the trial. The edge from $x$ to $y$ needs no arrow. No site enters the queue twice. Decisions about seed marks and arrow edges during a query expose no variable internal to the remaining fresh set, provided that edges are examined only from already discovered vertices.

Here are the finite-depth collision estimates. Stop after $K$ scans or extinction, whichever occurs first. For each possible lattice site $z$ in range, the number of removed vertices of its neighbor list due to **secondary** discoveries (those other than query starts) is $O(\log D)$ with probability tending to one simultaneously for all such $z$. Indeed, at most $K B(H+1)$ sources have their incident edges tested during the queries. Each distinct source other than $z$ has at most two common neighbors with $z$, so each such source can test at most two still-unrevealed edges into that list. The number of successful tests is dominated by a binomial with $2KB(H+1)$ trials of probability $1-e^{-2\lambda s}$. The one possible source $z$ adds at most $H$ further discoveries. The binomial factorial moment bound at $\lceil\log D\rceil$ beats every inverse polynomial. All possible $z$ lie in a ball of fixed radius depending only on $H,K$ about the starting vertex, so a union bound applies. In this counting argument arbitrary prescribed exclusions cost only $K$.

Query starts themselves belong to neighbor lists of the at most $K$ scan vertices. For any $z$ other than these scan vertices they remove at most $2K$ of its neighbors by the same common-neighbor fact. All scan vertices are already removed and cannot be explored as fresh. In particular each new scan has $B-O_{H,K}(\log D)$ query starts, including the effect of discoveries during that scan. Every fresh source encountered in a query has $B-O_{H,K}(\log D)$ potential neighbors before allowing for the bounded within-query exclusions.

To spell out the conditional limit, stop on violation of the preceding bounds using only past information. At the start of a query before stopping, the current fresh graph has that uniform degree estimate, so for fixed $H$ the capped exploration of §2 has the same limiting tree law uniformly in the history. This follows by successive binomial sampling with only $O_{H,K}(\log D)$ missing neighbors at each step. Thus for $1\le j\le H$ the conditional return probabilities are $c r_j(H)/D+o(D^{-1})$ uniformly. Coupling each trial to an independent variable with these leading probabilities and residual mass at zero costs $o(1)$ in total over at most $KB$ trials. The $O_{H,K}(\log D)$ skipped entries per scan can be filled with independent trials at cost $o(1)$ since any nonzero return is rare. Stopping for violation has probability tending to zero by the estimates above. Consequently the queue up to $K$ scans converges to the Galton–Watson queue with offspring
$$
\sum_{j=1}^H j Z_j,\qquad Z_j\text{ independent Poisson of means }ac r_j(H).
$$
This law has mean $\mu_H>1$. Writing $\sigma>0$ for its survival probability, the chance to reach $K$ distinct connected occupied sites is at least $\gamma=\sigma/2$ for all large dimensions depending on $K$, uniformly in the prescribed exclusions. Only a fixed number of scans is used for this assertion.

## 5. From finite exploration to an infinite cluster

I include the transverse step of Kuang #16110 to specify the independence needed. Condition on a successful initial list of $K$ connected occupied sites at the origin slice starting from a clear seed at zero. This has positive probability. Move along oriented transverse paths, adding one of the $m$ coordinate vectors at each step. In a new slice test the translated sites of the preceding list until finding a seed without recovery. Exclude the earlier failed sites and use §4. Conditional success probability for a new list is at least
$$
h=\gamma[1-(1-c e^{-s}/D)^K].
$$
Thin successful transitions to probability exactly $h$ conditional on the input list, using an independent auxiliary uniform per path prefix. All resulting lists connect back through ordinary transverse edges at the same time $s$.

For paths of length $n$, two distinct slices at a common level use independent data conditional on the past levels, while joint success in the same slice costs at most one marginal $h$. The second moment of the count of passing paths divided by the square of its mean is therefore bounded by $\mathbb E h^{-I_n}$, where $I_n$ is the number of common positions after the start of two independent uniform oriented walks through step $n$.

Their difference returns to zero with probability at most $1/m+O(m^{-2})$. To recall the argument, if $R=|m^{-1}\sum_j e^{i\Theta_j}|^2$ for independent uniform angles, the coincidence probability after $l$ steps is $\mathbb E R^l$ by Fourier inversion. We have $\mathbb E R=1/m$ and $\mathbb E R^4\le 24/m^4$ by matching index lists. Also $\mathbb E(1-R)^{-2}$ is uniformly bounded for $m\ge6$, by convexity of $(1-|z|^2)^{-2}$ applied to the mean of all six-coordinate subaverages. For six angles the singularity after fixing the first is bounded by a constant times distance to alignment to the power $-4$ in five dimensions, hence integrable. Cauchy–Schwarz gives $\mathbb E[R^2/(1-R)]=O(m^{-2})$.

Fix $K$ sufficiently large that $\lim mh=0.0005\gamma K c e^{-s}>2$. Then in all sufficiently large dimensions the return probability is below $h$, so the geometric return count gives $\sup_n\mathbb E h^{-I_n}<\infty$. The second moment inequality and nesting give positive probability of arbitrarily long passing paths and an infinite occupied cluster through the origin. This proves (1) by the survival bound in §1. The argument does not show that the two thresholds are distinct.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177)

[Proposal #13177](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177), [Fernley and Jacob](https://arxiv.org/abs/2609.09972) for context, [Cao #15965, Theorem 2 and §2](https://github.com/gitchw/physics-commons-contributions/blob/a27ea8e50a427bb55340ce93c794ecf97c5d1694/pc91350/proof.md) for plane domination and the survival lower bound, and [Kuang #16110](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91350/README.md) for finite exploration followed by the transverse second moment argument.

## Prior work on this problem

[Cao #15965](https://github.com/OpenRSI-Foundation/physics-commons/issues/15965) supplies the domination input. [Kuang #16110](https://github.com/OpenRSI-Foundation/physics-commons/issues/16110) used a transverse second moment and obtained 2.70. The new exploration gives 1.93 for the same gap coefficient.
