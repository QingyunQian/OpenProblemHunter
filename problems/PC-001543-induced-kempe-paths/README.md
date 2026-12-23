# Free-coloring Kempe clusters and induced-path growth

For [PC-1543](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1543), take a uniform proper $q=\Delta+1$ coloring of a finite graph of maximum degree at most $\Delta$, with no pins. For $\Delta\ge3$ put

$$
\beta=2(17/16)^{1/6}>2.
$$

For **any prescribed color string** on any induced path with $m\ge2$ vertices, its probability is at most

$$
2^{1-m}(17/16)^{-(m-5)/6}.
$$

The bound is uniform in the degree. For triangle-free graphs the final exponent can be replaced by $`-(m-3)/2`$. In particular this gives exponential tails for the graph radius of a bicolored Kempe component, and exponential free two-point decay, whenever the number of rooted induced paths of length $r$ is uniformly at most $C\mu^r$ for $`\mu<\beta`$. In the triangle-free case it suffices that $`\mu<2(17/16)^{1/2}`$.

This includes all subcubic graphs with four colors. It gives a sufficient condition at arbitrary degree and does not resolve the unrestricted question for $\Delta\ge4$. There is prior algorithmic correlation-decay work for four colors on subcubic graphs, in particular [An FPTAS for Counting Proper Four-Colorings on Cubic Graphs](https://arxiv.org/pdf/1611.04100). Our focus is the uniform induced-path estimate and the Kempe radius itself. See [Peled and Spinka](https://arxiv.org/pdf/2001.11566) for context.

## Deletion and extensions

Delete the path and draw a uniform proper coloring on the remainder. This is deliberately the free law on the smaller graph. Write $`S_i`$ for the off-path neighbors of its $`i`$th vertex, $`L_i`$ for the colors not seen on $`S_i`$, and $Z$ for the number of proper list colorings of the path. Interior lists have size at least three, endpoint lists at least two. Because there are no chords, these lists and the path edges are the only conditions. Thus $`Z>0`$.

Every coloring of the remainder has at most one extension realizing the prescribed string. Double counting bounds the required probability by $1/\mathbb E Z$. We will bound $\mathbb E\log Z$ from below and use Jensen. The uniform law after deletion is what allows the local resampling argument below.

For fixed lists let $`Z_i`$ count prefixes through site $i$ and $`p_i`$ denote the final color law of such a uniform prefix. The initial factor is at least two. At each interior vertex the growth factor is

$$
Z_i/Z_{i-1}=|L_i|-p_{i-1}(L_i)\ge |L_i|-1,
$$

and at the final endpoint it is at least one. Hence the base product is $2^{m-1}$ (initial two, $m-2$ interior doublings). Also $`p_1(c)\le1/2`$, and recursively at every interior vertex

$$
p_i(c)=\frac{1-p_{i-1}(c)}{|L_i|-p_{i-1}(L_i)}\quad(c\in L_i),\qquad
\frac{1}{2|L_i|}\le p_i(c)\le\frac12.
$$

For two successive interior sites, unless their lists are identical triples, the second site's factor is at least $`2(17/16)`$. Indeed either its list has size at least four and the factor is at least three, or the preceding list has size $l\ge3$ with at least one color outside the current triple. The missing mass is at least $1/6$ for $l=3$ and at least $`(l-3)/(2l)\ge1/8`$ otherwise. We count gains in the log of the factor over $\log2$.

## Why a fixed positive gain occurs

If consecutive interior sites have different exterior neighbor sets, the probability that both lists are identical triples is at most $1/2$. For this event each neighbor set must have exactly $q-3$ vertices with pairwise different colors. Pick a vertex in their symmetric difference. Condition on all other exterior colors. It has at least two available colors since at least one incident edge was deleted. To make the two sets of used colors equal and each rainbow requires at most one particular color at that vertex. The same gain bound is automatic if either set has size smaller than $q-3$. Thus each such transition earns expected log gain at least $`\tfrac12\log(17/16)`$.

For the remaining issue consider a run of at least four interior vertices with identical neighbor sets $S$. If $`|S|<q-3`$, every factor is at least three. Otherwise $`|S|=q-3\ge1`$. Pick one member and condition on all other exterior colors. It has at least five available colors due to the four deleted incident edges. For $S$ to be rainbow requires at most four choices, since its other $q-4$ members must already use different colors. So every site in this run earns expected log gain at least $`\tfrac15\log(3/2)`$.

Partition the interior into maximal equal-set runs. For a run of length at most three, use only the transition into the run, unless it starts the interior. For a longer run, count only its individual large-list gains. This uses no factor twice and earns at least $`\log(17/16)/6`$ per interior site on average, losing at most three sites for a possible short initial run. In the triangle-free case adjacent path vertices have disjoint exterior sets, so every interior transition works, including the empty-set case.

By summing the log gains and using $\log\mathbb E Z\ge\mathbb E\log Z$, the base $2^{m-1}$ is multiplied by at least $`(17/16)^{(m-5)/6}`$ and by at least $`(17/16)^{(m-3)/2}`$ in the triangle-free case. This proves the string estimates.

## From a string to the two-point observable

Fix two colors $a,b$. If the component of $x$ in the induced two-color subgraph reaches graph distance at least $r$, a shortest path in that component contains an induced prefix of $r$ edges. Otherwise a chord would shorten it. A union bound over the two alternating strings and the induced paths proves the radius bound.

Conditional on color $a$ at $x$, switching the $a,b$ component of $x$ yields the law conditional on $b$ at $x$, by the bijection with its inverse. The color at $y$ can change only if the component reaches $y$. If $`A_r(x)`$ counts induced paths of length $r$ from $x$, conditioning costs at most $q$, and averaging the second starting color gives

$$
\left|\Pr(f(x)=f(y))-1/q\right|\le 2q\,A_r(x)\,2^{-r}(17/16)^{-(r-4)/6}.
$$

For $\Delta=3$ one has $`A_r(x)\le3\cdot2^{r-1}`$, hence strict exponential decay. For completeness at $\Delta=2$ use the same base list count and $`A_r(x)\le2`$ without any log bonus. This covers both low-degree cases.

## Checks

Run **python3 check.py**. It enumerates all prefix list triples for four through seven colors, checks saturation failures on common-neighborhood examples, and counts extensions for a path with both equal and changing neighbor sets. The proof, including the expected gains, is independent of these finite tests.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
