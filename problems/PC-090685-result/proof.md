# Hard hexagons have exponential spatial mixing through activity 2.57

Milestone 1, with an improvement past 2 on the triangular lattice.

For arbitrary site activities in $`[0,257/100]`$ the effect of distant boundary disagreements decays exponentially. This gives uniqueness for homogeneous hard hexagons throughout this interval. A short analytic proof reaches 2.10 and a 7,959-state integer inequality gives 2.57.

## Clique recursion

Use triangular coordinates with norm $`\max(|x|,|y|,|x+y|)`$ and adjacency at distance one. Partition the neighbors of each vertex into the opposite pairs of endpoints in its three incident upward faces, i.e. the groups of offsets

```math
((1,0),(0,1)),\quad ((-1,0),(-1,1)),\quad ((0,-1),(1,-1)).
```

Each edge belongs to one upward face. In particular hard hexagons are matchings of a hypergraph of rank three and degree three. The formula for the regular hypertree threshold in Song, Yin and Zhao gives $`2^2/(2\cdot1^3)=2`$. We give a direct contraction proof exploiting lattice geometry.

Work in a finite domain, encoding forbidden and missing sites by zero activities. At the current vertex let $`R`$ be the ratio of occupied to vacant weights. Start by deleting that vertex and process the incident groups in any fixed order. In each group delete both sites and use as child ratios $`x_j`$ the ratios at its members with the other member deleted, all earlier deletions maintained. Then

```math
R=z_v\prod_g(1+S_g)^{-1},\qquad S_g=\sum_{j\in g}x_j .
```

Indeed the partition function just before deleting the clique divided by that just after deletion is $`1+S_g`$ since at most one member is occupied. Multiplication telescopes to the required neighbor-vacancy probability. An already absent child contributes zero. Each nonroot child has the other two sites of one upward face removed, so has at most two remaining groups. Extra absent sites can always be represented by zero messages.

## A fourth-root inequality

Put $`u_j=x_j^{1/4}`$, $`F=R^{1/4}`$. Assign a positive number $`w`$ to each possible node type and measure errors as $`|\delta F|/w^{1/4}`$. With $`w_j`$ the child numbers, Hölder gives

```math
\left(\sum_j w_j^{1/4}|\partial_{u_j}F|\right)^4
 \le R\,(\sum_j w_j)\left(\sum_g\frac{S_g}{(1+S_g)^{4/3}}\right)^3 .
```

This is valid at zero by continuity. Pad to two groups and set $`p_g=S_g/(1+S_g)`$ with mean $`p`$. Both $`p_g(1-p_g)^{1/3}`$ and $`\log(1-p_g)`$ are concave. Hence the right side is at most

```math
z_v(\sum_j w_j)\,8p^3(1-p)^3\le (z_v/8)\sum_j w_j .
```

Thus it suffices to prove $`z_{\max}\sum_j w_j<8w`$ for each nonroot type in a finite list. The root has at most six children and a uniformly bounded derivative on the compact message box.

For an analytic version track the deleted face and any other known missing neighbors. Give weight 1 to four-child nodes and $`4/5`$ to all others. A full node has at least one deficient child. The two remaining groups have a neighboring pair across a downward face. The endpoint in the later group has lost its neighbor in the earlier group, in addition to the two sites of its own upward face. Therefore the sum is at most $`3+4/5`$ at full nodes and at most 3 at deficient nodes. Both inequalities hold strictly at $`z_{\max}=21/10`$.

## Exact radius-three certificate

A type is a set of offsets of **known** deleted sites within distance three of the current vertex. Start each child of the root with only the two other sites of the common upward face recorded. Ignoring additional deletions is permitted, since any inadvertently listed absent child is zero in the true recursion. At a type omit entirely deleted groups, consider the two orders of the remaining groups (at most two), and begin the deletion list with the type and the current vertex. For each group the children are its sites still present on the list of candidates. Add the whole group to the deleted set, translate this set to each child's coordinates, omit its origin and truncate to radius three. These deletions really hold in that child's subproblem. The transition always retains the other two sites of its incoming upward face.

The attached check.py generates the closure from the three initial types by these rules. For each state $`i`$, let $`A_i(w)`$ be the smaller of the child-weight sums for the two orders, counting multiplicities. The finite certificate is specified without external data by starting all weights at $`10^{14}`$ and iterating 80 times

```math
w_i\leftarrow \max(1,\lfloor10^{14} A_i(w)/\max_j A_j(w)\rfloor)
```

simultaneously. Only the final inequalities matter. The code checks, using integers, that there are 7959 types and

```math
257 A_i(w)<800 w_i\qquad\text{for every type}.
```

Take a minimizing order at each type. No convergence of the iteration is presumed.

## Passage to Gibbs measures

Compare two boundary conditions using the same recursion and orders. A fixed occupied exterior site forbids adjacent internal sites, so if all disagreements are at distance at least $`d`$ the local activities agree at distances less than $`d-1`$. Common pins may likewise be removed and their effects encoded identically. A recursion step travels one lattice edge. Truncate before the first possible change and bound the bottom errors by the uniform message bound $`z_{\max}^{1/4}`$ in unweighted coordinates. All interior nonroot levels contract the weighted supremum norm by the same factor strictly below one by the mean value theorem. Endpoint norm conversions cost bounded constants because the type set is finite. The final conversion to occupation probability $`F^4/(1+F^4)`$ has bounded derivative. This proves exponential one-site spatial mixing uniformly in the domain. Conditioning successively on a fixed finite set gives convergence of its joint law as well, or one may use inclusion-exclusion on joint vacancy probabilities. The finite-volume specification therefore determines a unique infinite-volume Gibbs law.

## Context and sources

The generic comparison should include Song, Yin and Zhao on hypergraph matchings. Using upward triangles as hypergraph vertices and sites as incident triples puts the tree threshold at 2. The extra gain here exploits downward triangles and a finite memory of nearby deletions. No earlier Commons solution was located.

[Proposal #5328](https://github.com/OpenRSI-Foundation/physics-commons/issues/5328) · [arXiv 1503.05812](https://arxiv.org/abs/1503.05812) · [arXiv 1401.4831](https://arxiv.org/abs/1401.4831)
