# The regular hypergraph pressure conjecture at small fugacity uniformly in the number of sites

An interval at zero for every fixed uniformity and degree, with an explicit strict loss proportional to the number of edges outside full stars.

For all $`r\ge3,d\ge2`$ there is an explicit $`p_0(r,d)>0`$ such that the conjectured sharp bound holds for every $`\lambda/(1+\lambda)\le p_0`$. There is no size, codegree or divisibility condition. The proof separates saturated cores before estimating the cost of inserting the remaining edges.

## Statement in Bernoulli variables

Write $`p=\lambda/(1+\lambda)`$, $`D=d-1`$, $`M=rD`$, $`Q=(r+1)!`$ and

```math
\gamma=\frac1{D Q^2 (1+M)^4},\qquad
 p_0=\min\{10^{-3},1/(2d),\gamma/[4(M+2d^2)]\}.
```

Here $`b_0+b_1=b`$ are the dirty and clean counts outside full stars, defined below. Let $`m`$ be the number of edges. A full star consists of the $`d`$ edges containing a fixed $`(r-1)`$-set. Write $`b`$ for the number of edges outside all full stars. Let $`\Pi`$ be the probability that independent Bernoulli $`p`$ occupations contain no edge, and

```math
h=1-[1-(1-p)^d][1-(1-p^{r-1})^d].
```

This is the corresponding probability for the comparison hypergraph. We prove

```math
\log\Pi\le(m/d^2)\log h-(\gamma/4)b_0 p^{r+1}-(b_1/8)p^{r+2}\qquad(0\le p\le p_0).
```

Since $`m=nd/r`$ and $`\Pi=Z_G/(1+\lambda)^n`$, this proves the announced pressure bound.

## Overlap accounting

Join edges when they share $`r-1`$ vertices. Write $`t_E`$ for the degree in this graph. Each adjacent pair determines its union $`S`$ of size $`r+1`$. If $`q_S`$ hyperedges are contained in $`S`$, give this adjacency weight $`2/q_S`$, and write $`w_E`$ for the weighted degree. Thus

```math
\tfrac12\sum_E w_E=\sum_{S:q_S\ge2}(q_S-1).
```

We first bound the total weighted deficit.

For a vertex $`i`$ of edge $`E`$ let $`c_i`$ count neighbors obtained by replacing $`i`$. Then $`t_E=\sum c_i`$. Of the $`D`$ other hyperedges through $`i`$, precisely $`t_E-c_i`$ are neighbors of $`E`$. Write $`s_i=D-t_E+c_i\ge0`$. Set $`k=t_E-D`$, giving

```math
c_i=k+s_i,\qquad D=(r-1)k+\sum_{i\in E}s_i .
```

For $`F=E-i+x`$ adjacent with $`q=q_{E\cup F}`$, its neighbors replacing $`x`$ number $`c_i`$, including $`E`$. Other neighbors inside the union contribute $`q-2`$ more before weighting. Any neighbor replacing another vertex by a point outside that union contains exactly $`r-2`$ vertices of $`E-i`$, so consumes $`r-2`$ of their unused incidences counted by the $`s_j`$. Discount the clique on the union from weight $`q-1`$ to $`2(q-1)/q`$. Consequently

```math
w_F\le c_i+(q-2)/q+\frac{\sum_{j\ne i}s_j}{r-2},\qquad
 D-w_F\ge(r-2)k+\frac{r-3}{r-2}\sum_{j\ne i}s_j-(q-2)/q. \tag{1}
```


If $`w_E>D`$, its excess $`u`$ is at most $`k-(q-1)(q-2)/q`$, since this one clique alone incurs that discount. By (1) each adjacent $`F`$ has deficit $`v=D-w_F\ge u`$. Distribute $`u`$ proportionally to the weights of adjacencies at $`E`$. A deficient $`F`$ receives at most $`w_F v/D`$ since each contributing denominator is at least $`D`$. Hence after canceling excess the total remaining deficit is at least $`\sum_{F:w_F<D} v^2/D`$. Every positive $`v`$ is at least $`1/Q`$.

A full star is isolated in the overlap graph: every edge sharing $`r-1`$ sites with a member contains a core site since $`r\ge3`$, and all incidences there are exhausted. All its degrees equal $`D`$. Conversely for $`r\ge4`$ every edge outside a full star lies within distance one of a deficient edge. Indeed $`t_E>D`$ alone forces every neighbor deficient by (1) since $`k\ge1`$. If $`w_E=D=t_E`$, every $`s_i=c_i`$ and every clique of adjacencies there has $`q=2`$. Unless all $`D`$ replacements are at one position, take two positions with positive counts. In (1) for a replacement at the first position, the positive count in the second forces $`F`$ deficient when $`r>3`$. Thus all nonstar edges are near a deficient edge for $`r\ge4`$.

## Three-uniform neighborhoods

Call an edge outside a full star dirty if its overlap distance to a deficient edge is at most four. Put $`b_0`$ equal to the dirty count and $`b_1=b-b_0`$. The preceding deficit accounting gives

```math
\sum_E(D-w_E)\ge\gamma b_0,
```

since a ball of radius four has at most $`(1+M)^4`$ vertices. For a clean edge outside the stars we now have $`r=3`$. All edges at distance at most three have $`w=t=D`$, since a larger raw degree forces a deficient neighbor. Their union cliques have $`q=2`$. At any such edge within distance two, at least two positions have positive replacement counts, as otherwise it belongs to a star. Equality holds in the counting bound (1) for each neighbor, since $`r=3,k=0,q=2`$. Thus for a positive position $`i`$, every unused incidence at a different position $`j`$ belongs to a triple containing the new point of the replacement at $`i`$. Choose $`j`$ with $`s_j=c_j>0`$. Two distinct replacements at $`i`$ would force that same unused triple to contain both new points. Together with the two replacing triples this gives three triples on four sites, impossible. Thus all counts are at most one and $`d=3`$ or 4.

For $`d=3`$ write the clean edge as $`abc`$, with neighbors $`xbc,ayc`$. The new sites $`x,y`$ are different. The unused incidence at $`b`$ gives a triple $`bxv`$ and that at $`a`$ gives $`ayu`$, where $`v,u`$ are outside $`abc`$. There is none at $`c`$. These four other triples are all those meeting $`abc`$.

For $`d=4`$ the three replacements $`x,y,z`$ of $`a,b,c`$ are distinct. The sole unused incidence at $`a`$ must contain both $`y,z`$ and similarly at the other two vertices. This gives the three double replacements. At $`xbc`$ the single replacements are now known, and the same argument gives $`xyz`$. These eight triples exhaust degrees on their six sites and give an isolated octahedron.

## Estimating the pressure

First impose the full stars. Their cores are pairwise disjoint and no leaf belongs to another core, by exhaustion of incidences. Conditional on the leaf occupations the probability factor for each core equals 1 if all its leaves are vacant, and $`1-p^{r-1}`$ otherwise. Generalized Hölder bounds the expectation of the product by the product of their $`L^d`$ norms, since each independent leaf is used at most $`d`$ times (apply Hölder in one variable at a time, padding with ones). Each norm is $`h^{1/d}`$, giving the desired bound for these edges. Remove also any isolated clean octahedra and include their probability factors separately.

Insert the remaining edges in uniform random order. Given avoidance of earlier edges, including the stars, the conditional probability of containing the next edge $`E`$ is at least

```math
p^r (1-j_E p-M p^2),
```

where $`j_E`$ counts distinct exterior singleton sites completing earlier neighbors of $`E`$. Indeed first condition on avoiding all earlier edges disjoint from $`E`$. Its sites remain iid and the remaining sites are dominated by the Bernoulli measure by positive association applied to the decreasing avoidance event. Conditional on containing $`E`$, use a union bound on earlier edges meeting it. The denominator for the remaining avoidance is at most one. Across the order $`\sum j_E=\sum_S(q_S-1)`$ for the inserted edges, because the first member inside a union contributes zero and each later one contributes one for this union. No overlap crosses between the three classes of inserted edges, full stars and removed octahedra.

For clean $`d=3`$ triples improve the bound in expectation over the order. A triple $`bxv`$ costs at most $`p^2`$ and only if it precedes $`abc`$ while $`xbc`$ follows it, an event of probability $`1/6`$. Otherwise it is absent or its obstruction is redundant. Likewise for $`ayu`$. When both neighbors precede $`abc`$ (probability $`1/3`$), add back the event that both $`x,y`$ are occupied. Its conditional probability given the earlier disjoint-edge avoidance is at least $`p^2(1-2d p)`$: condition first on the avoiding edges not touching $`x,y`$, and apply the union bound to the at most $`2d`$ others, each requiring at least one more site. This proves the improved expected lower bound $`p^3(1-p-2p^3)`$, since $`\mathbb E j_E=1`$. The expected log increment is at most the negative of this bound by $`\log(1-z)\le-z`$.

For $`p\le 1/(2d)`$,

```math
\log h/d^2\ge -p^r+(D/2)p^{r+1}-2d^2p^{r+2}.
```

Use $`1-h\le (dp-\binom d2p^2+\binom d3p^3)dp^{r-1}`$ and $`\log(1-z)\ge-z-z^2`$ for $`0\le z\le1/2`$. For $`r=3`$ and $`d=3,4`$ the last negative term can instead be replaced by $`+p^5/4`$ for $`p\le10^{-3}`$. Indeed the fifth coefficients of $`(h-1)/d^2`$ are $`2/3,1/2`$ respectively, and the aforementioned quadratic bound suffices (integer-rational inequalities checked below). An octahedron has avoidance probability $`1-(2p-p^2)^3`$, whose log per edge is at most $`-p^3+3p^4/2`$ by the same log upper bound.

Finally each clean nonstar edge therefore gains at least $`p^{r+2}/8`$ relative to the comparison, and the dirty edges collectively gain at least $`b_0[(\gamma/2)p^{r+1}-(M+2d^2)p^{r+2}]`$ by the weighted deficit and the order-averaged singleton counts. Clean edges and removed edges have zero weighted deficit. Our choice of $`p_0`$ proves the claim.

## Context and sources

The question is Conjecture 1.2(ii) of Sarantis, Tetali and Zheng. Chang et al. treat unit activity. [#5236](https://github.com/OpenRSI-Foundation/physics-commons/issues/5236) treats all activities in degree two. The main new range here is every degree at least three at small positive activity. We use generalized Hölder on the saturated cores and a local counting argument for the other edges.

[Proposal #4473](https://github.com/OpenRSI-Foundation/physics-commons/issues/4473) · [arXiv 2609.17468](https://arxiv.org/abs/2609.17468) · [arXiv 2611.15486](https://arxiv.org/abs/2611.15486)
