# A stronger reset criterion and a five-layer obstruction to worst-case conditional independence

A strict enlargement for all depths, gates and conditioning regions, plus an obstruction at arbitrarily weak nonunital noise in dimension at least two. These are sufficient and failure regimes, without an exact critical threshold.

The inverse admissible residual scale can be taken of order the graph degree instead of its square. The terminal cost can also use only the measured diagonal effects. Conversely, for a family approaching the identity I give a fixed depth nearest-neighbor circuit with conditional mutual information bounded below independently of endpoint distance. The same family has a provable decay regime near reset.

## 1. An enlarged uniform region

Let $`E=N-R_\tau`$, $`\eta=\|E\|_\diamond`$, $`p_x=\langle x|\tau|x\rangle>0`$. With $`\Delta\ge1`$ the noise graph degree bound of Pu et al., define

```math
c=\max\left(\eta,\ \max_{x=0,1}\frac{\|E^*(|x\rangle\langle x|)\|_\infty}{p_x}\right),\qquad
a=\frac1{2(\Delta+1)},\qquad
r_\Delta=a\frac{(1-a)^{\Delta+1}}{(1+a)^\Delta}.
```

I claim depth-uniform exponential decay for $`c<r_\Delta`$. Indeed $`c\le\eta/(2a_\tau)`$ since the residual on any state is traceless, so its probability shift on an effect is at most half its trace norm. Furthermore

```math
r_\Delta>\frac1{2e(\Delta+1)}\ge\frac1{G_\Delta}.
```

For the first inequality use $`\log(1+a)\le a`$ and $`-\log(1-a)\le a+a^2/(2(1-a))`$ to bound $`\Delta\log(1+a)-(\Delta+1)\log(1-a)`$ strictly below one. For the second use (S12) of Pu et al. The enlargement is strict also on actual channels. Take $`N_\lambda=\lambda\,\mathrm{id}+(1-\lambda)R_{|+\rangle\langle+|}`$. The measured reset probabilities are $`1/2`$ and $`\eta=\lambda\|\mathrm{id}-R_{I/2}\|_\diamond`$ ranges continuously from zero to at least one. Choose $`\eta`$ strictly between the two cutoffs. This channel is nonunital.

### Component sum

Normalize each probability of an assigned string on a region $`L`$ by the product of its reset probabilities. Expand in $`R_\tau+zE`$ at every noise vertex, using the graph joining locations through a single gate. Let $`Z_L(X)`$ keep insertions only at vertices in $`X`$. The empty term is one. The weight of a support is the product over its connected components since resets cut the wires. A component $`S`$ has weight bounded by $`(|z|c)^{|S|}`$. In fact all interior residuals cost at most $`\eta`$ each in trace norm even with spectator wires. A final measured residual replaces its normalized effect by $`E^*(|x\rangle\langle x|)/p_x`$. An unmeasured final residual is zero upon tracing, and product effects have multiplicative operator norm. This proves the bound without a penalty for every biased output outside the support.

### Deletion estimate

For any $`v\in X`$ and $`|z|c\le r_\Delta`$,

```math
\left|Z_L(X)/Z_L(X\setminus v)-1\right|\le a.
```

Use induction in $`|X|`$. The contribution containing $`v`$ has a unique connected component $`S`$ containing $`v`$. The remaining support lies outside its closed neighborhood $`N[S]`$. Dividing by $`Z_L(X\setminus v)`$, deletion of the other vertices of $`N[S]`$ costs at most $`(1-a)^{-(\Delta+1)|S|}`$ by induction. The induction also gives nonzero denominators. It remains to bound the sum of $`t^{|S|}`$ over connected sets containing $`v`$, with $`t=r_\Delta/(1-a)^{\Delta+1}`$.

Choose a canonical spanning tree of each set rooted at $`v`$, and order each vertex's incident edges in fixed slots. The resulting trees embed injectively into rooted trees with $`\Delta`$ child slots per node, since the root and edge slots recover all visited vertices. The sum up to a depth cutoff is bounded by iterating $`b\mapsto t(1+b)^\Delta`$ starting at zero. It stays at most $`a`$ by the choice of $`t`$. This closes induction, including nonvanishing of the numerator.

### From ratios to conditional information

Write $`\rho=c/r_\Delta<1`$ and assume $`c>0`$, the zero case being immediate. The analytic log of each deletion ratio is bounded by $`-\log(1-a)`$ on $`|z|\le1/\rho`$ by the disk around one. Take $`A`$ as the smaller end set. At the final vertices in $`A`$ setting the insertion variables to zero is equivalent for the normalized marginal to omitting those measurements. Thus $`\log F_{ABC}-\log F_{BC}`$ is a sum of $`|A|`$ log deletion ratios. The same holds for $`\log F_{AB}-\log F_B`$.

The difference of those sums has zero coefficients below order $`\ell=d_G(A_T,C_T)`$, because log coefficients are supported on connected sets and the subtractions require both ends. To see connectedness, set all variables outside a proposed support to zero. Factorization over its components makes the log additive, killing mixed derivatives on disconnected supports. By Cauchy's estimate, summing the remaining coefficients at one and then averaging over outputs gives in nats

```math
I(A:C|B)\le2[-\log(1-a)]\min(|A|,|C|)\frac{\rho^\ell}{1-\rho}.
```

The disconnected case gives zero. Bounded geometric range converts graph distance to a spatial exponential.

## 2. A weak-noise obstruction in the same family

Take $`\lambda=1-\delta`$ with $`0<\delta\le 2^{-216}`$. Use a square grid graph $`[-2L,2L]^2\cap\mathbb Z^2`$, implemented with spacing two on the physical lattice, a qubit on each vertex and one halfway along each edge. Pad with idle qubits. Initialize all in zero. First apply Hadamards at the vertices. Then in four successive layers, one per compass direction, use each vertex as CNOT control into the edge in that direction if present. Each layer is disjoint. Apply the same $`N_\lambda`$ everywhere after every layer.

The entire measured law is classical after the first Hadamards. All following gates are basis permutations and the diagonal action of the channel flips a bit independently with probability $`\delta/2`$, regardless of coherences. Write $`X_v`$ for the final vertex bits and $`Y_e`$ for the final edge bits. The $`X_v`$ are independent fair bits. For each edge

```math
Y_{uv}=X_u\oplus X_v\oplus Z_{uv}.
```

The error $`Z`$ depends only on the flips. It consists of flips on the edge and flips on its endpoints after their respective contributions were copied. Each edge depends on at most 15 elementary flips, and each flip influences at most four edge errors. The original fair bits make $`X`$ independent of all flips. In particular given the full edge record $`Y`$ each single spin is still fair by global flip symmetry.

Take the two individual endpoints $`s=(0,0)`$, $`t=(L,0)`$ for $`A,C`$ and **all** edge qubits for $`B`$. From $`Y`$ choose an assignment $`\widehat X`$ minimizing the number of violated parities. There is no efficiency requirement for this inference statistic. I show that its predicted XOR of the two endpoints errs with probability below $`1/4`$.

### Contour estimate

The edge boundary of the set where $`X`$ and $`\widehat X`$ differ is an even dual subgraph including the exterior face, since a cut crosses every facial cycle evenly. Decompose into simple dual cycles, allowing parallel edges. On an endpoint error this cut crosses the straight $`s`$ to $`t`$ path oddly, so one cycle crosses it oddly. Every simple dual cycle represents a primal cut. Flipping that cut in $`\widehat X`$ cannot decrease its disagreement count. On the cycle the current violations are exactly the complements of the true errors. Thus at least half of its $`m`$ edges have true errors. At least $`m/8`$ distinct elementary faults are necessary, with probability at most $`2^{15m}\delta^{m/8}`$ by a union bound, without assuming independent edge errors.

For specificity, at most $`20m\,4^m`$ length-$`m`$ cycles can cross the path oddly. For a cycle avoiding the exterior face, the polygon separates the endpoints and encloses one. Its horizontal span is at most $`m`$ and contains that endpoint's horizontal coordinate. Hence at most $`2(m+1)`$ possible crossing edges on the path can be used as an anchor. A cycle through the exterior must reach the boundary from the path, requiring $`m\ge L`$ and leaving at most $`L`$ possible anchors. Starting at an oriented anchor, a cycle avoiding the exterior has at most four choices per step. For a cycle through the exterior, specify the step of arrival at that face, and grow the two arms from the anchor independently up to the exterior, never taking a step **from** that face. To avoid an extra factor $`m`$, for each anchor grow all pairs of arms of total length $`m-1`$ with fixed arm lengths using at most three choices per step, since backtracking along the same edge is excluded. There are at most $`m`$ splits and $`m3^{m-1}\le 2\cdot4^m`$. These bounds give the stated loose constant.

The endpoint error probability is therefore at most

```math
20\sum_{m\ge1}m(4\cdot2^{15}\delta^{1/8})^m<1/4.
```

Knowledge of $`X_s,Y`$ now predicts $`X_t`$ with the same error bound. Conditional binary entropy and fairness yield $`I(X_s:X_t|Y)\ge\log 2-h(1/4)>0`$ with natural entropy $`h`$, independently of $`L`$. The two outputs have diverging separation at fixed depth. This rules out an extension covering all nonzero weak noise, even on a one-parameter nonunital family with an exactly solvable diagonal action. The sufficient and obstruction regimes need not meet.

## Context and sources

Pu et al. supply the biased reset expansion and the previous constant. My related [PC-14165 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/7363) computes the expansion in polynomial time under the original criterion. Here I use a deletion argument to enlarge the region, and a classical parity reconstruction experiment to disprove unrestricted extension toward weak noise.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14166) · [arXiv 2612.01582](https://arxiv.org/abs/2612.01582)
