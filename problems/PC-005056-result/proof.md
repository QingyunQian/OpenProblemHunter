# Sharp dimension-only one-tick bound and the uniform conjecture for two-state machines

All one-tick lengths and all classical dimensions for the uniform bound, equality classification, and arbitrary words for machines with at most two states.

For every $`L>d`$, the probability of $`0^{L-1}1`$ is at most $`(d/(d+1))^{d+1}<1/e`$ even for unrestricted stochastic kernels. This is the sharp envelope over lengths. Equality forces $`L=d+1`$ and the sequential clock up to relabeling. The same envelope holds for every subthreshold binary word when $`d\le2`$. This proves the comparison with the one-tick word at deterministic complexity three, and gives a block criterion at general dimension.

## A bound on discrete absorption times

Let $`Q=T_0`$ be substochastic on $`d`$ states and $`b=\mathbf1-Q\mathbf1`$. Let $`\tau`$ be the transition on which a tick is emitted, with $`\tau=\infty`$ allowed. Then $`\Pr(\tau=L)=\pi Q^{L-1}b`$. Define $`c_d=(d/(d+1))^{d+1}`$. We prove

```math
\sup_{L>d,\pi,Q}\Pr(\tau=L)=c_d.
```

This in particular establishes the $`1/e`$ statement for every classical one-tick clock. The proof requires no restriction on the transition graph.

### 1. Exact positive decomposition by last exits

Ignore paths that never tick. Each finite path, including its starting state and all states just before each step through the tick, has a simple skeleton $`v_1,\ldots,v_k`$. Start at $`v_1`$ and follow the step after its **last** occurrence. If this is the tick, finish. Otherwise call its target $`v_2`$ and repeat. Each vertex occurs once in the skeleton, so $`1\le k\le d`$.

For this particular skeleton let $`F_i(z)`$ be the first-return generating function from $`v_i`$ to itself along a path of one or more transitions all labeled 0, avoiding $`v_1,\ldots,v_{i-1}`$ throughout. Its coefficients are sums of products of the original $`Q`$ entries, with no renormalization. Before the last departure at $`v_i`$ there is an arbitrary ordered list of such first returns. The last departure then uses the prescribed next skeleton edge or the tick. These choices are independent in the sense of product weights. Concatenation reconstructs the unique path and does not disturb any earlier last exit. Conversely the successive returns in the original path recover every list uniquely. Thus the subprobability generating function for this skeleton is

```math
a z^k\prod_{i=1}^k(1-F_i(z))^{-1},\qquad
 a=\pi_{v_1} Q_{v_1v_2}\cdots Q_{v_{k-1}v_k} b_{v_k}.
```

Only $`a>0`$ is relevant. For these skeletons each $`F_i(1)<1`$ since the direct remaining skeleton to a tick has positive probability and avoids return. This argument also handles defective clocks.

### 2. A mixture with a single jump law

Let $`U`$ be uniform on the probability simplex with $`k`$ coordinates, degenerate at one for $`k=1`$. Put $`G_U(z)=\sum_i U_i F_i(z)`$. The elementary identity

```math
\prod_i (1-F_i(z))^{-1}=\mathbb E(1-G_U(z))^{-k}
```

follows by expansion. For exponents $`n_i`$ of sum $`m`$ the simplex moment is $`(k-1)!\prod_i n_i!/(k+m-1)!`$ by iterated beta integration, cancelling exactly the expansion coefficient. Nonnegativity justifies the identity up to $`z=1`$.

Write $`r=G_U(1)<1`$. Conditioned on the skeleton and a finite tick, the excess $`\tau-k`$ is therefore a mixture with the simplex law tilted by $`(1-r)^{-k}`$ and normalized by its integral. At a fixed mixing point draw

```math
\Pr(N=m)=\binom{k+m-1}{m}(1-r)^k r^m,\qquad m\ge0.
```

When $`r>0`$, sum $`N`$ independent positive integer jumps with common generating function $`G_U(z)/r`$, independently of $`N`$. This gives the stated conditional law by the generating function. If $`r=0`$ the excess is identically zero. The tilt is essential when the vertices have different return probabilities.

### 3. The largest positive atom

For each **positive** target $`n`$, couple all jump sums by one infinite sequence of independent jumps. Its partial sums are strictly increasing, so $`\sum_{m\ge1}\Pr(S_m=n)\le1`$. Consequently

```math
\Pr(S_N=n)\le\max_{m\ge1}\binom{k+m-1}{m}(1-r)^k r^m .
```

For fixed $`m`$ the maximum over $`r`$ occurs at $`m/(k+m)`$. Denote the optimized value by $`a_{k,m}`$. It decreases strictly with $`m`$ because

```math
\frac{a_{k,m+1}}{a_{k,m}}
 =\frac{(1+1/m)^m}{(1+1/(k+m))^{k+m+1}}<1 .
```

The numerator is less than $`e`$ and the denominator greater. Thus the bound is $`a_{k,1}=c_k`$, which increases strictly with $`k`$ to $`1/e`$ by the monotone decrease of $`(1+1/k)^{k+1}`$ (differentiate its logarithm). Since $`L>d`$ gives positive excess on every skeleton, averaging over the tilted laws and then the original skeleton masses proves $`\Pr(\tau=L)\le c_d`$. Missing mass at infinity can only reduce the bound.

### 4. Equality and rigidity

Take a sequential chain starting at 1. At every state wait by emitting a zero and staying with probability $`1/(d+1)`$. With the remaining probability emit a zero and advance, or tick at the last state. At $`L=d+1`$ there is exactly one wait with $`d`$ possible locations, giving $`c_d`$.

Conversely equality forces eventual absorption with probability one and every positive skeleton to have $`k=d`$. On any such skeleton the strict bounds above force $`r=1/(d+1)`$ and $`\Pr(S_1=L-d)=1`$ for almost every mixing point, since counts other than one have strictly smaller optimal probability. The tilted simplex measure has full support. By linearity in $`U`$ and nonnegativity, each $`F_i`$ has total mass $`1/(d+1)`$ and is supported at $`L-d`$. At the final vertex only a self-loop can return while avoiding all previous vertices. Hence $`L-d=1`$ and all self-loop probabilities are $`1/(d+1)`$.

Use one positive skeleton to order all states. No backward edge is possible, since the forward path from its target to its source followed by the backward edge would be a longer first return in the appropriate restricted graph. No forward skip, earlier tick or later starting mass is possible, as that gives a shorter positive skeleton. Thus the pre-tick machine must be exactly the sequential one up to relabeling. The destination after a tick is irrelevant.

## Binary words

The deterministic complexity $`D`$ is the smallest number of states that suffice with certainty. A stochastic perfect generator also gives a deterministic one by fixing any positive initial choice and a positive labeled successor at each state. The resulting finite path has positive probability, hence the prescribed outputs. In particular deterministic complexity cannot increase under taking a contiguous substring, by starting in the state at its beginning. The one-tick word of length $`L`$ has $`D=L`$ since a repeated state before or at the tick would force the final one to occur earlier.

For $`d=1`$ every subthreshold word contains both symbols. Among nonconstant words of length $`L`$, the largest Bernoulli maximum occurs with one minority symbol, by convexity of $`x\log x+(L-x)\log(L-x)`$. Its value $`(L-1)^{L-1}/L^L`$ decreases with $`L`$, proving even the one-tick comparison at length $`D`$.

For $`d=2`$, any word with $`D>2`$ contains at least one of

```math
001,\quad110,\quad0100,\quad1011.
```

Indeed if the first two patterns are absent, the first doubled symbol begins a terminal constant run, with an alternating prefix. An alternating word is deterministic with two states. If the double starts at position one or two, a constant or a single initial transient followed by a constant suffices. Otherwise the double together with the preceding two symbols gives one of the last two patterns.

For the first two patterns apply the absorption theorem and symbol interchange. For $`0100`$ use $`Q=T_0`$, $`u=Q\mathbf1`$, $`w=Qu`$. Then

```math
\pi Q T_1 w\le\max_i(u_i-w_i)\,\max_j w_j
```

since $`T_1\mathbf1=\mathbf1-u`$. If the maxima can be attained at the same index, $`w_i(u_i-w_i)\le1/4`$. Otherwise write the two row sums in decreasing order as $`a,b`$. If the first factor is attained on the larger row, the product is at most $`a(1-b)ba\le1/4`$ since $`bu_i\le w_i\le au_i`$. In the reverse case it is at most $`b(1-b)a^2\le1/4`$. The complemented pattern is identical after relabeling. Containing the substring cannot increase the probability since its starting distribution can be arbitrary and the rest of the word only adds constraints. Thus $`P_2(s)\le8/27`$ whenever $`D>2`$, sharp at $`001`$. This also proves the full comparator for $`D=3`$.

## A block criterion for larger dimensions

The length-$`r=L-D+1`$ suffix first occurs at position $`D`$. Indeed an earlier occurrence beginning at $`i<D`$ would allow the deterministic path on positions $`1,\ldots,D-1`$ to loop from $`D-1`$ back to $`i`$. The substring equality gives exactly the required periodic continuation, including overlaps. If $`D-1\ge dr`$, the $`d`$ immediately preceding disjoint $`r`$-blocks all differ from the final block. Sample at their block boundaries, declaring a tick precisely when the block equals this suffix. This is a $`d`$-state time-independent binary machine, since its tick kernel is the ordered product for the block and its total kernel is $`(T_0+T_1)^r`$. Hence $`P_d(s)\le c_d`$ in this regime. More generally any substring consisting of at least $`d+1`$ equal-length blocks whose last block is different from all preceding blocks gives the same bound. These criteria are sufficient. They need not hold for every subthreshold word.

## Checks

The exact test sums first-return series and skeleton products for rational kernels, comparing each coefficient with direct matrix propagation. It also checks the sharp family, the negative binomial optimum, the two-state obstruction list and the block criterion's suffix property.

## Context and sources

The multicycle proposal in arXiv:2104.02467 and discussion in arXiv:2212.11616 motivate the question. The operative reduction here is a mixture of compound negative binomial distributions obtained by last exits and a simplex integral. It allows returns of arbitrary lengths, arbitrary feedback, and unbounded first-tick times.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5056) · [arXiv 2104.02467](https://arxiv.org/abs/2104.02467) · [arXiv 2212.11616](https://arxiv.org/abs/2212.11616)
