# Exact scaled pressure for labeled two-orders and Fisher zeros obstructing continuation

The controlled-continuation part of the question. I determine the real scaled pressure and an interval observable, and prove a shrinking analyticity radius at the origin. The normalized limit at the fixed imaginary point remains open.

For $`0<\epsilon\le1`$ and $`\beta=z\log N/N`$ the log partition function divided by $`N\log N`$ tends on the real line to $`\max(2,1+2\epsilon^2\max_j z f_j)`$. Zeros in the rescaled plane accumulate at both real corners. For $`0<\epsilon<1`$ above the positive corner the link density tends to $`1/4`$ per $`N^2`$.

## Statement

Write $`N_j`$ for the number of comparable pairs with exactly $`j`$ intervening elements and $`B=\sum f_j N_j`$. For $`X\sim\mathrm{Bin}(j,\epsilon)`$ the coefficients are

```math
f_j=\Pr(X=0)-2\Pr(X=1)+\Pr(X=2),\qquad S/\hbar=4\epsilon N-8\epsilon^2 B.
```

In particular $`f_0=1`$, $`-2\le f_j\le1`$, and they decay to zero. At least one coefficient is negative since each of the three probabilities sums over $`j`$ to $`1/\epsilon`$. Let $`Z_N`$ be the sum in the question. All logs are natural.

## Short intervals cost factorial entropy

Fix an integer $`K`$. Form a simple graph on the labels by joining comparable pairs with at most $`K`$ intervening elements. Call vertices of degree at least $`\delta N`$ active and put $`m=yN`$ for their number, for fixed small $`\delta>0`$.

1. The edges incident to inactive vertices number at most $`\delta N^2`$. Among active vertices there are at most $`m^2/4+o(N^2)`$ edges. Indeed each triangle has a unique long comparable pair with the third vertex strictly inside, so $`T\le K E`$ for triangles and edges of the induced graph. Summing endpoint degrees over edges gives $`\sum d_i^2\le m E+3T`$ by bounding the union of the two neighborhoods by $`m`$. Cauchy gives $`E\le m(m+3K)/4`$.
2. All active vertices are covered by $`O_{K,\delta}(\log N)`$ antichains. A sample of $`\lceil3\log N/\delta\rceil`$ uniform labels hits every active neighborhood with positive probability by the union bound. The upper neighbors of any sampled point in the short-interval graph have no chain longer than $`K+1`$, and likewise below. Partition each by longest-chain rank, assigning overlaps once.
3. Consequently the number of labeled orders with $`m`$ active labels is at most $`\exp((2-y)N\log N+o(N\log N))`$, uniformly in $`m`$. Indeed assign each label one of these antichain colors or the unused color, at cost $`\exp(O(N\log\log N))`$. For fixed assignment the first total order has $`N!`$ choices. In the second, the internal order of each used color is forced to reverse. This leaves $`N!/\prod n_i!`$ choices with $`n_i`$ the used color sizes. Convexity gives $`\sum\log(n_i!)\ge m\log N-O(N\log\log N)`$. Counting all realizers in this direction only enlarges the bound.

Set $`b_z=\max_j z f_j`$. Then $`zB/N^2\le b_z(y^2/4+\delta+o(1))+|z|\sup_{j>K}|f_j|/2`$. Sum over the possible $`m`$, take the large-size limit, then send $`\delta`$ to zero and $`K`$ to infinity. The upper bound for scaled log pressure is

```math
\max_{0\le y\le1}(2-y+2\epsilon^2 b_z y^2)=\max(2,1+2\epsilon^2 b_z).
```


## Lower bounds with distinguishable orders

Use a point diagram with the two total orders given by the two coordinate rankings. Avoid coordinate ties. All labels used for markers are fixed in advance. Set $`p=\lfloor N/\log N\rfloor`$.

For the baseline 2, put $`N-2p`$ points in a square, with $`p`$ marker points below it probing horizontal ranks and $`p`$ to the left probing vertical ranks. Each interior label can choose a bin independently along each axis, detected by its comparabilities with the markers. Thus there are at least $`p^{2(N-2p)}`$ distinct orders. By the entropy bound the number of all orders with at least $`\eta N`$ active points is negligible relative to this for every fixed $`\eta>0`$. On the remainder $`|B|/N^2`$ is as small as desired by taking $`\eta,\delta`$ small and $`K`$ large. This gives the baseline for either real sign.

For the second bound fix $`j`$ attaining $`b_z`$. Place two antichains of nearly equal sizes in small southwest and northeast squares, with $`j`$ further points strictly between the squares in both coordinates. Reserve $`2p`$ additional markers. One group has horizontal coordinates probing the lower square but vertical coordinates above **both** squares. The other probes the upper square horizontally but lies below both vertically. Each large-antichain label chooses one of $`p`$ horizontal bins independently, with vertical order then chosen decreasing within its square. The choices are recovered from comparabilities with the corresponding markers. No marker can intervene between the two antichains. Every cross pair has exactly $`j`$ interior points and there are only $`o(N^2)`$ other comparable pairs. Thus at least $`p^{N-2p-j}`$ distinct orders have $`B=f_j N^2/4+o(N^2)`$ uniformly. A bare bilayer without markers would lose a leading factorial. This proves the formula.

## Observables and complex obstruction

At each differentiability point convexity gives convergence of derivatives by secant bounds. The limit of $`\langle B\rangle/N^2`$ is zero on the central interval and $`f_j/4`$ on either exterior branch for its maximizing index. For $`0<\epsilon<1`$, $`f_0=1`$ is the unique maximum with a strict gap. The total short-edge bound $`N^2/4+O_K(N)`$, the decaying tail and positivity of the real weights then force $`\langle N_0\rangle/N^2\to1/4`$ above the positive corner. In the central open interval every fixed short-interval density vanishes: the upper variational bound is strictly smaller than 2 for $`y`$ bounded away from zero, and the inactive edge error can be arbitrarily small.

Both real corners, at $`1/(2\epsilon^2)`$ and $`1/(2\epsilon^2\min f_j)`$, are approached by zeros of $`Z_N(z\log N/N)`$. Otherwise a fixed disk around a corner is zero-free along a subsequence. Take the analytic logarithm real at the center, divided by $`N\log N`$. Its real part is uniformly bounded above from the elementary bound $`(N!)^2`$ on the number of orders and $`|B|\le N^2`$. Its value at the center is bounded. Borel–Carathéodory gives local boundedness on smaller disks and a subsequence converges to an analytic function. Its restriction to the real diameter would have the proved corner, a contradiction.

Every zero gives a pole of the logarithmic derivative, hence of the normalized weighted interval observable. Its Taylor radius in $`\beta`$ is therefore $`O(\log N/N)`$. This does not preclude paths around the zeros. In fact for algebraic $`\epsilon`$ the finite sum at $`\beta=-i`$ cannot vanish, by Lindemann–Weierstrass applied after grouping equal algebraic actions with positive integer multiplicities. That fact supplies no uniform conditioning estimate.

## Context and sources

I take the action from Eqs. (2)–(3) of arXiv:1110.6244. Compare the numerical scaling study arXiv:1706.06432. The proof counts each labeled order once, using the number of realizers only as an upper bound. Sparse distinguishing markers give the matching lower bound. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7546) · [arXiv 1110.6244](https://arxiv.org/abs/1110.6244) · [arXiv 1706.06432](https://arxiv.org/abs/1706.06432)
