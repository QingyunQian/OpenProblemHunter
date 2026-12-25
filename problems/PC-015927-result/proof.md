# A static independent-sign chain with asymptotically maximal OTOC in sublinear time for every 1 < α < 2

Counterexample for the stated independent, centered, bounded ensemble. One fixed inhomogeneous law and one fixed product state work along a sequence of separations.

For every $`1<\alpha<2`$ the supremum of the product-state squared commutator by time $`r^{\alpha/2}\log^2 r`$ converges in probability to four along dyadic distances. At fixed rescaled time the limiting law is $`4\sin^2(cZ/2)`$ with $`Z`$ standard normal. The local dimension is three. All terms are static and two-site.

## Claim and mechanism

Let $`O`$ be a fixed single-site unitary at zero and $`A_r`$ the same unitary at the probed site. For each fixed $`1<\alpha<2`$ I construct a quenched law satisfying all the term hypotheses, with a nonrandom product vector $`\Omega`$, such that for $`r=2^n`$ tending to infinity,

```math
\sup_{0\le t\le r^{\alpha/2}\log^2 r}
\|[e^{iHt}Oe^{-iHt},A_r]\Omega\|^2
\xrightarrow{\mathbb P}4.
```

This is a statement about a typical individual sample. In particular no choice of finite linear velocity makes the entire prior-time OTOC small with high probability. The mechanism needs no periodically reset randomness.

## One law for all distances

Use the integer line with local states blank, cursor and mark, denoted by $`0,c,1`$. Orient one path outwards from zero along the negative integers. At each sufficiently large dyadic $`r`$ orient a path from $`r`$ to $`r+\lfloor r/4\rfloor`$ to the right. They are disjoint. On each successive ordered bond put

```math
\xi (|1,c\rangle\langle c,0|+|c,0\rangle\langle1,c|)
```

with independent fair signs. All paths have hopping amplitude one. For this $`r`$ put

```math
m=\lfloor r^{\alpha/2}/\log r\rfloor,\qquad
g=(2r)^{-\alpha}.
```

For each of the first $`m`$ sites of the path at zero and each of the first $`m`$ sites of this right path add

```math
g\,\eta_{ij}|1\rangle\langle1|_i\otimes|1\rangle\langle1|_j ,
```

with fresh independent fair signs drawn once. Distances are at most $`2r`$ after omitting finitely many small $`r`$. Thus after factoring out distance to the power $`-\alpha`$ the norm is at most one. Each pair occurs at most once. Unused terms are deterministic zero. All pair terms are independent, centered and fixed in time. The initial state is all blank. Both probes exchange blank and cursor and fix mark.

An active path started at its first site evolves in the span of words with $`x`$ initial marks, one cursor and then blanks. In this basis its Hamiltonian is signed nearest-neighbor hopping, unitarily gauge equivalent by successive signs to unsigned hopping. The gauge fixes the starting vector and all mark projectors. Inactive paths remain blank. For this commutator only the zero path and the selected right path are ever active. All other interactions vanish there. This also defines the calculation directly in finite volume with the left path truncated at length $`r`$, up to a vanishing boundary error justified below. The infinite interaction is absolutely summable per site for $`\alpha>1`$.

## Exact echo

Write $`K_A,K_B`$ for the two walks, $`o`$ for either starting vector, $`K=K_A\otimes I+I\otimes K_B`$, and $`V`$ for the diagonal cross term on their joint path space. In positions $`x,y`$ it has eigenvalue

```math
V(x,y)=g\sum_{0\le i,j<m}\eta_{ij}{\bf1}_{i<x}{\bf1}_{j<y}.
```

The two commutator vectors in the active-pair sector are exactly

```math
e^{i(K+V)t}(o\otimes e^{-iK_Bt}o),\qquad
e^{iK_A t}o\otimes o.
```

Indeed in the first order the right cursor starts before the forward segment and the left cursor is inserted at its end. In the other order the vacuum is stationary and the right cursor is inserted last. This ordering matters. Replacing $`V`$ by the scalar $`S=g\sum\eta_{ij}`$ makes the vectors differ only by $`e^{itS}`$.

## Replacing the potential on the echo vector

Let $`\sigma=gm`$ be the standard deviation of $`S`$. Let $`p_A(s),p_B(s)`$ be the free probabilities that the cursor position is less than $`m`$ at time $`s`$. The signs on the walks do not affect these. Duhamel's formula, keeping the exact propagator on the left of the insertion, bounds the expected norm error of the scalar replacement by

```math
\int_0^t\mathbb E\left\|(V-S)
(e^{iK_A s}o\otimes e^{-iK_B(t-s)}o)\right\|\,ds
\le\sigma\int_0^t\sqrt{p_A(s)+p_B(t-s)}\,ds .
```

The scalar phase on the comparison vector drops out of the norm. At fixed $`x,y`$ the mean squared missing potential equals $`g^2[m^2-\min(x,m)\min(y,m)]`$, bounded by $`\sigma^2({\bf1}_{x<m}+{\bf1}_{y<m})`$. Independence from the free vectors and Cauchy–Schwarz give the estimate. In particular there is no assumption that a state evolved with the actual disorder is independent of it.

## Escape estimate

For unit hopping on the half-line the sine transform gives the amplitude from zero to $`x`$ as

```math
\frac2\pi\int_0^\pi e^{-2is\cos u}\sin u\sin((x+1)u)\,du.
```

It is $`O(s^{-1/2})`$ uniformly for $`x+1\le s/2`$ and $`s\ge1`$. To see this split the second sine into exponentials. On the middle third the phase derivative has magnitude bounded below by a constant times $`s`$, giving $`O(1/s)`$ by integration by parts. On the two outer thirds the second derivative has fixed sign and magnitude at least $`s`$. Discard the region where the first derivative has magnitude at most $`\sqrt s`$, of length at most $`2/\sqrt s`$, and integrate by parts on the remaining monotone intervals. The amplitude and its total variation are bounded. Thus $`p(s)=O(m/s)`$ when $`s\ge2m`$. A path terminated at distance $`R`$ has the same initial Taylor powers on the starting vector up to order $`R-1`$. Both generators have norm at most two, so the norm difference is bounded by $`2(2s)^R/R!`$ by the integral Taylor remainder. This vanishes uniformly for $`s=o(R)`$.

## Probability limit

Fix $`c>0`$ and take $`t=c/\sigma`$. Then $`t=O(r^{\alpha/2}\log r)=o(r)`$ and $`m/t\to0`$. For every fixed $`0<u<1`$ the escape bound makes both probabilities in the integrand at $`s=ut`$ tend to zero. The prefactor after rescaling is $`\sigma t=c`$, so dominated convergence gives vanishing mean norm error. The squared commutator thus differs from $`4\sin^2(c S/(2\sigma))`$ by a quantity tending to zero in probability. The same assertion holds jointly at any fixed finite list of $`c`$ values. The ordinary central limit theorem gives $`S/\sigma\Rightarrow Z`$.

For any positive tolerances choose a compact interval $`[a,b]\subset(0,\infty)`$ catching $`|Z|`$ with all but the desired small probability. On it a fixed sufficiently fine finite grid of $`c`$ values in $`[\pi/b,\pi/a]`$ attains a value arbitrarily near four, by uniform continuity and the choice $`c=\pi/|Z|`$. All these times fit under the displayed horizon for large $`r`$. The joint approximation and the upper bound four prove the supremum claim. No adaptive change of the Hamiltonian or initial state occurs.

If a chain indexed only by nonnegative integers is desired, interlace the paths on even and odd sites, probing at odd distances $`2r+1`$. Multiply the entire Hamiltonian by $`3^{-\alpha}`$ to respect the new distances. The constant time rescaling is absorbed by the extra logarithm in the horizon.

## Context and sources

Chen gives high-probability upper bounds for the static ensemble. Long-range Frobenius constructions motivate using two intervals. Here two autonomous signed walks leave occupied trails. A random diagonal interaction acts as a scalar during almost all of the commutator echo, as shown by an independent-sign second moment and Duhamel's formula.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15927) · [arXiv 2103.09186](https://arxiv.org/abs/2103.09186) · [arXiv 2105.09960](https://arxiv.org/abs/2105.09960) · [arXiv 2611.18829](https://arxiv.org/abs/2611.18829)
