# Infinite mean critical boundary in the periodic excitation metastate, even after taking the local limit first

A necessary heavy-tail law for finite critical boundaries, in every dimension $`d\ge2`$ for periodic excitation limits. It also applies to any translation-covariant excitation law equivariant under finite spin gauges with the standard one-bond update.

Let $`S`$ count the bonds in a critical boundary rooted at a uniformly chosen positive coordinate edge at the origin. For $`p=d/(d-1)`$, $`\mathbb E\min(S^p,R^d)\ge c_d R`$ and $`\mathbb E\min(S,R^{d-1})\ge c'_d\log R`$. The mean boundary in the infinite-volume law is infinite. Under cubic symmetry this holds for each orientation.

## A local moment estimate

In a large periodic box work with an embedded observation cube $`Q=[-R,R]^d`$ of lattice sites, $`R\ge 16`$. Use the ground state modulo simultaneous flip. Let $`D_e`$ denote the relative spin field between the two minimizers constrained to have opposite bond products at $`e`$. It is defined up to overall sign. Its disagreement edges $`\partial D_e`$ are precisely the bonds with different products. This construction does not use the value of $`J_e`$, and reversing that coupling either does nothing to the ground pair or exchanges the two optimizers. Continuous independent couplings ensure uniqueness for each of the finitely many comparisons.

Take $`x`$ inside the central cube of radius $`R/4`$ and $`y`$ at sup radius greater than $`3R/4`$ in $`Q`$. For each integer $`j`$ between $`R/3`$ and $`2R/3`$, reverse the signs of all couplings crossing the boundary of the centered radius-$`j`$ cube. This is exactly a spin gauge and must reverse the product at $`x,y`$. Reverse one edge at a time in deterministic order. At some step $`D_e(x)\ne D_e(y)`$ in the current environment. Every intermediate environment has the original law, by symmetry of each independent coupling. The union bound and disjointness of the cuts give

```math
\sum_{e\subset Q}\mathbb P(D_e(x)\ne D_e(y))\ge c R .
```

No lower bound on the probability of an antiperiodic response was used. The argument also works directly in a covariant excitation limit with the gauge and one-bond rules stated above. For periodic limits it suffices to take the finite estimate to the limit.

Let $`m_e`$ be the smaller of the counts of the two relative signs on $`Q`$, and $`s_e`$ the number of disagreement edges **internal** to $`Q`$. There are at most $`2|Q|m_e`$ ordered pairs of opposite relative signs. Summing the last display over the indicated $`x,y`$ therefore gives

```math
\sum_{e\subset Q}\mathbb E m_e\ge c_d R|Q|.
```


Here is a short proof of the relative isoperimetric estimate needed next. Write $`b=2R+1`$ and take the smaller sign set of size $`m>0`$. Its coordinate projections have product at least $`m^{d-1}`$ by Loomis–Whitney. In some direction at least $`m^{(d-1)/d}`$ parallel lines meet it. At most $`m/b`$ are full, so at least $`(1-2^{-1/d})m^{(d-1)/d}`$ are mixed. Each supplies a different internal boundary edge. Thus

```math
m_e\le C_d\min(s_e^p,R^d),\qquad p=d/(d-1).
```


For every root in $`Q`$ its incident boundary count here is bounded by the boundary count $`S_{2R+2}`$ in a cube of radius $`2R+2`$ around the translated root. Use translation invariance, allowing the sum over all $`d`$ orientations for each site. It follows that

```math
\mathbb E\min(S_{2R+2}^p,R^d)\ge c_d R.
```

This is a bounded **local** test of the joint excitation marks for fixed $`R`$. It survives every periodic excitation limit. In particular the estimate cannot be accounted for by rare events disappearing at the system size. Since $`S\ge S_{2R+2}`$ the first assertion follows.

## Summing scales

For $`s\in[0,\infty]`$ and $`J\ge4`$,

```math
\sum_{j=4}^J 2^{-j}\min(s^p,2^{dj})\le C_d\min(s,2^{(d-1)J}).
```

Indeed split at $`2^{(d-1)j}=s`$ and sum the geometric series on each side. The preceding lower bound gives a constant per scale on the left in expectation. This proves the logarithmic bound for large $`R`$ by dyadic rounding, and constants can be reduced to cover smaller $`R\ge2`$ since the root is always on its own boundary. The same conclusion holds using $`S_{2R+2}`$ in place of $`S`$ by monotonicity across the tested scales.

There is also a radius tail. For a single cut at radius $`\lfloor R/2\rfloor`$ take $`x=0`$ and $`y=R e_1`$. Each edge $`e`$ on that cut has an $`x`$-to-$`y`$ path staying at sup distance at least $`R/10`$ from its first endpoint for large $`R`$. One can use the two routes going first to $`\pm\lfloor R/3\rfloor e_2`$, then parallel to $`e_1`$, then to $`y`$. Their horizontal segments are separated by more than $`R/2`$, and their vertical segments are confined to sup distance $`R/3`$ from one of $`x,y`$, each of which is at least $`R/2-2`$ from the cut edge. A relative sign change forces a boundary edge on this path. The single-cut union bound yields probability at least $`c_d R^{1-d}`$ of boundary radius at least $`R/10-2`$ at a random orientation. The witness is again local before taking the limit.

## Context and sources

[Chatterjee's Theorem 6 and Corollary 3](https://arxiv.org/abs/2301.04112) give finite-volume size bounds. [Newman and Stein](https://arxiv.org/abs/2611.31584) use seam reversals for a conditional incidence bound. I use contractible cuts with guaranteed gauge response and a truncated relative isoperimetric estimate before the metastate limit. [The no-space-filling theorem](https://arxiv.org/abs/2510.27507) is compatible with the result.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5204) · [arXiv 2301.04112](https://arxiv.org/abs/2301.04112) · [arXiv 2611.31584](https://arxiv.org/abs/2611.31584) · [arXiv 2510.27507](https://arxiv.org/abs/2510.27507)
