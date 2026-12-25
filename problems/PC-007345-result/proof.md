# All-order gate variance localization in the ballistic meeting window

Single gates and arbitrary interaction sets, with an asymptotically sufficient interval in every layer at the ballistic meeting depth and for sublinear overshoot.

For every fixed moment order, the total variance from all sets touching the exterior of an explicit strip is superpolynomially small. At depth $`d=5(n-1)/3+o(n)`$ its width is $`O(\sqrt n\log n+|d-5(n-1)/3|)`$. Conditional on inverse-polynomial variance, this retains a fraction tending to one. An exact tensor contraction gives each individual contribution at any depth.

## The exact position-dependent quantities

Index layers in the direction in which $`B`$ is propagated, from site 1 toward site $`n`$. For a gate $`g`$ let $`E_g`$ integrate it with respect to Haar measure, leaving all other gates fixed. Write $`F=F_k`$ and let $`v_S`$ be the squared $`L^2`$ norm of $`\prod_{g\in S}(1-E_g)\prod_{g\notin S}E_g F`$. These commuting orthogonal projections are exactly the irreducible decomposition in the question. In particular

```math
\mathbb E|F-\mathbb E[F\mid G_A]|^2=\sum_{S\not\subset A}v_S .
```


For an exact finite formula form two copies of the trace network, conjugating the second. At each spacetime position use the gate tensor $`D(g)=g^{\otimes 2k}\otimes\bar g^{\otimes 2k}`$ with the actual wire ordering in the trace (transposes are handled by the connections). Put $`P=\int D(g)\,dg`$ and $`Q=\int D(g)\otimes\overline{D(g)}\,dg`$. Use $`P\otimes\bar P`$ outside $`S`$ and $`Q-P\otimes\bar P`$ in $`S`$, keeping the two normalized traces and their Pauli insertions. The resulting scalar is $`v_S`$: the shared integral minus the independent one implements the centered kernel, one gate at a time. For the contribution function itself use $`D(g)-P`$ on $`S`$ and $`P`$ elsewhere. The local integrals are finite projectors onto invariant tensors. One may find them without any large-dimension hypothesis by intersecting the kernels of the differentiated action of a real basis of $`\mathfrak u(4)`$ and projecting orthogonally. This works because exponentials generate the unitary group. It gives a location rule even for overlapping multi-gate sets.

## Resampling estimate independent of replica dimension

For independent replacement at $`g`$,

```math
\sum_{S\ni g}v_S=\tfrac12\mathbb E|F-F^{(g)}|^2 .
```

Indeed conditioning on every other gate gives twice the conditional variance. Cut immediately before the gate on the $`B`$ side. Decompose the incoming Hermitian unitary operator into its Pauli expansion and let $`p_B`$ be the squared normalized Hilbert–Schmidt weight of strings touching the bond. The identity part on that bond is exactly unaffected. Thus the change in the outgoing operator has normalized Hilbert–Schmidt norm at most $`2\sqrt{p_B}`$. All subsequent conjugations preserve it. Telescoping the $`2k`$ copies of that operator in the trace and applying Cauchy–Schwarz against products of unitaries gives $`|F-F^{(g)}|\le4k\sqrt{p_B}`$. Cyclically reverse the cut and repeat from the $`M`$ side. Therefore

```math
\sum_{S\ni g} v_S \le 8 k^2 \min(\mathbb E p_B,\mathbb E p_M).
```

In particular any one gate of a set can suppress its entire contribution. This argument works for the whole variance, including terms with arbitrarily many gates.

## A strip from two endpoint walks

Under independent Haar gates the expected squared Pauli coefficients follow the classical support process. On a nonidentity two-qubit input the 15 traceless outputs are equiprobable in squared weight by isotropic adjoint second moments, while identity is fixed. To see isotropy, Pauli conjugations eliminate cross terms and Clifford conjugations permute nonidentity Pauli labels transitively. The chance that the right site is nontrivial is $`12/15`$. This is the usual endpoint calculation in the operator spreading literature.

Let $`J`$ be the left site of the bond about to touch the right endpoint. At an interior bond the next such label moves right with probability $`4/5`$ and left with probability $`1/5`$. Include virtual bonds 0 and $`n`$ for idle boundary sites. From either virtual bond the next label moves one step inwards. Start at 0 or 1. Write $`v=3/5`$. Up to an absolute constant the mean drift line is $`vs`$ after $`s`$ steps. More precisely for $`b>0`$ the upper tail beyond $`2+vs+b`$ is bounded by

```math
(s+1)\exp(-b^2/(2\max(1,s))).
```

Pre-sample independent $`\pm1`$ increments of mean $`v`$. A forced move at the right boundary only decreases the path. Use the last departure from zero or the initial step as a restart at height at most one, and take a union bound on all suffix sums using Hoeffding. No conditioning on the last departure is required. The rightmost occupied site differs from the label by at most one.

For a physical gate on $`(x,x+1)`$ at layer $`j`$, contact from the left requires an endpoint at least $`x`$, and in reversed coordinates from the right at least $`n-x`$. Take

```math
A_b(j)=\{x:n-v(d-j)-4-b\le x\le v(j-1)+4+b\}.
```

Discard all gates outside these intervals. Every discarded gate incurs at most $`8k^2(d+1)\exp(-b^2/(2d))`$ total variance incident to it. Summing over gates bounds the **whole discarded variance** by

```math
8 k^2 n d(d+1)\exp(-b^2/(2d)).
```

Each retained interval has at most $`\max(0,v(d-1)-n+9+2b)`$ possible bond positions up to integer rounding. At $`d=\Theta(n)`$ take $`b=\sqrt d\log n`$. The error is smaller than every inverse power. It is enough to condition on one interval per layer even if the irreducible support has unbounded order. If $`\operatorname{Var}F\ge n^{-p}`$, choosing instead $`b=\sqrt{2(p+5)d\log n}`$ gives a vanishing relative loss and width $`O(\sqrt{n\log n})`$ for overshoots of that size. For sufficiently early depths the interval is empty, proving superpolynomial concentration when the shortfall is much larger than $`\sqrt{n\log n}`$ (take $`b`$ a fixed small fraction of that shortfall).

For a positive linear overshoot the two bounds overlap over a linear width. A proof in that regime would require an additional late-time estimate. In particular the present proof has no premise of an independently established higher-order front velocity.

## Context and sources

Mele et al. give the first-order influence picture and higher-order nonconcentration. I use the known Haar Pauli endpoint walk and two opposite resampling estimates to control the sum over all gate sets for any fixed order, without an expression for the higher-order mean.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7345) · [arXiv 2609.37890](https://arxiv.org/abs/2609.37890) · [arXiv 1705.08975](https://arxiv.org/abs/1705.08975)
