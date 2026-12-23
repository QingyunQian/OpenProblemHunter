# Both spherical spectral partition limits exist with power rates and reduce to one finite-square inequality

Existence with an error estimate for both sequences. The two constants are characterized by planar infima, and a single necessary and sufficient planar inequality for the joint hexagon claim follows. The inequality itself is open.

For each objective the normalized spherical value differs by $`O(k^{-1/8})`$ from its own planar constant. The unit square has error $`O(k^{-1/5})`$. Both spherical limits are the unit hexagon eigenvalue if and only if every finite disjoint family in the open unit square has sum of first eigenvalues at least that eigenvalue times the square of the family size.

## Constants and localization

Normalize area to one by scaling the metric. Let $`F_n`$ stand throughout for either the mean or the maximum of first Dirichlet eigenvalues, minimized separately over the families in the question. Infima are sufficient everywhere. Put $`Q=(0,1)^2`$ and

```math
c_F=\inf_{n\ge1} F_n(Q)/n.
```

The two constants lie in $`[c_D,c_H]`$ for the area-one disk and hexagon eigenvalues. Indeed planar Faber–Krahn and Cauchy give the lower bound. In a large square of side $`s`$ a unit-area hexagon tiling has at least $`s^2-O(s)`$ whole tiles, giving the upper bound after rescaling. In particular $`0<c_U\le c_M\le c_H`$.

Here is a useful localization fact. Suppose a finite quadratic partition of unity $`\sum_i\psi_i^2=1`$ has supports inside open sets $`B_i`$ and $`\sum_i|\nabla\psi_i|^2\le E`$. For each original cell choose a smooth compactly supported normalized Rayleigh test within $`\delta`$ of its eigenvalue. By the product rule, the sum of cut energies increases by at most $`E`$ and the cut squared norms sum to one. Some nonzero piece thus has quotient at most the original eigenvalue plus $`E+\delta`$. Keep one connected component of the intersection of the cell and that $`B_i`$ with this same bound, allowing an extra $`\delta`$ if needed. This follows by summing over components and restricting the compact test. All chosen domains are still disjoint. Send $`\delta`$ to zero in the resulting inequalities. Lipschitz cutoffs work by approximation.

Suppose each $`B_i`$ is a square of Euclidean area $`a_i`$ in coordinates in which a physical Rayleigh quotient dominates the Euclidean one times $`1-\eta`$. If $`n_i`$ cells are assigned there, their sum of energies is at least $`(1-\eta)c_U n_i^2/a_i`$, and their maximum at least $`(1-\eta)c_M n_i/a_i`$. Summing in the former case and taking a maximum in the latter yields

```math
F_k\ \ge\ (1-\eta)c_F k/\sum_i a_i-E .
```

There is no control of diameters of the original cells in this step.

## Quantitative planar approximation

On the open square of side $`\sqrt N`$ the optimal objective is $`F_N(Q)/N`$. Given a large real $`l`$, tile the plane with squares of side $`l`$, enlarged on each side by $`w=l^{1/3}`$. Use cutoffs one on each base square and zero by distance $`3w/4`$ outside, and normalize by the square root of the sum of squares. The overlap is bounded, so $`E\le Cw^{-2}`$. Keep only squares meeting the large box after enlargement. Their coordinate areas sum to at most

```math
N(1+Cw/l+C l/\sqrt N)
```

when $`N\gg l^2`$. The same localization works at the outer boundary because the test functions already have compact support inside the large box.

Take $`N`$ arbitrarily large with $`F_N(Q)/N\le c_F+l^{-2/3}`$. This is possible by repeating any near-minimizing square family in a square grid and rescaling. Among the nonempty enlarged squares there is one of area $`a=(l+2w)^2`$ with count $`n`$ satisfying

```math
F_n(Q)/n\le c_F+C l^{-2/3}.
```

Indeed the localization lower bound just proved works with the minimum of $`F_{n_i}(Q)/n_i`$ over occupied squares in place of $`c_F`$. We also need $`n\le C l^2`$. For the maximum this follows from Faber–Krahn and the bounded localized maximum. For the mean, a good ratio alone would not ensure that count bound. The following selection takes care of both requirements.

For the mean write $`s_i`$ for the sum of the assigned energies in tile $`i`$, and $`b=(l+2w)^2`$. For $`n_i>0`$ one has $`s_i\ge c_D n_i^2/b`$. Set a fixed constant $`B> 4(c_H+1)/c_D`$. For $`n_i>Bb`$, $`s_i\ge 2(c_H+1)n_i`$. Write $`m`$ for the total count in these heavy tiles and $`c'`$ for the smallest normalized square optimum among the other occupied tiles. Such a tile exists since the total energy is at most $`N(c_F+C l^{-2/3})`$. With $`T`$ the total area of enlarged squares, Cauchy gives

```math
N(c_F+C l^{-2/3})\ge 2(c_H+1)m + c'(N-m)^2/T.
```

If $`c'>c_H+1`$, replacing it by $`c_H+1`$ makes the right side at least $`(c_H+1)N^2/T`$ since $`T\ge N`$, impossible for large $`l`$. Hence $`c'\le c_H+1`$ and the right side is at least $`c'N^2/T`$. This gives the required tile of bounded count.

To reach any sufficiently large prescribed $`k`$, tile $`Q`$ by $`p^2`$ squares with $`p=\lceil\sqrt{k/n}\rceil`$ and replicate that $`n`$-family. Keep the $`k`$ cheapest cells. Neither objective increases upon this deletion. Thus

```math
c_F\le F_k(Q)/k\le (c_F+C l^{-2/3})(1+\sqrt{n/k})^2.
```

Taking $`l=k^{3/10}`$ proves the planar rate.

## The sphere

Take a coarse mesh of diameter comparable to $`h=k^{-1/16}`$ and a fine side $`b=k^{-3/16}`$. The six faces of a centered cube subdivided into squares of side comparable to $`h`$ project radially to a decomposition with $`O(h^{-2})`$ patches, diameter $`O(h)`$ and boundary length $`O(h)`$ per patch. Use normal coordinates about a point of each patch in a neighborhood covering its $`10b`$ enlargement. On these charts the metric and volume distortion factors are $`1+O(h^2)`$ by the smooth normal-coordinate expansion on the fixed sphere. Coordinate boundary lengths are still $`O(h)`$. The area within $`Cb`$ of one such boundary is $`O(hb+b^2)`$, by covering its arclength parametrization by $`O(1+h/b)`$ disks.

For the lower bound take, in each chart, all grid squares of side $`b`$ meeting the closed patch and enlarge each on all sides by $`w=b k^{-1/8}`$. They cover and have total coordinate area at most

```math
1+C(h^2+b/h+w/b).
```

The overlap is bounded independently of $`k`$, since nearby coarse patches have comparable area at least $`c h^2`$, disjoint interiors and lie in a common ball of radius $`O(h)`$. Normalize cutoffs just as in the planar proof. The localization bound yields

```math
F_k(S)/k\ge c_F-C(h^2+b/h+w/b+1/(kw^2))=c_F-O(k^{-1/8}).
```


For the upper bound keep instead whole open $`b`$-squares with closures interior to their respective patches. If there are $`P`$ squares, $`P b^2=1+O(h^2+b/h)`$. Put $`n=\lceil k/P\rceil`$ cells in each according to a nearly optimal unit square family, scale and map into the chart. Again discard the most expensive excess cells. Here $`n\asymp k^{5/8}`$, giving

```math
F_k(S)/k \le (1+C h^2)(c_F+C n^{-1/5})\, n/(k b^2)
 \le c_F+C k^{-1/8}.
```

The ceiling error is $`O(1/n)`$. Restoring the area gives $`A F_k(S)/k=c_F+O(k^{-1/8})`$.

## Exact reduction

Both hexagon limits hold if and only if $`c_U\ge c_H`$ by the ordering of the constants. This is equivalent to $`\sum_i e(D_i)\ge c_H n^2`$ for every finite disjoint family in $`Q`$. A single strict violation for the mean, even with unequal individual eigenvalues, would refute the joint question.

## Context and sources

[Geng and Lin](https://files.sciengine.com/pdfs/1674-7283/DC26CABE111C411A8D258291C1FD852A.pdf) proved shape-independent mean asymptotics for smooth Euclidean domains. The [sphere question](https://www.esi.ac.at/preprints/esi2128.pdf) asks for the hexagon value. The contribution here is a quantitative square-to-sphere argument for both objectives without shape regularity of the competing cells. No polygonality is assumed.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3123) · [Source 1](https://files.sciengine.com/pdfs/1674-7283/DC26CABE111C411A8D258291C1FD852A.pdf) · [Source 2](https://www.esi.ac.at/preprints/esi2128.pdf)
