# A dichotomy for normal square PEPS

Use periodic squares and the edge duality convention in PC-15813. For each fixed pair, either there is an exact one-site gauge and nonzero scalar, or along $`L=bm` the absolute normalized overlap is at most $`\exp(-c m^2)` for all sufficiently large $`m`, for some $`b,c>0`. In particular, for the all-size hypothesis in the question one may take **zero** as modulus for $`0\le\varepsilon<\sqrt2`. No uniform conditioning input is needed.

## Two tests suffice

Choose a common square blocking side $`b` making both block maps injective. Multiples work by tensoring injective maps and inserting nonzero bond vectors on internal edges. For either network any torus of such blocks is nonzero by the same argument. Use normalized maximally entangled bonds throughout.

On two adjacent blocks take the range of their joint map from the remaining exposed legs, with their common bond inserted. Test membership in the A range by orthogonal projection, separately for the horizontal and vertical orientations. A passes every test with certainty.

If both B ranges are contained in their A counterparts, the B torus state is proportional to the A state for every sufficiently large blocked square. Indeed membership on all edges implies membership in the individual block ranges everywhere. Apply the local left inverses of A there. For each edge the resulting virtual vector must lie in the prescribed bond line on its two halves tensored with everything else. These restrictions are on disjoint factors and leave only the product of bonds. Undoing the inverses proves the claim.

Apply the exact translationally invariant normal PEPS fundamental theorem of [Molnár et al.](https://arxiv.org/abs/1804.04964) to the **original** tensors on a sufficiently large such torus, absorbing the scalar by an $`L^2`-th root. Here normality is the usual injectivity after sufficiently large rectangular blocking and the size can exceed any of the theorem's finite rectangle thresholds. This gives the single-site horizontal and vertical inverse gauges and overall scalar of the question. No inference of factorization of an arbitrary blocked gauge is required.

## A mismatch survives arbitrary exterior conditioning

Otherwise choose a failing orientation. Denote the B pair map by $`T`, the A test by $`P`, the number of exposed pair coordinates (boundary Hilbert space dimension) by $`h`. Surround the pair by one complete layer of blocks, giving a $`3\times4` or $`4\times3` rectangle. Its B collar map $`C` from the inner and outer virtual boundary spaces is injective by the same tensor-product argument. Let $`l,u` be its least and largest singular values.

For any pure exterior including arbitrary reference systems, the state before normalization is the image under $`T\otimes C` of the normalized inner bond vector of dimension $`h` times some vector $`\eta` on the outer boundary and reference. Tensor legs may be permuted. Applying $`I-P` on the central pair gives squared norm at least

```math
l^2\,\|(I-P)T\|_F^2\,\|\eta\|^2/h.
```

The original squared norm is at most $`u^2\|T\|_F^2\|\eta\|^2/h`. Thus the failure probability is at least

```math
\delta=(l/u)^2\|(I-P)T\|_F^2/\|T\|_F^2>0.
```

This holds also after arbitrary operations outside the rectangle, by absorption into $`\eta` or purification.

Pack $`\lfloor m/3\rfloor\lfloor m/4\rfloor` disjoint rectangles and condition successively on previous passes. The B probability of passing all is at most $`(1-\delta)^{\lfloor m/3\rfloor\lfloor m/4\rfloor}`. Cauchy–Schwarz against the normalized A vector in the common pass space bounds the **squared** overlap by this number.

Finally the phase-optimized distance squared is two minus twice the absolute overlap. The hypothesis forces a uniform positive overlap on this subsequence for each pair separately. Even if the pair changes with the error, any positive $`\delta` for that pair yields a contradiction by taking its own $`m` sufficiently large. At distance $`\sqrt2` the overlap premise becomes vacuous.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
