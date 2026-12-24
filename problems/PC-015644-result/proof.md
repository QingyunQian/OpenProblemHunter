# Sharp dimension threshold for common VGP bases and an interval test for annealing paths

Both the pointwise common-basis question with separate phase gauges and the entire positive two-Hamiltonian interpolation question.

For $`m\ge2,d\ge3`$ almost every tuple fails exactly when $`m(d-2)>2d`$. For every remaining pair the feasible set contains an open set. For interpolation over any interval of schedule ratios there is a finite semialgebraic test including missing entries and interior zeros.

## Pointwise membership and dimension

For a trial basis $`U`$ define $`b^j_{uv}=-(UH_jU^*)_{uv}`$ for $`u\ne v`$. For each $`j`$ require the oriented product along every simple cycle of length at least three to have zero imaginary part and nonnegative real part. Together with unitarity this is the promised semialgebraic feasibility test. A zero factor makes the test vacuous. On each nonzero support component, fix phases along a spanning tree. Every other edge becomes positive by the fundamental cycle test. This proves sufficiency, and telescoping proves necessity.

Each single matrix in a fixed VGP basis has at most $`d(d+1)/2+d-1`$ real parameters (real stoquastic matrix and diagonal phases modulo scalars). The basis adds at most $`d^2-d`$, since rephasing its vectors preserves feasibility. One may use local smooth sections of the flag manifold and the above parameterization, including matrices with missing edges. If $`m(d-1)(d-2)/2>d^2-d`$, all these smooth images have measure zero by dimension. This is the stated strict inequality.

## Full dimension in every remaining case

At a real stoquastic matrix with all off-diagonal entries strictly negative the tangent space in the fixed basis consists of arbitrary real symmetric variations and imaginary edge variations whose entrywise ratios to the original entries form a gradient on the complete graph. Indeed these are exactly the derivatives in the real matrix and diagonal phases. This statement conjugates by any diagonal gauge. The quotient is measured by sums of imaginary ratios along triangles $`(0,i,j)`$, $`1\le i<j<d`$, a basis of cycle tests.

For two matrices take the same strictly stoquastic off-diagonals of magnitude $`\epsilon`$ and distinct real diagonal energies, then conjugate the second by phases with all pair differences nonzero modulo $`\pi`$. For an infinitesimal change of basis with anti-Hermitian generator $`K`$, the variation is $`[K,H]`$. As $`\epsilon`$ tends to zero the ungauged imaginary parts of the two variations on edge $`ij`$ approach the diagonal energy difference times the imaginary parts of $`K_{ij}`$ and of its phase rotation. This is an invertible real two-by-two map on each edge, with cross-edge derivatives tending to zero. Thus for sufficiently small positive $`\epsilon`$ arbitrary imaginary variations are attainable simultaneously, more than needed. Combined with independent real variations this gives a submersion.

For three or more matrices the only maximal pairs $`(d,m)`$ left are $`(3,6),(4,4),(5,3),(6,3)`$. The attached short exact certificate gives the following ranks of the common basis derivative in the stacked cycle quotients.

| d | m | rank | rows |
|---|---|---|---|
| 3 | 6 | 6 | 6 |
| 4 | 4 | 12 | 12 |
| 5 | 3 | 18 | 18 |
| 6 | 3 | 30 | 30 |

Here is why the modular certificate suffices. Construct each matrix with integer diagonal and strictly negative integer off-diagonals before conjugation by phases $`(1+it)/(1-it)`$ with integer $`t`$. Complexify the real derivative. The off-diagonal anti-Hermitian tangent space now has basis $`E_{ab}`$ for all $`a\ne b`$. The edge functional multiplied by $`2i`$ becomes

```math
[E_{ab},H]_{uv}/H_{uv}-[E_{ab},H]_{vu}/H_{vu}.
```

This identity follows first on anti-Hermitian generators by Hermiticity and then by linearity. Sum on each oriented triangle. The code specifies concrete integer choices via a fixed seed and evaluates in the prime field of order 1009 at a square root of minus one. It checks all divisors. Nonvanishing of a maximal minor there implies nonvanishing over the Gaussian rationals. The rank of a real linear map equals its complexified rank, giving surjectivity. Deleting matrices preserves row independence. The submersion theorem now gives interior in every listed case.

## One basis for an entire path

Let $`t=B/A`$ range over the specified interval of positive ratios. In the same trial basis use for each cycle the polynomial

```math
P(t)=\prod_{uv\ {\rm on\ cycle}} (b^0_{uv}+t b^1_{uv}).
```

For an interval of nonzero length require every imaginary coefficient to vanish. Require the real polynomial to be nonnegative on the interval. Test finite endpoints by continuity, an infinite right endpoint by the leading nonzero coefficient, and all real critical points in the interior. Treat constant polynomials directly. These are semialgebraic conditions by real quantifier elimination, or root isolation for an algebraic trial basis. An equivalent test after identically zero cycles are removed is positivity at one nonroot interior point and even multiplicity of every real interior root. At any exceptional ratio where an edge drops out, all remaining cycles still pass. Hence the spanning-tree argument at each ratio proves sufficiency without demanding a common gauge. A singleton or finite set of ratios just uses the pointwise tests with common $`U`$. Continuous positive schedules on a connected parameter interval always have interval image.

## Context and sources

Bringewatt and Brady ask about the VGP extension. The problem card describes the counting prediction and small two-matrix submersions. I give the transverse construction in every remaining dimension, with four finite exact rank certificates. No earlier Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15644) · [arXiv 2202.08863](https://arxiv.org/abs/2202.08863) · [arXiv 2607.18596](https://arxiv.org/abs/2607.18596)
