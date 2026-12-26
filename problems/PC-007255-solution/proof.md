# Ergodic geodesic flows with singular uniform-projection measures in every dimension at least three

## Counterexamples in every dimension $`n=m+2`$, $`m\ge1`$

We use the classical regular-set ergodicity theorem in the following form. On a smooth connected closed nonpositively curved manifold, if Liouville-almost every geodesic admits no nonzero parallel **normal** Jacobi field, the geodesic flow is Liouville ergodic. Equivalently the singular vectors have measure zero and the regular set has full measure. See [Constantine et al., proof of Theorem 5.1(3)](https://people.math.osu.edu/lafont.1/MMJ-2019.pdf) and the explicit formulation in [Verjovsky, Eq. (2)](https://arxiv.org/pdf/2611.02106). We prove the full-measure hypothesis below. No general assertion of ergodicity for all rank-one manifolds is needed.

### Building blocks and seams

Fix $`p\ge\max(3,m)`$. We need a compact connected surface $`S`$ with $`p`$ geodesic boundary circles of the same length $`L`$, strictly negative Gaussian curvature in the interior and metric agreeing with a flat product to infinite order at each boundary.

For an explicit choice double a regular ideal hyperbolic $`p`$-gon along its sides. This is a smooth hyperbolic surface with $`p`$ cusp ends. In the upper half-plane, sending a vertex to infinity exhibits the two adjacent sides as parallel vertical lines, so doubling a sufficiently high strip gives the cylindrical cusp. By symmetry, choose disjoint congruent ends with metric
```math
 dt^2+e^{-2t}d\theta^2,\qquad t\ge0,\quad\theta\in\mathbb R/L_0\mathbb Z .
```
Let $`\chi`$ be smooth, one for $`t\le0`$, zero for $`t\ge1`$ and positive nonincreasing in between. Replace $`e^{-t}`$ in the length factor by
```math
 f(t)=1-\int_0^t e^{-s}\chi(s)\,ds
```
and truncate at $`t=1`$. This matches at zero to all orders, $`f\ge e^{-t}>0`$ on the retained interval, and
$`f''=e^{-t}(\chi-\chi')>0`$
off the boundary. Thus $`-f''/f<0`$ there. At 1 all positive-order derivatives vanish and the boundary length is $`L=L_0 f(1)`$.

Write $`C=\mathbb R/L\mathbb Z`$ with the arclength metric. Take two copies of $`S\times C^m`$. Glue matching boundary tori. Choose $`m`$ distinct seams labeled by $`i=1,\dots,m`$. At seam $`i`$ **exchange** the boundary arclength coordinate with circle coordinate $`i`$, leaving all other coordinates fixed. At the remaining seams use the identity. This is a product-block gluing of the kind illustrated in [Gromov, Section 5.1](https://www.ihes.fr/~gromov/wp-content/uploads/2018/08/321.pdf).

All boundary metrics are flat products of equal circles. In signed normal distance, the two metric jets agree to every order after each gluing, since all positive-order normal derivatives vanish. Hence the glued space $`M_m`$ is smooth, connected, closed, complete and nonpositively curved by the product curvature formula and continuity. The seams are totally geodesic. A geodesic hitting a seam tangentially lies entirely in it by uniqueness. Geodesics starting in a block interior thus have only transverse hits, isolated with no accumulation in finite time (an accumulation would give a tangency).

### Every labeled seam is crossed almost surely

Prove Liouville ergodicity by induction on the number of added circles, with fixed $`S`$ and **any** assignment of distinct seams to them. In dimension two, $`M_0`$ is the ordinary double. At an interior point the negative curvature rules out a nonzero parallel normal Jacobi field. The seams comprise a position-null set, proving the base case by the criterion.

Suppose the assertion holds with $`m-1`$ circles. Fix one label $`i`$ and temporarily replace only its exchange by the identity. This comparison manifold is isometric to
```math
 M_{m-1}\times C ,
```
since the $`i`$-th circle is now untouched at every gluing. The selected hypersurface in the comparison manifold is an ordinary seam downstairs times the free circle.

Almost every unit vector in this product projects to a nonzero vector downstairs. Its direction after normalization and its projected position jointly have the downstairs Liouville law, by rotational symmetry of the fiber measure and product volume. The projected geodesic has constant positive speed. By the induction hypothesis almost every downstairs orbit visits a small open set of vectors that cross the selected seam transversely within a bounded future time. Such a set exists by taking a short normal crossing and using continuous dependence. It has positive Liouville measure, so ergodicity gives visits in forward time. Time rescaling by the projected speed causes no obstruction.

The original and comparison manifolds are identical off the selected seam, including their Liouville laws there under the common identification. Before its first hit of that seam the original orbit is exactly the comparison orbit, even if it crosses other seams. Thus almost every original orbit crosses seam $`i`$. Intersect over the finitely many labels.

### Why these crossings imply rank one

Consider one such orbit with velocity $`V`$, and any parallel Jacobi field $`J`$. Inside each block segment the surface part $`V_S`$ is nonzero, since the segment abuts a transverse crossing and the surface speed is constant. The Jacobi equation gives $`R(J,V)V=0`$. By strict negativity on the surface this forces $`J_S`$ proportional to $`V_S`$. Parallelism and the product connection yield
```math
 J=cV+\sum_{j=1}^m w_j E_j ,
```
where $`c,w_j`$ are constant on the segment and $`E_j`$ are the unit circle vectors.

At a seam the normal component of $`V`$ is nonzero. Comparing normal components of $`J`$ gives the same $`c`$ on both sides. At seam $`i`$ the residual $`J-cV`$ must be purely in the circle directions on **both** sides. The incoming $`E_i`$ becomes the outgoing surface boundary tangent and conversely. Thus the incoming and outgoing coefficients $`w_i`$ both vanish, and all other coefficients are unchanged. At an identity seam all are unchanged.

After all labeled seams have been encountered, every coefficient has therefore been zero throughout. In particular there is no nonzero parallel normal Jacobi field. This proves the required full-measure condition, closing the induction.

### A second invariant probability

On each open block take unit direction $`E_1`$ at every point. Push normalized Riemannian volume forward by this measurable unit section, assigning directions arbitrarily on the null seams. Its position marginal is volume by construction. The chosen unit geodesics remain in their open block forever. The flow on this section is simply translation at unit speed in circle 1 and preserves the product volume, giving invariance for every real time. The section has Liouville measure zero since a single direction has zero spherical measure in every fiber. The two probabilities are mutually singular. One can also average with the reversed section to impose velocity-reversal symmetry.

The position marginal therefore fails to determine the invariant probability even for compact examples in each dimension in the question. The construction uses flat mixed planes throughout the block interiors, so it does not address the separate negative-curvature rigidity conjecture or conflict with [Han's strictly negative curvature entropy estimate](https://arxiv.org/pdf/2611.18817).

[The check script](check.py) verifies a smooth cutoff derivative and the exact seam exchange identities up to dimension seven. The argument above works in arbitrary dimension.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
