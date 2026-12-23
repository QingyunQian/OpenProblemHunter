# An entropy bound for impenetrable membranes gives size exponent at least 2/3

Milestones 1 and 2 for the specified three-dimensional impenetrable plaquette measure with the full Gaussian spring energy.

There are $`c,b>0`$ such that $`\Pr(R_G^2<c L^{4/3})\le e^{-b L^2}`$ for all large $`L`$. In fact with this probability of exception the product of the three principal radii enlarged by one is at least $`cL^2`$.

## Tree comparison

Write $`N=L^2`$. All constants below are absolute, with no attempt at optimizing them. Use one triangle at each anchor $`a=(4i+1,4j+1)`$ in a complete disjoint four-by-four vertex block, taking the other vertices $`a+(1,0),a+(1,1)`$. Both are adjacent to the anchor. They can all be leaves of one spanning tree rooted at the pinned origin. Indeed after their deletion all columns except those numbered 2 modulo 4 are complete and joined along row zero. Any remaining vertex in the exceptional columns connects horizontally to a complete one. Take a tree of the remainder and attach the leaves. There are $`m=\lfloor L/4\rfloor^2\ge c_0N`$ selected faces for large $`L`$, say $`c_0=1/64`$.

Under the normalized Gaussian energy of this tree, edge differences away from the root are independent standard three-dimensional Gaussians by a triangular change of variables. Write $`P_T`$ for this law. For any event $`A`$ the desired measure satisfies

```math
\mu_L(A)\le e^{C N}P_T(A\cap\mathcal C_L).
```

Indeed dropping all extra springs bounds the numerator by $`(2\pi)^{3(N-1)/2}`$ times that probability. For a denominator lower bound, allow each unpinned vertex a fixed small ball about its flat equilateral position. In the flat plane, the piecewise affine interpolation of the projected perturbation has Lipschitz constant less than $`1/2`$ for sufficiently small radius, by the uniform shape of the faces and convexity of the reference parallelogram. The projection of the perturbed mesh is therefore injective. All edges have bounded length, giving a lower bound $`e^{-C' N}`$ by product volume.

## A factorial bound, conditional on the backbone

Fix all nonleaf positions. The selected triangles now have independent Gaussian edge pairs from their anchors. Project onto the first two coordinates. For a pair of projected columns $`U=(u,v)`$ call it good if $`\|U\|\le K`$ and $`|\det U|\ge 1/K`$. The failure probability tends to zero as $`K`$ grows, since the Gaussian matrix is nonsingular almost surely. Choose $`K`$ so large that the tree probability of at least $`m/2`$ failures is at most $`e^{-(C+3)N}`$ by the bound $`2^m p_{\rm fail}^{m/2}`$. Condition also on the projected columns. The two vertical increments per selected face are still independent standard normals.

Use a fixed cubic grid of sufficiently small side $`\delta>0`$. For each cube there are finitely many types, at most $`J(K)`$, so that the good faces anchored in that cube can be grouped as follows. In one type all projections contain two fixed planar points $`p,q`$ in their interiors. For every member with projected anchor $`w`$, the matrix

```math
D=\begin{pmatrix}(U^{-1}(p-w))^t\\(U^{-1}(q-w))^t\end{pmatrix}
```

has determinant bounded away from zero uniformly. To see this, first place the anchor at zero. For a given $`U`$ take the images of $`(1/4,1/4)`$ and $`(1/2,1/4)`$, with determinant of the coefficient matrix of absolute value $`1/16`$. Interior membership and determinant above $`1/32`$ persist on an open neighborhood of $`U`$ and of the anchor. Use a finite subcover of the compact good set, the minimum anchor tolerance and translate the points by the projected cube center. Assign the first matching type. This rule does not inspect any leaf heights.

Relative to the cube center height, the two heights over $`p,q`$ equal a bounded common translation of $`D`$ times the Gaussian pair. Since the rows are barycentric and the determinant is bounded below, the joint density is at most $`C_1 f(x) f(y)`$ for a fixed normalized one-dimensional Gaussian density $`f`$ of sufficiently large variance. Indeed the covariance eigenvalues are bounded above and away from zero, and the shift is at most $`\delta`$ in each coordinate.

For $`k`$ faces of one type and cube, nonintersection requires identical strict orders of the $`k`$ heights at both points. Otherwise two affine graphs coincide somewhere on the common projected segment. The original triangles have disjoint vertex sets. Under the dominating product density the two permutations are independent uniform, so this necessary event costs at most $`C_1^k/k!`$. Different groups use disjoint Gaussian increments. These are bounds under the tree law before imposing any other self-avoidance constraints.

## Crowding and the shape tensor

Consider any set of at least $`\kappa N`$ good anchors, $`\kappa=c_0/4`$, occupying at most $`\varepsilon N`$ grid cubes. Existence and selection of such a set depend only on the conditioning data above. If one exists, choose the first in a deterministic order. For its $`h`$ faces in $`g\le J(K)\varepsilon N`$ nonempty groups, the conditional probability of admissibility is at most

```math
C_1^h/\prod k_i!\ \le\ (e C_1 g/h)^h
```

by convexity of $`x\log x`$. Choose $`\varepsilon`$ small enough that this is at most $`e^{-(C+3)N}`$. There is no summation over possible grids or centers. Combined with the failure bound and tree comparison, the probability of either bad event under $`\mu_L`$ is at most $`2e^{-3N}`$.

The shape eigenvalues $`\lambda_i`$ are the empirical variances about the centroid in the principal directions. A box centered there with half lengths $`A\sqrt{\lambda_i}`$ contains all but at most $`3N/A^2`$ vertices by Chebyshev, with zero directions included automatically. Choose $`A`$ with $`3/A^2<c_0/4`$. Outside the bad events this box contains at least $`\kappa N`$ good anchors and so meets more than $`\varepsilon N`$ cubes. The union of those grid cubes lies in the same oriented box enlarged by $`\sqrt3\delta`$ in each direction. Comparing volumes proves

```math
\prod_{i=1}^3 (1+\sqrt{\lambda_i})\ \ge\ c_2 N .
```

Although this box uses the leaf heights, the exceptional event already covered **every** crowded subset of the good anchors. Finally $`\sqrt{\lambda_i}\le R_G`$, proving the stated tail and hence $`\langle R_G^2\rangle\ge c_3 L^{4/3}`$ and $`\underline\nu\ge2/3`$.

## Context and sources

The proposal and the membrane literature distinguish the flatness prediction from the elementary Gaussian upper bound. This lower bound uses the cost of matching two height orders in a stack of triangles. No excluded thickness is imposed. No earlier Commons solution was located.

[Proposal #5321](https://github.com/OpenRSI-Foundation/physics-commons/issues/5321) · [arXiv cond-mat/0006383](https://arxiv.org/abs/cond-mat/0006383) · [arXiv cond-mat/0002038](https://arxiv.org/abs/cond-mat/0002038)
