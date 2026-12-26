# The four-outcome census, with a uniform bound on active inputs

**Theorem.** The facets of $(3,3,4,2)$ fall into 159 classes, with 23,973,264 facets in total. The same problem with $m$ Alice inputs and four outcomes has 766 classes at $m=4$, then 1,262 for every $m\ge 5$.

## A four-dimensional quotient for one party with three binary inputs

Use $m$ inputs with $a$ outputs for Alice and three binary inputs for Bob. Write $b\in\{-1,1\}^3$ and $u\in\{0,\ldots,a-1\}^m$ for complete assignments. The affine Bell functionals, including constants, evaluated on deterministic vertices, have basis

$$
(1,b),\qquad [u_x=j](1,b) \quad (x=1,\ldots,m,\ 1\le j<a).
$$

Indeed marginal probabilities and joint probabilities span these coordinates and conversely, and subtracting the all-zero assignment from a single-change assignment proves independence. Thus the height of the homogenized space is $D=4(1+m(a-1))$. Facets correspond exactly to extreme rays of the cone of nonnegative functions in this space. For a nonzero function on the cone the equations where it vanishes have rank $D-1$ exactly on such rays. A second independent direction in their nullspace would allow a sufficiently small two-sided perturbation on the finite set.

Let $Q$ have columns $q_b=b_1b_2b_3(b_1,b_2,b_3,1)^t$. Its four rows are the degree two and three Walsh monomials. Its kernel consists precisely of the affine functions of $b$.

### A unique nonnegative representation

For a valid slack $F$ write

$$
 F(u,b)=s(b)+\sum_x l_{x,u_x}(b),\qquad s,l\ge0,\quad\min_j l_{x,j}(b)=0.
$$

Indeed take $s=\min_u F$ and $l_{x,j}=\min_{u:u_x=j}F-s$. The decomposition holds since at fixed $b$ the function is additive across Alice inputs. This also proves uniqueness. In these variables the linear equations for membership in the Bell space are exactly

$$
 Ql_{x,j}=z_x\ \text{independent of }j,\qquad Qs+\sum_x z_x=0.
$$

To see sufficiency, the baseline and every single-outcome difference are then affine on the cube. No assumption has been made that $s=0$.

Hold all zero coordinates of this representation fixed. The map back to $F$ is injective on this support subspace, even for signed perturbations. At each $b$ select a zero index in each group to read off $s$ and then change one choice to read each $l$. Thus at a facet the space of supported perturbations obeying the linear equations has dimension one. We use this only as a necessary condition.

If some slice (including $s$) uses dependent columns of $Q$, perturb just that slice in a supported kernel direction. The dimension test forces all other slices to vanish and that one to be affine. A nonnegative affine function on the sign cube is a nonnegative combination of $1\pm b_i$, by subtracting its minimum and expanding each signed coefficient. For $s$ alone these functions split over Alice outcomes. For one Alice slice this leaves only the joint positivity class, included explicitly and rank tested.

### Enumerating the remaining rays

Every nonzero slice now uses independent columns, so each active input has $z_x\ne0$ and all its slices are nonzero. Set

$$
 L_x=\bigcap_{j=0}^{a-1}\mathrm{span}\{q_b:l_{x,j}(b)>0\},\qquad
 L_s=\mathrm{span}\{q_b:s(b)>0\}.
$$

Drop zero spaces. Supported perturbations of a group are parametrized bijectively by $L_x$ since the positive coordinates in each slice are determined by its image. The same holds for $L_s$. Consequently the addition map from the external direct sum of these spaces to $\mathbb Q^4$ must have nullity one. In particular

$$
 \sum_x\dim L_x+\dim L_s\le5 .
$$

This yields a small finite search independent of any previously discovered inequalities.

1. Enumerate nonempty independent subsets of the eight columns. Intersect their spans up to $a$ times for Alice. For the optional residual use only a single span. Enumerate multisets of at most $m$ nonzero input spaces within the dimension budget. There must be at least two summands including the residual.
2. Compute the nullspace of addition in the displayed bases. Keep dimension one with no zero component and use both orientations. A common scale is immaterial. For each component $z$ enumerate all nonnegative preimages with independent support by solving on every four-column basis. Any smaller support extends to one of these bases with the extra entries zero. Remove duplicates.
3. Choose the distinct preimages in each input, then all multiplicities adding up to $a$. Require empty common support, exactly the stipulated intersection of spans and the stipulated residual span. Partial intersections must still contain the requested space. For a one-dimensional Alice space there are only two directions up to positive scale. Pretesting both via this same group procedure excludes 93 of the 104 lines from Alice positions only. Restore inactive inputs by zeros. This enumerates every necessary pattern, regardless of coincidences of outcomes.
4. Use integer row reduction with primitive rows and exact fractions for the basis equations. At every retained orbit representative evaluate all deterministic assignments, check nonnegativity, normalization and vanishing Walsh coefficients, and compute the tight rank in the original basis above. The last step discards possible projected nonfacets.

### The two symmetry reductions

Bob acts on the cube by 48 signed permutations $g$. The action on columns is $\operatorname{diag}(g,1)$ times a common sign, irrelevant to the subspaces. In `patterns` first minimize the residual space index. At each subsequent step in a nondecreasing list retain only indices minimal under the pointwise stabilizer of the prefix. To verify coverage, take the lexicographically least sorted list in an orbit, with residual marked first. If a stabilizer lowered the next index, resorting the suffix (or the whole input list) would give a smaller representative. This pruning can keep redundant patterns, which is harmless.

For the final equivalence test clear all denominators and divide by the common positive gcd of the unique representation. For each Bob transformation sort outcome vectors within inputs, then sort inputs and take the least transformed pair of residual and sorted groups. By uniqueness this is a complete invariant. For the orbit size count distinct transformed sorted pairs and multiply by the multinomial for permuting input groups and all multinomials for permuting outcomes within each group. The Alice orbits so counted are disjoint and have equal sizes. No exchange of parties is imposed.

The certificate `representatives.jsonl` gives one record per class. Its fields are orbit size, number of tight vertices, residual, and the input-by-outcome list of vectors in lexicographic order of Bob assignments $(-1,-1,-1)$ through $(1,1,1)$. The slack formula above reconstructs every inequality. No probability tolerances, adjacency stopping rules or reference lists enter this computation.

### Independent check and extension in the input count

The separate `audit.py` reads just the final representatives, evaluates an affine interpolation from four Boolean cube points with Alice's last output as reference, and checks this interpolation on every vertex. It recomputes orbit sizes via explicit permutations of the small multisets and a different ordering of objects. Rank $D-1$ over the prime field of order 65537 proves rank at least that large over the rationals. The nonzero normal gives the opposite bound. This check certifies the lower count. Exhaustion uses the preceding enumeration.

There is also a stabilization result. If an input is inactive, deleting it from a facet preserves extremality, since a decomposition downstairs lifts. In the reverse direction let $T$ be the set of Bob assignments with any tight vertices. For a facet the rows $(1,b)$ for $b\in T$ span dimension four. Otherwise a nonzero affine function of Bob vanishes on all tight vertices, hence is proportional to the facet, impossible for a Bob-only inequality (it splits over the outcomes of one input). Adding an inactive input therefore increases tight rank by exactly $4(a-1)$, by varying that input alone. Thus lifting preserves facets, and deletion of all inactive inputs commutes with equivalence. All classes with exactly $h$ active inputs are available for every $m\ge h$ and occur with labeled counts proportional to $\binom mh$. The dimension budget proves that no new classes appear beyond five inputs.

### Results for four outcomes

The primary run uses $m=3$, with 581 candidates before adding positivity. The rank-39 survivors are precisely the first three rows below. A second run uses $m=5$, yielding 1,975 candidates before positivity, rank 63 and 75,262,840,680 labeled facets in total.

| Active inputs | Zero residual | Nonzero residual |
|---:|---:|---:|
|1|1|0|
|2|9|0|
|3|149|0|
|4|586|21|
|5|496|0|

Deleting the last row and using the lifting argument gives the four-input count as well. The separate extension script uses a shorter generating set of tight rows. At each $b$ with zero residual, choose one assignment of zero entries as reference and change one input at a time to each other zero entry. Every tight row at this $b$ is the reference row plus the sum of its single-input differences, by additivity of the coordinates. There are exactly the product of the numbers of choices many tight assignments. The full enumeration and this shorter calculation give the same counts. See [the three-input run](trace/check.txt), [five-input calculation](trace/extension.txt), [primary catalogue check](trace/audit.txt) and [extended check](trace/audit5.txt).

This calculation starts from the deterministic vertices alone. The known count from slicing therefore exhausts the classes.
