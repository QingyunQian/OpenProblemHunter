# A finite-sample obstruction criterion for moderate stability

## 1. Criterion

Fix a representative $V$ on a compact three-dimensional control cube with the distinguished point in its interior, translating that point to $0$. Work inside the specified neighborhood in which the bifurcation is to persist. Use the joint $C^3$ norm on the control cube times $S^2$. The construction works on arbitrarily small representative cubes and one can require a continued center in any specified smaller open neighborhood.

Here is a criterion in terms of short trajectory samples and compact finite tests. It is infinitary. In particular it can be used without having a finite list of topological moduli. No search over phase homeomorphisms, over time changes on trajectories or over continuously selected families of portrait matches occurs in the tests.

For a trial family $U$ form the tests in Sections 2–4. We say a **failure** occurs when every control box assignment and every marked cover in Section 2 has at least one control address for which the root of the tree in Section 3 is deleted. Define the threshold
$$
 d(V)=\inf\left\{
  \sum_{j\ge1}\|p_j\|_{C^3}\ :\
  \sum_{j\ge1}\|p_j\|_{C^3}<\infty,\quad
  U=V+\sum_{j\ge1}p_j\ \text{has a failure}
 \right\}. \tag{1}
$$
Here each $p_j$ is a vector of rational polynomials in controls and ambient Cartesian coordinates restricted to the sphere and projected onto its tangent space by $I-xx^\mathsf T$. The infimum of the empty set is $+\infty$.

**Theorem.** The answer is stable exactly for $d(V)>0$. When the convention requires persistence in every arbitrarily prescribed neighborhood of the center, apply the positive test for each member of a shrinking countable neighborhood basis. For the fixed-neighborhood convention $d(V)$ equals the distance in the stated norm to the perturbations for which persistence fails.

The condition accommodates nonhyperbolic configurations. In each family let the marked points be the ones specified by moderate equivalence, in particular including the required boundary points of accumulation sets of cycles and separatrices. Use the marks in the control-phase product, restricting to the central fiber when that is the convention. Evaluate these sets separately from the given families. The construction does not assume that continuity is required elsewhere.

## 2. Controls and marked covers

Choose a small closed cube $K$ about $0$ in the source, of positive rational side length. Subdivide dyadically, using closed cubes. To every dyadic cube $Q$ assign a nonempty closed rectangular target box $T_Q$ with rational endpoints in the interior of the allowed target domain. Require the following conditions.

* A child box is contained in the parent box. Maximum target diameter at depth $n$ tends to zero. Intersecting source cubes at the same depth have intersecting target boxes.
* For every integer $j\ge1$ there is a depth with source cube diameter less than $1/j$ at which any two cubes at distance at least $1/j$ have disjoint target boxes.

Each infinite nested source address gives a source point $a$ and by intersection a target point $b$. Every source point occurs, and two addresses of the same point give identical target points by the intersection rule. Write $b=b(a)$. These rules use no prescribed central target. Require the box limit for $a=0$ to belong to the chosen neighborhood of persistence.

The box limit is a continuous injection. For continuity, at a sufficiently fine fixed level the finitely many cubes not containing a given point stay a positive distance from it. All other boxes at this level contain its target point and have small diameter. For separation of two distinct points choose $j$ so that $3/j$ is smaller than their distance. At the depth in the second rule the corresponding source cubes are separated by $1/j$ or more. Invariance of domain makes the image of the interior open. Conversely every continuous injection on $K$ into the interior of the target domain admits such boxes. Enclose the compact image of each cube in a rational rectangle with small slack inside the preceding one, keeping the image strictly inside. Uniform continuity guarantees shrinking diameters. Compactness gives positive separation for the images of pairs at any fixed positive source distance. Thus these boxes impose exactly the needed local control change.

For each $j\ge1$ give two countable lists of product boxes with rational control boxes and spherical open balls from a countable basis. Each box is assigned a target phase center on the opposite sphere from a fixed countable dense set. Use chord distance throughout.

* The first list covers the source marks over $\operatorname{int}K$. For a box $A\times B$ with assigned center $q$, at a pair $(a,b)$ with $a\in A$ require that every source sample in $B$ have target within $2^{-j}$ of $q$.
* The second covers the target marks over $b(\operatorname{int}K)$. For a target box $A'\times B'$ with center $p$, at a pair with $b\in A'$ require that every sample whose target is in $B'$ have source within $2^{-j}$ of $p$.

Use closed inequalities for “within”. These lists concern just the specified continuity sets. If tests are required only at the central parameter, compute the target marks with the chosen $b(0)$ as its center. In the converse construction from a genuine equivalence take $K$ strictly inside its domain. Then all the box restrictions can be imposed even at the boundary of $K$, by choosing the marked boxes inside that larger domain.

## 3. Finite tests at one address

Fix $a,b$. Write $X=V_a$ and $Y=U_b$. Rescale each vector field by a positive constant so its ambient chordal Lipschitz constant on the sphere is at most $1/4$. This is only a normalization for short positive times. Write $\phi,\psi$ for their flows. For $s\in(0,1]$ a regular point $x$ cannot return at time $s$. Indeed Gronwall applied to velocities gives
$$
 \|\phi_s(x)-x-sX(x)\|
 \le \|X(x)\|\int_0^s (e^{t/4}-1)\,dt<s\|X(x)\|.
$$
The same holds in the target.

Use a fixed countable dense set of source positions and add all their rational-time translates. Enumerate the resulting set as $x_i$. At level $k$ of a tree choose four positive integers defining four thresholds $\delta_k,\eta_k,\zeta_k,\tau_k$ of the form $2^{-m}$. A node of length $N$ retains the preceding choices and must pass the following compact finite test. Use the first $N$ samples, the first $N$ listed marked constraints in a fixed enumeration and the following constraints for $k\le N$. Variables are only $N$ positions $y_i$ on the target sphere.

1. If $\|x_i-x_l\|<\delta_k$, require $\|y_i-y_l\|\le2^{-k}$.
2. If $\|x_i-x_l\|>2^{-k}$, require $\|y_i-y_l\|\ge\eta_k$.
3. If $\|X(x_i)\|<\zeta_k$, require $\|Y(y_i)\|\le2^{-k}$.
4. Enumerate all source pairs $x_l=\phi_t(x_i)$ with positive rational $t\le1$, including their times. Use the first $N$ such records with both endpoints among the first $N$ samples (equivalently truncate both lists at $N$). If $\|X(x_i)\|>2^{-k}$ and $t<\tau_k$, require
$$
 \min_{0\le s\le1}\|y_l-\psi_s(y_i)\|=0. \tag{2}
$$
5. Use the two types of marked box constraints of Section 2.

Pass when the constraints are feasible. Each constraint is closed in the compact variables. In particular the inverse box rule excludes the open condition that the target enters the specified open ball when the given source sample is too far away. Condition (2) only needs a compact one-dimensional minimum. Equivalently test zero minimum of the maximum of the continuous deficits on the finite product. For a forbidden open ball use the positive part of radius minus distance. Compact minima can also be defined as infima over dense meshes. The trajectories tested in (2) have duration at most one.

Delete nodes without children repeatedly, intersecting at limits until no further deletion occurs. This stabilizes at a countable ordinal since the tree is countable. Its root survives exactly when there is an infinite branch. A branch survives by induction, and from a surviving node one can always choose a surviving child.

### Why the tree is exact

If the root survives, fix such a branch. All constraints for that branch are simultaneously satisfiable on the countable samples by compactness of the countable product of spheres. Every finite subcollection is included at a sufficiently deep node. The first two tests extend the assignment to a continuous injection $f_a:S^2\to S^2$ by uniform continuity and separation. Invariance of domain and compactness give surjectivity. Test 3 carries zeros to zeros. The marked conditions extend to all points by density, openness of the antecedents and the closed consequent bounds.

For any regular source point choose $k$ so its speed is strictly above $2^{-k}$. Every positive segment starting there of duration less than $\tau_k$ satisfies (2) for the recovered endpoints, by continuity, density of the positions, rational approximation in time and compactness of $[0,1]$. Injectivity and the short-time estimate exclude $s=0$ and a stationary target. Moreover $s$ must tend to zero as the source duration tends to zero, since otherwise a subsequential limit would give a target return in $(0,1]$. This also holds locally uniformly near the regular point by the same compactness argument. In local flow boxes the map therefore sends each sufficiently short plaque into a plaque in positive order. An injective continuous map on such an interval maps its interior onto a relative neighborhood in the target orbit. The source regular orbits consequently map to disjoint relatively open parts of target regular orbits, exhausting them by surjectivity. Connectedness in the intrinsic orbit topology gives one whole oriented orbit per source orbit.

Conversely suppose an oriented portrait homeomorphism at this pair satisfies the marked constraints. Uniform continuity of it and its inverse, and compactness at the zero set, give the first three thresholds. For test 4 use compactness of the source set of speed at least $2^{-k}$. Its image lies in the regular set. In small flow boxes an oriented portrait homeomorphism carries sufficiently short plaques to positive arcs of target duration less than one. To see that a connected short image arc lies in a single plaque, its transverse coordinate belongs to the countable set of visits of its one orbit to the box, and hence is constant. Shrink each box and use a finite cover of the compact set to get a uniform $\tau_k$. The thresholds yield an infinite branch. This proves the one-address assertion.

## 4. From sample feasibility to stability

A successful box and cover assignment has a surviving root at **every** address. Choose one recovered homeomorphism per source control. There is no independent selection regularity assumption. In a forward marked box at resolution $j$ all images of points in that box, including the marked point, are within $2^{-j}$ of the same center. This bounds the phase oscillation by $2^{1-j}$ on an ordinary product neighborhood of the mark. Letting $j$ grow gives the required joint continuity. The inverse lists give exactly the inverse continuity by surjectivity of each $f_a$. Together with the control embedding on the open interior this is moderate equivalence.

Conversely an actual moderate equivalence supplies the control boxes. At each marked point take a small product neighborhood on which its phase images lie strictly within $2^{-j}$ of one dense-set center. Countable basis boxes suffice. Do the same for the inverse. The portrait maps then give surviving trees everywhere. Thus the failure predicate in (1) is precisely failure of persistence for the individual perturbation. Its test used only control boxes, marked covers and finite feasibility with integer thresholds. In particular little oscillation is imposed near the required accumulation boundaries even if these boundaries have more points than the central separatrices.

Finally rational polynomial tangent projections are dense in joint $C^3$ on the compact cube times sphere. Extend off the sphere in a tube with a smooth cutoff, extend slightly beyond the cube faces by ordinary finite-order extension, approximate simultaneously through three derivatives on a box by polynomials (for example tensor Bernstein approximation and its differentiated finite-difference formulas), approximate coefficients by rationals, and project tangentially. Consequently every joint $C^3$ perturbation $D$ can be written as such a convergent series with sum of norms at most $\|D\|_{C^3}+\varepsilon$ for arbitrary $\varepsilon>0$. Approximate $D$ successively within $\varepsilon 2^{-j-2}$ and take the first approximant and the successive differences. Conversely every series in (1) is a $C^3$ perturbation of norm at most the listed cost. This proves the distance formula, hence the stability criterion.

## Scope

The test concerns moderate stability for the literal prescribed marking sets. It allows arbitrarily small short-time thresholds at different parameters. Requiring one common modulus for all the sphere maps could instead impose extra regularity. The criterion uses infinite data and control addresses and does not claim an effective finite algorithm or a finite set of numerical obstructions. The sample checks included here illustrate the distinction between injective control displacement and folding, and the significance of the positive time direction.
