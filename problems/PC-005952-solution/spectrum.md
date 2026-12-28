# Prime sets and undecidability for cotangent bundles

This is a second realization result for [PC-5952](https://openrsi.foundation/openrsi-physics/commons/p/PC-005952/). It is independent of the subcritical transfer argument of [Theorem 2](proof.md). It also puts a limit on the possible effectivity of any general criterion.

For a closed connected spin manifold $`Q`$ let $`\mathcal P(Q)`$ be the set of primes $`p`$ for which the system in the question exists on $`W=D^*Q`$, using $`p`$ as the permitted prime. Use the usual Weinstein model of the unit disk bundle. The answer is independent of the metric.

**Theorem 3.** The sets $`\mathcal P(Q)`$ are precisely the sets of primes of the form

```math
p\in S\quad\Longleftrightarrow\quad
\exists j\in\mathbb N\ \forall s\in\mathbb N\ R(p,j,s), \tag{1}
```

where $`R`$ is a total computable predicate. Even if we restrict $`Q`$ to integral homology spheres of any one fixed dimension $`d\ge 6`$, all these sets occur. The examples can be taken to be smooth hypersurfaces in Euclidean space.

More precisely, from a finite triangulation of the base, the tests “$`p`$ works” and “some prime works” are both $`\Sigma^0_2`$-complete on this class. The assertion concerns the promise that the input triangulates a closed smooth spin manifold, or even an integral homology sphere as above. An upper bound means a formula of type (1) with the input as another argument, correct on the promised inputs. Hardness means that any predicate of that type reduces by a computable map to promised inputs. One can fix the tested prime in the first test. Neither test has a decision algorithm.

## 1. Reduction to the sphere group

For $`G=\pi_1Q`$ put $`A(Q)=\pi_2(Q)_G`$. We use

```math
p\in\mathcal P(Q)\quad\Longleftrightarrow\quad A(Q)/pA(Q)\ne0. \tag{2}
```

Here is the argument, to specify exactly what is used from [Albers–Frauenfelder–Oancea, Sections 1 and 2.1](https://arxiv.org/pdf/1509.02455). Retract the bundle to the zero section. In their equation (3), characters trivial on constants are exactly the invariant characters on $`\pi_2(Q)`$, or equivalently the linear forms on $`A(Q)/pA(Q)`$ after identifying the $`p`$-th roots with the additive group of the prime field. Any nonzero such form gives a local system nontrivial on the connected space of contractible based loops. Its homology with these coefficients vanishes by the H-space argument of that paper. In fact the transported point class is a unit and its degree-zero coinvariants are zero over $`\mathbb C`$. The evaluation fibration then gives zero twisted homology on contractible free loops. The isomorphism in the proof of their Theorem 2 has trivial sign correction here, by orientability and $`w_2(Q)=0`$. It gives the required vanishing of contractible symplectic homology. In contrast the trivial system has nonzero loop homology already in degree zero. This proves (2), including the direction needed when the only character allowed by the topology is trivial.

### Upper bound

From a finite triangulation, $`A(Q)`$ has a uniformly computably enumerable abelian presentation. One description uses symbols for based piecewise linear maps of a two-sphere to $`Q`$ with rational subdivisions and rational barycentric data. Impose the addition relations from pinching the sphere and using two such maps, and identify symbols joined by **free** homotopies. For the latter enumerate rational piecewise linear maps on triangulations of the cylinder with the prescribed boundary maps. The checks on finite linear pieces, including agreement after refinement, use rational linear operations. One may fix a piecewise linear pinch map with rational data by collapsing an equatorial band and mapping each remaining disk to a sphere with its boundary collapsed. For example, map a smaller disk homeomorphically onto the complement of an open star of the basepoint, and map the outer collar to that star as a cone with the outer boundary sent to its vertex. Choose the two signs to give the based sum.

Simplicial approximation, relative to the ends for homotopies, supplies representatives and witnesses for every required class and relation. Before passing from based to free homotopies, the addition and based homotopy relations present the abelian group $`\pi_2`$. Two based classes are freely homotopic exactly when they are in the same $`G`$-orbit, by following the basepoint around the homotopy. Thus the presentation gives precisely the coinvariants.

In an enumerated presentation, $`x\in pA(Q)`$ is semidecidable for each named generator $`x`$. Enumerate finite integral combinations of relators and $`p`$ times generators and test for the formal vector $`x`$. By (2), $`p`$ works exactly when **some** generator is **never** found by that search. This is (1). Allowing the prime itself as part of the existential witness gives the same upper bound for existence of a prime.

## 2. Encoding a predicate with torsion groups

Allow a parameter $`e`$ and fix any computable $`R(e,p,j,s)`$. We construct a family of abelian groups $`B_e`$ with uniformly enumerable presentations. For each pair $`(p,j)`$ use an independent summand with generators $`b_0,b_1,\ldots`$ and relations

```math
p b_0=0,\qquad b_k=m_k b_{k+1}\quad(k\ge0),
```

where $`m_k=1`$ if $`R(e,p,j,s)`$ holds for every $`s\le k`$ and $`m_k=p`$ otherwise. Take the direct sum over all the pairs.

If no refutation occurs the summand is cyclic of order $`p`$. If there is a first refutation, all multipliers from then on are $`p`$. The summand is the increasing union of cyclic groups under the inclusions sending a generator to $`p`$ times the next one, after a finite string of identities. It is the Prüfer $`p`$-group. In particular multiplication by $`p`$ is onto in this case. All other primes act invertibly in either case. Equivalently one can reduce the displayed presentation directly modulo the tested prime. Consequently

```math
B_e/pB_e\ne0\quad\Longleftrightarrow\quad\exists j\ \forall s\ R(e,p,j,s). \tag{3}
```

No decision about an infinite tail is used to write down the relations. The groups $`B_e`$ are torsion. A nontrivial character obtained here cannot come from reducing a real-valued homomorphism on the coinvariants.

## 3. Two homology shifts

We recall the double suspension construction described by [Nabutovsky and Weinberger, pp. 3–4](https://arxiv.org/pdf/math/0610759#page=3), following Baumslag, Dyer and Miller. We need finite presentations for groups $`G_e`$ with

```math
H_1(G_e;\mathbb Z)=H_2(G_e;\mathbb Z)=0,\qquad H_3(G_e;\mathbb Z)\cong B_e. \tag{4}
```

Only the basic embedding results are needed. For clarity about uniformity, the following version uses fixed embeddings for whole sequences.

A uniformly recursively presented family of groups $`K_e`$ on countably many named generators embeds, with computable words for all the generators, in a **single** finitely presented acyclic group $`U`$. To see this take the free product over $`e`$, with its enumerable presentation. Write its generators as $`x_i`$ for $`i\ge1`$, adding trivial ones if needed. In the free product with the free group on $`a,b`$, adjoin a stable letter $`t`$ with

```math
t^{-1}a^{-i}ba^it=x_i b^{-i}ab^i .
```

The two lists being identified are free bases for their subgroups. This is immediate for the first list by free reduction and for the second by killing the original factor and applying the same argument. The HNN normal form theorem gives an embedding. The relations express every $`x_i`$ as a computable word in $`a,b,t`$. Eliminating them gives a finitely generated recursively presented group. Use Higman's embedding theorem, then the embedding of a finitely presented group in a finitely presented acyclic one. These inputs are recalled on p. 3 of the cited paper, and the acyclic embedding is also Theorem 2 of [Palmer–Wu](https://arxiv.org/pdf/2612.35001) for type $`F_2`$. The final embeddings only require fixed images of three generators. For this existence of a computable reduction those finitely many words and a presentation of $`U`$ can be fixed once for the family.

For $`K\subset U`$ form $`S K=U*_K U`$. In presentations one takes two copies of the presentation of $`U`$ and identifies the two copies of each generator of $`K`$ written as a word in $`U`$. Mayer–Vietoris gives $`H_1(SK)=0`$ and $`H_{i+1}(SK)\cong H_i(K)`$ for $`i\ge1`$, with integral coefficients. The degree-one assertion uses injectivity of the diagonal with signs on $`H_0`$. The amalgam has finitely many generators and enumerable relators, and is finitely presented by this procedure whenever the list of generators of $`K`$ is finite.

First apply the family construction to the $`B_e`$ (including the commutation relations). This gives uniformly recursively presented $`S B_e`$ **with a fixed finite generating list**. Apply the family embedding again to this sequence, using another acyclic group if necessary. The second amalgam $`G_e=S(S B_e)`$ therefore has a finite presentation computable from $`e`$. The shifts give (4), since $`H_1(B_e)=B_e`$.

## 4. A homology sphere with the required coinvariants

We give details of the topological realization so that the finite input in the theorem is explicit. Suppress the index $`e`$. Start with the finite presentation two-complex $`P`$ of $`G`$. For any connected complex $`Y`$ with this fundamental group the low-degree sequence is

```math
H_3(Y)\longrightarrow H_3(G)\longrightarrow
\pi_2(Y)_G\longrightarrow H_2(Y)\longrightarrow H_2(G)\longrightarrow0 .
\tag{5}
```

Use integral homology. Indeed, in the homology spectral sequence for the universal cover the row of fiber degree one vanishes, and $`H_2`$ of the cover is its $`\pi_2`$ by Hurewicz. The only possible incoming differential at $`(0,2)`$ is from $`(3,0)`$, giving (5). The map to $`H_2(Y)`$ sends a sphere to its ordinary homology class.

By (4) every basis element of the finite free group $`H_2(P)`$ is represented by a sphere. The surjection from coinvariants suffices since a sum of spheres can be represented by a single based sphere. Find the basis by integral linear algebra and the maps by enumerating simplicial sphere maps on subdivisions until their image classes equal the prescribed basis elements. This search halts by surjectivity. Attach one three-cell along each. The resulting finite complex $`X`$ is acyclic. The new cellular boundaries are a basis of the kernel in degree two, so they also create no $`H_3`$, and $`H_1`$ already vanishes. Its fundamental group is still $`G`$. These operations have finite simplicial models, for instance by using mapping cylinders and cones for the attaching maps. One can start with a simplicial model of the presentation complex made the same way from edge paths for the relators.

Embed the resulting complex of dimension at most three linearly in $`\mathbb R^{d+1}`$ using rational points on the moment curve. Indeed any at most eight of the chosen vertices are affinely independent since $`d+1\ge7`$. Triangulate a larger rational box compatibly with $`X`$ in its interior. This can be done by the arrangement of rational hyperplanes defining the simplices, followed by subdivision of the resulting cells. After barycentric subdivision $`X`$ is a full subcomplex. Give its vertices value zero and the others value one, with linear interpolation $`\phi`$ on each simplex. The set $`N=\{\phi\le1/2\}`$ is interior to the box. It retracts by deformation onto $`X`$. The level $`Q=\{\phi=1/2\}`$ has a computable finite triangulation by subdividing its rational polyhedral pieces.

Here are details justifying smooth realization. For $`0<\phi(x)<1`$ there is a canonical expression

```math
x=(1-t)x_0+t x_1,\qquad t=\phi(x),
```

by normalizing the barycentric coordinates on the zero and one vertices separately. The endpoints $`x_0,x_1`$ are continuous there and constant along the indicated open segment. This gives the retraction and a product collar at the level. On a compact band about $`1/2`$ the vector $`V=x_1-x_0`$ has directional derivative of $`\phi`$ equal to one in every incident top-dimensional simplex, since it is parallel to the minimal face containing the point. For all sufficiently small convolution radii the smoothed function has derivative along $`V`$ greater than $`1/2`$ throughout a smaller compact band. Indeed if this failed, take points tending to a limit in the band. Only simplices containing that limit can meet shrinking convolution balls eventually, their gradients are fixed, and $`V`$ is continuous. Use a nonnegative smooth mollifier and the almost everywhere gradient formula. Uniform approximation now gives a unique crossing of the smoothed level on each collar segment, varying continuously. Interpolating linearly in the collar coordinate on either side of that crossing identifies the original sublevel and boundary with the smooth ones. Hence $`N`$ is a compact orientable manifold with boundary $`Q`$ up to homeomorphism, and the base is realized by a smooth hypersurface with stably trivial tangent bundle. The finite triangulation is used only for the underlying space. The spin cotangent test (2) only involves its homotopy type.

By duality for the acyclic $`N`$, $`Q`$ is an integral homology $`d`$-sphere. In particular it is connected and $`H_2(Q)=H_3(Q)=0`$. We have $`\pi_1Q=G`$. In fact $`N\setminus X`$ retracts by deformation to $`Q`$ along the segments above, and paths and filling disks in $`N`$ can be moved off $`X`$ by general position since $`2+3<d+1`$. One may first push into the interior by the collar and keep an already disjoint boundary disjoint. Apply (5) to $`Q`$ to obtain

```math
A(Q)\cong H_3(G)\cong B_e .
```


## 5. Consequences

Equations (2) and (3) prove the realization for each $`e`$. For hardness fix any set of integers given by $`\exists j\ \forall s\ R_0(e,j,s)`$ with $`R_0`$ computable. Use $`R(e,p,j,s)=(p=p_0)\land R_0(e,j,s)`$ for a single fixed prime $`p_0`$. The resulting input has either the singleton $`\{p_0\}`$ or the empty prime set. Thus both questions in the theorem detect membership. Even the halting set and its complement reduce in this way.

In particular there is no general decision procedure from triangulated spin bases, even though for one **specified** character in this class the mathematical criterion is particularly simple. The obstruction can reside entirely in whether the required nontrivial character exists. This does not assert noncomputability of individual finite Floer counts, nor does it preclude uniform criteria on more restricted classes of domains.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
