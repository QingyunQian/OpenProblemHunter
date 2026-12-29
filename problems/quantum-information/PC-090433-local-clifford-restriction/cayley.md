# Left-right Cayley geometries and two families of good qubit codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We verify the geometry for [the two-dimensional theorem](README.md). A single auxiliary complex serves both bipartite and quadripartite presentations. Its vertices are the group elements. We forget the finite type labels of the original cells when assigning positions, so the auxiliary complex does not have to coincide with the cell poset used to define a code.

## 1. Local product structure

Let $G$ range through finite groups of growing order, with two symmetric generating sets $A,B$ of bounded size, omitting the identity. Here $A,B$ are generator sets only. Assume the two ordinary Cayley graphs have girth tending to infinity and that
$$
             \max_{x\in G\setminus\{1\}} |C_G(x)|=o(|G|).       \tag{1}
$$
The sets $A,B$ may coincide. Denote word lengths by $|\cdot|_A,|\cdot|_B$. Use the vertex metric
$$
          d_X(g,g')=\min_{g'=xgy}\max(|x|_A,|y|_B).
$$
It is symmetric by inversion of the two words and satisfies the triangle inequality by composition on each side. Each fixed-radius ball has bounded size. Make a complex with one edge per distinct unordered pair of vertices $g,ag$ or $g,gb$, and one square per distinct unoriented cyclic boundary
$$
                     (g,ag,agb,gb)\qquad(a\in A,\ b\in B)
$$
with four distinct vertices. Use all such squares and no higher cells. This is a regular cell complex even if two squares share several edges.

Fix an integer $T\ge1$. Call $g$ exceptional if the map
$$
                        (x,y)\longmapsto xgy
$$
fails to be injective on the product of the word balls of radius $T+2$ about the identity. A collision between distinct pairs implies $x'^{-1}x=g(y'y^{-1})g^{-1}$, with both displayed group elements being compared by conjugation nonidentity. For each choice of the four words this equation has at most $\max_{z\ne1}|C_G(z)|$ solutions in $g$. There are boundedly many choices for fixed $T$, so (1) gives $o(|G|)$ exceptional vertices.

At any other $g$ the induced complex on a ball of integer radius $1\le t\le T$ is exactly a product of two trees for sufficiently large members. Its vertices are parametrized by $|x|_A,|y|_B\le t$. Left edges multiply $x$ on the left, right edges multiply $y$ on the right. Every declared edge or square with vertices inside the ball has this coordinate description by injectivity at radius $T+2$, since stepping from any of its vertices needs at most one further letter in each factor. Conversely every product edge and square is present by construction. The two Cayley balls are trees by the girth hypothesis, so their product is contractible. This proves all the local homology conditions, including vanishing of two-cycles.

Consequently the theorem applies to qubit codes with bounded qubit multiplicity per element of $G$, generators supported in bounded $d_X$-balls, $n=\Theta(|G|)$ and $d=\Omega(n)$. To treat any fixed gate radius choose an integer $R_0$ large enough for that radius and the checks, then take $T=81R_0$ for the theorem on the main page. For the [common-basis theorem](frame.md) and [block application](blocks.md), take $T=3^8 R_0$ and include the larger fixed neighborhoods in those statements. See [the growing-radius version](scales.md) for quantitative bounds. The fixed enlargement of the exceptional set has size $o(|G|)$, hence carries fewer than $d$ qubits for all sufficiently large members. All other individual balls in the distance test have bounded qubit count.

## 2. The group and graph inputs

The groups $G=\operatorname{PSL}_2(\mathbf F_q)$ with $q\to\infty$ satisfy (1). A lift $M\in\operatorname{SL}_2(\mathbf F_q)$ of a nonidentity element is nonscalar. A matrix centralizing $M$ is determined by the image of a cyclic vector $v$ with $v,Mv$ independent, giving at most $q^2$ matrices. Such a vector exists since a linear map preserving every line in a two-dimensional space is scalar. Commuting projectively allows conjugation to $M$ or $-M$, at most doubling this count. The group order is $q(q^2-1)/\gcd(2,q-1)$ by counting determinant-one bases and then factoring out the scalar center. These coarse estimates suffice.

For connected Cayley graphs of fixed degree at least three with the Ramanujan bound on the nontrivial spectrum, the girth condition also holds. Indeed at most the eigenvalues equal to plus or minus the degree are outside the tree spectral interval. Dividing by graph size, the fraction outside tends to zero. By [Abért, Glasner and Virág, *The measurable Kesten theorem*, Theorem 4, page 3](https://arxiv.org/pdf/1111.2080#page=3) and [Proposition 14, page 11](https://arxiv.org/pdf/1111.2080#page=11), fixed-radius balls about a uniformly random vertex converge to the corresponding tree balls. Vertex transitivity gives the tree balls at every vertex eventually, for each fixed radius. A bounded cycle length on a subsequence would contradict this conclusion. The reasoning uses the actual Ramanujan bound or another source of growing girth. A fixed spectral gap alone does not give this input.

## 3. Quantum Tanner codes

Use the left-right Ramanujan complexes over $\operatorname{PSL}_2$ in [Leverrier and Zémor, *Quantum Tanner codes*, pages 8 and 12](https://arxiv.org/pdf/2202.13641#page=12). In [Section 4.1, pages 17–18](https://arxiv.org/pdf/2202.13641#page=17), qubits are on squares and a local check sees squares incident to a vertex. Assign each qubit the group coordinate of any one of its four corners. Assign the check the group coordinate $g$ of its vertex. The corners have group coordinates $g,ag,gb,agb$ for some $a,b$, so each assigned qubit in the check lies at $d_X$-distance at most one from its center. The vertex copy number and the generator degrees are fixed, giving bounded multiplicity. The number of squares is proportional to the group size by counting incidences. The same assignments work with the [four vertex types on page 13](https://arxiv.org/pdf/2202.13641#page=13).

Take the good families there with fixed component codes and linear distance. For the two full generating sets of degree $q+1$ over an odd base field see also [Dinur et al., Claim 6.6(v) and Claim 6.7](https://arxiv.org/pdf/2111.04808#page=29). These supply actual Ramanujan graphs before any degree reduction. Sections 1 and 2 apply to the stated Ramanujan choices. This uses no property of the component codes beyond bounded local support and the resulting distance. It makes no claim that every choice of group and generators used in a quantum Tanner code has this geometry.

## 4. Lifted products

Take the binary instances of [Panteleev and Kalachev, *Asymptotically good quantum and locally testable classical LDPC codes*, Theorem 2 and its construction on page 40](https://arxiv.org/pdf/2111.03654#page=40). The graphs are the double covers of the fixed-degree Ramanujan Cayley graphs on $\operatorname{PSL}_2$ of [Example 1, page 12](https://arxiv.org/pdf/2111.03654#page=12). Use the original generating set in both directions of Section 1.

Here is the locality check. In the [lifted Tanner boundary, page 15](https://arxiv.org/pdf/2111.03654#page=15), an edge of type $i$ with coordinate $x$ has endpoint blocks at $x$ and $s_i x$, for a generator $s_i$. The other data at such blocks have fixed finite multiplicities. The code uses one such complex and the dual of another in their product over $G$. In right-action coordinates for both original lifts, a pair $(x,y)$ of group coordinates is taken modulo simultaneous right translation. Its orbit coordinate is $xy^{-1}$. This follows also from the balanced tensor relation, since on the dual the corresponding left action on the dual basis sends $y$ to $yg^{-1}$ for multiplication by $g$. A boundary transition on the first coordinate changes $xy^{-1}$ by a left generator or leaves it fixed. One on the second changes $xy^{-1}$ by a right generator or leaves it fixed. Transposing a boundary reverses these changes, and both generator sets are symmetric.

Thus each binary check of either type, assigned its orbit coordinate, acts only within radius one of that coordinate. This applies to the qubits in both summands of the middle term, with one group orbit per fixed pair of basis types. The formula for $n$ and the linear distance bounds on [page 40](https://arxiv.org/pdf/2111.03654#page=40) give $n=\Theta(|G|)$ and $d=\Omega(n)$. The required local multiplicity is bounded because all type sets are fixed. Hence this family also satisfies the theorem.

## Comparison with geometric and product bounds

* [Bravyi and König](https://arxiv.org/abs/1206.1609) give the Clifford restriction for geometrically local constant-depth circuits in two-dimensional topological stabilizer codes. [Pastawski and Yoshida](https://arxiv.org/abs/1408.1720) develop related correctability, distance and erasure-threshold bounds. [Lu, Fu and Liu](https://arxiv.org/abs/2605.31441) use intrinsic locality dimension. Here we impose local homological conditions on an auxiliary complex. Neither a Euclidean lattice nor uniform polynomial growth of balls is assumed. Our results cover single-qubit products, local diagonal phases, arbitrary gates on disjoint bounded-diameter blocks, and the classes in the [common-basis theorem](frame.md). They leave general overlapping circuits open.
* [Fu, Zheng, Li and Liu](https://arxiv.org/abs/2507.16797) prove restrictions for hypergraph products, with lifted products and sheaf codes discussed as further directions [on page 44](https://arxiv.org/pdf/2507.16797#page=44). The application here includes the nonabelian balanced quotient with the dual Tanner factor described above.
* The positive higher-dimensional gate constructions, including [Li et al.](https://arxiv.org/abs/2612.39619), need separate analysis. In a higher-dimensional complex a small two-cycle may bound a three-chain. In the two-dimensional transfer argument a local two-cycle must itself be zero. No conclusion for a higher-dimensional family follows just from acyclicity of its full balls.

OpenAI Codex assisted with source review, proof development and verification.
