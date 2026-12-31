# PC-91535 · Strict pair correlation through rank seven or nullity five, with an exact block criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do two pairwise connectivity events have nonnegative covariance in the random-cluster model below cluster weight one?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091535/)

**Partial result**

For every $0<q<1$ the covariance is nonnegative if each biconnected block individually has rank at most 7, nullity at most 5, or at most 14 edges. For feasible pairs in this class it is positive exactly when the two routes in the block tree traverse a common block (counting bridges). At fixed q even the unnormalized determinant has nonnegative coefficients in the edge activities.

The finite step uses a graph generator and exact integers. It gives no sign test for all larger irreducible blocks. The previous reported unconditional thresholds were 5, 3 and 9 respectively.

## A coefficient statement

Let $D$ have the normalization in the question, so that the covariance is $D/Z^2$. Use the convention that a pair with identical endpoints is connected. Write $r=|V|-k(E)$ and $h=|E|-r$. First consider the minor-closed union
$$
 r\le 7\quad\text{or}\quad h\le5\quad\text{or}\quad |E|\le14.
$$
I prove coefficientwise nonnegativity of $D$ as a polynomial in the individual activities for each fixed $0<q\le1$. Allow repeated terminal labels, disconnected graphs, loops and parallel edges in the induction.

Terminal coincidences making an event constant give zero, except that two identical nonconstant events give the polynomial $Z(X)Z(\bar X)$. Loops contribute a common factor $(1+z)^2$. Replace parallel edges by one with activity $\prod(1+z_i)-1$ by summing over the nonempty choices. These operations preserve the coefficient statement.

For disjoint components or graphs meeting only at a cut vertex, each event factors into the required connections on its route, with the sure event on other pieces. An infeasible event gives zero determinant. The component counts add up to a fixed correction of minus one per one-vertex join. Thus, after removing a positive scalar, the determinant for two pieces has the form
$$
 A_1 A_2-B_1 B_2=(A_1-B_1)A_2+B_1(A_2-B_2),
\quad A_j=Z_j(XY)Z_j,\quad B_j=Z_j(X)Z_j(Y).
$$
Single edges are immediate. It remains to check simple biconnected graphs with at least three vertices.

Suppress any degree-two **nonterminal** with incident activities $z,w$ and distinct neighbors. With neither or just one incident edge present its contribution is $q+z+w$ after summing those choices. With both present it acts as an edge of unnormalized weight $zw$. Thus each partition sum gets the same factor $q+z+w$ and the replacement edge has activity $zw/(q+z+w)$. In the determinant the factor is squared and clears all denominators term by term, preserving coefficient positivity. The replacement graph is a contraction with renamed edge.

## Why only one coefficient per pair remains

An exponent zero means deletion. For exponent two, the edge must be in both copies and can be contracted in both, with connectivity labels carried to the quotient. These smaller graphs are covered by induction on edges. For the square-free product of **all** edges, color each edge red or blue. Let $X_R,X_B,Y_R,Y_B$ denote the four connectivity indicators. This coefficient is
$$
 C(q)=\sum_{\text{first edge red}} q^{k(R)+k(B)}
 (X_R-X_B)(Y_R-Y_B).
$$
Indeed the two orientations of a coloring combine the two terms of the determinant into this product. Both graphs retain all isolated vertices. We must check all unordered pairs of distinct two-element subsets whose union contains every degree-two vertex.

In a remaining block of order $n$ and size $m$ at most four vertices have degree two. Hence $2m\ge 3n-4$. For rank at most seven we have $n\le8$. For $h\le5$ we have $m\le n+4$, so $n\le12$. Finally $m\le14$ gives $n\le10$. These are precisely covered by the caps in the run script, allowing extra cases only if they also meet the stated bounds.

## Finite certificate

The only external enumeration dependency is nauty's **geng** with option **-C** (one representative per isomorphism class of biconnected simple graphs). The script supplies both endpoints of every edge range. The C++ source decodes the upper triangle in graph6 column order. For each color the initial vertex masks are singletons. Adding an edge between distinct masks replaces both components by their union and decreases the component count by one. An already connected pair in both colors cannot become disconnected, so recursion can stop when both graphs are connected. Omitting pairs that cannot cover the degree-two labels even with a second pair saves space in the scan.

For $C(q)=\sum c_j q^j$ the first sufficient test is nonnegative prefix sums, by summation by parts. For any failed prefix the program instead checks, with $b=\deg C$,
$$
 \sum_{j\le t} c_j {b-j\choose t-j}\ge0\qquad (0\le t\le b).
$$
These are the coefficients of $(1+x)^b C(x/(1+x))$. Each polynomial also satisfies $C(1)>0$ in the retained scan, checked by assertion. Both tests therefore imply strict positivity for $0<q\le1$. All counts fit signed 64-bit arithmetic since the sum of absolute raw coefficients is at most $2^{27}$ and the binomial multiplier at most $2^{24}$. The number of vertex bits is at most twelve. The [run output](../check_output.txt) records each order including cases where raw monomial positivity would fail. The earlier formal reduction #351913 reports cases through rank five, nullity three or nine edges. This is a separate finite computation with its own reduction, without relying on those cases as a base.

## Equality and arbitrary assemblies

Within a biconnected block with four distinct terminals, there are two vertex-disjoint paths from the two-element set of the first pair to the two-element set of the second. This follows by the vertex version of Menger's theorem since deletion of any one vertex leaves a link. Extend these two disjoint trees to a spanning tree. The unique joining segment then belongs to both requested paths. With three terminals take a path between the two unshared ones avoiding the common terminal, and join the latter to that path before completing a spanning tree. Identical pairs and bridge blocks are immediate.

Setting all other activities to zero gives a tree with strictly positive covariance. Indeed its independent edges have opening probabilities $z_e/(q+z_e)$ and the paths share an edge. Thus at least one coefficient is positive, and the coefficient result gives strict positivity at every positive activity vector. This part also covers blocks reduced by series suppression.

In any graph assembled at cut vertices from qualifying blocks, the factorization above applies regardless of total order, rank or nullity. For feasible events every $B_j$ is positive. Hence one common required block suffices for strict positivity and disjoint block routes give independence. Infeasible pairs have zero covariance.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091535/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15307)

[Çiçeksiz and Ravichandran](https://arxiv.org/abs/2610.00549) · [Earlier finite cases and reductions, #351913](https://github.com/lefttosolve2/open-math-agents/pull/351913) · [Pivotal support work, #410605](https://github.com/lefttosolve2/open-math-agents/pull/410605) · [McKay and Piperno, graph generator and citation information](https://pallini.di.uniroma1.it/)
