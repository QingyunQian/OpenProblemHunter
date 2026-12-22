# PC-90546 · Switching a cut and building a layout from Gaussian averages

In the model of [#3821](https://github.com/OpenRSI-Foundation/physics-commons/issues/3821), for uniform simple cubic graphs on $n=L^2$ vertices, $L$ even, we prove

$$\limsup \mathbb E[W/P]\le 8.54,\qquad
 W\le (1.275+o_{\mathbb P}(1))nL.$$

The first inequality improves [#4709](https://github.com/OpenRSI-Foundation/physics-commons/issues/4709) from 9. The second bounds the absolute literal cost using a layout chosen separately. The lower comparison remains 1. All distances below are Manhattan and cost is in CNOTs.

## 1. The routing facts used

We recall the [bounded-tree construction from #4709](https://github.com/QingyunQian/OpenProblemHunter/tree/5f9adc318c8feea712952045b94e3a74cff91ab7/problems/PC-090546-parity-routing-bound). Specify distinct grid homes and an intended contact per edge. At each vertex take the sum of the horizontal and vertical ranges of home and incident contacts, called its box cost. A collection of trees of fixed bounded size and degree at most three with $O(n)$ total vertex occurrences can be served for at most six times the sum of these costs **per occurrence**, plus $o(nL)$, when the edges partition a subgraph of our cubic graph. A repeated label on different trees returns home in between.

In brief, four or fewer planar points have a closed tour of twice the box cost. For four, at most one of three cyclic orders is bad in each coordinate. Local visit orders combine on a tree by removing and reinserting a leaf. Use square tiles of side between $\lfloor\sqrt L\rfloor$ and twice that. First handle all edges incident to labels on the first two rows and first column of each tile by separate restored trips at cost $o(nL)$. These freed labels still occupy the grid. First rows and columns are now connected roads, with second-row parking off the roads. For each tree, swap active labels into separate parking positions near home by endpoint transpositions preserving intermediates. Provide two adjacent parking slots near each contact. Only the moving label and circulating road labels participate along the route between slots, with Manhattan length plus $O(\sqrt L)$ per trip. Mark by two gates, return everyone and undo the home exchanges. The bounded tree size gives sufficient parking even if all contacts coincide. This realizes the factor six, including three gates per swap. Deleting initially served edges leaves a forest. An individual restored trip for distance $d$ costs at most $6d$.

We work on the following high-probability events.

* A Hamilton cycle exists by [Robinson and Wormald](https://users.monash.edu.au/~nwormald/papers/hamreg.pdf). Its alternating edges and its complement give a proper three-edge-coloring.
* For every fixed radius all but $o_{\mathbb P}(n)$ rooted neighborhoods are trees. This follows from bounded expected counts of each fixed short cycle in the pairing model conditional on simplicity, as detailed in #4709.
* Edge expansion is at least $1/5$ by the cubic bound $1/4.95$ of Kostochka and Melnikov as reported by [Kolesnik and Wormald, introduction](https://arxiv.org/pdf/1311.6555). We use the strict slack in that comparison.

For any one color the other two form cycles. Cut them into paths on at most $K$ vertices, losing at most $n/K+o_{\mathbb P}(n)$ edges at fixed $K$, since the total number of cycles is $o_{\mathbb P}(n)$ (split at any fixed length and then let that length grow). Attach each matching edge to one path, copying its other endpoint as a leaf. Edges internal to one path are handled separately, since they belong to cycles of length at most $K$. This gives trees of size at most $2K$. Handle omitted edges by restored trips at cost $O(nL/K)+o_{\mathbb P}(nL)$. All uses below permit first taking $L$ large at fixed $K$ and then $K$ large.

## 2. A strict loss when contacts move along almost every edge

Use the parity optimizer's initial homes. For each edge take a parity witness site, clamped coordinatewise to the rectangle between its endpoints. Let $B$ be the total box cost, and $D$ the sum of home distances over edges. As in #4709, $B\le P$. On each cut between successive rows or columns, a charged vertex has a parity witness beyond the cut with the other home there. The cumulative span seen on that side, restricted to inputs from the opposite side, contains its unit vector. Each dimension requires a directed cross-cut operation. Summing over both directions and all cuts counts each gate only once. Separate trips give the deterministic comparison $W\le6D\le18B\le18P$.

Of the three colors choose one with smallest sum of edge lengths. For each matching edge copy the endpoint nearer its intended contact. The extra leaf cost is at most half the edge length since the contact lies between the homes in both coordinates. The total extra is thus at most $D/6$. By Section 1,

$$W\le 6B+D+o_{\mathbb P}(nL).$$

At a grid cut write $t$ for the smaller side size, $b$ for the number charged, $d$ for the number of crossing edges. The charged vertices cover every crossing edge. **Switch every charged vertex to the opposite side** in the abstract graph partition. Its new edge boundary is at most $3b-d$. An old crossing edge with one switched endpoint vanishes, with two it contributes one, and a previously internal edge contributes at most the number of switched endpoints. The smaller side now has at least $t-b$ vertices. Hence $3b-d\ge(t-b)/5$. Since the sum of smaller side sizes over both directions is $nL/2$, we obtain

$$W\le 9.2P-0.1nL+o_{\mathbb P}(nL).$$

Also $P=\Omega(nL)$ here by the original cut expansion $3b\ge d\ge t/5$.

## 3. Independent absolute bound

Fix a large integer radius $R$ and a proper coloring. Use two independent sets of i.i.d. standard normals $Z_v$. For each coordinate put

$$ X_v=\frac{\sum_{d(v,w)\le R}2^{-d(v,w)/2}Z_w}
 {\sqrt{1+3R/2}},\qquad x_v=\Phi(X_v) $$

with graph distance $d$ and normal CDF $\Phi$. On tree balls the variance is one. For adjacent vertices the correlation tends to $\rho=2\sqrt2/3$ as $R\to\infty$ because the two sides of their edge each contribute $R/\sqrt2$ to the covariance numerator. The average of the three neighboring $X$'s equals $\rho X_v+o_{L^2}(1)$ on tree neighborhoods. Indeed the coefficients match on shells $1,\ldots,R-1$, and the squared mismatch on the center and the two outer shells is $O(1/R)$ after normalization. Thus distinct neighbors have limiting correlation $(3\rho^2-1)/2=5/6$ by symmetry.

At fixed $R$, the two coordinates give asymptotically uniform points in the unit square. For each fixed square bin, all but a vanishing proportion have the right marginal, and only $O_R(n)$ pairs of bin indicators can be dependent, conditional on the graph and coloring. The same variance bound applies to averages of bounded local costs. To make a bijective layout, fill a fixed fine partition of the square within bins up to available grid capacity. The remaining $o_{\mathbb P}(n)$ labels fill arbitrary holes. Letting the mesh tend to zero makes the total displacement negligible in units of $nL$. Bounded degree and Lipschitz continuity of ranges with midpoint contacts give the same for the costs.

Use the paths and leaves of Section 1, choosing either endpoint of each matching edge as the copy **before** drawing the Gaussians. Give every edge its midpoint contact. Ignoring deletions, half the original labels have three contacts, half have two, and half the labels occur once more with one contact. For two standard normals of correlation $c$ define

$$A(c)=\mathbb E|\Phi(X)-\Phi(Y)|=\pi^{-1}\arccos((1+c)/2).$$

Indeed this is the probability an independent normal lies between them. The two differences have correlation $(1+c)/2$, giving the angle formula by isotropy. Put $a=A(\rho)$ and $b=A(5/6)$. In units of $L$, expected box costs across **both** coordinates for one, two and three contacts are bounded in the limit by

$$a,\qquad a+b/2,\qquad 3b/2+z,\quad
 z=\frac{1-\rho}{\pi(1+\rho^2)}.$$

The midpoint factor cancels the two coordinates. For three points the range is half the sum of the three pair distances. For three neighbors alone this gives $3b/2$. In the limiting Gaussian law $\rho X_v$ lies in the neighbors' range, so adding home increases the transformed range by at most $|\Phi(X_v)-\Phi(\rho X_v)|$. Its mean is $(\pi/4-\arctan\rho)/\pi\le z$ by the planar angle formula. All functions used in passing to the limiting normal law are bounded and continuous.

The tree bound gives $W/(nL)\le3(2a+2b+z)+o_{\mathbb P}(1)<1.275+o_{\mathbb P}(1)$. Here one first fixes $R$, bin mesh and $K$ for any desired error, takes $L$ large, then removes the errors. The auxiliary randomness proves existence because the optimum can choose the layout.

## 4. Combining the bounds

With $p=P/(nL)$ bounded away from zero with high probability, maximize the minimum of the increasing $9.2-0.1/p$ and decreasing $1.275/p$. At their crossing the value is $9.2\cdot1.275/(1.275+0.1)<8.54$. The uniform comparison 18 handles exceptional events in expectation.

Run `python3 -I -B verify.py` and `python3 -I -B audit.py` on Python 3.12. These check the strict numerical margins by rational arcsine and cosine bounds respectively, and test the switching inequality locally and on all covered cuts of a cubic example. The asymptotic arguments above are analytic.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
