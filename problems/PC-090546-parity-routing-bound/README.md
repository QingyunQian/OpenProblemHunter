# From parity locations to literal meetings on a full grid

For [PC-90546](https://github.com/OpenRSI-Foundation/physics-commons/issues/3821), in the notation of the question, we obtain

$$1\le\liminf \mathbb E(W/P)\le\limsup \mathbb E(W/P)\le9,\qquad
\mathbb E\big|W/P-\mathbb E W/\mathbb E P\big|=O(1/L).$$

In particular any subsequential limit of the ratio of means is also the limit in probability of the ratio on that subsequence. We have no matching lower bound above one. Both the layout and schedule may depend on the graph. All token movements below use ordinary nearest-neighbor swaps of two occupied sites, counted as three CNOTs.

## 1. A geometric bound from an arbitrary parity circuit

Use the circuit's initial layout, denoting each home by $x_v$. For each edge $uv$ fix a site witnessing its parity. Clamp each coordinate of that site to the interval between the corresponding coordinates of $x_u,x_v$, obtaining a meeting point $p_{uv}$. For a finite set $S$ let $b(S)$ be the sum of its horizontal and vertical ranges. Put

$$b_v=b(\{x_v\}\cup\{p_e:e\ni v\}),\qquad B=\sum_v b_v.$$

**Claim.** $B\le P$ for an optimal circuit. For a cut between consecutive columns or rows, one unit is counted at $v$ just when at least one of its clamped meeting points is across the cut from home. The corresponding edge must straddle the cut at its homes, and its original witness is on the same side as its clamped point. Restrict all rows ever seen on that opposite side to the coordinates initially on the home side. Their cumulative span contains the singleton of each such $v$. It starts at zero and only a CNOT directed into the opposite side across this cut can add a dimension. Add the two directions, then sum over cuts. Each grid CNOT is charged on just one cut. This argument refines the matching observation in the proposal and does not assume fixed final locations.

Each edge satisfies $\|x_u-x_v\|_1\le b_u+b_v$ by clamping. To mark an individual pair at distance $d$, swap one token $d-1$ steps, mark by two CNOTs, and reverse. This costs at most $6d$. Thus $P\le W\le18P$ for every nonempty subcubic instance. The first inequality holds by literal expansion.

## 2. Serving a bounded tree

For a tree of maximum degree three with bounded size, let $b_v'$ use only the incident contacts of that tree. We want paths from home through these contacts and back of total length $2\sum b_v'$. For at most four planar points the shortest closed rectilinear tour has length twice the sum of the two coordinate ranges. For four labeled points there are three undirected cyclic orders. In one coordinate at most one order alternates the two smallest with the two largest, and all nonalternating orders attain twice the range. Avoid the at most two forbidden orders. This also works with ties and repeated points.

At each vertex choose such an order starting at home. The resulting local orders of edges have a common linear extension. Remove a leaf edge and extend inductively, then insert the removed edge at the position prescribed relative to the other edges at its unique remaining endpoint. Thus each token can follow its own tour, waiting between moves, with both endpoints present at each meeting.

Here is how to realize those lengths up to additive lower-order costs, including the space needed while waiting. Fix a constant upper bound $k$ on tree size. Tile both axes in intervals of length between $a=\lfloor\sqrt L\rfloor$ and $2a$, merging a short remainder. Set aside the first row, first column and second row of each tile. These are occupied by $O(n/a)$ labels in total. Mark **all** edges incident to these labels first by the individual round trips above, for $O(nL/a)$ CNOTs. For subsequent operations these labels can circulate freely. No site is empty. Removing their edges turns trees into forests, whose components we serve separately.

* First rows and first columns form connected grid roads. In each tile, second-row sites off the first column serve as parking. Allocate distinct home slots to active vertices and two horizontally consecutive meeting slots to each edge in the tile containing its clamped point. There is room for large $L$ since $k$ is fixed and slots may be reused for the next tree.
* Exchange every active label with its own home slot in its home tile. An endpoint transposition along a path of length $d$ takes $2d-1$ swaps by going forward and reversing all but the last swap. This preserves all intermediate labels. The total cost in swaps is $O(a)$ per vertex, including reversal after service.
* To transfer a label between parking slots, step onto the first row, go via the source and destination tile origins using the grid roads, and enter the destination slot. Choose a simple road path by erasing loops. Its length is at most the Manhattan distance between the intended points plus $O(a)$. Only circulating labels are displaced along roads. Unoccupied-by-active-label slots always contain circulating labels. At each meeting perform the two-CNOT expose-and-restore operation on the adjacent slots. After the last visit move each active label back to its own home slot and undo the home exchanges.

With $O(1)$ moves per vertex, the CNOT charge is therefore at most $6\sum b_v'+O(a|V_{\rm tree}|)$. Every unsacrificed label is at home again before the next tree, and the final rows are singletons.

## 3. The cubic decomposition

With probability tending to one the uniform simple labeled cubic graph has a Hamilton cycle by [Robinson and Wormald](https://users.monash.edu.au/~nwormald/papers/hamreg.pdf). Also $P=\Omega(nL)$ with probability tending to one. Indeed the [Friedman bound, Bordenave Theorem 1](https://arxiv.org/pdf/1502.04482) gives a second eigenvalue bounded away from three. The centered indicator of any balanced side then gives $\Omega(n)$ crossing edges by its Laplacian quadratic form. On each central grid cut the charged vertices in Section 1 cover these edges and each covers at most three. There are $\Omega(L)$ such cuts.

Fix an integer $K\ge3$. Break a Hamilton cycle into consecutive paths of at most $K$ vertices, setting aside at most $\lceil n/K\rceil$ cycle edges. Its complement is a perfect matching. Set aside matching edges internal to one path as well. Each makes a cycle of length at most $K$, so their count is $o(n)$ in probability for fixed $K$ by the short-cycle estimate below. Handle all set-aside edges individually with restoration, at total cost at most $12L(\lceil n/K\rceil+o(n))$ in probability.

For each remaining matching edge, attach one endpoint as an extra leaf of the path containing the other endpoint. **Choose the endpoint with smaller $b_v$ as the extra leaf.** Sizes are bounded by $2K$. The endpoints lie on different paths, and no label appears twice within one tree. A label can occur both on its original path and as a leaf elsewhere, which is allowed by restoration. Sum the box charges over all trees. Original occurrences cost at most $B$ and the extra leaves cost at most $B/2$ by disjointness of the matching. Deleting previously handled edges only shrinks the boxes.

The bound is now

$$W\le9P+O(na+nL/a)+12L\lceil n/K\rceil+o_{\mathbb P}(nL)$$

on events of probability tending to one. The first two error terms divided by $nL$ vanish at fixed $K$. Use the uniform ratio bound 18 to pass to expectations and then let $K$ tend to infinity. This proves the upper comparison.

## 4. Randomness estimates and concentration

Use a uniform pairing of three half-edges per vertex. Conditional on simplicity this gives a uniform simple cubic graph, since every simple graph has the same number of stub labelings. The probability of simplicity stays bounded below. Briefly, let $X$ count loops and $Y$ count unordered pairs of parallel nonloop edges. Expected counts tend to one each, using $3n$ possible loops and $18\binom n2$ possible double edges. For fixed $i,j$ the joint falling-factorial moment of orders $i,j$ tends to one. Vertex-disjoint choices have the product asymptotic by the pairing probability $\prod_{\ell=1}^{i+2j}(3n-2\ell+1)^{-1}$. Overlapping compatible choices have a component with more edges than vertices, so give $O(1/n)$ by counting each fixed shape. Incompatible choices contribute zero. Thus $X+Y$ converges to Poisson of mean two by factorial moments, and simplicity has limiting probability $e^{-2}$. For each fixed length the same pairing count gives bounded expected simple cycles, which remains true conditional on simplicity. Markov's inequality suffices for Section 3.

Extend each cost to pairings by forgetting loops and multiplicities. Replacing two paired edges by a switching changes either optimum by at most $24L$, by appending at most two individual round trips in the final singleton layout, and applying the same argument in reverse. Reveal successive partners of the first unused stub. Conditional completions for any two partner choices are bijective by one switching, giving Doob increments bounded by $24L$. The variance of either cost is $O(nL^2)$ by orthogonality. Conditioning on simplicity changes this bound by at most a constant factor, by testing the unconditional mean as a center.

Return to simple-graph expectations and put $R=W/P$. The pointwise identity

$$R-\mathbb EW/\mathbb EP=(W-\mathbb EW+R(\mathbb EP-P))/\mathbb EP$$

gives the stated $L^1$ bound using $R\le18$, Cauchy-Schwarz, $n=L^2$ and $\mathbb EP=\Omega(nL)$.

## Reproduction

Run **python3 check.py** with the standard library. It checks all 6,561 labeled four-point inputs on a three-by-three grid and simulates occupied-site routing for 120 seeded subcubic trees on a 96-by-96 grid, including cut charges, parking, edge order, adjacency and restoration of all protected labels. These tests illustrate the proof. They do not assert finite-instance optimality.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
