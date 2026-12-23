# A depth-three fixed-angle guarantee for cubic MaxCut on all bipartite graphs and all graphs of girth at least five

Historical intermediate result for [proposal #3694](https://github.com/OpenRSI-Foundation/physics-commons/issues/3694), 19 December 2026. For the complete argument see [SOLUTION.md](SOLUTION.md) and [TREE.md](TREE.md). The latter uses the stationary point check below. The original question asks for a single global maximizer of the tree objective that works on every cubic graph. The calculation below uses a specified rational point on six circles.

## Claim and choice of angles

For the cost and mixer conventions of the proposal, write $`f_e`$ for the expected contribution of edge $e$ and $t$ for that of the central edge of the depth-three cubic tree. Choose

$$
\tan(\gamma_j/2)=(198727/928130,223733/530359,387967/766630)_j,\qquad
\tan(\beta_j)=(279012/400099,460000/929461,33224/138357)_j .
$$

For every finite simple cubic graph whose components are each bipartite or have girth at least five, the certificate gives

$$
\sum_{e\in E} f_e\ \ge\ t\,M(G),\qquad
t>0.792398428763 .
$$

The constant $t$ is tight **for these angles** because a bipartite cubic graph of girth at least eight attains it. This does not round up to a guarantee of $0.7924$. Compare [Wurtz and Love, §VII.A](https://arxiv.org/pdf/2010.11209#page=13), [Wurtz and Lykov, Table I](https://arxiv.org/pdf/2107.00677#page=5) and [Binkowski, Corollary 3 and §V](https://arxiv.org/pdf/2609.27703v2).

## From one edge to all graph sizes

First suppose the girth is at least five. For an edge $uv$ take the depth-three cone. At each distance include all incident edges of vertices of distance less than three from $\{u,v\}$. Edges between vertices of distance three are immaterial. Conjugating a two-site observable backwards through each cost layer grows its support by at most one, since all cost terms commute.

The two roots have four distinct other neighbors, called branches. Girth at least five implies that branches have no edges among themselves. Each branch has two outgoing slots. On the same side all four slots have distinct targets. Across sides a target may be shared by one slot on each side. These targets are the layer-two vertices. Define the following numbers in the cone.

- $`a_5`$ counts shared targets.
- $`a_6`$ counts paths from a left branch to a right branch via two distinct adjacent layer-two vertices. Use the choices of incident slots as part of a path.
- $`b_6`$ counts paths from one branch to another on the same side through a layer-two vertex, a layer-three vertex, and a different layer-two vertex.
- $`a_7`$ counts such paths between branches on opposite sides.

The integer check establishes the local inequality

$$
1000(f_{uv}-t)\ge 2(a_6-b_6)-33a_5-a_7 . \tag{1}
$$

For $`N_j`$ the number of unoriented simple $`j`$-cycles, $`\sum a_5=5N_5`$ and $`\sum a_6=6N_6`$. Indeed, deleting the root edge on a five- or six-cycle leaves exactly the path in the definitions, since any shortcut making its interior vertices lie closer would give a triangle or a square. Each counted $`b_6`$ gives a distinct six-cycle with an incident unused edge at a specified vertex. Each vertex of such a cycle has exactly one unused incident edge. Each counted $`a_7`$ gives a distinct seven-cycle through the root edge. Thus $`\sum b_6\le6N_6`$ and $`\sum a_7\le7N_7`$. Shortcuts may prevent these last two counts being equalities. Only the upper bounds are used.

Write $`U=|E|-M(G)`$. Every odd cycle contains at least one of those $U$ uncut edges. A fixed edge lies in at most four five-cycles, since it has four slots on its left and each can meet at most one slot on the right. For seven-cycles follow one orientation of the edge, take three more steps without immediate reversal (at most eight choices), then one more (at most two choices). The last two edges back to the start have at most one choice, since two distinct common neighbors would make a square. Therefore $`N_5\le4U`$ and $`N_7\le16U`$. Summing (1) gives

$$
\sum f_e\ge t|E|-\frac{33\cdot5\cdot4+7\cdot16}{1000}U
=t|E|-0.772U\ge t M(G).
$$

## Exhaustion and symmetry

In gen5.py a partial matching of the four left and four right slots describes all shared layer-two targets. Remaining free stubs at layer two are either joined directly, grouped by a common layer-three neighbor in pairs or triples, or left as distinct terminal neighbors. Distinct targets sharing a branch cannot be linked directly or by a common neighbor, since this would create a triangle or a square. No direct pair or common-neighbor pair can occur twice. Remaining edges outside the cone need not be completable. Including extra cases only strengthens the check.

The search adds these objects in order. It bounds each degree by three and discards a new length-$`w`$ connection when its endpoints already have a path of length less than $5-w$. The starting distance table stores lengths of actual walks through the two roots and branches, taking a minimum over incident slots. Each new table entry is also a walk length, via the new edge or star. Even an overestimate can only retain additional cases. The inserted connection uses a fresh edge or a fresh interior vertex, so any discard certifies a prohibited cycle. The implementation also retains some matchings for which two branches share two targets. Consequently the count is of tested representatives, not necessarily of realizable neighborhoods.

The order-128 automorphisms of the binary skeleton act on the eight slots by four sibling swaps, two branch swaps and one root swap. First use a lexicographically least matching. For its stabilizer, keep lexicographically least sorted lists of connections. A prefix of a least list is least, because a smaller image of the prefix would also give a smaller sorted image of the full list. No admissible orbit is lost.

## Exact edge evaluation

All entries are Gaussian integers after denominators are cleared. For $`\tan(\alpha/2)=a/b`$, the cosine and sine of $\alpha$ have numerators $b^2-a^2,2ab$ and denominator $a^2+b^2$. Use $`\alpha=\gamma_j`$ or $`2\beta_j`$. The floating point output is for display. The comparisons in girth5.py are integer comparisons.

At a site before a cost layer write the forward spin as $z=\pm1$ and the backward spin as $pz$ with $p=\pm1$. Each site's initial density matrix contributes $1/2$. The edge joining $`(z,p)`$ to $`(w,q)`$ contributes $1$ when $p=q$, otherwise $\cos\gamma+i zw\sin\gamma$. The transition to the next pair $`(w,q)`$ under a mixer contributes $`(1+zw\cos 2\beta)/2`$ when $p=q$, otherwise $`i zw\sin(2\beta)/2`$. At a root, the final mixer and $Z$ give $`z\cos(2\beta_3)`$ for $p=1$ and $`iz\sin(2\beta_3)`$ for $p=-1$. These factors follow by multiplying the matrix elements on the ket and conjugate bra. The spin at the last used layer of any nonroot is diagonal because all later operations there cancel. The resulting histories have sizes 64 at a root, 32 on a branch, 8 on layer two and 2 on layer three.

For clarity, let $`c=\cos\gamma_1,\ s=\sin\gamma_1`$. The layer-two baseline takes every free stub to a separate terminal. This contributes $1$ for $p=1$ and $c$ for $p=-1$. Expand the remaining interactions as the baseline plus corrections.

1. A direct join replacing two stubs has zero correction for two plus signs, $s^2$ for two minus signs, and $`is z_i z_j`$ for opposite signs.
2. For a shared terminal, average over its single diagonal spin. The correction is a sum over pairs of its incident edges, with both signs minus, contributing $`-s^2 z_i z_j`$ times baseline factors for the remaining stubs. This is exhaustive because there are at most three incident edges and every odd moment of the terminal spin vanishes.

Expand over subsets of selected corrections. In a term, each affected target needs only a required sign, a parity of powers of $z$, and a count of used stubs. Contradictory signs give zero. Independent targets contract locally, while the eight histories at a shared target must agree in both branches and its initial density and mixer occur only once. Finally contract along the four branches and across the central edge to obtain the expectation of $`Z_uZ_v`$. The resulting cut probability is $`(1-\langle Z_u Z_v\rangle)/2`$.

If the reduced denominators of the three cost angles are $e,f,k$ and those of the doubled mixer angles are $v,w,x$, the denominator of the spin correlation with $h$ shared targets is

$$
[2(2v)(2w)efk]^4[2(2v)(2w)x]^2efk\ [2(2v)]^{8-h} e^{24-3h}f^8 .
$$

In particular a direct join replaces two baseline denominators $e$ by one edge denominator padded with another $e$. Each cut denominator divides the cut denominator for no shared targets. This explains the common scale in the check.

## Including all bipartite cubic graphs

Girth four requires additional shapes. Color the roots oppositely. The two branches on each side have a common color, and branches on different sides have opposite colors. All edges between branches are therefore a subset of a two-by-two bipartite graph. Enumerate all such subsets up to the same symmetry, reserving one slot at each endpoint of each chosen edge. A target of the remaining slots can be shared only between the two branches on the **same** side. The number of shared targets on each side determines this assignment up to permutations of sibling slots. Layer-two direct edges run across the sides. Shared terminals can join pairs or triples on the same side. Two different terminals may join the same pair, which is included by enumeration with repetition subject to degree. This is precisely the enumeration in bipartite.py. Additional copies of an isomorphism class do not affect coverage.

Write $`A_i`$ for the number of $`i`$-cycles through the central edge, and $`B_i`$ for the number through one endpoint avoiding the other. Let $`H_4`$ count choices of a branch and a four-cycle through it avoiding the root to which the branch is attached. All are counted **inside** the cone. Every four- or six-cycle through the edge is visible because every one of its edges has an endpoint of distance at most two. Also $`\sum B_i\le iN_i`$ for $i=4,6$ by the unused-edge argument. For every vertex on a square the unused edge can lead to the central root, where at most two choices for the central edge remain. Thus $`\sum H_4\le8N_4`$.

The second integer check proves

$$
1000(f_{uv}-t)\ge 44A_4-40B_4-2H_4+2(A_6-B_6). \tag{2}
$$

The right side summed over edges is nonnegative. This gives the claimed bound since the graph is bipartite. The reasoning applies component by component.

For the contraction, a branch-to-branch edge has just two cost interactions. In evaluatebip.py the left branches participating in these edges are conditioned on their first two spin pairs. There are 16 choices per conditioned branch. The two edge factors are inserted on the right branch and the conditioning is summed out. When there are $j$ branch-to-branch edges and $h$ shared layer-two targets, there are $n=8-2j-h$ distinct layer-two vertices. In the preceding denominator replace the last three factors after $efk$ by $`[2(2v)]^n e^{3n+j} f^{8-j}`$. Indeed the layer-two vertices each account for three first-layer cost factors including padded direct joins, and there are $j$ additional first-layer factors. The second layer uses $8-2j$ branch slots and $j$ branch-to-branch edges. The tensor product of the three four-by-four spin-pair matrices implements the root edge.

## Strict local optimality, with an explicit neighborhood

Use coordinates $`(\gamma_1,\gamma_2,\gamma_3,2\beta_1,2\beta_2,2\beta_3)`$ and let $`x_0`$ be the above center on the principal positive branches. In the closed Euclidean ball of radius $R=5\cdot10^{-8}$ around $`x_0`$, the tree objective has a unique maximum in the interior. The guarantee for the two graph classes holds at that maximum, using its own tree value. A comparison to distant stationary points is still needed for global optimality.

Here are explicit derivative bounds and details of the check. For a unit-norm observable, a derivative of unitary conjugation is bounded by the generator's spectral width, by subtracting the midpoint of its extreme eigenvalues before taking the commutator. In the light cone the three active cost layers have at most 29, 13, 5 edges. The doubled mixer parameters have generators with spectral widths at most 14, 6, 2. Thus any mixed derivative of a local cut expectation is bounded by the product of the corresponding entries of $`w=(29,13,5,14,6,2)`$, by differentiating the conjugations layer by layer. In particular, the gradient norm is at most 69 and the Hessian varies by at most $69^3$ times the Euclidean displacement.

stationary.py computes exact rational tree values by a direct contraction without joins. Each central difference uses $h=10^{-10}$ in the denominator, with actual displacement $`\delta=2\arctan(h/2)`$ in the numerator via the rational half-angle addition rule. Thus $`0<h-\delta<h^3/12`$. The first differences have truncation and scaling error at most $29^3 h^2/6+29 h^2/12$. The diagonal second difference is a triangular average of a second derivative. The mixed difference is a rectangular average. Each differs from the central Hessian entry by at most $2h\cdot29^3+29^2 h^2/6$, including the factor $`(\delta/h)^2`$. Rounding the estimates to the nearest multiple of $10^{-20}$ keeps the component errors below $10^{-14}$ for the gradient and $10^{-5}$ for the Hessian.

Exact elimination verifies that the negative of the rounded Hessian minus $I/5$ has strictly positive successive pivots. The true negative Hessian on this ball therefore dominates $0.18 I$ since $`1/5-6\cdot10^{-5}-69^3 R>0.18`$. The gradient norm at the center is below $2\cdot10^{-11}$ after error allowance. On the boundary Taylor's inequality gives a change at most $`2\cdot10^{-11} R-0.09 R^2<0`$. Compactness and strict concavity give the assertion.

Finally, both integer checks require a strict margin above the displayed per-edge lower bound exceeding $10^{-5}$ for every nontree cone, in units of expected cut probability. The change of $`f_e-t`$ is at most $`2\cdot69R<10^{-5}`$. The tree cones agree identically for all angles. The tree value stays above 0.772 in the ball. This proves both guarantees at the certified local maximizer.

## Isolated triangles and a local sufficient condition

The same guarantee holds whenever **each central edge independently** has one of the following three kinds of cone.

1. The cone has girth at least five, including a tree.
2. The cone is bipartite.
3. The only cycle in the cone is a triangle.

This allows odd cycles and squares in the same component. The cones here consist of all edges incident to vertices at distance at most two from the central edge, with their endpoints. The proof only uses visible edges, and does not require that the entire graph lie in one class.

In case 3 there are just three possible shapes. If the triangle contains the central edge, the roots have one common branch with one child and each root has one ordinary branch. If it contains one root and avoids the other, two branches at that root are joined. Otherwise the nearest triangle vertex is a branch and its two layer-two descendants are joined. Indeed distances to the central edge differ by at most one on adjacent vertices. A triangle whose closest vertex is at distance two would require two vertices at distance three, whose joining edge is absent, or two paths back to the root forming another cycle. The same second-cycle obstruction rules out any further attachments in the three listed shapes.

The integer check in triangles.py contracts these three networks. It counts the common branch history once in the first case, inserts the branch-to-branch interaction at the first two costs in the second, and uses the ordinary direct-join formula in the third. At the center the single edge probabilities exceed $t-0.139,t+0.001,t+0.001$, respectively. Thus throughout the certified ball the first case costs at most $0.14$ and the other two have no deficit.

For a local-to-global proof, use (1) for type 1 and (2) for type 2, choosing (1) on their overlap. Every square through an edge is visible in its cone and forces type 2. Every six-cycle through an edge is visible and forces type 1 or 2. Consequently the positive counts still sum to $`4N_4`$ and $`6N_6`$. The negative four- and six-cycle terms are upper bounded as before, since they count subsets of incidences and each central edge uses only one formula. For any odd cycle of length 3, 5 or 7 through an edge, the entire cycle is visible in its cone. An uncut edge paying for a triangle can belong to just one such triangle and to no five- or seven-cycle. An uncut edge paying for a five- or seven-cycle has a type 1 cone. The bounds of four and sixteen respectively apply within that cone, which contains every choice being counted. Thus each uncut edge has total debit at most $`\max(3\cdot0.14,0.772)=0.772`$. Summing proves the claim.

**Consequence for uniformly random labeled simple cubic graphs.** For even $n$ tending to infinity, the fixed-angle guarantee holds with probability $`1-O(1/n)`$. Every failed local condition requires a connected simple subgraph of at most 30 vertices containing at least two independent cycles, hence with $e\ge v+1$ edges. There are only finitely many abstract patterns to consider.

To see the probability bound directly, condition on the presence of a fixed set of at most 45 prescribed edges and consider one more edge $ab$. In graphs containing $ab$, switch it and an oriented edge $xy$ to $ax,by$. Exclude prescribed edges and require $x,y$ outside the closed neighborhoods of $a,b$ so the result remains simple. Of the $3n$ oriented edges, at most a constant number are excluded. Given the output, the inverse has at most nine choices for the neighbors $x$ of $a$ and $y$ of $b$. The conditional probability of $ab$ is thus $`O(1/n)`$ whenever the conditioning event is nonempty. For a fixed labeled embedding the probability is $`O(n^{-e})`$, and at most $n^v$ embeddings are possible. A union bound gives the assertion. This is a distributional corollary, not a worst-case result for arbitrary cubic graphs.

## Reproduction

Run on a remote CPU with ordinary Python 3.10 or later, without disabling assertions. Keep the modules together.

~~~sh
python3 stationary.py
python3 girth5.py
python3 evaluatebip.py
python3 triangles.py
python3 crosscheck.py
python3 bipcheck.py
~~~

The first four programs certify the stationary neighborhood, re-enumerate both families of cones, compare integers in (1) and (2), and check the triangle cases. The bins files are optional diagnostics. The last two compare the local formula to direct statevector evolution on small regular graphs and check the cycle counts separately. The finite examples are sanity checks only. The angle-search code optangle.py and the exploratory analysis6.py are not used to establish the inequalities.

## Global test, subsequently completed

There is a simple exact reduction from six angles to five for the tree calculation. Immediately before the final mixer let $`a=\langle Z_u Z_v\rangle`$, $`b=\langle Y_uY_v\rangle`$, $`c=\langle Z_u Y_v+Y_u Z_v\rangle/2`$. The final correlator is the quadratic form of the real symmetric matrix with rows $`(a,c)`$ and $`(c,b)`$ on the unit vector $`(\cos(2\beta_3),\sin(2\beta_3))`$. Thus the largest tree cut probability over this final angle equals

$$
 \tfrac12-\tfrac{a+b}{4}+\tfrac14\sqrt{(a-b)^2+4c^2}.
$$

To exclude a region of the first five angles from containing any global optimizer, it suffices to prove that the matrix minus $`(1-2t_0)I`$ is positive definite throughout the region, where $`t_0`$ is the exact rational tree value at the certified center. This is a two-principal-minor test. The uniform exclusion and local concavity argument are in [TREE.md](TREE.md).
