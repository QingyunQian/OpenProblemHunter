# PC-13737 · Exact local recovery and arbitrary deletion on a blocked honeycomb at zero Levin–Wen entropy

Replacement for the main theorem of [#3131](https://github.com/OpenRSI-Foundation/physics-commons/issues/3131). Partial result. The fixed lattice of blocks is part of the assertion.

## Setting and result

Use a planar honeycomb tiling by disjoint finite quantum cells of diameter $O(b)$, with adjacency by shared side. Index cells by the triangular lattice with steps $(1,0),(0,1),(-1,1)$ and their negatives. Take $b$ large enough that the following one-ring tests are admissible with all features above the input scale. All statements concern finite regions on the plane. In particular, an arbitrary finite collection of exterior cells can be included in a larger disk patch.

For a disk $X$ let $H(X)$ be its full ring of external neighboring cells. Use M0 for the empty conditioner and M1 for a nonempty proper consecutive arc $B$ of the ring, discarding its complement. Thus $I(X:E|B)=0$ for any finite $E$ outside $X\cup H(X)$, by discarding parts of the exterior on the target side. We need these tests only for a single cell, two adjacent cells and a bent path of three consecutive neighbors of a cell. The rings and arcs are specified below. We also use vanishing annular CMI $2\gamma_{\rm LW}$ on the six-cell ring geometry. These are explicit geometric hypotheses. One must check admissibility if working with a different convention for small corners or local patches. See [Yang–Shi–Lee, Axioms 2–3, Definition 14, Proposition 17 and Lemma 27](https://arxiv.org/pdf/2506.04221).

**Theorem.** Under these assumptions the entropy of every finite cell set is a sum of terms supported on individual cells, neighboring pairs and elementary triangles. Consequently, for any disjoint sets $A,B,C$ of whole cells with no adjacency from $A$ to $C$, $I(A:C|B)=0$. This conclusion survives arbitrary deletion of cells. Any two states satisfying the hypotheses admit bidirectional finite-depth local channels preparing a disk of one inside the other, with exact P0, M0 and M1 at every layer for all cell-aligned tests with separated targets. A depth bound is 52 and the gate diameter is at most four graph steps plus cell diameters. Nothing depends on disk size.

## 1. Comparing two neighboring holes

Let $x,m$ be neighbors. Write $B=N(x)\cap N(m)=\{l,r\}$, $T=N(x)\setminus(B\cup\{m\})$, $A=N(m)\setminus(B\cup\{x\})$. Here $N$ is the six-neighbor set. Thus $A,T$ are opposite bent triples. Define $g_m=I(x:A|B)$ and $g_x=I(m:T|B)$. They are twice the corresponding oriented annular entropies. By the chain rule,

$$g_m-I(T:A|B)= I(x:A|BT)-I(T:A|Bx).$$

The first term keeps five consecutive neighbors of $x$ and omits $m$. The second keeps $l,x,r$ on the ring of $T$. For example with $x=(0,0)$ and $m=(1,0)$ one has $l=(0,1),r=(1,-1)$ and $T=\{(-1,1),(-1,0),(0,-1)\}$. Both kept sets and their complementary arcs are connected, and $A$ is outside the rings. Interchange $(x,T)$ with $(m,A)$ for the other comparison. Each difference lies in $[-\delta,\delta]$ if the four M1 tests have error at most $\delta$. Therefore $|g_m/2-g_x/2|\le\delta$. This argument needs neither a dimension-dependent continuity bound nor a recovery approximation.

In particular, across a locally straight crossing with a straight row of $K+1$ holes ($K$ neighboring pairs, $K\ge1$), apply the same comparison to one edge at a time. At an intermediate center the distinguished singleton swaps with the opposite side. To avoid assuming orientation independence in the approximate wall, compare consecutive orientations as follows. On the cyclic six sites $0,\ldots,5$, write $g_i=I(i:\{i+2,i+3,i+4\}\mid i-1,i+1)$, indices modulo six. Shrink the far arc first to $\{i+3\}$ by **moving sites into the conditioner**, one from each end. Each change is a CMI of the singleton against the moved site given the current conditioner. The current conditioner is disconnected, so a direct M1 invocation here would be unwarranted. Instead use

$$ g_i=I(i:i+3\mid i-1,i+1,i+2,i+4)+I(i:i+2,i+4\mid i-1,i+1). $$

The last term is at most $2\delta$. To see this, set $i=0$. First $I(0:2|5,1)\le I(05:2|1)$ by the chain rule. For target $2$, site $1$ is a single kept neighbor and both $0,5$ are exterior. Next $I(0:4|5,1,2)\le I(012:4|5)$, again with one kept neighbor of $4$. The same estimate holds starting with $i+3$, with the identical first term by symmetry. Hence $|g_i-g_{i+3}|\le2\delta$. It follows that

$$|\gamma_\alpha-\gamma_\beta|\le (2K-1)\delta(r)$$

if the endpoint rings lie wholly in exact bulks with their bulk values, all the listed M1 instances have error at most $\delta(r)$, and holes of linear size $r$ can be placed as above. This is an explicit straight-crossing version of the deformation argument of Proposition 17. For bounded $K$ and arbitrarily large $r$ it proves equality at any vanishing rate. For unbounded $K$ the estimate requires $K\delta(r)\to0$. It makes no assertion about information-convex isomorphisms. The circuit theorem can also be used directly with two zero-entropy bulks without the crossing assumption.

## 2. Sweep formula for every subset

Sweep in lexicographic order. Each $x$ has precisely three possible earlier neighbors $l,m,r$ consecutive in its ring, with $l$ and $r$ nonadjacent. For any set of earlier cells, let $B$ be its intersection with this triple and $E$ its other members. We claim $I(x:E|B)=0$. The empty and single-arc cases follow by M0 and M1. The only other possibility is $B=\{l,r\}$. Enlarge the target $E$ to include the triple $A$ of Section 1 across $m$. The chain rule bounds the result by

$$ I(x:A|B)+I(xm:E\setminus A|BA)=0.$$

The first term is the assumed zero annular CMI. For the second, the ring of $xm$ consists of $B,A,T$, the kept run is $l,A,r$, and $E\setminus A$ misses the entire ring since its sites are nonneighbors of $x$ and $m$ was absent. This is the relevant two-arc argument of Lemma 27, now on a specified geometry.

Thus the entropy increment is $f_x(B)=S(xB)-S(B)$. It cannot contain a term jointly depending on $l,r$. Indeed for $D=\varnothing$ or $\{m\}$,

$$ f_x(Dlr)-f_x(Dl)-f_x(Dr)+f_x(D)
=I(l:r|D)-I(l:r|Dx)=0. $$

For $D=\varnothing$ this uses M0 and M1. Otherwise $m$ and $x$ are adjacent neighbors of $l$, so both conditioning sets are single arcs on the ring of $l$, with $r$ outside. Expanding the Boolean function $f_x$ in membership indicators, the first identity removes the coefficient of $lr$ and the second removes $lmr$. Only the constant, three singletons and two adjacent pairs survive. Multiplication by the indicator for $x$ and summation in sweep order proves the stated clique expansion with coefficients **independent of the region being swept**. For $S(AB)+S(BC)-S(B)-S(ABC)$ every clique cancels since no clique can touch both $A$ and $C$. Intersection with any deletion mask preserves this property. This deals with combs, triple junctions, isolated holes and holes meeting a boundary in the same argument.

## 3. A circuit with truncation built into its supports

Reset each cell in a chosen finite set $D$ to a pure product. Use color $j(i,k)=(i-k)\bmod 3$. In increasing color order, insert each cell $x$ of the target state by a channel on $x$ and its strictly lower-color neighbors $B_x$. These neighbors are pairwise disjoint from $x$ and are exactly its already prepared neighbors. For empty $B_x$ prepare its marginal. Otherwise discard the blank at $x$ and use the Petz map associated with the target marginal on $xB_x$, with a trace-preserving extension off the support. Exact recovery follows from $I(x:S\setminus B_x|B_x)=0$ for the previously prepared set $S$, as proved above. This uses [the exact quantum Markov structure theorem](https://arxiv.org/abs/quant-ph/0304007).

For truncation, declare the footprint of the gate at $x$ to be the graph ball of radius $j(x)$, padding by identity wires. Keep a gate only when that footprint is in $D$. Every lower-color neighbor then has its own footprint inside it. Hence no required input is ever missing. All color-zero preparations are parallel. Split each of the other colors into 25 slots according to both coordinates modulo five. Different centers in a slot have graph distance at least five, so radius-two footprints are disjoint. This gives one reset, one preparation and at most fifty further layers. Padding is a specified scheduling rule for truncation. Equivalently use a disk closed under taking earlier neighbors, obtained by adding the earlier-neighbor closure of a large disk, and omit the padding for centers in this disk.

After each slot the exact state is the source marginal outside $D$, tensor the target marginal on $S$, tensor blanks on $D\setminus S$. This follows by sequentially applying the marginal recovery just proved to the disjoint gates. At the end every cell at distance greater than two from the complement has been prepared. Any blanks are restricted to a constant-width wall. Each test decomposes into a sum of CMIs on intersections with the three masks. The clique argument kills both nontrivial terms. This proves the claimed layer property, including along the wall. Reverse source and target for the other direction.

## Limits and review response

A partition cutting a cell internally can expose correlations invisible in the entropy function of whole cells. We make no extension to such cuts. The construction replaces the earlier depth-ten claim and requires the stated admissible honeycomb tests. For general nonzero entropy we withdraw the earlier sufficiency assertion based only on isolated local moves. A conditional four-stage argument would also need consistent global intermediate states satisfying the tests, equality of exterior marginals for each replacement and exact target collar marginals before each erasure, excluding trapped sectors. The earlier bounded-ball observation offers no exclusion theorem for larger saddles. We remove that claim and the stronger claims about the information convex from this result.

The script test.py checks the finite geometry, entropy signs and schedule. It does not infer the axioms from numerical data. The remaining physical question is the extension beyond aligned tests and the nonzero-entropy case.

## 4. A quantitative version for imperfect input tests

The sweep also gives a dimension-independent error estimate for a fixed finite mask. Assume the bulk M0 and M1 tests used in Section 2 have errors at most $\delta$ and the required six-site annular CMIs at most $a$. Both constants are in entropy units. For every set $U$ there is a **common** clique functional $F$ such that
$$ |S(U)-F(U)|\le |U|(a+2\delta). $$
Indeed the error of replacing the true entropy increment by $f_x(B)$ is $I(x:E|B)$, at most $\delta$ in the arc cases and at most $a+\delta$ for the split shield. For fixed membership $D$ of the middle neighbor replace the value with both end neighbors present by
$$ f_x(Dl)+f_x(Dr)-f_x(D). $$
The difference is the difference of two CMIs in $[0,\delta]$, by the mixed-difference calculation. Thus this second replacement costs at most $\delta$ even when the middle cell is present. The modified function is affine in the two endpoint indicators at fixed middle indicator. It has precisely the clique form used above. The resulting functional works for every mask at once. For separated $A,C$ this proves
$$ I(A:C|B)\le (2|A|+4|B|+2|C|)(a+2\delta) $$
also after arbitrary whole-cell deletion. This is a local error estimate. At fixed error it gives no system-size-independent approximate circuit theorem.

## 5. Status of earlier arguments

This note replaces the claims of the initial proof in full. The old Theorem 1 is restricted here to the whole-cell setting. The old Theorem 2 would be conditional on exact bidirectional bubbles, compatible saddle and intermediate states, equality of the replacement exteriors, and the target bulk collar marginal on **each** pocket after Layer 3, including absence of any trapped sector. None of these is inferred from an asymptotically transparent bubble. We make no general claim based on that construction. Section 1 gives a bounded-length crossing estimate with the geometric hypotheses made explicit. The proposed large-scale exclusion in the old Theorem 5(a) is withdrawn. Marginal conservation on bounded balls alone does not exclude large saddles or concave walls.


## Reading the layer statement

For P0 choose the complete separating collar as $B$ and the exterior as $A$, for M0 set $B$ empty and leave the intervening cells unobserved, and for M1 keep the prescribed partial collar. In each case the two targets are nonadjacent. The clique cancellation uses precisely that property, including when the collar intersects all three masks simultaneously. The claims concern finite cell unions or consistent limits of their finite exterior tests. We impose no global finite-torus entropy condition.
