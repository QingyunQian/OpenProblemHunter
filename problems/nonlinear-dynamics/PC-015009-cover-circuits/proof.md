# A cover and circuit criterion for compact manifolds admitting minimal maps

## The topological input

Let $M$ be any nonempty compact metrizable space, in particular any of the compact topological manifolds in the question. Choose finite closed covers
$$
 \mathcal K_r=\{K^r_i:i\in I_r\},\qquad r=1,2,\ldots,
$$
each refining the preceding one, with nonempty cells and mesh tending to zero in a compatible metric. For each child choose one containing parent. These covers exist by taking finite closed small-ball covers and successive common refinements by nonempty intersections. No triangulation is needed. Equivalently, require eventual refinement of every finite open cover, by the Lebesgue number lemma and finite small-ball covers. This makes the input purely topological.

Only the following discrete data are used.

* $i\sim_r j$ if $K^r_i\cap K^r_j\ne\varnothing$, including $i=j$.
* $p_{rn}:I_n\to I_r$ is the composite parent map for $r\le n$, with $p_{nn}$ the identity.

Here is one answer to which manifolds admit minimal maps. It is a graph criterion using transfinite deletion. It gives a yes or no for every such topology, with no assumption of a finite running time.

## The tree and the criterion

Build a rooted tree starting at the empty list. At step $k=1,2,\ldots$ append a strictly increasing level $n=n_k\ge k$ and a directed graph $E\subset I_n\times I_n$. Loops are allowed. Retain the extension exactly when it passes all of the following tests.

1. Each vertex has an outgoing edge. If there is a previous level $m=n_{k-1}$, both endpoints of each edge project by $p_{mn}$ to an edge of the previous graph.
2. For every $r\le k$, whenever $uEv$, $u'Ev'$ and $u\sim_n u'$, require
$$
 p_{rn}(v)\sim_r p_{rn}(v').
 \tag{1}
$$
3. Form the enlarged graph $D=\sim_n\,\circ E\circ\,\sim_n$. Explicitly $uDv$ means there are $i,j$ with $u\sim_n i$, $iEj$, $j\sim_n v$. For every $r\le k$ and $b\in I_r$, delete from $D$ all vertices of the set
$$
 S_{r,b}^n=\{u:p_{rn}(u)\sim_r b\}. \tag{2}
$$
The induced graph left over must be acyclic, including absence of self-loops.

Each node test uses finite sets and acyclicity of finite directed graphs. All of the tree is specified by the given contact matrices and parent maps alone.

Starting with the entire tree, simultaneously delete nodes without children, repeat at successor stages and take intersections at limits. Stop at the first unchanged stage. This stage exists at a countable ordinal. Indeed the tree is countable, and distinct strict successor deletions remove distinct nodes, so strict deletion at every countable ordinal is impossible.

**Criterion.** The manifold admits a minimal continuous map if and only if the root remains at stabilization. In particular the answer is independent of all choices of covers and parents. Equivalently, nonexistence is certified by a decreasing countable ordinal rank on the tree, strictly decreasing along every extension.

A surviving root is equivalent to an infinite branch, since every remaining node has a remaining child and no node of an infinite branch can be deleted, by transfinite induction. If the root is deleted all nodes are deleted, and the deletion times give the negative certificate. The classifier is thus an invariant of the topology described without a quantifier over continuous self-maps. The countably branching tree matters. Passing arbitrarily many tests separately, without consistency or a surviving root, is not the assertion.

## Sufficiency and explicit reconstruction

Fix a surviving branch. For its $k$-th graph $E_k$ at level $n=n_k$ form the compact subset
$$
 \Gamma_k=\bigcup_{uE_kv}K^n_u\times K^n_v\ \subset M\times M.
$$
The first rule says that these sets project onto $M$ in the first coordinate and are nested. Thus $\Gamma=\bigcap_k\Gamma_k$ has nonempty compact vertical sections. If $(x,y),(x,y')$ belong to it, then for any $r$ use a graph with $k\ge r$. The two source cells intersect at $x$, so by (1) the two projected target cells intersect. Consequently $d(y,y')\le2\,\operatorname{mesh}(\mathcal K_r)$. Letting $r$ grow gives $y=y'$. The first projection from $\Gamma$ is a continuous bijection from compact to Hausdorff and hence a homeomorphism. The second projection composed with its inverse is a continuous map $f:M\to M$.

Now fix any nonempty open $U$. Choose a point $z\in U$ and a level $r$ so fine that all cells meeting a cell $K^r_b$ containing $z$ lie inside $U$. This follows from the bound by twice the mesh. At any step $k\ge r$ and for any orbit $x_i=f^i(x)$, choose vertices $u_i$ containing $x_i$ at level $n_k$. Then $u_iD u_{i+1}$, since $(x_i,x_{i+1})\in\Gamma_k$ and the witnessing edge cells meet the chosen cells. This is why both endpoint contacts are included. If the orbit avoided $U$, all these vertices would avoid (2), an infinite directed path in a finite acyclic graph. That is impossible. Indeed the first $|I_{n_k}|+1$ orbit points already suffice for a hit. Every orbit therefore meets every nonempty open set, as required.

## Necessity

Suppose $f$ is a minimal continuous map. At every level $n$ draw $iEj$ when $f(K_i^n)$ meets $K_j^n$. These graphs automatically satisfy the first rule under projection to any earlier level. We show that for a fixed $k$ all sufficiently large $n$ pass the two other rules. This permits choosing a single consistent sequence of graphs.

For a fixed coarse $r$ the distances between disjoint coarse cells have a strictly positive minimum if any are disjoint, by finiteness and compactness. With $u,u'$ meeting, witnesses of the two edges in (1) have source distance at most twice the fine mesh. By uniform continuity their images eventually lie closer than the stated positive separation. Their coarse cells must then meet. If no coarse pair is disjoint the test is automatic.

For the circuit condition, fix $r,b$. Take $z\in K^r_b$ and a neighborhood $W$ of $z$ disjoint from every coarse cell disjoint from $K^r_b$. Such a neighborhood exists by finiteness. By minimality the sets $f^{-i}(W)$ for $i\ge0$ cover $M$. Compactness gives an integer $N$ such that every orbit hits $W$ by time $N$.

Suppose the acyclicity test fails for arbitrarily fine levels. Repeating a surviving cycle gives a path of length $N$ avoiding (2) at each such level. Choose any point $x_i^n$ in each path cell, $0\le i\le N$. All lie outside $W$ by construction. If the mesh is $\delta_n$, each consecutive pair has a witness $s$ with
$$
 d(x_i^n,s)\le2\delta_n,\qquad d(x_{i+1}^n,f(s))\le2\delta_n,
$$
by the two contact relations used to define $D$. Pass to a subsequence for the finite tuple in $M^{N+1}$. The limit is an actual orbit segment by continuity, entirely outside $W$, contradicting the choice of $N$. This proves eventual acyclicity. There are only finitely many constraints for $r\le k$, so they hold simultaneously at some level larger than the previous one. This constructs an infinite branch and proves the criterion.

## Interpretation and checks

The construction distinguishes a covering of a prescribed manifold from a partition of a symbolic space. If one followed only a single nested address at each point, overlapping cells could give differing images. Rule (1) forces those images to coincide. If the circuit test used only the raw edges, independent addresses for the intermediate points of an orbit could break the path. The enlargement in rule 3 makes the test valid across all such overlaps.

The accompanying finite checks use the same rules on closed circle arcs. A rational rotation passes a coarse circuit test but fails a finer one, while an identity map already fails the coarse test. These are checks of the finite operations. The proof above settles all levels and does not rely on the checks, on dimension bounds or on an assumed homeomorphism.
