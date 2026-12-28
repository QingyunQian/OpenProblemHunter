# Square-root distance with trivalent sites in both check matrices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Theorem

Let a CSS qubit code with $k>0$ admit a presentation with all check weights at most four. Suppose

1. two distinct X rows overlap in at most one qubit, and the same holds for Z rows,
2. each Z row contains at most two sites of X incidence at least three.

Then $d=O(\sqrt n)$ with an absolute constant. The roles can be interchanged globally. No independence of the rows, lower incidence bound or limitation on the number of $(3,3)$ sites is assumed. In hypergraph terminology each of the two families of row supports is linear.

This is a partial result for [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155). The [smaller-incidence bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/12160) allows arbitrary overlaps but would charge once for each $(3,3)$ site. Here the new step bounds the number of relevant degree-three vertices **per connected component** using shortest paths. We then reduce long stretches of degree two using a path case of [the earlier counting proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/motion.md). We give details of that application because the present check lists can be dependent.

## 1. Two elementary operations

All vector spaces are over $\mathbb F_2$. Write $A(p),B(p)$ for the X and Z row labels containing a site $p$, also viewed as binary columns. We can assume $d>1$. If a type is absent at a site, a single-site Pauli commutes with all checks and is a stabilizer. Remove that fixed tensor factor, projecting the rows and keeping the original row indices even if some rows become empty. This preserves the code dimension in logical qubits and its distance. Both incidences at every remaining site are between one and three. Indeed a Z row through $p$ must meet every X row through $p$ again. These further intersections are disjoint by hypothesis 1. The reverse argument uses an X row.

A shortening operation will be used twice. Choose some Z rows with a site of Z incidence one and choose one such site per selected row. Delete the rows and the chosen pivot sites, projecting the X rows. The Z rows kept are unchanged. The pivot submatrix is the identity with zeros on unselected rows. Hence the Z rank drops by the number of pivots. An X stabilizer supported only on the pivots would violate a selected check unless zero, so the X rank is unchanged. The new code has the same $k$. A new Z logical lifts by zero, with nontriviality by the pivot identity. A new X logical lifts uniquely by satisfying the selected rows, staying nontrivial by projection. Every retained coordinate meets at most three selected rows. Thus $d_{\rm before}\le4d_{\rm after}$. These statements allow redundant checks.

A column operation will be used at the end. Call sites of X incidence three heavy and other sites low. The X incidence of a retained site does not change under shortening. If a heavy column is the sum of boundedly many surviving low columns from within bounded incidence distance, add those low columns to it to clear it. Do this simultaneously on any such targets. Use the inverse transpose change on Z. The transformation on X is the identity plus a matrix squaring to zero because sources are low and targets heavy. By bounded incidence every low site is used a bounded number of times. Both transformations and their inverses have bounded row and column weights. Consequently they preserve $k$, scale the distances by at most a constant in either direction, and leave Z row weights bounded. In particular **all heavy Z columns stay unchanged**. A low X column stays low. Incidence distances here may be measured before either shortening.

## 2. The graph and two rounds of shortening

At a heavy site $p$ on a Z row, the three X labels of $p$ must each meet a different one of the three other sites of that row. Thus that row has weight four. If it also contains a heavy site $q$, these two sites share exactly one X label. The two remaining sites are low by hypothesis 2. Each joins one of the two other labels of $p$ to one of the two other labels of $q$. Indeed each meets a label of each triple by the preceding argument. These two labels are distinct since the shared label already met its partner. Each such low site therefore has X incidence two.

Represent a Z row with two heavy sites by an edge between them. There are no parallel edges by hypothesis 1. On an edge the common label continues unchanged while the other two labels are matched by the two low sites. In a Z row with a single heavy site, its X column is the sum of the other three low columns by commutation.

* In the **first round**, shorten every Z row containing a heavy site of Z incidence one, choosing such a heavy site as pivot. Denote the resulting list by $C_1$. Every edge remaining here had endpoints of original Z incidence at least two. A heavy site of original Z incidence one that was spared is now isolated.
* In the **second round**, shorten every two-heavy Z row of $C_1$ containing a low site of Z incidence one in $C_1$, choosing such a low site as pivot. Call the result $C_2$. Each low site on an edge remaining in $C_2$ had Z incidence at least two in $C_1$. Single-heavy rows of $C_1$ are untouched. A site in such a row cannot be a second-round pivot.

Set aside all heavy sites in single-heavy rows of $C_1$ and their neighbors on edges **retained in $C_2$**. Their columns can be cleared using at most five low sites of $C_2$, by adding respectively a single row or that row and a neighboring edge. Here and below this means an identity among the X columns, obtained from commutation with those Z rows.

Let $G$ be the graph of **all edges of $C_1$** on the remaining heavy vertices, taking the induced subgraph. Isolated vertices are harmless. We deliberately keep edges of $G$ even if their Z rows will be deleted in round two. For a vertex in $G$, call its Z incidence in $C_1$ its multiplicity. All its incident rows there are edges, possibly to vertices set aside. Call a vertex of multiplicity three a junction. These include every vertex of degree three in $G$.

## 3. Shortest paths have few junctions

We prove that every connected component of $G$ has a bounded number of junctions. We work before any column operations. A label has at most four occupied sites. The arguments involving original rows use the list immediately before the first round.

Take a shortest path $p_0,\ldots,p_m$ in $G$. Its subpaths are shortest as well. Write $A_i=A(p_i)$. Call $i,j$ a repetition if $j-i\ge3$ and $A_i\cap A_j\ne\varnothing$.

**Propagation.** Suppose $0<i<j<m$ is a repetition, with common label $x$. Neither position is a junction. Moreover repetitions propagate out to at least one end of the path.

Indeed the two incident path edges at $p_i$ require two distinct additional sites of $x$ by Z linearity. Neither can be $p_j$. The same holds at $p_j$, so the two pairs of required sites coincide. Both are low, since the two pairs of path edges here have disjoint sets of heavy endpoints. This uses all four slots of $x$. A third edge at $p_i$ would have to contain $p_j$, because it must use a different partner and the two low sites are already used. This would give a chord in $G$. The same holds at $p_j$.

Each of the two low sites thus matches a path edge at $p_i$ to one at $p_j$. Its second X label is common to the corresponding neighboring vertices. If the left edge matches the left edge, we get repetitions at $i-1,j-1$ and $i+1,j+1$. Iterate in the two directions separately. The shared low site on the incoming edges forces the same pairing at the new interior pair. This excludes junctions at all positions from 1 through $i$ and from $j$ through $m-1$. In the other pairing we obtain $i-1,j+1$. Again the shared incoming low site forces the pairing at each successive interior pair. Iteration excludes junctions on one full side, either from 1 through $i$ or from $j$ through $m-1$, depending on which end is reached first. This proves the propagation assertion.

**A junction forces a nearby repetition.** Let $6\le t\le m-6$ and suppose $p_t$ is a junction. We claim there is a repetition with both indices in $[t-6,t+6]$. Temporarily use local indices with $p_t$ denoted by $p_0$. Assume the contrary.

First consider a label common to two consecutive path vertices in the interior of this window. Take its maximal run along the path. Whenever both adjacent positions outside the run are present in the window, this run has length exactly two and the label has no other heavy site. In fact a run has at most three vertices under the no-repetition assumption. On both edges leaving the run, the label has a low partner site. If these two sites coincided, the other label there would occur at the two outside positions, at distance at least three. So they are distinct. The four slots then allow only the two consecutive heavy sites and these two low sites. In the applications below the consecutive pair lies within indices $[-3,3]$, so both outside positions are available.

Let $a,b$ be the labels shared by $p_0$ with $p_{-1},p_1$ respectively. They are distinct by the run argument. Call the third label $c$. Let $r$ be the other neighbor of $p_0$ in the edge graph of $C_1$. It may have been set aside. It is off the path, since otherwise there would be a chord or a repeated edge.

The Z edge from $p_0$ to $r$ has to use the remaining partner of $a$ at $p_0$. The previous paragraph identifies it as the low site on the edge from $p_{-2}$ to $p_{-1}$ matching some $a'\in A_{-2}$ to $a$. Indeed the low site on the edge from $p_0$ to $p_1$ cannot be used again at $p_0$ by Z linearity. Likewise the partner of $b$ on the edge to $r$ is the low site on the edge from $p_1$ to $p_2$ matching $b$ to some $b'\in A_2$. Thus
$$
                     A(r)=\{a',c,b'\}.                         \tag{1}
$$
Here $c$ is shared directly with $p_0$. Both low sites of this side edge occur also on other $C_1$ edges. The side edge survives in $C_2$. Since $p_0$ was not set aside, $r$ does not lie in a single-heavy row of $C_1$.

The original Z incidence of $r$ was at least two. Consider any other **original** Z row through $r$. If it has just one heavy site, it survives in $C_1$ because $r$ was not a leaf, a contradiction. It is therefore a two-heavy row. Its shared X label cannot be $c$, which has used its slots at $p_0,r$ and the two low sites of the path edges at $p_0$. Suppose the shared label is $a'$, the other case being symmetric. This label already occurs at $p_{-2},r$ and the low site joining it to $a$. Its remaining slot must meet the edge from $p_{-3}$ to $p_{-2}$. That slot is low. Otherwise $a'$ would be shared by $p_{-3},p_{-2}$ with a third heavy site $r$, contrary to the run argument. Hence the new edge must join $r$ directly to $p_{-2}$.

This edge is in $C_1$, as its endpoints both had original Z incidence at least two. The vertex $p_{-2}$ is now a junction with the same side neighbor $r$. Apply the argument giving (1) at $p_{-2}$. It forces a label from $A_{-4}$ to occur at $r$. Among the three labels in (1), $c$ and $b'$ would give repetitions with positions 0 and 2. The label $a'$ cannot occur at $p_{-4}$ either, since its only heavy sites are $p_{-2},r$. This contradiction proves the claim.

**Counting.** If a path had three junctions at least seven apart from one another and all at distance at least seven from the ends, apply the claim to the middle one. The two indices of the repetition are interior and lie strictly between the other junctions. Propagation excludes at least one of those two junctions. Hence a shortest path contains only boundedly many junctions. For example the first and last seven positions contribute at most 14 and the remaining junction indices are covered by at most two intervals of seven consecutive positions by greedy selection.

To pass from paths to the whole component, observe that every nonjunction has graph degree at most two. Connect junctions that can be joined without an intervening junction. This auxiliary graph on the junctions is connected when nonempty and has maximum degree three. A shortest path in $G$ between any two of its vertices gives a walk of bounded length in this auxiliary graph. Its diameter and therefore its order are bounded. This proves the assertion of §3.

## 4. From junctions to distance

The [path estimate](path.md) gives an absolute $K$ with the following consequence. Consider a simple path of surviving edges of $C_2$ between vertices of $G$, all interior vertices of multiplicity two in $C_1$. Apart from at most $K$ positions, its interior X columns are sums of at most $K$ surviving low columns within bounded incidence distance. The distinction between the two lists ensures that low sites used in the proof survive.

Clear the sites set aside in §2 and all heavy sites admitting the indicated local sums, by one shear as in §1. Mark the remaining heavy columns. Join marked sites that occur on a common remaining Z row. Their Z columns did not change, so the resulting graph is a subgraph of $G$ using only surviving edges. In each component there are at most a bounded number of junctions by §3. Any simple path splits at those junctions into a bounded number of stretches covered by the path estimate. Each stretch has bounded length since all its interior sites are marked. Thus the components have bounded diameter and maximum degree three, hence bounded size.

Every other X column has weight at most two. Every Z row meets marked sites from at most one component. The [bounded-block theorem of Zhang and Cui, Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) gives distance squared $O(n+\sum_i r_i^2)$ where $r_i$ is the rank of the Z columns in one marked component. The sum of squares is $O(n)$ because the component sizes are bounded and disjoint. Alternatively use [one-sided elimination](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/weighted.md) with unit costs. Undoing the shear and both shortenings costs only an absolute factor. This proves the theorem.
