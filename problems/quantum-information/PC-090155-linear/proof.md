# A square-root distance bound for linear CSS check families

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

Let a qubit CSS code encode at least one qubit. Suppose it has a list of pure X and pure Z checks of weights at most four in which any two different X checks meet at most once, and likewise any two different Z checks. Then
$$
                              d^2=O(n)
$$
with an absolute constant. The lists may be dependent. Here linearity refers to the two hypergraphs of supports. There is no restriction on the number of sites with both incidences three, or on how they occur together in a check.

This extends [#12175](https://github.com/OpenRSI-Foundation/physics-commons/issues/12175) by removing its second hypothesis. The new issue is a row giving a clique of order four in the graph below. We bound how often such rows and vertices of degree three can occur on shortest paths, including when a shortening step deletes some of the cliques.

## Lists and graphs

We work over the binary field. Write $A(p),B(p)$ for the X and Z labels of a site, viewed also as columns. Assume $d>1$. At a site missing one type, a single-site Pauli commutes with the checks and must be a stabilizer. Delete the fixed factor by projecting all rows, retaining row indices. This preserves $k,d$. At each remaining site both incidences lie between one and three. Indeed any Z row through it needs a different further site for each incident X label by X linearity and commutation. Interchange X and Z for the other bound. Call this list $C_0$.

An X incidence of three makes a site **heavy**. Other sites are **low**. A Z row through a heavy site has weight four. Each other site on it shares exactly one X label with the heavy site, with three different labels used. Any two sites share at most one X label. In particular a row with at least two heavy sites has one of two forms.

* **E** has two heavy sites. They share one label. Each of the two low sites matches one remaining label of one heavy site to one remaining label of the other. It has exactly these two labels.
* **K** has four heavy sites. Their six pairs share six distinct labels. Indeed if three sites are heavy the fourth must meet each on a different label. The three pair labels on each heavy site are distinct, and one label on two disjoint pairs would violate this rule.

Apply the following two shortenings, in order.

1. Delete all Z rows containing a **heavy** site of Z incidence one in $C_0$, with one such site as pivot per deleted row. Call the resulting list $C_1$.
2. Delete all Z rows containing **any** site of Z incidence one in $C_1$, with one such site as pivot per deleted row. Call the resulting list $C_2$.

In each operation delete the pivot columns and project the X rows. All surviving Z rows are unchanged. The X labels on a surviving site never change. The Z rank drops by exactly the number of deleted rows by the identity submatrix on pivots. No nonzero X stabilizer is supported on those pivots alone, so the X rank is preserved. Z logicals lift by zero, with nontriviality by the same identity. X logicals lift uniquely to satisfy the deleted rows and stay nontrivial by projection. Each surviving site touches at most three deleted rows, so $k$ is preserved and $d_{\rm before}\le 4d_{\rm after}$ at each step. In particular every site of a $C_2$ row has at least two incidences in $C_1$.

Use two simple graphs on heavy sites, allowing isolated vertices.

* $G$ uses every E and K row of $C_2$, placing an edge or a four-clique respectively.
* $J$ uses just the E rows of $C_1$, placing an edge for each.

Z linearity ensures uniqueness of the row witnessing each edge. The maximum degrees are nine and three. A **junction** is a heavy site of Z incidence three in $C_1$, even if the third row will disappear. We will need both graphs because a disappearing E row can shorten paths in $J$.

## Shortest paths

Write $p_0,\ldots,p_m$ for a shortest path in either graph, $T_i$ for its row between $p_i,p_{i+1}$, and $A_i=A(p_i)$. Each row has two further sites called its extras. No heavy extra is a path vertex, since it would give a chord or repeat an edge. Consecutive rows are distinct and meet only at the common path vertex. In $G$, two nonconsecutive path rows cannot share a heavy site. Indeed a shared site on $T_i,T_j$ for $j\ge i+2$ gives a path of length at most two between $p_i,p_{j+1}$. In $J$ all extras are low.

The following local results are proved in [windows.md](windows.md) and [cliques.md](cliques.md). The first two apply in both graphs, with the qualifications shown.

1. In the index interval $[4,m-4]$, mark every position sharing an X label with another position of that interval at separation at least three. The marked set is a union of boundedly many intervals. Both path rows at each marked position are E. In $J$ no marked position has graph degree three. In $G$ a marked junction must have **all three** of its $C_1$ rows of type E.
2. In a consecutive unmarked interval, away from a constant number of positions at each end, no junction occurs. In $J$ it suffices to exclude vertices of graph degree three.
3. In $G$ only boundedly many K rows occur within each such unmarked interval. The proof projects onto the path labels and then controls the labels lost by projection using the four-site limit on each X row.

Here and below all bounded quantities are independent of the code and of the path. Empty and short intervals can be included in the constant terms.

First apply 1 and 2 in $J$. Every shortest path has boundedly many degree-three vertices. Consequently each component has boundedly many such vertices. In general, in a graph of bounded degree connect the vertices of degree at least three when joined by a path without other such vertices. In each component the resulting graph is connected when nonempty and still of bounded degree, by following the at most two choices of direction at vertices of degree two, with the incoming edge already fixed. Its diameter is bounded if every shortest path in the original graph has boundedly many such vertices. The size bound follows by counting a ball.

Now use 1–3 in $G$. Each shortest path has boundedly many K rows. Split at those rows. Every remaining E stretch lies in one component of $J$. By 1 every marked junction in it is a degree-three vertex of $J$. There are boundedly many such vertices per stretch by the preceding paragraph. By 2 there are boundedly many other junctions in the path. Thus every shortest path in $G$ has boundedly many junctions and K rows.

An interior vertex of graph degree at least three in $G$ must be a junction or touch a K row of the path. Indeed if both path rows are E, any further neighbor requires a third row. Apply the same ball argument to $G$. Each component has boundedly many vertices of degree at least three and hence boundedly many K rows, because every vertex of a K row has degree at least three. We will also use the following slight strengthening. In each component there are boundedly many **degree-two** vertices which are junctions in $C_1$. To see this, remove the vertices of degree at least three. Boundedly many paths or cycles remain, since the original degree is bounded. Each nontrivial such stretch uses only E rows. A junction on its interior may have a disappearing third row. Equivalently one can bound these vertices directly by covering the component by boundedly many shortest paths, as detailed next.

For that covering, split the paths and cycles just obtained into subpaths of length at most half the length of the respective path or cycle, allowing singletons. These are shortest also in the original graph. An alternative route would have to exit the stretch by one end and enter at the other because all interior vertices have degree two. It would therefore have to use at least the complementary length. A whole cycle component has the same property. Include the removed vertices as singleton paths. This proves the strengthening using the shortest-path bound on junctions, and also bounds the number of all junctions in each component.

## Finishing the distance estimate

Use the [path estimate of #12175](https://github.com/QingyunQian/OpenProblemHunter/blob/21fd12832b4a0da23e17971f5acb18fb913ad522/problems/quantum-information/PC-090155-geodesics/path.md) on any simple E path of $C_2$ with interior sites of Z incidence two in $C_1$. Except for boundedly many interior sites, the X columns are sums of boundedly many nearby low X columns surviving in $C_2$. To specify why it applies here, the calculation takes just the path rows as $V$. Their two extras are low pairs. Interior heavy sites have all Z incidence in $V$ within $C_1$. Each extra used just once has another row in $C_1$. The proof uses only commutation and weight at most four on exterior rows, allowing arbitrary other heavy sites there. Its extra low singletons have at least two incidences in $C_1$ and survive our second shortening. Its endpoint labels account for the entire boundary. These are all the hypotheses used in that calculation, which does not require independence.

Delete from consideration the boundedly many junctions and sites of K rows in each component of $G$. Boundedly many paths or cycles remain and every edge on them is E. Cut a cycle once, and include isolated vertices as exceptions. The path estimate shows that all except boundedly many heavy columns per original component can be cleared by the indicated low sums.

Clear these columns together by adding the low columns to the heavy targets on the X side. Apply the inverse transpose on Z. The shear is its own inverse since the sources and targets are disjoint. Bounded incidence and bounded path length in the incidence graph give bounded reuse of each source. Both transformations have bounded row and column weights. Thus $k$ is preserved, distances scale by at most a constant and Z rows stay bounded in weight. All heavy Z columns stay unchanged. The uncleared heavy sites in each component form one bounded block, and each Z row meets at most one block. All other X columns have weight at most two.

The [one-sided block estimate with unit costs](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/weighted.md) gives $d^2=O(n)$ for this last presentation. It eliminates a basis of the marked Z columns per block and uses the graph ball bound for the unmarked columns. Undo the shear and the two shortenings to finish.

## A Pauli consequence

The same bound holds for a weight-at-most-four Pauli generating list using at most two nonidentity axes per site in which any two rows agree on a nonidentity factor in at most one position. Change axes locally to use only X and Z, and write the binary rows as $(P\mid Q)$. In the CSS double the two check matrices are $[P\mid Q]$ and $[Q\mid P]$. They commute by the original symplectic equations, each row still has weight at most four, and same-type overlap counts agreements. The double encodes $2k$ qubits. A pure logical of either type gives an original logical by reading its two halves in the appropriate order, of Pauli weight at most its binary weight. This proves the consequence.
