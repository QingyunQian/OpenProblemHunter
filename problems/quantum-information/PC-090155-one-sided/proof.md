# Square-root distance with a restriction on just one CSS family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Results

All codes are on qubits with $k>0$. We use the ordinary minimum distance $d$. A check list generates the stabilizer and may be dependent. A family of supports is **linear** if two different members intersect in at most one position. Use one copy of each check.

**Theorem 1.** If a CSS code has X and Z generating lists of weights at most four and the X family is linear, then $d^2=O(n)$ with an absolute constant. The Z family may have arbitrary overlaps. The types can be exchanged.

We prove a quantitative version. Let $L$ have the physical positions as vertices, adjacent when contained in a common given check of either type. In a graph power $L^R$ distinct vertices are joined at distance at most $R$ in $L$. For a set $D$ define
$$
             \Phi_R(D)=\sum_{B\in\operatorname{comp}(L^R[D])}|B|^2 .
$$
The power is taken before inducing on $D$.

**Theorem 2.** For CSS lists of weights at most eight put in $D$ the following positions.

* All common positions of any two X checks having at least two positions in common.
* The full supports of all checks of either type of weight greater than four.

There are absolute constants $R,C$ such that
$$
                    d^2\le C\big(n+\Phi_R(D)\big).                \tag{1}
$$
In particular $|D|=O(\sqrt n)$ suffices for square-root distance, as do bounded component sizes in $L^R[D]$ with arbitrarily many components. Theorem 1 is the case $D=\varnothing$.

**Corollary 3.** For a general Pauli list of weight at most four, let $D$ consist of the sites using all three nonidentity axes and the sites of nonidentity agreement for pairs of rows agreeing on at least two nonidentity factors. Then (1) holds with possibly different absolute constants. The proof is at the end. These results leave open [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155) with no conditions.

## 1. Bounded incidence and a list closed under short dependencies

We prove Theorem 2. Assume $d>8$, as smaller distances are immediate. Write $A(p)$ for the X rows at $p$, identified also with the corresponding binary column. Define $B(p)$ using the Z rows, specifying the list when necessary. All sums use the binary field.

Remove the tensor factors fixed by one-site stabilizers, projecting all rows off them. This preserves $k,d$. Indeed one can clear these sites using the one-site stabilizers and strip off the fixed factors. A site missing one type would itself support a commuting Pauli and hence a one-site stabilizer. Thus all remaining sites have both types. Denote the projected lists by $X_*,Z_*$.

A minimal dependency is a nonempty set of columns summing to zero with no nonempty proper such subset. Every zero sum splits into disjoint minimal dependencies. Every dependency of size at most eight on the Z columns is an X stabilizer, and conversely with types exchanged, by distance.

* Split each $X_*$ row into minimal dependencies on $Z_*$ and keep an independent spanning sublist of these pieces as X rows. Thus each X support is a subset of an original support, with pieces of any one original disjoint.
* Use as Z rows **all** minimal dependencies of size at most four on these X columns, plus any larger minimal pieces needed by splitting $Z_*$. Discard duplicates.

Call the resulting lists $C_0$. They generate the same stabilizer. Minimality uses only the opposite row span. Each type now has bounded incidence. For instance to enumerate minimal Z dependencies containing $p$, begin with $p$ and take the first violated X equation in a fixed order. Branch by adjoining one further site in that equation. There are at most seven choices. Any desired minimal support can be reached by some such choices since every proper nonempty subset violates an equation and the whole support satisfies it. Stop at a dependency or at size eight. The same argument applies to the X pieces using $Z_*$. This bound requires no column bound at input.

Let $H$ be site adjacency from $C_0$ as $L$ was from the original lists. Its degree is bounded. Every edge has endpoints at distance at most seven in $L$. In fact the support of a minimal Z dependency is connected by shared X labels, since any disconnected part would be a dependency. All X rows remain within original checks. Retain $D_0=D\cap V(H)$. In $C_0$ every overweight row and every pairwise X overlap of size at least two is supported, respectively has its entire intersection, in $D_0$. Nothing is required about the degree of $L$.

Call a site heavy if $|A(p)|\ge3$, and low otherwise. Away from $D_0$, a site shares at most one X label with any other site. Each incident Z row needs a distinct partner there for every X label by commutation. Thus a heavy site there has exactly three labels, and each incident Z row consists of it and three partners matching the three different labels. In a region disjoint from $D_0$ any Z row through at least two heavy sites has one of two forms.

* **E** has two heavy endpoints sharing a label. The other two sites each match one remaining label at one end to one remaining label at the other, with no further labels.
* **K** has four heavy sites with six distinct pair labels. Indeed if three are heavy, the fourth meets each on a different label and so is heavy. A repeated pair label on disjoint pairs is impossible since every heavy site must use three different labels on its three partners.

## 2. Shortening at a connected family of rows

Color the heavy sites of $C_0$ so that two on any common Z row have different colors. Boundedly many colors suffice. Process each color once. At each site $r$ of that color consider the current Z rows through it, joining two when they share **another** site. If the family is nonempty, all those rows have weight at most four, and this graph is connected, select $r$ for deletion. Delete all selected sites of the color together. Project X rows and discard all Z rows touching deleted sites. Keep X row indices even if rows become dependent or equal. In particular X label sets on surviving sites never change. After the color pass write $C_1$ for the lists.

Here is the pivot argument. Throughout these operations every original minimal Z dependency of size at most four on the surviving sites is present. This is true initially and persists by restriction, since the X columns at surviving sites are unchanged. Two joined rows at $r$ have sum of weight at most four avoiding $r$. It avoids every other pivot of this color too. Split the sum into minimal dependencies on these sites. All are retained rows. Thus modulo retained rows just **one** row through $r$ is needed, by connectivity. The chosen rows, one per pivot, give an identity on the pivot columns.

Finally, in $C_1$ delete every Z row with a site of Z incidence one, choosing one such site as pivot per deleted row. Delete only the chosen sites and project X rows as before. Call the resulting lists $C_2$. The same identity holds. In particular every site in a surviving Z row has at least two incidences in $C_1$. A site of $C_1$ with at least two incidences survives as a column whether or not its rows survive.

At each step the Z rank drops by the number of pivots. The X rank stays fixed since an X stabilizer supported only on pivots must vanish by the identity. Thus $k$ stays fixed. Z logicals lift by zero extension and remain nontrivial by the identity. X logicals extend uniquely to satisfy the chosen rows and remain nontrivial by projection. Bounded incidence makes the weight increase at most a constant factor per step. Since there are boundedly many steps and CSS distance is the minimum of the two pure distances, $d\le O(1)d(C_2)$.

## 3. A path estimate

Let $G$ have the surviving heavy sites as vertices. Put a clique on the heavy sites of each $C_2$ Z row and ignore parallel edges. Then $G$ is a subgraph of $H$. Use distances in the fixed $H$ even for sites used in earlier lists.

**Path lemma.** There are absolute constants $a,b$ with the following property. On any shortest path in $G$ all of whose vertices are at $H$ distance greater than 30 from $D_0$,

1. at most $b$ vertices have degree at least three in $G$,
2. at most $b$ vertices $p$ fail to have $A(p)$ in the span of the columns at surviving low sites within $H$ distance $a$ of $p$.

See [the proof of the path lemma](paths.md) and [the final projection argument](projection.md). The separation from $D_0$ ensures the usual four-site rules even on the exterior rows used there. In particular every site on a path row lies one step from the path, all X partners of path labels are within one step, and sites of an exterior Z row through an extra are within two. All uses of row supports and their intersections in these arguments are within ten steps. The numerical margin of 30 is for convenience.

## 4. From paths to the cluster bound

Mark a heavy vertex exactly when the column expression in part 2 fails. There is an absolute $M$ such that any $G$ ball, of any radius, lying entirely at $H$ distance greater than 30 from $D_0$ contains at most $M$ marked vertices. Indeed take a breadth-first tree from its center. Each root-to-leaf path is shortest in $G$. Every branching vertex except possibly the root has graph degree at least three. With maximum degree bounded by $\Delta$ (increase it to at least two), there are at most $\Delta^{b+1}$ leaves. Each root-to-leaf path has at most $b$ marks. Take $M=(b+1)\Delta^{b+1}$.

Partition the marked vertices into the components of their induced graph in $G$. A component of size greater than $M$ has **every** vertex within $H$ distance $l=M+30$ of $D_0$. Otherwise its radius-$M$ ball in $G$ would be far from $D_0$ yet contain at least $M+1$ marked vertices, by following the component from that vertex. Assign each vertex of these large components to one such nearby defect. Each defect receives at most a constant number, by bounded degree of $H$. Adjacent marked vertices in a large component have assigned defects within distance $2l+1$ in $H$, hence within $R=7(2l+1)$ in $L$. Consequently each large component is assigned within just one cluster of $L^R[D]$. If the marked components have sizes $m_i$, we have
$$
                  \sum_i m_i^2=O(n+\Phi_R(D)).
$$
Indeed small components cost at most $Mn$ and the total mass charged to a cluster is at most a constant times its size.

For each unmarked heavy target add the corresponding low columns to it in the X matrix to clear it. Use the inverse transpose on Z. Sources and targets are disjoint, so the column transformation is its own inverse. Bounded degree and the fixed radius $a$ bound both the number of sources per target and the reuse of each source. Both maps and inverses have bounded row and column weights. They preserve commutation, logical dimension and pure logicals under the respective maps, distorting distance by at most a constant factor. Check weights stay bounded. All heavy columns of the **Z** matrix remain unchanged.

Thus outside the marked blocks every X column has weight at most two. Each transformed Z row hits at most one block by the definition of $G$. Apply [Zhang and Cui, Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) with the transformed constant weight bound. It gives squared distance $O(n+\sum_i r_i^2)$ with $r_i$ the Z column rank on the block, at most $m_i$. Undoing the transformations proves (1).

## 5. General Pauli lists

Again suppose $d>8$. To avoid any assumption on the original incidence, split each generator into minimal commuting subwords, meaning restrictions to nonempty subsets of its positions which commute with every original generator and are minimal for that property. Successive disjoint splitting works by additivity. Each piece belongs to the stabilizer modulo phase by distance. Retain an independent spanning sublist. Its degree is bounded by the same violated-equation search, starting with one of three letters and each time adding an anticommuting letter at a new position in a violated original generator. There are at most six choices at a step and at most three steps. No new triple-axis site or pair of agreements is introduced, since pieces of one row have disjoint supports.

Choose local axes sending all used letters into X and Z wherever possible. In binary symplectic notation let the rows be $(P\mid Q)$. Take the CSS double with X rows $[P\mid Q]$ and Z rows $[Q\mid P]$. Commutation follows from the symplectic equations, each rank is $n-k$, the length is $2n$, and the double encodes $2k$. A pure X logical gives an original logical by reading the two halves in order, and a pure Z logical by reading them in reverse order. Pauli weight is at most the binary weight, so the doubled distance is at least $d$.

The doubled weights are at most eight. A doubled row of weight above four must project to a piece containing a triple-axis site of the original list. Two X rows sharing two positions either come from pieces touching a triple-axis site, or those positions project to two original nonidentity agreements. Assign each doubled defect to an original defect on the corresponding piece, at distance at most one in $L$. The bounded degree of the split list bounds how many are assigned to a single defect, even when $L$ has unbounded degree. Each edge of doubled site adjacency projects to distance at most one in $L$. Therefore a doubled cluster at radius $R$ is assigned within one original cluster at radius $R+2$. Summing squares as in §4 and applying Theorem 2 proves Corollary 3.
