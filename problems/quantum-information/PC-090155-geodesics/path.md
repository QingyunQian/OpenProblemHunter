# Reducing a stretch of multiplicity two

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the notation of [the proof](proof.md). Consider a simple path on $p_0,\ldots,p_l$ of surviving edges of $C_2$ with vertices in $G$. Assume every interior vertex has multiplicity two in $C_1$. We prove that all but boundedly many interior heavy columns can be cleared using boundedly many nearby low sites of $C_2$. Constants do not depend on $l$.

We use the [string calculation from the previous local estimate](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/motion.md#strings-of-single-use-edges). Here the only components we need are those meeting the ends of the path. We spell out the accounting to avoid any independence or basis requirement from the more general result.

## Auxiliary graph

The calculation takes place in $C_1$. Write $V$ for the $l$ path rows and $R$ for their support. Each interior heavy site occurs twice in $V$ and nowhere else in the Z list of $C_1$. The endpoints are boundary sites. Make a graph on the X labels of the heavy sites in the path. Each distinct low site $e$ on the path rows joins two of those labels, by the matching description of a two-heavy row. Its multiplicity $m_e$ counts how many rows of $V$ use it. Its exterior set $F_e$ consists of its Z rows in $C_1$ outside $V$. In particular $m_e=1$ implies $F_e\ne\varnothing$ because every edge under consideration survived the second round.

Mark the at most six labels of the two endpoints as boundary labels. **Every component contains a boundary label.** From any occurrence of a label in a heavy triple, move to the preceding triple, following the common label or the low edge matching it. This reaches the first triple in the same component. All labels occur on some triple.

For a label $x$ let $f_x$ count its occurrences on interior heavy sites. At a nonboundary label the sum of incident multiplicities is even by summing commutation over $V$. The total score is exactly
$$
       2\sum_x f_x-3\sum_e m_e=6(l-1)-6l=-6,
$$
since each path row has two low sites. Take $l\ge1$ throughout.

## Pieces and strings

Keep edges with $m_e\ge2$ and keep all vertices. In a connected piece $D$ let $u$ be the number of vertices, $j$ the number of retained edges and $a$ the number of incident ends of deleted edges. Its contribution before accounting for the deleted edges is
$$
 R_D=2\sum_{x\in D} f_x-3\sum_{e\ {\rm retained\ in}\ D}m_e
     \ \le\ 8u-10j-2a\ \le\ 10-2u-2a.                          \tag{2}
$$
Indeed $\sum f_x\le4u-2j-a$ and $j\ge u-1$. Keep all pieces with a boundary label as junction pieces. Every other piece has even $a\ge2$ by parity and the boundary property.

If $u=1,j=0,a=2$, the label has $f_x=1$ or $2$ and is an ordinary letter of that type. The lower bound follows from occurrence on a triple. For other pieces the only remaining possibility of a strictly positive $R_D$ off the boundary is $u=2,j=1,a=2$, with multiplicity two and all slots used. The two deleted ends then lie on the same vertex by parity. The opposite vertex has three interior heavy sites, forcing the retained edge to have empty exterior set by commutation. At the vertex with the two deleted ends the two exterior sets on those ends are equal. Treat the piece as a formal letter of type 2 and remember that the additional label can reach it by one low edge. The piece has $R_D=2$ instead of 4. All remaining pieces are junction pieces, of nonpositive contribution away from the boundary.

The letters form strings along multiplicity-one edges between junction pieces, with a direct edge allowed as a string of length zero. There is no component made only of letters by the boundary property. At a type 2 letter the two exterior sets are equal and nonempty. At a type 1 letter with distinct exterior sets the remaining slot must be a site off $R$ with Z row set equal to their symmetric difference. These are the hypotheses of the [string bounds and alternating-interval argument](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/motion.md#strings-of-single-use-edges). In that argument all interior heavy sites used at letters have their entire Z incidence in $V$. The relevant row weights are at most four, including exterior rows. Only nonboundary labels are used as letters. Labels at the two ends may agree.

More explicitly the cited bounds give the following facts.

* With $\sigma$ the number of twos minus the number of ones, $\sigma\le3$. Equality forces the two ends to be the same **individual** label.
* The number of equal adjacent letters is $O(1+\max(0,-\sigma))$.
* In any alternating interval of length at least 17, every letter is within bounded low-edge distance of a label having a singleton X column outside $R$. That singleton meets at least two Z rows in $C_1$. Indeed its Z set is the union of two nonempty disjoint exterior sets at consecutive internal twos. The singleton therefore survives the second round. A path to it along the string uses only low sites of the surviving path rows.

## Bounded loss

A string with $a'$ letters uses $a'+1$ multiplicity-one edges. Including their cost, its contribution is $\sigma-3-2f$ where $f$ is the number of formal letters. Budget eight per junction piece touching the boundary and zero per other junction piece and per string. Each difference between the budget and contribution is nonnegative by (2) and the string bounds. Their sum is at most $8\cdot6+6=54$.

Equation (2) bounds the total size of junction pieces with positive loss or boundary labels. Each other junction piece has bounded size and must touch a positive-loss string. Otherwise every incident string comes back to its starting label and the component misses the boundary, a contradiction. Thus there are only boundedly many junction vertices, strings, formal letters and equal adjacencies. Splitting at equal adjacencies leaves only boundedly many short alternating intervals. Apart from boundedly many labels, each label can consequently be expressed as a sum of a bounded number of low X columns in $C_2$. Take the low-edge path to the singleton and add the singleton to obtain the unit vector at the starting label.

Each exceptional label occurs on at most four heavy sites. All but boundedly many interior heavy columns can now be expressed by adding the three such unit expressions. Their paths have bounded length in the original incidence graph. This proves the estimate used in [§4](proof.md#4-from-junctions-to-distance).
