# A CSS case with unbounded incidence on the low-weight X side

The [track proof](revisits.md) gives $d=O(\sqrt n)$ in the following pure CSS setting. Suppose $k>0$ and both check weights are at most four. Write $A(p),B(p)$ for the X and Z row sets of each site.

* If $|A(p)|\ge3$, require $|B(p)|\le2$, and if $|B(p)|=2$ in this case require $|A(p)|=3$.
* On each Z row require at most two sites of pattern $(|A|,|B|)=(3,2)$.

There is no overlap restriction on X rows. As a special case, when no two X rows meet more than once this overlap bound already implies $|A(p)|\le3$ at every site on a Z row. In fact every X row at $p$ must meet another site on that Z row, and the other sites for different X rows must be distinct.

Use the original CSS matrices. Mark the X columns with $|A|>2$ and $|B|\le1$. Also mark sites with $|A|=2$ and $|B|=1$. Use the sites with $|A|=2,|B|\ge2$ as the graph $G$ and those with $|A|=1$ as units. Reduce type $(3,2)$ columns by a unit or a short pair as in seams.md. Mark those unresolved. At every Z row having a marked unit Z column choose one such column as pivot, adding to it on the X side all the unresolved type $(3,2)$ columns incident to the row. The pivot is never a source. This leaves the unresolved Z columns with those endpoints removed as in all311.md. All operations are bounded both ways by the same source-use arguments. An arbitrarily high X column only occurs as an untouched column or a pivot target.

Along a simple path of surviving edges each interior Z vertex sees two triples, and its remaining sites can only be low columns. A unit cannot supply a changed label by preprocessing. Thus we obtain precisely the track walks, with the two X rows of a step as its endpoint labels and the remaining Z rows besides the focal vertex as its nonempty auxiliary set. No step site can be on the path. All simple-string arguments use only that the auxiliary set is nonempty, with no size bound. At the transverse sites in the alternating obstruction the auxiliary rows automatically have the common Z label. A singleton X incidence there would have supplied a unit.

The only change needed in revisits.md is that a step site can be traversed more than three times. Let $c$ count the edges with at least three traversals. Then $2t\ge s+2b+3c$. For $c=0$ use the previous proof. For $c\ge1$ the attaching vertex has at most $b$ chains. Including string charges the score is bounded by
$$
8-2(s+b+c)-3\left\lceil(s+2b+3c)/2\right\rceil+3b+s+\lfloor s/2\rfloor.
$$
For $c\ge2$ this is at most $8-2s-2b-13c/2<0$. For $c=1$ and $s+b\ge1$ the same upper bound is strictly negative. For $c=1,s=b=0$ the integer expression is zero. Such a vertex has degree one and its neighbor cannot be simple, since their edge is traversed at least three times. Unless the entire component consists of just the two vertices, each such zero-budget vertex is adjacent to an exceptional or negative-budget junction, which has at most four neighbors. The count of zero-budget vertices is therefore bounded as well. Once the graph size is bounded, the number of path positions is bounded by four times its vertex count, regardless of how many visits intermediate tokens make.

This proves the same square-root conclusion in the CSS setting, with no normalization or shortening step and no use of a bounded Z column degree at the movement sites.
