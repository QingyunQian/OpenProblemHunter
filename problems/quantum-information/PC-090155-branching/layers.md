# From a local estimate on the heavy columns to the CSS distance bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We give the reduction, including all effects of open boundaries. The combinatorial estimate used below is proved separately. All graphs and simultaneous changes of coordinates are binary. For CSS input with $k>0$ and check weights at most four, write $A(p),B(p)$ for the X and Z row sets at coordinate $p$. Assume both incidences are bounded by $M$ and that $\min\{|A|,|B|\}\le2$. We may take $M=39$ after [normalization](normalization.md), so constants depending on $M$ are suppressed.

Call a site with $|A|\ge3$ and $|B|=2$ heavy. These sites form the edges $W$ of a multigraph on the Z rows. Call every other site with $|A|\le2, |B|\ge2$ low. Work with the original sets until an explicit shortening is made.

## The local input

Consider a connected set $V$ in $W$, all of whose Z rows avoid sites with $|B|=1$. Let $R$ be its support and $b$ the number of $W$ edges crossing its boundary. The following is one convenient form of the required estimate, with $K$ an absolute constant.

There is a set $E\subseteq R$ of at most $K(1+b)$ sites, including all crossing edges, and a binary matrix $T$ indexed by X rows and physical sites, with these properties.

1. Each row of $T$ uses at most $K$ low sites. Each column of $T$ has at most $K$ entries.
2. For $p\in R\setminus E$ the column $e_p+T^T A(p)$ has zero X syndrome, where $A(p)$ denotes the binary column. Equivalently, $H_XT^TA(p)=A(p)$.
3. If $T_{xq}=1$, then $x$ is at bounded distance, depending only on $K$, from $q$ in the incidence graph of the **original** X matrix. A row of $T$ is used only when its label occurs on $R$.

For example, this follows if all but $O(1+b)$ sites use only X labels partitioned into bounded sets as follows. Each set is connected by low two-entry columns. Either it reaches a low singleton by a bounded path of low pairs, or it occurs evenly on every nonexceptional site. In the first case use the paths to the singleton to produce all the unit columns in the set. In the second case fix a root, giving every label the path to that root. Then the extra root labels cancel on each nonexceptional site. Paths may use sites outside $R$ provided those sites are low in the original presentation. Only the path lengths, evenness and the original bounded incidence matter.

In every use below we work component by component. A physical site or X row can occur in boundedly many components at any fixed stage, by the original incidence bound. The distance condition in item 3 also bounds reuse of corrections between components.

The [local counting proof](motion.md) establishes this input. We now show how it implies $d=O_K(\sqrt n)$.

## A forest of Z pivots

Take as roots all Z vertices having a site with $|B|=1$, choosing one such site as pivot per root. In each component of $W$ meeting these roots, let $h(v)$ be the distance to the nearest root, setting $h=0$ at the roots. For every other vertex there choose one incident $W$ edge to a parent one level nearer, as its pivot. These choices yield distinct sites $p_v$ for all finite-height vertices. Unreached vertices have height infinity. The submatrix on the chosen rows and chosen columns is triangular with ones on the diagonal. Each chosen column is zero on all unreached rows.

Delete all chosen rows and pivot sites, restricting the other rows. This preserves logical dimension. Indeed the other Z rows are unchanged and independent of the deleted ones, and an X stabilizer supported on the pivot sites alone would violate the triangular constraints. Each Z logical of the new code lifts by zero, with nontriviality guaranteed by the invertible pivot submatrix. Each X logical $c$ lifts uniquely to a vector $y$ agreeing with it and satisfying every original Z check. This is nontrivial since a stabilizer would project to a stabilizer. In particular lifting a projected original X row recovers precisely that row.

For $r\ge1$ let $V_r$ consist of the finite-height vertices of height at least $r$. All sites meeting $V_r$ have at least two Z incidences. Each connected component $S$ of the induced $W$ graph on $V_r$ has at least one crossing edge, necessarily joining heights $r-1$ and $r$. These include every pivot of a row in $S$ at level $r$. Apply the local estimate separately to each $S$, writing $E_{r,S},T_{r,S}$ for its data. The key summability bound is
$$
\sum_{r,S}|E_{r,S}|\le2K|W|.
$$
Indeed each edge can cross at most one of these levels and at that level belongs to exactly one such boundary. Throughout, all low sites used by $T_{r,S}$ survive the shortening. They have at least two Z incidences, excluding the root pivots, and are never heavy.

## Charging the lifting cost only once

Assume $d>1+MK$, enlarging the constant in the final estimate otherwise. For each local matrix and $p$ outside the exceptions, $e_p+T_{r,S}^TA(p)$ is a Z normalizer of weight at most $1+MK$. It is a Z stabilizer since $d>1+MK$. Thus for **every** original X normalizer $y$ one has
$$
y_p=A(p)^T T_{r,S} y.
$$

Fix $c,y$ as above. For a given $r,S$, add the X stabilizer with row coefficients $T_{r,S}y$ to $y$, obtaining $y'$. This clears every site of the support of $S$ outside $E_{r,S}$. The coefficients use only the surviving entries $c$. One makes this change separately for each $r,S$ and uses it only to estimate the pivotal entries at level $r$ within $S$. There is no succession of operations over the depth of the forest.

Each pivot at level $r$ is determined by summing the surviving syndrome contributions of all vertices of the subtree rooted at its vertex. Indeed the deeper pivot incidences cancel in pairs. The subtrees for the distinct level-$r$ vertices of $S$ are disjoint and contained in $S$. Consequently the number of nonzero entries of $y'$ on these level-$r$ pivots is at most
$$
M\sum_{p\in E_{r,S}\text{ surviving}}
 \left( |c_p|+\sum_{x\in A(p)}\sum_{q:T_{r,S}(x,q)=1}|c_q|\right).
$$
The factor $M$ bounds the number of subtrees a site can meet. Each exceptional site contributes only a bounded number of charges. Hence the sum of the coefficients in all these estimates is $O_K(n)$.

To count the original entries of $y$ instead, add for each such pivot $p_v$ the charge
$$
\sum_{x\in A(p_v)}\sum_{q:T_{r,S}(x,q)=1}|c_q|.
$$
Each pivot is used in exactly one of these differences. These coefficients also sum to $O_K(n)$. At level zero use the unmodified vector and the same subtree rule, with no exceptions removed. These root charges have coefficient sum at most $Mn$. Finally add the original $|c|$ itself. This gives fixed positive integer costs $c_i^*$ on the surviving sites, with
$$
\sum_i c_i^*=O_K(n),\qquad |y|\le\sum_i c_i^*|c_i|.
$$

## A uniform bound for lifts with small support

Although the preceding sum estimate allows large individual costs, a short **normalizer** always has a cheap lift. This handles any individual exceptions in a bounded marked block.

Suppose $|c|\le L$ and write $m$ for the number of nonzero pivot entries of $y$. At fixed $r\ge1$, let $m_r$ count such entries at levels at least $r$. Every pivot counted by $m_r$ touches $V_r$. If it is nonexceptional for its component, its nonzero value equals $A(p_v)^T T_{r,S}y$. This expression uses a site in the support of $c$. Each such site supplies only a bounded number of pivots at that level, even across components, by the original bounded incidence and the distance condition in the local estimate. For $K'$ depending only on $K$,
$$
m_r\le\sum_S|E_{r,S}|+K'L.
$$
On the other hand there are at most $ML$ nonzero pivots at any single level, by the unmodified subtree formula. Thus $m_r\ge m-MLr$. If $m>4(K'+M)L$, then for every $1\le r\le\lfloor m/(2ML)\rfloor$ the sum of the exceptional counts in that layer is at least $m/4$. Summing shows $m^2=O_K(nL)$. In particular every logical with support bounded by a fixed constant already proves the desired bound. The same assertion for $L=0$ is immediate by uniqueness.

## The remaining closed components

Every site in the remaining Z support is low or heavy in the original list. On each connected component of the remaining $W$ graph the local estimate with $b=0$ applies. The original Z rows there have not lost any sites. For every nonexceptional heavy column there add the low X columns given by $T^TA(p)$ to clear it. The low columns have survived, including any outside the remaining Z support.

Use the additions as a single binary shear of the X check matrix, with inverse transpose on the Z matrix. All sources are low, all targets heavy. Each target uses boundedly many sources, and each source has bounded use by the original incidence bound and item 3. The shear and its inverse have bounded row and column weights. It scales the Z check weights by a constant and the ordinary Z distance by at most a constant factor in either direction. On X logicals assign to each new coordinate the sum of the old costs of the entries it can affect under the inverse shear. The total remains $O_K(n)$, and bounded support before or after the change differs by only a constant factor. The Z columns of the heavy sites stay unchanged. The remaining marked columns are the exceptional heavy sites, at most $K$ per component. Each Z row meets at most one such block.

Mark as separate singletons of Z rank zero all further sites outside the remaining Z support that have X column weight above two. Their Z columns remain zero, since the sole columns that can change on the Z side are low sources. A low source may acquire a nonzero Z column but is unmarked. It remains an X column of weight at most two.

Apply the one-sided weighted block argument of [weighted.md](weighted.md). There the only use of the maximum individual cost is the possibility of a nontrivial X logical on at most $K$ marked sites. Here any such logical has a bounded-support pullback to the shortened code, already treated above. In all other cases that argument bounds the smaller of the ordinary Z distance and the X distance measured with the new costs by $O_K(\sqrt n)$. Lifting proves the stated bound.
