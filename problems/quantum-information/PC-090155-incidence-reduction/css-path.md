# Square-root distance for a mixed CSS incidence pattern

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a shorter independent proof of a special case of [the one-sided CSS theorem](css-inclusion.md). It avoids the general argument for repeated visits by first grouping equal low columns. It uses the same block theorem. The additional overlap hypothesis in item 1 below is only needed for this shorter proof.

## Result

Take a qubit CSS code with positive logical dimension and given checks of weight at most four. Call a site heavy if it belongs to at least three $X$ checks. Assume the following.

1. Every heavy site belongs to exactly three $X$ checks. Two heavy sites share at most one $X$ check.
2. A heavy site belongs to at most two $Z$ checks.
3. Each $Z$ check contains at most two heavy sites.

Then $d=O(\sqrt n)$ with an absolute constant. Both check families may have arbitrary overlaps on the other sites, which have no upper bound imposed on their $Z$ incidence. The roles can be interchanged.

The key case is a long sequence of sites of incidence $(3,2)$. The simple graph test in [Zhang and Cui, #2425](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) would naturally leave such a sequence as one block. We use their block estimate after shortening and binary coordinate changes.

Write $A(p)$ and $B(p)$ for the sets of $X$ and $Z$ row indices at a site $p$. Addition of sets denotes symmetric difference. At any $Z$ row the incident $A$ sets sum to zero, and at any $X$ row the incident $B$ sets sum to zero.

## Preliminary shortening

Assume $d\ge3$. Discard single-site factors of either type by clearing their sites from all rows. In particular this removes every site of zero incidence of either type. Keep the row indices of the $X$ checks, even if some become redundant. The $A$ sets at retained sites are unchanged.

Group sites by equal $A$ sets. Each class has at most four sites because it lies in any one of its nonempty set of $X$ checks. All heavy classes are singletons. For any two distinct sites in a class the $Z$ pair is a stabilizer by $d\ge3$. Keep just one coordinate per class, keeping a single copy of the common $X$ column and replacing each $Z$ row within the class by its parity. This preserves commutation and the $X$ rank. The kernel of the parity map within the $Z$ space is exactly the even subspace on each class, since the pairs are all present. Hence each deleted coordinate costs one in $Z$ rank and the dimension stays unchanged. A $Z$ logical lifts by placing each bit on its representative, and an $X$ logical lifts by copying each bit throughout its class. Both lifts are logical since a stabilizer lift would project back to a stabilizer. Thus this step costs a factor at most four in distance.

From this point on, assume the $A$ sets are distinct and nonempty. The heavy sites and their memberships have not changed. Remove zero and repeated $Z$ rows. The resulting $Z$ incidence is at most nine. Indeed, at a site $p$ fix an $X$ witness through it. Each incident $Z$ row must meet another site $x$ of that witness. For fixed $p,x$ the incident rows have pairwise disjoint tails off $\{p,x\}$, since otherwise two such rows would sum to a nonzero weight-at-most-two $Z$ stabilizer, impossible by the distinct nonempty $A$ sets. Some $X$ row detects the pair $\{p,x\}$ because $A(p)\ne A(x)$. It must meet all those tails as well, hence there are at most three tails per choice of $x$ and nine rows in all.

For every $Z$ row that contains a site of $Z$ incidence one, choose one such site. Delete all those rows and chosen sites at once, projecting all $X$ rows onto the retained sites. Keep all original row indices of the $X$ checks, even if some become redundant. All the $A$ sets of retained sites are unchanged. The removed $Z$ rows have an identity submatrix on the removed sites, so the $Z$ rank drops by their number. The $X$ rank does not drop since an $X$ stabilizer supported just on removed sites would violate those same constraints. The dimension is preserved.

A $Z$ logical of the shorter code extends by zeros and remains nontrivial by the identity submatrix. An $X$ logical extends uniquely on the removed sites by satisfying the removed rows. It remains nontrivial by projection. Its weight increases by a factor at most ten since each retained site occurs in at most nine removed rows.

In the argument below all row sets $A,B$ and all commutation equations refer to the normalized code **before** the simultaneous shortening, except when explicitly taking columns of the shortened matrices. In particular every site of a surviving $Z$ row has at least two original $Z$ incidences. We do not iterate the shortening.

## Column operations and the remaining graph

Let $N=10000$. On the $X$ row indices form a graph $G$ with each retained site of $X$ weight two giving the edge $A(p)$. Its maximum degree is at most four. A retained site of $X$ weight one gives a unit vector. For every heavy column do one of the following reductions if possible.

* If one of its entries is available as a unit, add that unit.
* If two entries are within distance $N$ in $G$, add the edge columns on a shortest path joining them.

The resulting $X$ column has weight at most two. The operation $H_X\mapsto H_X M$ is accompanied by $H_Z\mapsto H_Z M^{-T}$. All sources are low columns and targets are heavy columns. Each target uses a bounded number of sources, and each source is used a bounded number of times since the graph degree and the number of heavy sites per $X$ row are bounded. This is a shear with $M^{-1}=M$. Both check weights stay bounded, the distance changes by at most a constant factor, and the $Z$ columns at all heavy sites remain unchanged. These claims follow also by transforming the $X$ and $Z$ logical rows by $M$ and $M^{-T}$ respectively.

Mark the remaining heavy columns. Make a graph on surviving $Z$ rows by joining the two endpoints of each marked column still having two endpoints. All other marked columns have zero or one endpoint. The graph has degree at most two. We prove that it contains no simple path of $N$ edges. The marked blocks connected by common $Z$ rows will then have bounded rank. Since there are at most $n$ columns, [Zhang and Cui, equation (1)](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) gives the claim.

## Three walks

Suppose such a path has consecutive heavy sites $p_1,\ldots,p_N$ and consecutive vertices $z_0,\ldots,z_N$. Then
$$
B(p_i)=\{z_{i-1},z_i\}.
$$
In an interior row $z_i$ the two $A$ triples at $p_i,p_{i+1}$ have at most one common entry by assumption 1. The other two slots can supply at most four entries in all by assumption 3. Commutation forces the triples to share exactly one entry and the other slots to be two disjoint pairs covering the four changed entries. A pair cannot have two entries from the same triple, since the corresponding edge of $G$ would have reduced that triple. Thus we can follow three walks on the $X$ rows. At each transition one walk stays still and the other two move across one edge of $G$ each, supplied by the other two sites of $z_i$. Call these sites the movement sites.

The three walks are disjoint in their sets of visited vertices. Otherwise at a visit by one walk to a shared vertex, the other could reach that vertex along its own walk in fewer than $N$ steps. This contradicts nonreduction of the triple there.

Fix one walk. Its movement graph $P$ consists of its visited vertices and the distinct edges it traverses. A movement edge determines its physical site uniquely by the preliminary grouping of equal columns. For a vertex $x$, let $m(x)$ count positions among the $N$ triples where the walk is at $x$. Then
$$
m(x)+\deg_P(x)\le4
$$
since all these sites occur in the $X$ row $x$. If $m(x)=1$ its degree is at most two as well. Thus $P$ is a simple path or a simple cycle with at least $N/4$ vertices. In particular a consecutive run at a vertex has length at most three, and length three is possible only at a degree-one vertex. We call a run of length two at a degree-two vertex a double visit. The vertex of a double visit occurs nowhere else, and the two incident movement sites are distinct and used just once.

We consider visits away from the first and last positions. For a movement site $e$ used just once, at transition $i$, put
$$
F_e=B(e)\setminus\{z_i\}.
$$
This is nonempty by the preliminary shortening. It contains none of $z_1,\ldots,z_{N-1}$. Indeed each movement site occurring on one of these rows is used by a walk there, and could only be used by this same walk by disjointness. At a double visit the entering and exiting movements have equal $F$ sets. This is the commutation equation for the visited $X$ row, whose four sites are precisely its two heavy sites and the two movements.

## Adjacent double visits

Suppose two double visits occur consecutively, with at least ten positions of the walk on each side of them. Their four consecutive vertices, including one on either side, have the form $l,x,y,r$ in $P$. They are distinct because $P$ is a long path or cycle and the two double visits pass through their vertices without reversing. The three movements have a common nonempty $F$ set. Each $Z$ row in that set uses these three movements. Their $A$ sets sum to $\{l,r\}$, so the fourth site must be the unique weight-two $X$ column $s$ with $A(s)=\{l,r\}$. It cannot be a movement site since $l,r$ are not adjacent in $P$.

Here is the continuation argument. At any step we have an interval of the walk running once along a simple subpath of $P$ of at least three edges, with repetitions only within runs. Its interior vertices have no occurrences outside that interval. The endpoints $l,r$ have inward movements with equal nonempty $F$ sets, and their $X$ rows share a site $s$ with $A(s)=\{l,r\}$. Every row in the common inward $F$ set contains $s$. As long as at least ten positions remain on each side, the endpoints cannot be adjacent by another edge. Otherwise the subpath closes the entire cycle $P$, and all positions outside it would have to use just the two endpoints, which together occur at most eight times. Thus $s$ is not a movement site.

Each endpoint has another movement to the outside, distinct from the inward movement. Indeed the walk has to reach a vertex outside the interval on each side, since the endpoint cannot occupy ten positions and no interior vertex can recur. At $l$, the site $s$, the inward and outward movements and its heavy position now fill all four slots. Thus $l$ occurs exactly once. The same holds for $r$. In particular the outward movements are each used just once. The two commutation equations give
$$
F_{\rm out,left}=F_{\rm in,left}+B(s)
=F_{\rm in,right}+B(s)=F_{\rm out,right}.
$$
Any row in this common nonempty set uses both outward movements and $s$. To see the last assertion, the inward $F$ set cannot share a row with the outward one, since the row would have to contain both inward movements, both outward movements and $s$.

The new endpoints outside $l,r$ are distinct, since otherwise $P$ would already close and all remaining outside positions would be at that one vertex. Adding the $A$ sets of the two outward movements and $s$ leaves the pair of new endpoints. So a fourth site with that exact pair is forced. This continues the argument with one more vertex on each side.

For a pair of adjacent double visits in positions $4001,\ldots,6000$, we can continue at least $2000$ steps on both sides. Thus every other position in that interval is a single visit. There is at most one adjacent pair of double visits in this interval of a given walk, since even an overlapping pair would require another double visit beside the initial two.

## Alternation forces a unit

Take the common middle interval of $M=2000$ positions, numbered $4001,\ldots,6000$ in the original walks. Over all three restricted walks there are $M-1$ stationary steps, hence $2M+1$ runs in total. Denote the counts of length one, two and three by $L,H,J$. We have
$$
H+2J=M-1,\qquad L-H=3+3J,\qquad J\le6.
$$
Discard the first and last run of each restricted walk and any run at a degree-one vertex of its movement graph. At most $24$ runs are discarded, since each of the at most six degree-one vertices contributes at most three positions. The remaining segments contain only single and double visits. There are at most $27$ segments. They contain at most three adjacent pairs of double visits in all by the preceding continuation argument. In each binary segment the number of adjacent single pairs minus the number of adjacent double pairs differs from the difference in letter counts by at most one, as seen by counting starts of maximal constant subwords. Thus there are at most $3+21+24+27=75$ adjacent single pairs. Cutting at the at most $78$ equal adjacencies leaves at most $105$ alternating segments with at least $3977$ visits in total. One has more than thirty visits.

Inside such a segment, every single visit between two double visits is at a vertex that occurs just once in the entire walk. Its neighbors are distinct, each used only in its own double visit. Another occurrence of the single vertex would have to use one of those neighbors since its degree in $P$ is two, which is impossible. Consequently the interior of the segment follows a simple subpath of $P$.

Use $r_j$ for consecutive single vertices in this interior, with one double vertex between $r_j$ and $r_{j+1}$. Write $F_j$ for the common nonempty $F$ set of the two movements between that pair. These sets are pairwise disjoint. A row in two of them would have to contain four distinct movements. Their $A$ sets sum to the symmetric difference of two distinct pairs of endpoints, violating commutation.

The $X$ row at $r_j$ has the heavy position and its two adjacent movements. Commutation forces a fourth site $s_j$ with
$$
B(s_j)=F_{j-1}+F_j.
$$
Consecutive such sites are distinct since $F_{j-1}\ne F_{j+1}$. Every row in $F_j$ must contain the two movements between $r_j,r_{j+1}$ and both $s_j,s_{j+1}$. These four sites are distinct, since the $s$ sites have no internal path row among their $Z$ incidences. Commutation at this row gives
$$
A(s_j)+\{r_j\}=A(s_{j+1})+\{r_{j+1}\}.
$$

At least five consecutive internal $r_j$ are available, with both neighboring movement intervals. Their $s_j$ are pairwise distinct by the displayed description of $B(s_j)$ and pairwise disjointness of the nonempty $F$ sets. The common set in the last display must be empty, since any member would occur in five different sites of one $X$ row. Thus $A(s_j)=\{r_j\}$. This unit site survives the preliminary shortening since $B(s_j)$ is the union of two disjoint nonempty sets. It would have reduced the heavy column at $r_j$, a contradiction. This proves the result.
