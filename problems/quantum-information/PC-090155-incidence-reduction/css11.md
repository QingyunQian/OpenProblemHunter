# The last CSS cases at incidence twelve

Use the notation and reductions of the CSS refinement in [the main incidence proof](incidence.md). This argument is for the stipulated basis, all active sites after the weight-two components have already been taken care of. Those components also satisfy the desired bound because the first kind has at most three large checks in the pure CSS table, the second kind at most nine in total, split evenly over two sites, and the path contributes at most two. Thus their maximum incidence is at most $3+5+2=10$.

It suffices to rule out $(a,b)=(9,3),(8,4),(7,5),(6,6)$ at an active site $q$, where $a$ counts X rows at $q$ and $b$ Z rows there. These twelve independent commuting rows must use at least eleven sites outside $q$. For each exterior site $i$ let $x_i,z_i$ count these X and Z rows at $i$. Both counts are at most three by the fixed-label cell argument. Two same-type rows share at most one exterior site. Opposite-type pairs share either one or three exterior sites, the latter called a triple intersection.

### No triple intersection

For $a\ge7$ use the partitions from the CSS refinement. When $a\ge8$ the Z rows are pairwise disjoint off $q$, giving $b\le3$. For $a=9,b=3$, each X row must use all three exterior slots on the three Z rows, so there are at most nine exterior sites, impossible.

For $a=7,b=5$ the refinement shows that a Z row uses at least four X incidences on sites private to it among the Z rows. Any shared block has size three and the two remaining blocks both have size two and cannot be shared. If one Z row had no shared block at all, the total X incidences would be at least $7+4\cdot4>21$. Hence each Z row has one shared block. The five Z rows must be in two groups sharing the corresponding sites, of sizes three and two, because no site carries more than three Z rows. Their two shared blocks cover at most six X rows. An uncovered X row could meet at most three Z rows, a contradiction.

Now take $a=b=6$. Each X row partitions the six Z rows into blocks of sizes $3+3,3+2+1$ or $2+2+2$. The same holds with the roles exchanged. If an X row realizes $3+3$, neither site can be shared with another X row since one sharing the first would have to cover three members of the second in at most two slots, each meeting at most one member by the Z intersection property. Every other X row uses all its slots to meet two Z rows per slot, one from each triple. Each Z row needs two more slots to meet the five other X rows. Their twelve further Z incidences therefore use six sites, and there is at most one additional site on the original X row. This gives at most $2+6+1=9$ exterior sites. By symmetry exclude $3+3$ on both sides.

Hence all rows use all three exterior slots, and every exterior site carries both types. Let $N_j$ count sites with $x_i=j$, and let $p$ count Z rows whose partition has type $3+2+1$. We have
$$
 \sum_{x_i=1} z_i=\sum_{x_i=3}z_i=p,
 \qquad N_1\le p,\quad N_3\ge p/3.
$$
The number of exterior sites is $9+(N_1-N_3)/2\ge11$ by the total of 18 exterior X incidences. Thus $p=6,N_1=6,N_3=2,N_2=3$. Equality forces $z_i=1$ wherever $x_i=1$ and $z_i=3$ wherever $x_i=3$. Symmetry then forces $z_i=x_i$ everywhere. The two sites with three rows of each type partition the X and Z rows separately. A site with two X and two Z rows cannot take both X rows from the same triple. If from different triples, each of its Z rows has already met one of them. Both possibilities are contradictions.

### A triple intersection

Choose such $X_0,Z_0$ and let $T$ be their three common exterior sites. Every other X row meets $T$ exactly once by commutation with $Z_0$ and the same-type intersection bound with $X_0$, and similarly for Z. Split the remaining rows by which site $j\in T$ they meet, getting sizes $a_j,b_j\le2$. Hence $a\le7$.

If $a=7,b=5$ all $a_j=2$. A further Z row in group $j$ uses both its remaining exterior slots to meet all four X rows in the other two groups, at most one per group per slot. The eight resulting Z incidences use at least three sites by the cell bound. At every one of them at least two X rows occur. If any such Z row also meets an X row of its own group outside $T$, parity requires that same X row at both of its other sites. Thus there would be at least two sites with three X rows, and at least one further site with two X rows. Since there are at most twelve X incidences outside $\{q\}\cup T$, this would leave at most $12-2-2-1=7$ distinct such sites. No Z row adds any more, so there are at most eleven sites in all, impossible. Otherwise an exterior site outside $T$ used by a Z row of group $j$ meets precisely the two other X groups. This determines $j$. Different Z groups therefore cannot share that site, and Z rows in the same group already share a site of $T$. Thus the eight Z incidences use eight distinct sites, requiring at least sixteen X incidences, impossible.

In the remaining case $a=b=6$, both group size distributions are permutations of $(2,2,1)$. Every further row must meet at least three opposite rows in other groups by using its two remaining exterior slots. A slot can meet at most one member of each group, so both slots are used and both meet opposite rows. Outside $\{q\}\cup T$ there are $m\ge8$ sites, each with $x_i,z_i\ge1$ and $\sum x_i=\sum z_i=10$. Each opposite pair in different groups must meet there. Therefore
$$
16\le25-\sum_{j\in T}a_jb_j\le\sum_i x_i z_i
=20-m+\sum_i(x_i-1)(z_i-1)
\le20-m+(10-m)^2\le16.
$$
Equality requires $m=8$ and one site with $x_i=z_i=3$, the others having both counts one. But that site must see one row of each group of each type. Its same-group opposite pairs were not counted in $25-\sum a_jb_j$, contradicting equality. This proves the CSS incidence cutoff eleven.
