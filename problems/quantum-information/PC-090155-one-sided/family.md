# A connected family with no linear short Z presentation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Here is a family separating the hypothesis of [Theorem 1](proof.md) from the earlier condition requiring both families to be linear. For each integer $L\ge5$ it has
$$
 n=8L^2+(L-1)^2,\quad k=1,\quad d=L.
$$
The displayed generating set is independent, connected, has X and Z weights at most four, and has $\lceil L^2/2\rceil$ sites of incidence $(3,3)$. Its X family is linear. **No** pure Z list of weight at most four generating its Z stabilizer space is linear, even allowing dependencies. This concerns the given physical coordinates. It makes no claim about equivalence after local circuits or the applicability of other distance bounds.

## Starting patch

Use a planar grid with $L$ columns of vertical edges, each with $L$ edges from levels 0 through $L$. Put horizontal edges between adjacent columns only at levels $1,\ldots,L-1$. Each edge is a qubit. Take X stars at internal levels, and Z boundaries of the $L(L-1)$ unit cells with the horizontal edges on levels 0 and $L$ omitted. An internal corner of a cell contributes two incidences to the star there, so these checks commute. Stars form a linear family and both types have weight at most four.

The $L(L-1)$ stars are independent by scanning vertical edges up each column from the bottom. The same number of cell rows are independent by scanning vertical edges across each layer from left to right. The $L^2+(L-1)^2$ sites therefore give $k=1$. Every nonzero Z stabilizer has weight at least three. Every occupied cell layer contributes at least two vertical edges, at the ends of an interval of selected cells. If only one layer is occupied it contributes at least one horizontal edge too.

## The attachment

Fix a site $q$ in just one X row $U$ of weight at most three. Add seven new sites $c,a_0,b_0,a_1,b_1,a_2,b_2$. Put $P_j=\{a_j,b_j\}$, $Q=\{q,c\}$. Enlarge $U$ by $c$, keep all other checks and add three Z rows $Q\cup P_j$ and four X rows
$$
                 \{c,a_0,a_1,a_2\},\quad P_0,\quad P_1,\quad P_2 .
$$
On a leaf replace the X row $P_0$ by $\{c,b_0,b_1,b_2\}$, which sums all four new X rows. These operations preserve X linearity and commutation. The new Z rows are independent over the old ones by their disjoint new pairs. Projecting X rows to the old coordinates shows independence as well, since the four additional rows on the new sites are independent. Thus each step preserves $k$.

Use the first $m=L^2$ vertices of the binary tree in breadth-first order. Attach the root at the bottom vertical edge in the leftmost column, whose only X row has weight three. Attach the left and right children of an internal vertex at its $b_1,b_2$ respectively. They each belong just to their pair row when used. The incidence graph stays connected. Each leaf has three X rows through $c$ (the enlarged parent row and the two new four-site rows), and three Z rows there. Other centers have X incidence two, and no other site has X incidence three. There are $\lceil m/2\rceil$ leaves.

## Distance

For the logical Z take each of the $L$ vertical columns. For the logical X take, in each of the $L$ layers, all the vertical edges between that pair of consecutive levels. Augment the bottom layer by the center $c$ of the root. These operators commute with the checks. In particular the extra center compensates for the bottom left edge in the three root Z rows. Every X representative meets every Z representative once. Hence they are nontrivial, and within each type they represent the unique nontrivial pure logical class since $k=1$. Each family consists of $L$ disjoint representatives. A nontrivial pure logical must meet all $L$ representatives of the opposite type, and a column has weight $L$. This proves $d=L$.

## Every short Z list has repeated overlaps

Induct on attachments. The new contribution to a Z stabilizer is an even selection of the four disjoint pairs $Q,P_0,P_1,P_2$. Any nonempty such selection has weight four or eight and meets old sites only possibly at $q$. Adding a nonzero old Z stabilizer increases its weight by at least one since the old minimum weight is at least three. Thus the old minimum bound persists and the only new Z stabilizers of weight at most four are the six unions of two pairs. The argument applies at every step, including when a subsequent child uses a site from one of the pairs.

The full Z space is a direct sum, as vector spaces, of the patch Z space and one new rank-three summand per attachment. Every short Z stabilizer lies in just one summand. To span each new summand requires at least three of the six pair unions, yet at most two can be taken without sharing a whole pair (a matching on four objects). Thus linearity fails independently in every attachment. Changing the pure X basis cannot change this obstruction.
