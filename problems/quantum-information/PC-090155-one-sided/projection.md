# The projection and the low columns

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is the [projection argument of #12259](https://github.com/QingyunQian/OpenProblemHunter/blob/a0b77e9fb309fa9f0e68a913b75495da4158f2d5/problems/quantum-information/PC-090155-linear/cliques.md), with the hypotheses checked for the new shortening and the final column expressions made explicit. We give the details to isolate what is needed of the exterior rows.

Use a subpath as obtained in [§§3–4](paths.md) with $l$ rows, and denote this set of rows by $V$. Its vertices have $A_i=\{x_{i-1},x_i,y_i\}$ with distinct names, and every interior vertex has only its incident path rows in $C_1$. Each extra on a path row projects to a pair of labels when restricting X coordinates to all the vertex labels of this subpath. Indeed a K decoration is outside those labels. Each extra matches from $\{x_{i-1},y_i\}$ to $\{x_{i+1},y_{i+1}\}$.

## 1. Three words

Draw the two matches at $T_i$ as directed steps from the left labels to the right labels. The $x_i$ common to both vertices continues unchanged. Each label occurs on a single interval of positions, so when it first appears it has one incoming step and when it ends it has one outgoing step, except at the boundaries. We get three disjoint directed paths from the initial triple to the final triple. Each step uses a different physical extra. Its ordered pair of labels fixes the unique transition between the two intervals, and reversal would violate time order.

For a step $e$ let $F_e$ be the set of Z rows of $C_1$ outside $V$ through it. It is nonempty since the step occurs once in $V$ and survived the second shortening. In each directed path omit its endpoint labels and write 1 for each $y$, 2 for each $x$. A 2 uses all four sites on two interior vertices and its incident steps, so the exterior row sets of these steps agree by commutation. At a 1, distinct incident exterior sets $F,F'$ require a fourth site off the support of $V$ with row set $F+F'$. Indeed the interior vertex has no exterior row, and the only sites of $V$ using this label are that vertex and these two steps.

## 2. Bounding equal adjacencies

The word 222 cannot occur. A row in the common exterior set contains the four consecutive steps, whose projected sum consists of the two different end labels. An exterior row here has weight at most four.

Consider $1,2,2,1$ with flanking labels $a,b$. A row in the common nonempty exterior set $F$ of the three inner steps needs a fourth site $s$ with projected labels $a,b$. The vertex and two steps already at each of $a,b$ give disjoint triples, so $s$ is off $V$ and is forced for all of $F$. The steps immediately outside the run have equal nonempty exterior sets $J=B_{C_1}(s)+F$ by commutation at $a,b$. Every row of $J$ contains $s$, since $F\subseteq B_{C_1}(s)$, and $J$ is disjoint from $F$.

If the next 2 on either side is separated by just one 1 from this double run, a row in $J$ must contain $s$, both outside steps and one further step across that 2. Their projected sum is nonzero, with distinct labels at the two outer ends. Thus two or more ones are needed on that side. If two double runs flanked by ones have just two ones between them, the step joining the two ones must have an exterior row containing it, two further outside steps and the two distinct sites $s$ for the respective runs. Five sites are impossible.

In each word with $b$ runs of twos let $h$ count the double runs other than the first and last runs of twos. There are at most $b+h+2$ twos and at least $b-1+2h$ ones, charging an extra one for each side of an interior double run. The preceding paragraph ensures enough ones even when both neighboring runs charge the same gap. Thus the surplus of twos is at most $3-h$, also valid when $b=0$. The total surplus over three words is bounded in absolute value since there were $l+2$ labels $x$ and $l+1$ labels $y$ before omitting endpoints. This bounds the total $h$ and hence the number of 22 adjacencies. In each word the difference between the numbers of 22 and 11 adjacencies differs from the surplus by at most one (count runs of each letter). It follows that there are only boundedly many equal adjacencies.

Consequently except at boundedly many rows the matching is crosswise,
$$
                (x_{i-1},y_{i+1}),\qquad (y_i,x_{i+1}).        \tag{2}
$$
Indeed any other matching uses equal letters or a word endpoint.

## 3. Full columns

Work in each consecutive stretch of (2), always using interior indices with the indicated neighbors available. There are boundedly many stretches. Restore the X coordinates that were discarded. Write $t_i=0$ in E and let $t_i$ be the unit vector of the extra common label in K, also identifying other labels with unit vectors. The two steps at $x_i$ have columns
$$
                 x_i+y_{i-1}+t_{i-1},\qquad x_i+y_{i+2}+t_{i+1}.
$$
Call their common nonempty exterior set $F_i$. Different $F_i$ are disjoint. A shared row would need four different steps, but their projected sum is the difference of two distinct pairs of $y$ labels, which is nonzero.

At $y_j$ the neighboring steps therefore have disjoint nonempty exterior sets $F_{j-2},F_{j+1}$. There is a fourth site $s_j$ off $V$ with Z set their union. All $s_j$ are distinct by the distinct unions of disjoint sets. Each has at least two incidences in $C_1$ and thus survives as a column of $C_2$. Set $z_j=A(s_j)+y_j$. A row in $F_i$ consists precisely of the two steps at $x_i$ and $s_{i-1},s_{i+2}$. Its unprojected equation is
$$
                     z_j+z_{j+3}=t_j+t_{j+2},\qquad j=i-1.     \tag{3}
$$

Suppose $t_u$ has label $q$ well inside this stretch. If any other $t$ in the stretch has label $q$, all four sites of $q$ have been used on extras. No $z$ has a $q$ coordinate, since $q$ is outside the path labels and $s_j$ is off $V$. Equations (3) at $u-2,u$ force both $t_{u-2}$ and $t_{u+2}$ to carry $q$, impossible. If only $t_u$ has the label, use (3) at $u-6,u-3,u,u+3,u+6$. The six successive $q$ coordinates of $z$ at spacing three are constant for the first three and take the opposite value for the last three. This uses three further physical sites of $q$ besides the two extras, again impossible. Thus $t=0$ after a fixed trimming (15 positions suffice).

Now (3) gives $z_j=z_{j+3}$. Five consecutive equal values at spacing three must all be zero. A nonzero common coordinate would occur at all five distinct $s$ sites, since $z_i$ never contains its own $y_i$ coordinate. The four-site bound excludes this. After a further fixed trimming, $A(s_j)=y_j$. These are surviving low sites. Each $x_i$ is also a sum of low columns, using the step $x_i+y_{i-1}$ and $s_{i-1}$. Thus $A_i=x_{i-1}+x_i+y_i$ uses at most five low columns, all within $H$ distance ten by following path edges and the rows carrying the labels. At these positions the incident path rows are E. All trimmings cost a bounded number of positions, as claimed.
