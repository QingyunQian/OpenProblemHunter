# Bounding the number of K rows in an unmarked interval

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We prove item 3 of [the main proof](proof.md). We work in the graph $G$ with path notation and label rules from [§3 of windows.md](windows.md). We may discard 25 positions at each end of the interval. This costs only a constant number of rows, and gives the path label description and Z incidence two in $C_1$ throughout the subpath. Call its rows $V$. All exterior Z row sets in this proof are taken in $C_1$ relative to $V$.

## Projection

Keep just the X labels on the subpath vertices for the moment. For a row $T_i$ the two extras now both have exactly two labels, even in case K. They match
$$
                 \{x_{i-1},y_i\}\quad\text{to}\quad
                 \{x_{i+1},y_{i+1}\}
$$
in one of the two orders. Draw each extra as a directed step from its left label to its right label.

The labels form three directed paths from the initial triple to the final triple. Indeed each $y_i$ is present at one position and each $x_i$ at two consecutive positions. The latter label just continues through $T_i$ without a step. Whenever a label ends it has one outgoing step, and when it begins it has one incoming step, except at the ends of the subpath. Time increases strictly along each step. The paths have disjoint label sets. Each physical extra appears once. Consecutive rows cannot share it, and the same ordered pair of labels cannot be matched twice since their occupied intervals specify the unique separating step. Reversing the pair is impossible by time order.

Write $F_e$ for the exterior Z rows at a step $e$. This set is nonempty, because each path row survives the second shortening. Use the interior labels of each directed path as a word, writing 1 for $y$ and 2 for $x$. At a 2 the two steps have equal exterior sets, since its four slots are two interior path vertices and the steps. At a 1 with distinct exterior sets $F,F'$ there is a fourth site off the support of $V$ with Z row set $F+F'$. Both assertions follow by commutation, since the interior path vertices have no exterior row in $C_1$. The label occurs nowhere else on the projected subpath. Endpoint labels of the three directed paths are omitted from the words.

## Counting equal neighbors

Here are details of the string argument, a special case of [the earlier estimates](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/motion.md). Work throughout with the projected X labels. A common exterior row through three consecutive letters 2 would see the four consecutive steps. These sum to the two distinct end labels and cannot commute. Thus 222 is impossible.

In a run $1,2,2,1$ call the two flanking labels $a,b$. Each row in the common exterior set $F$ of the three inner steps uses a fourth site $s$ with projected labels $a,b$. This site lies off the path rows. Indeed both labels already have a path vertex and two steps, no shared site among these. The same $s$ must serve all of $F$ by the slot bound. At $a,b$ the two steps just outside the run have the same nonempty exterior set $J=B_{C_1}(s)+F$, disjoint from $F$, and each row of $J$ contains $s$.

Two adjacent runs of twos with an interior double run on either side require at least two intervening ones. Otherwise a row of $J$ contains $s$, both outside steps and the further step at the neighboring 2. These four sites have nonzero projected sum since the two remaining end labels are distinct. If both runs are interior double runs, two intervening ones are also impossible. The step between those ones would require an exterior row containing itself, two other outside steps and the two different sites $s$ for the respective runs. This takes five slots.

Consequently if a word has $b$ runs of twos and $h$ interior double runs, the number of ones is at least $b-1+2h$ by charging one extra one on either side of each interior double run. The number of twos is at most $b+h+2$. Its surplus of twos over ones is thus at most $3-h$, also valid with no twos. Over the three words the total surplus is bounded in absolute value, because in a subpath with $l$ rows there are $l+1$ labels $y$ and $l+2$ labels $x$ before omitting endpoint labels. Hence $h$ is bounded in total, and so is the number of 22 adjacencies. The numbers of 22 and 11 adjacencies differ by the surplus up to an endpoint correction of at most one per word. This bounds all equal adjacencies.

Each step from an $x$ to an $x$ or a $y$ to a $y$ accounts for such an adjacency or meets a word endpoint. Thus, except for boundedly many rows, the matching is
$$
                (x_{i-1},y_{i+1}),\qquad (y_i,x_{i+1}).       \tag{1}
$$
It suffices to handle a consecutive interval of these matchings. There are boundedly many intervals.

## Restoring the missing labels

Return now to the actual X columns. Let $t_i$ denote zero in case E and the unit vector of the additional common label of the two extras in case K. Throughout (1) the two steps at $x_i$ have columns
$$
                x_i+y_{i-1}+t_{i-1},\qquad
                x_i+y_{i+2}+t_{i+1}.
$$
We identify labels with their unit vectors. Denote their common nonempty exterior set by $F_i$. Use only indices whose indicated steps lie within the interval, dropping a fixed number of boundary rows whenever necessary.

The sets $F_i$ are pairwise disjoint. A shared exterior row would have to contain four different steps whose projection sums to the symmetric difference of two distinct pairs $\{y_{i-1},y_{i+2}\}$. This cannot vanish. At $y_j$ the two neighboring steps have exterior sets $F_{j-2}$ and $F_{j+1}$. Hence there is a fourth site $s_j$ off the subpath support with Z set their union. These sites are distinct because these unordered pairs of disjoint nonempty sets have distinct unions. Put
$$
                            z_j=A(s_j)+y_j .
$$
An exterior row of $F_i$ contains exactly the two steps at $x_i$ and $s_{i-1},s_{i+2}$. Its **unprojected** equation gives
$$
                      z_j+z_{j+3}=t_j+t_{j+2},\qquad j=i-1.   \tag{2}
$$

We show $t_l=0$ in the interior. Assume it has label $q$. This already uses two sites of the X row $q$. If another $t$ anywhere in the interval has that label, all four slots are used on extras, so every $z$ has zero $q$ coordinate. Taking $j=l-2,l$ in (2) would force both $t_{l-2},t_{l+2}$ to carry $q$, impossible. Thus only $t_l$ has that label in the interval.

Take the $q$ coordinate of (2) at $j=l-6,l-3,l,l+3,l+6$. The six successive $z$ entries at spacing three must be constant for the first three and constant with the opposite value for the last three. This needs three further sites of $q$ in addition to its two extras, also impossible. This calculation is valid, for example, at distance at least 15 from either end of (1). The constant margins and the boundedly many excluded rows prove the assertion.
