# Repetitions and junctions on a shortest path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the notation of [the main proof](proof.md). In particular $G$ contains all cliques of surviving K rows and $J$ contains all E rows before the **second** shortening. A path in either graph is shortest within that graph. We use a fixed margin of four at each end when marking positions. Throughout, a label on a path vertex can have at most three other occupied sites in the original list $C_0$.

## 1. Repeated labels

Suppose $i,j$ are interior positions, $j-i\ge3$, sharing a label $x$. This observation also applies outside the margin. The two path rows at $i$ must give different partners of $p_i$ for $x$, neither equal to $p_j$. The analogous requirement at $j$ forces the same two partners by the four-site bound. Neither partner can be heavy. Indeed the corresponding path rows are separated by at least two in row index, excluding a shared heavy site. Thus all four rows are E. The four sites of $x$ are precisely $p_i,p_j$ and the two low partners.

Each low partner carries one additional label, shared by the corresponding two neighbor positions. The rows at $i$ and $j$ are therefore paired in one of two ways.

* Matching left with left gives the pairs $(i-1,j-1)$ and $(i+1,j+1)$.
* Matching left with right gives $(i-1,j+1)$ and $(i+1,j-1)$.

Continue whenever the new pair stays in $[4,m-4]$ at separation at least three. The incoming shared low partner fixes the pairing, so the direction cannot change. The pairs lie in chains with constant difference or constant sum of the indices. Every chain reaches a pair with at least one index on the boundary of the interval. For constant sum, move outward to see this. There are at most six such boundary pairs, since a label at a boundary position has at most one other heavy partner in such a pair. Each boundary pair fixes its entire chain by the matching rule, and its two coordinate projections are intervals. This proves the bounded interval assertion for the marked positions.

At $p_i$ a third row in $C_1$ must contain $p_j$, because both low partners are unavailable by Z linearity. In particular it cannot be a single-heavy row. In $J$ this excludes degree three by shortestness. In $G$ that third row would have to disappear at the second shortening.

## 2. A K row cannot disappear at a marked junction of G

Take a marked pair $i<j$ as above, and suppose the third row $S$ at $i$ is K. It contains $p_j$ and is also the third row there. Since it is missing from $C_2$, one of its other two sites has Z incidence one in $C_1$. Such a site lies on no path row.

At either of $i,j$, the labels shared with the predecessor and successor are distinct. Otherwise the common label has three consecutive path sites and a fourth site on $S$ distinct from all three, by Z linearity. That fourth site would have to occur on both rows leaving the run of three, by the slot bound and shortestness. It is heavy because $S$ is K, a forbidden shortcut. Consequently at each of $i,j$ there is only one label capable of a repetition at distance at least three with an interior position. Indeed a repeated label has just two heavy sites.

Write $a,b$ for the labels at $i$ shared with the predecessor and successor respectively. Its remaining label is $x$, shared with $j$. Let $u,v$ be the partners of $p_i$ on $S$ for $a,b$ respectively. They are distinct heavy sites.

**First, $v$ belongs to $T_{i+1}$.** Otherwise the four places of $b$ are $p_i,p_{i+1},v$ and a low extra of $T_{i-1}$. At $p_{i+1}$ the outgoing row $T_{i+1}$ must use that low extra. Its second label repeats at $i-1,i+2$. Another label at $i-1$ repeats with $j-1$ or $j+1$ by following the $x$ partner on $T_{i-1}$. The distance in this second pair is at least three since $j-i\ge3$. These labels are distinct, since the two low extras of $T_{i-1}$ match different labels at $i-1$. Hence neither can be shared with the predecessor at $i-2$, and the shared label there must be $a$. Now $a$ occupies $p_{i-2},p_{i-1},p_i$ and the low extra of $T_i$ matching $a$. This forces $u=p_{i-2}$. The K row $S$ then gives $p_j$ two different labels repeated at distance at least three, with $p_i$ and $p_{i-2}$, a contradiction.

**Next, $u$ belongs to $T_{i-2}$.** Otherwise the same slot count for $a$ forces $T_i$ and $T_{i-2}$ to share a low extra. Its second label repeats at $i-2,i+1$. The matched incoming rows for this repetition are the right row at $i-2$ and the left row at $i+1$. Thus $T_{i+1}$ is E and there is an outward repetition at $i-3,i+2$. The already established $v\in T_{i+1}$ gives $v=p_{i+2}$, since this is the only heavy possibility other than $p_{i+1}$, which is excluded by Z linearity. At $p_{i+2}$ the third row $S$ must then contain $p_{i-3}$ by §1. All four sites of $S$ are path vertices on surviving rows, impossible for a deleted row.

Both $u$ and $v$ are therefore on path rows, contradicting the requisite site of incidence one. All applications above use interior positions even for the outward pair, by the margin of four. This proves that at a marked junction of $G$ the third row is E.

## 3. A window without repetitions

Use local indices centered at the position under discussion. Work with a window having no label shared at separation at least three. The following structural rules apply in its interior, discarding a fixed margin. For definiteness, in applications of this section one may discard 20 positions at either end.

**Path labels.** A label shared by consecutive positions has a maximal run of length two. In fact the run could have at most three positions. The two leaving rows give extra partners at the ends. These are distinct. A common heavy partner gives a shortcut, and a common low partner gives a repeated label on the two outside positions, at separation at least three. Thus the four slots allow exactly two consecutive path sites and two extras. This argument uses only runs whose two outside positions belong to the window.

No label occurs at separation two either. Such a label at $i,i+2$ could not occur at $i+1$ by the run rule. Its two pairs of path partners must coincide by the slot count, as in §1. Consecutive rows cannot share an extra, so $T_{i-1}$ shares a low extra with $T_{i+1}$ and $T_i$ with $T_{i+2}$. Their second labels occur on the pairs $i-1,i+1$ and $i+1,i+3$. Neither can be one of the two consecutive-pair labels at $i+1$, since including either adjacent position in one of those pairs would give a run of three or a separation of at least three. Thus these second labels coincide, contradicting the separation of $i-1$ and $i+3$.

We can consequently write
$$
                       A_i=\{x_{i-1},x_i,y_i\}
$$
with all the displayed label names at different indices or of different letters distinct. Here $x_i$ is shared with $i+1$. An extra on $T_i$ matches a label in $\{x_{i-1},y_i\}$ to one in $\{x_{i+1},y_{i+1}\}$. In type K the two extras have a further common label $t_i$ absent from all path triples in the interior under consideration. Indeed $t_i$ cannot occur at either endpoint of $T_i$. At any other interior occurrence the two incident path rows would need distinct partners. Neither can use either heavy extra of $T_i$ by Z linearity for adjacent rows and shortestness otherwise. This would require at least five sites.

These rules can also be applied on a long interval by trimming ten positions at each end, using the original interval for the run and separation arguments. All applications below involve path rows with both endpoints inside the trimmed interval.

**Excluding a third row.** Suppose $S$ is a third $C_1$ row at $p_0$. In $J$ we need only consider the case where all three rows there are E. Put $a=x_{-1}, b=x_0,c=y_0$. The slots of $a$ force $S$ to use the extra $u$ of $T_{-2}$ carrying $a$. The other two possible partners are already used on incident path rows. Likewise $S$ uses the extra $v$ of $T_1$ carrying $b$. Let $a'$ be the label of $u$ from position $-2$, and $b'$ the label of $v$ from position 2. In particular
$$
 a'\in\{x_{-3},y_{-2}\},\qquad b'\in\{x_2,y_2\}.
$$
The fourth site $r$ of $S$ has label set $A_0+A(u)+A(v)$ by commutation. This contains the three distinct path labels $a',c,b'$. Any extra labels from K rows must cancel because they are outside the path labels and incidence is at most three. Thus
$$
                          A(r)=\{a',c,b'\}.
$$
The site $r$ is neither a local path vertex nor a local extra, since a heavy extra has a label outside these path triples.

The label $a'$ has sites $p_{-2},u,r$ and a fourth site on $T_{-3}$, since $u$ cannot also occur there. This fourth site is an extra $s$ matching $a'$ to a label from $p_{-3}$. Indeed if $a'=x_{-3}$, the consecutive run would require the fourth place besides $p_{-3},p_{-2},u$ to be an extra of $T_{-4}$, whereas it is $r$. Similarly the fourth site for $b'$ besides $p_2,v,r$ is an extra $t$ of $T_2$ with a label from $p_3$. Finally $c$ has slots $p_0,r$ and one extra on each of $T_{-1},T_0$.

As $S$ survived the first shortening, $r$ has another row $F$ in $C_0$. Since $F$ may not use another site of $S$, its three remaining sites must be
$$
 \text{one of }\{p_{-2},s\},\qquad
 \text{one of }\{p_2,t\},\qquad
 \text{one of the two extras carrying }c.
$$
These are distinct partners by X linearity. If $F$ is K, all three are heavy path sites or heavy extras. This is impossible in $J$ because the extras there are low. In $G$ they all lie on surviving path rows. Thus $F$ survives the first shortening, as $r$ also occurs on $S$. Now $r$ has both $F,S$ in $C_1$, so $F$ survives the second shortening as well. Its first and second partners give a path of length at most three between $p_{-2}$ and $p_2$, a contradiction.

Otherwise at most one of the three partners is heavy. A heavy extra would contribute a label outside the path labels which no other site could cancel. Thus at least one of $s,t$ is used and is low. Its label from $p_{-3}$ or $p_3$ cannot cancel. The opposite choice is on the other side, and the extra carrying $c$ has its other label at $p_{-1}$ or $p_1$. All these possible matches are excluded by the path label rules. This contradiction finishes the proof.
