# The local estimate with branching

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Claim and notation

Use the pure CSS basis of [normalization.md](normalization.md), with X and Z supports $A(p)$ and $B(p)$ at site $p$. Both sets are nonempty. A site with at least two Z incidences either has $|A|\le2$ and is called low, or has $|A|\ge3$ and $|B|=2$ and is called heavy. View the heavy sites as edges between Z rows. This proof supplies the local input of [layers.md](layers.md). It uses the short-string argument of [#12131](https://github.com/OpenRSI-Foundation/physics-commons/issues/12131) in a different counting problem. The count here is over a whole connected part of the heavy graph, allowing unrestricted branching.

Take a nonempty connected set $V$ of Z vertices avoiding sites of Z incidence one. Write $R$ for the sites meeting $V$, $W$ for the heavy edges internal to $V$, $v=|V|$, $w=|W|$, and $b$ for the number of crossing heavy edges. The binary cycle rank of the induced graph is
$$
\rho=w-v+1.
$$
Parallel edges are permitted. Put $U=R\setminus\{\text{all heavy sites}\}$. Set addition denotes symmetric difference.

We prove that there are $O(1+b)$ exceptional sites in $R$, including every crossing edge, and a binary matrix $T$ as follows. Each row $T_x$ is a bounded sum of low sites, uses only sites within bounded distance of the X row $x$ in the original incidence graph, and vanishes if $x$ does not occur in $R$. For every nonexceptional $p\in R$,
$$
\sum_{x\in A(p)} H_X T_x^{\mathsf T}=A(p).
$$
In particular each low site is used only a bounded number of times by bounded incidence. All constants are absolute. Low sites outside $R$ may be used.

## An auxiliary graph and its budget

Make a graph on all X labels occurring in $R$. Each $e\in U$ is an edge on the two labels of $A(e)$ or a half-edge at its one label. A half-edge has no second vertex. Give $e$ multiplicity
$$
m_e=|B(e)\cap V|\ge1,\qquad F_e=B(e)\setminus V.
$$
In particular $F_e\ne\varnothing$ when $m_e=1$. We count distinct physical sites as distinct edges even when their endpoints agree.

For a vertex $x$ let $d_x$ be its number of incident edges including half-edges, let $f_x$ be its number of occurrences on $W$, and put
$$
t_x=\tfrac12\sum_{e\ni x}m_e,\qquad S_x=2f_x-3t_x.
$$
Then $d_x+f_x\le4$. Call the at most $39b$ labels on crossing heavy edges boundary vertices. At every other vertex $t_x$ is an integer. Indeed summing the commutation equations with all Z rows of $V$ counts internal heavy sites twice and the low sites with multiplicity $m_e$.

For each connected component $C$ of the auxiliary graph use the score
$$
S(C)=\sum_{x\in C}S_x-\frac32\sum_{\text{half-edges in }C}m_e.
$$
The total score satisfies
$$
\begin{aligned}
\sum_C S(C)&=2\sum_{p\in W}|A(p)|-3\sum_{e\in U}m_e\\
&\ge 6w-3(4v-2w-b)=12(\rho-1)+3b.
\end{aligned}
$$
We will show that away from boundary vertices a positive component costs at most eight units of score and gives one independent cycle on $W$. The strict gap between twelve and eight controls both the cycle rank and all losses in the estimates below.

## Strings of single-use edges

Call edges with $m_e=1$ single-use. We first record facts about paths of vertices with exactly two single-use edges and no other incident edges. At a nonboundary vertex of this kind with $f_x=1$ or $2$, write its type as $1$ or $2$. A type $2$ vertex satisfies $F_e=F_{e'}$ for the two edges there, since its row is full and commutes with the Z rows outside $V$. At a type $1$ vertex with $F_e\ne F_{e'}$, its one remaining site $s$ must be outside $R$, with
$$
B(s)=F_e+F_{e'}.
$$
The arguments in this section also apply to a formal type $2$ vertex with two single-use edges and the same equality of the two $F$ sets, provided its row is full and contains no site outside $R$. We specify the use of formal vertices below.

A string consists of consecutive such vertices, with its incident single-use edges, ending on other vertices or at missing ends of half-edges. Its interior vertices, the letters of the string, are distinct and do not occur as ends. The two end labels may agree. For summing $A$ sets write a missing end as zero. Define the surplus $\sigma$ as the number of letters $2$ minus the number of letters $1$. A cycle of letters has the analogous definition.

**String bounds.** A string has surplus at most three. Equality requires equal end labels, where two missing ends count as equal. For a string with $\sigma\ge-D$, the number of equal adjacencies is $O(1+D)$ for $D\ge0$. In particular a long such string consists mainly of alternating intervals.

Here and below we can handle a string of length zero by the same upper bound. For the proof, consecutive letters $2$ force the same nonempty exterior set $F$ at all the corresponding steps. A run of $j$ such letters thus uses $j+1$ distinct sites at each Z row of $F$. It follows that $j\le3$, and $j=3$ requires the two flanking labels to coincide, by summing their $A$ sets in that row. It can only be the entire string $222$ with equal ends.

Consider a run $22$ flanked by two letters $1$ of labels $a,b$. Each Z row of its common $F$ uses three steps and must have a fourth site $s$ with $A(s)=\{a,b\}$. This site is outside $R$. Indeed $a,b$ each have their two single-use edges and one internal heavy site, and no step between $a,b$ occurs. The remaining site at each must therefore be this same $s$. In particular $F\subseteq B(s)$. The two steps just outside the pattern $a,2,2,b$ have the same exterior set $J=F+B(s)$, disjoint from $F$. Every row of $J$ contains $s$.

Two consequences give the spacing bounds.

* Such an interior run $22$ cannot be separated from another run of twos by just one $1$, except in an entire string $21221$ or its reversal with equal end labels. Indeed if the letter preceding $a$ is a $2$ of label $u$, the two steps at $u$, the step after $b$, and $s$ exhaust a row of $J$. Commutation forces the label before $u$ and the label after $b$ to agree.
* Two interior runs $22$ cannot be separated by just two letters $1$. The step between these ones is an exterior step for both runs. A row of its exterior set would have to contain this step, the other two exterior steps, and the two distinct sites $s$ given by the two different pairs of flanking labels. This requires five sites.

Exclude the short exceptional strings just listed. If there are $k$ runs $22$, allowing one separating $1$ per gap between runs of twos gives $\sigma\le 1+k$. For each end of a gap adjacent to an interior run $22$ an extra $1$ is required, including two extras if both ends are so adjacent. Hence if $h$ of the $k$ runs are interior, $\sigma\le 1+k-2h$. In particular $\sigma\le3$, and equality with three requires $k=2$, both at the ends, with one $1$ in every gap. These bounds include strings with no twos. Since $h\ge k-2$, they also give $k\le5+D$ when $\sigma\ge-D$. The counts of $22$ and $11$ adjacencies differ by $\sigma$ up to an error of at most one, by counting the endpoints of runs. This proves the adjacency estimate.

To check equality, the remaining pattern is two end runs $22$ with zero or more single $2$ runs between them, separated by single $1$ letters. The exterior sets of the runs of twos are pairwise disjoint. Indeed two runs sharing an exterior row would need at least four steps. Equality would involve two interior single $2$ runs, and the corresponding endpoint pairs are distinct, so commutation forbids it. Each intervening $1$ must have an exterior site with $B$ set the union of the two neighboring exterior sets. These sites are distinct since the sets of runs are disjoint. Choose one Z row from each run's exterior set. It contains exactly the steps of that run and the intervening sites on either side when present, a total of four. Adding these commutation equations cancels the intervening sites and leaves just the end labels. Thus the ends agree.

**Alternating intervals.** In a string of alternating types, consider consecutive letters $2$ flanked by letters $1$. Write $r_i,r_{i+1}$ for the labels of these two flanking ones and $F_i$ for the common exterior set at that $2$. The $F_i$ are pairwise disjoint by the four-step argument above. The intervening site $s_i$ at $r_i$ has $B(s_i)=F_{i-1}+F_i$, so these sites are distinct and each has at least two Z incidences. A row of $F_i$ sees the two steps and both adjacent sites $s_i,s_{i+1}$, and gives
$$
 A(s_i)+\{r_i\}=A(s_{i+1})+\{r_{i+1}\}.
$$
Whenever there are five consecutive such sites, the common set must vanish by the X row-weight bound. Indeed a label in that set is on all five sites unless it is one of the five distinct $r_i$. In that case it is on the other four and already occurs inside $R$. Thus the $s_i$ are low singletons. In particular in a sufficiently long alternating interval, all its letters have bounded distance along the string to a low singleton, including letters near its ends. For instance, every alternating segment of 17 letters contains seven internal twos flanked by ones, hence at least six intervening sites. The same applies to a long alternating subinterval of a cycle.

**Cycles of letters.** The cyclic surplus is at most four. If it is positive, there are at most two letters $1$ and at most six letters in total. To see this, if all letters are $2$, the common exterior row bounds the length by four. If the length is at most four and there are some ones the claim follows immediately. On a longer cycle there cannot be three consecutive twos. For a pair $22$ the two flanking ones must use a common site $s$ as above, since on a cycle of length greater than four these two ones are not adjacent. The same spacing rules apply, except that a one-letter gap next to a $22$ may close a cycle of exactly five letters, and a two-letter gap between two $22$ runs may close a cycle of exactly six letters. In the latter case the two pairs of flanking labels can coincide. These small cycles have at most two ones if their surplus is positive. On a cycle of length greater than six, each run $22$ requires at least one extra separating one at each end of its neighboring gaps, so the surplus is nonpositive. This last conclusion also follows for a single run $22$ since then all other letters are ones. Cutting a long cycle at any one vertex and dropping that vertex gives the preceding adjacency estimate with $D$ increased by one.


## Connected pieces using higher multiplicities

Remove all edges and half-edges of multiplicity one, retaining their endpoints. A piece is a connected component of what remains, including isolated vertices. Write $l$ for its number of vertices, $j$ for its number of ordinary internal edges, $u$ for its number of half-edges, and $a$ for its number of incident ends of the removed edges, counting a removed half-edge once. All $j+u$ retained edges have multiplicity at least two. Define
$$
 R_D=2\sum_{x\in D}f_x-3\sum_{e\text{ retained in }D}m_e .
$$
We use a separate letter $D$ for a piece. For an entire auxiliary component the score is the sum of the $R_D$ minus three per single-use edge or half-edge. The row budget gives
$$
 R_D\le8l-10j-8u-2a\le10-2l-8u-2a.                    \tag{1}
$$
Indeed at most $4l-2j-u-a$ slots can be on $W$, and $j\ge l-1$. A piece containing a boundary vertex will always be kept as a junction. Such pieces number at most $39b$.

For a piece free of boundary vertices consider the following cases.

* If $a=0$ it is already a whole component, treated below.
* If $a>0$ and $u>0$, (1) is strictly negative. If $u=0$ then $a$ is even by the parity of the $2t_x$. When $l=1,a=2$ with no retained edge, the vertex with $f_x=1,2$ is an ordinary letter. Leave $f_x=0$ as a junction of score $R_D=0$.
* The only remaining possibility with $a>0$ and $R_D>0$ is $l=2,j=1,u=0,a=2$. Positivity forces multiplicity two and both rows full, since one more incidence in the multiplicity sum loses three and an unused slot loses two. By parity the two single-use ends are on the same vertex $x$. The other vertex $y$ has three internal heavy sites and the retained edge $e$. Commutation at $y$ outside $V$ forces $F_e$ empty. Hence at $x$ the two single-use edges have equal exterior sets. Replace the piece by a formal letter $2$ at $x$, keeping track of $y$ as an attached vertex. Its contribution after subtracting the two incident charges of $3/2$ is $R_D-3=-1$, so deduct two from the formal letter's surplus. Neither row has any site outside $R$.

All other pieces with $a>0$ are junctions. Thus a junction away from the boundary has $R_D\le0$. Every such junction with $R_D=0$ has bounded size by (1). Ordinary and formal letters have exactly two single-use ends. Join consecutive letters into maximal strings. Junction endpoints count **individual labels**, even if several labels belong to one piece. A single-use edge directly between junctions or from a junction to a missing end gives a string of length zero. Components consisting entirely of letters are cycles or strings between two missing ends. This describes all single-use edges. There is no choice of a pairing of edges at a junction.

For a string with $j'$ letters and two ends there are $j'+1$ single-use edges, including any half-edges. Each ordinary letter contributes $2f_x-3$ after paying for its two incident ends, and a formal one contributes $1-2$. Thus its total after accounting for the two further ends is
$$
 \sigma-3-2\,(\text{number of formal letters}).             \tag{2}
$$
For a cycle of letters omit the $-3$. It follows that the total score is the sum of all junction $R_D$, the terms (2), and these cycle terms. Single-use half-edges need no separate correction in this formula.

## Positive components give independent cycles

For any auxiliary component $C$ disjoint from boundary vertices let $P_C$ be the sum of its X rows restricted to $W$. If it has no half-edges then the contributions on all low sites cancel. Its restriction to $R$ is exactly $P_C$. Commutation with the Z rows in $V$ makes $P_C$ a binary cycle in the heavy graph on $V$.

We claim that every positive component without boundary vertices has no half-edges, has score at most eight, and the sum of its X rows equals $P_C$ up to a combination of basis rows entirely outside $R$. We check the only two cases that can be positive by (1), (2) and the string bounds.

**A piece with no single-use ends.** A half-edge precludes positivity by (1). A cycle of retained edges also precludes it. Thus this is a tree on $l\le4$ vertices. Put $g=\sum_e(m_e-2)$ on the tree and let $z$ be the number of unused row slots plus occurrences outside $R$. Then
$$
                    R_D=10-2l-2z-3g.
$$
In particular $R_D\le8$. All retained multiplicities are even by taking the parity sum on either side of a tree edge. Positivity implies $g=0$ when $l\ge2$. All residual outside sites in the sum of the rows have zero combined B set, since internal sites of $W$ have B sets wholly in $V$ and the low sites cancel. No single residual site is possible.

For $l\ge3$ the budget permits at most one outside occurrence, so there is no residual. For $l=1$ there is a nonempty cycle within one row, of length at least two. A residual pair would mean the row is a union of two pairs with identical B sets within each pair. This contradicts normalization. For $l=2$ at most two outside occurrences are possible. If both occur in the same row, the opposite row is full with three heavy sites. The retained edge has empty exterior set. The row with the two outside occurrences consists of this retained edge, one heavy site with the same B set, and the matching outside pair. This again contradicts normalization. If one outside occurrence is in each row, either they cancel or [the external pair argument](normalization.md#external-pairs-in-the-local-count) expresses the residual using only basis rows outside $R$.

**A cycle of letters.** Positive score implies positive cyclic surplus, hence length at most six, surplus at most four and at most two letters $1$. Only those ones can have exterior sites. A single residual site is impossible. With two ones and positive surplus the length is five or six, there is a run $22$ flanked by these ones, and they are not adjacent. The three steps in the common exterior row of that run force the same fourth site at both labels, as in the string proof. The exterior occurrences therefore cancel. The attached vertices at formal letters have no exterior occurrences.

This proves the claim. A nonempty sum of distinct positive-component projections cannot vanish. Otherwise the corresponding disjoint nonempty sets of X basis rows, all meeting $R$, would sum to a combination of rows not meeting $R$. This contradicts independence. Thus there are at most $\rho$ positive components disjoint from boundary vertices. In particular their total score is at most $8\rho$.

## Bounding losses and constructing the correction matrix

Discard from the accounting just performed the positive components without boundary vertices. They have boundedly many vertices each. For the remaining components allocate eight units to every junction containing a boundary vertex. Every other contribution is nonpositive, using the **net** score for cycles. Define the loss as the sum of the following nonnegative differences in the remaining components.

* For a junction with boundary vertices use $8-R_D$, and for any other junction use $-R_D$.
* For each string use the negative of (2), and for a cycle use its negative net score.

Let $\Lambda$ be this sum. Combining the lower and upper counts gives
$$
  12(\rho-1)+3b\le 8\rho+8\cdot39b-\Lambda.
$$
Consequently $\rho+\Lambda=O(1+b)$.

Here are details that convert this bound into control of sizes, including the zero-loss cases.

1. All junctions with a boundary vertex or positive loss have total size $O(1+b)$ by (1). Each has at most four single-use ends per vertex. A zero-loss junction away from the boundary has bounded size. If all strings touching it have zero loss, each returns to the very same label by the equality rule. The piece and its returning strings then constitute a whole connected component. All other zero-loss junctions touch a string of positive loss, so their number is at most twice the number of such strings.
2. Except for whole components of score zero without boundary vertices, the total number of strings and cycles in the remaining accounting is $O(1+b)$. Indeed the preceding step controls all junctions in these components. A component consisting of a single string with missing ends or a cycle and negative score incurs at least one unit of loss. Formula (2) and the cyclic version show that the sum of numbers of formal letters and equal adjacencies in these strings and cycles is $O(1+b)$. For cycles with positive surplus but nonpositive net score use the length bound of six. For the others use the adjacency estimate with $D$ equal to the loss. A cycle of alternating letters can be cut once for this purpose.
3. Split each such string or cycle into alternating intervals at equal adjacencies. Every letter in a sufficiently long interval has a path of bounded length along low sites to a low singleton, by the alternating-interval argument. A formal letter's attached label is only one low edge farther away. All letters in shorter intervals together number $O(1+b)$. Mark these short pieces, the junction vertices counted above, the boundary vertices and the discarded positive components as exceptional labels. The total number so marked is $O(1+b)$.
4. A whole component of zero score without boundary vertices needs a little care, since there can be many of them. It is a single piece without ends, a bounded junction with returning strings, a single string between missing ends, or a cycle of letters. All losses in its junction and string accounting vanish, or it is a cycle of zero net score. Thus it has boundedly many pieces apart from a bounded number of alternating intervals of arbitrary length. If one such interval is long, **all** labels in the component are at bounded distance along low edges from a low singleton. Indeed each long interval has these singleton paths throughout, and the union of all short intervals and junctions here has bounded size. If no interval is long, the component has bounded size. In a bounded component a half-edge also gives such paths. For the remaining bounded components without half-edges, at most $39\rho$ have $P_C\ne0$. Choose a spanning tree in $W$ on $V$. Any nonzero cycle must contain one of the $\rho$ nontree edges, each of which carries at most 39 X labels. Mark those bounded components with nonzero projection as exceptional as well.

For each label with the stated short path to a low singleton, take $T_x$ to be the sum of the path coordinates and that singleton. Then $H_X T_x^{\mathsf T}$ is exactly the unit at $x$. In a remaining bounded component without half-edges and with $P_C=0$, choose one root and take the low path to it for each label. This gives the unit at $x$ plus the root unit. The root contributions cancel on every site of $R$ since the component has zero projection and no half-edges or crossing incidences. Set all other $T_x$ to zero.

Declare all sites in $R$ incident to exceptional labels, and all crossing edges, exceptional. Their number is $O(1+b)$ by row weight. Each other site satisfies the required identity. Bounded path lengths give bounded row weight and the locality condition, and bounded incidence in the original graph gives bounded column weight. This completes the local estimate.
