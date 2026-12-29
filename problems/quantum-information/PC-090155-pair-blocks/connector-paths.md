# The path bound with exceptional five-site Z checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a sufficient condition on the **output** of a CSS reduction. The reduction itself has separate hypotheses. In particular, this theorem alone does not settle PC-90155. The proof uses the ordinary-row case of [#12410](https://github.com/OpenRSI-Foundation/physics-commons/issues/12410), and spells out where an additional kind of row can enter the argument.

## 1. Model

Let $A(p)$ be the set of X checks through site $p$, called its labels. All X checks have weight at most four and any two distinct ones meet at most once. Equivalently, two sites share at most one label. Assume both check lists have bounded incidence and all $A(p)$ are nonempty. Take a set $D$ of distinguished sites. The Z checks are of the following three kinds.

1. An ordinary row avoids $D$ and has weight at most four.
2. A short row through $a\in D$ has weight at most three and contains no other member of $D$.
3. A special row consists of $p,q,a_1,a_2,a_3$ where
   $$
   A(p)=\{x_1,x_2,x_3\},\qquad A(q)=\{x'_1,x'_2,x'_3\},
   \qquad A(a_i)=\{x_i,x'_i\}.
   $$
   The six labels are distinct, and precisely $a_1,a_2,a_3$ belong to $D$. Each $a\in D$ occurs on exactly one special row.

The five supports in a special row have the incidence pattern of the vertices of $K_{2,3}$ with its six edges as labels. The endpoints $p,q$ may be used again on other rows.

**Theorem.** For $k>0$ this model satisfies $d^2=O(n)$, with the implicit constant depending only on the incidence bound.

A site of X incidence at least three is heavy. The rest are low. Each heavy site in a Z row has exactly three labels. For an ordinary row through it, the other three sites must each meet it on a different label. A short row through $a\in D$ has no heavy site by the same argument. More explicitly it consists of $a,u,v$ with
$$
 A(a)=\{x,x'\},\qquad A(u)=\{x\}+t,\qquad A(v)=\{x'\}+t
$$
for $t$ zero or a single other label, after possibly exchanging $u,v$. Equality of two columns of size two is impossible. The form follows by commutation and X linearity.

On an ordinary row with at least two heavy sites we have the two familiar cases E and K. The two heavy sites share one label. The two remaining sites pair up the other labels across the heavy endpoints. In E they have just these projected pairs, in K they also share one further label and are themselves heavy. This follows by commutation and X linearity, since there is at most one common label of the two extras.

## 2. Shortening without closing through distinguished sites

Assume $d>8$. Add all minimal dependencies of size at most four on the X columns **avoiding $D$** as ordinary Z rows. They are stabilizers by distance. Keep the specified short and special rows. The completed list has bounded incidence. To enumerate a minimal dependency starting at any site, repeatedly choose the first violated X equation and branch on at most three other sites in it. At most three such steps are needed. Denote the resulting list by $C_0$ and its site adjacency graph, joining sites on any common check, by $H$.

Use the two shortening steps of [#12410, §2](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9207d98d381a3e57b37522fa396d48d8e45c83/problems/quantum-information/PC-090155-one-sided/proof.md) with one restriction.

* In the first pass, skip every heavy site on a special row. Color heavy sites with boundedly many colors, separating sites on a common Z row. For each color in turn consider the current ordinary rows at each eligible site $r$. Join two if they have another position in common. If the family is nonempty and connected, delete $r$ and all its rows, projecting X rows only, keeping all X indices. This gives $C_1$ after the last color.
* In $C_1$ remove every Z row with a site of Z incidence one, choosing one such site per removed row and deleting these pivots only. Again project X and keep its indices. This gives $C_2$. The second operation can remove any of the three kinds of Z row.

For two joined ordinary rows their sum has weight at most four and avoids every same-color pivot and $D$. Decompose it into disjoint minimal dependencies. They are still in the list because X columns at surviving sites never change. Thus one pivot row per deleted site suffices modulo retained rows. In each simultaneous step the pivot matrix is an identity, the Z rank drops by the number of pivots, and the X rank stays fixed by commutation with the pivot rows. A Z logical lifts by zero and an X logical by satisfying the pivot rows. Triviality of either lifted logical would imply triviality before lifting by the identity or projection respectively. The lift costs only a constant factor by bounded incidence and boundedly many steps. In particular $k$ stays fixed and $d(C_0)\le O(1)d(C_2)$.

Every site on a surviving row has at least two Z incidences in $C_1$, and every site of at least two such incidences survives as a column. An ordinary dependency of size at most four avoiding $D$ and containing a heavy site must have size four and be minimal, since the three labels require three distinct partners. It is available whenever all its sites survive.

## 3. Geodesics and repetitions

In $C_2$ make a graph $G$ on the heavy sites, joining any two on a common Z row. Choose a shortest path $p_0,\ldots,p_m$ and a witnessing row $T_i$ between consecutive vertices. The extras of a witnessing row are its sites other than those two vertices. They are either the two matches in E or K, or the three distinguished matches on a special row. No extra can be a path vertex. Nonconsecutive path rows cannot share a heavy site by shortestness. Consecutive ordinary rows intersect just at their shared path vertex, as a second common site would yield a short ordinary dependency containing both outer vertices and hence a chord. If either row is special the same intersection property follows from its unique distinguished sites and shortestness.

Here are the details on labels that recur along the path. They reduce to [#12410, path proof §§1–3](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9207d98d381a3e57b37522fa396d48d8e45c83/problems/quantum-information/PC-090155-one-sided/paths.md). We include the mechanism to specify the reduction.

For a pair of interior positions at separation at least three sharing a label, the two incident rows at each must use distinct partners for that label. These partners cannot be the other vertex of the pair. The four-site bound forces exactly the same two partners at the two positions. They are shared low extras. Neither is distinguished, because a distinguished site occurs on just one possible path row. **All four incident rows are E.** The second label at each shared extra pairs the corresponding neighboring path positions. Following such pairs while interior and at separation at least three gives chains of constant sum or constant difference of the two indices. The incoming match fixes the continuation as the other partner must be used. Each chain reaches an interval endpoint in at least one direction. A shared label has only two heavy occurrences, so at most six chains arise from the two ends of the interior interval.

Cut at endpoints of the projected index intervals of these chains, counting coincident projections with multiplicity. In each remaining interval the number of labels with a distant partner is constant. Trim a fixed margin to disregard chain ends. If at least two such labels occur at each position, both extras of every E row are used by the continuations, leaving the third label unchanged throughout. That label has at most four sites.

For exactly one repeated label $R_i$ at each position, every shared-label run has size two. Its two leaving rows use distinct extras for that label, since a common extra would have a second label repeated at the two exterior positions, different from the continuation of $R$. This leaves just two vertex slots. Thus away from ends we have
$$
 A(p_i)=\{x_{i-1},x_i,R_i\},\qquad
 A(c_i)=\{R_i,R_{i+1}\},\qquad A(d_i)=\{x_{i-1},x_{i+1}\}.
$$
Here $c_i,d_i$ are the two ordinary extras. Every $x_i$ is saturated by $p_i,p_{i+1},d_{i-1},d_{i+1}$, none distinguished. In particular **a special row cannot be an additional row at $p_i$**, as it would need a distinguished partner for $x_i$. All possible ordinary rows at $p_i$ are exactly as in §2 of the cited path proof. For completeness, if $p_j$ is the distant partner of $R_i$, the partner choices are
$$
\begin{array}{c|ccc}
 R_i & c_{i-1} & c_i &p_j\\
 x_{i-1}& p_{i-1}& d_{i-2}&d_i\\
 x_i& p_{i+1}&d_{i-1}&d_{i+1}.
\end{array}
$$
Using $c_i$ forces $p_{i+1}$ to cancel $R_{i+1}$ since the other $d$ sites carry only $x$ labels and $p_{i-1}$ cannot be its distant partner. The last column is then fixed and has at least two labels, which determine the site. The left choice gives the other path row. With $p_j$ a K row would require both neighboring vertices, which share no label. In an E row for $j>i$, the $x_{i-1}$ partner would be $d_{i-2}$ or $d_i$, forcing $x_{i-3}$ or $x_{i+1}$ at $p_j$, impossible by saturation. Reverse the path for $j<i$.

Consequently only the path rows meet these interior vertices in $C_1$. Commutation on $x_{i+1}$ implies equality of the nonempty exterior row sets of $d_i,d_{i+2}$, removing their own path row from each. These are non-distinguished low sites with a common label, so no special row can contain both and a common exterior row has weight at most four. Iteration on five such distinct sites contradicts this bound. This eliminates long intervals with repetitions, including repeats lying outside the current interval. Only boundedly many trimmed positions and intervals have been used.

On a remaining interval with no distant repetitions, each shared-label run has size two by the same leaving-row argument, since a repeated extra would again require two E rows and a distant repetition. A label shared at positions $i,i+2$ would similarly force two shared partners, hence all four incident rows ordinary of type E. The consecutive-intersection rule pairs $T_{i-1}$ with $T_{i+1}$ and $T_i$ with $T_{i+2}$. The other labels of the two shared extras occur on the pairs $i-1,i+1$ and $i+1,i+3$. Neither can be shared with a neighbor at $i+1$, by the run rule and absence of distant repetitions. Thus both must be the third label there, giving a distant repetition. All statements discard a bounded margin at each end.

Write $x_i$ for the label common to $p_i,p_{i+1}$ when $T_i$ is ordinary. On a special row there is no common label. Call labels occurring at just one path position single labels, allowing two or three at a vertex. The occurrences of each label now form one interval of length one or two. Every $x_i$ is saturated by the two vertices and two extras of $T_{i-1},T_{i+1}$ respectively. A K decoration is outside all interior path triples. Otherwise two further partners at the other vertex would be needed, distinct from both heavy extras by shortestness and consecutive intersections, exceeding four sites. Work on the interval trimmed to such interior positions.

## 4. Additional rows at a vertex

Write $V$ for the path rows of such an interval. We show that every interior path vertex has only its two path rows in $C_1$, except possibly rows with three low singleton extras at vertices flanked on both sides by special rows. These exceptions have no other heavy vertex and are handled separately in the projection.

**A special row and an ordinary row.** Put the vertex at index 0 with $T_{-1}$ special and $T_0$ ordinary. The common label $x_0$ has partners $p_1$, the distinguished extra $a$ on $T_{-1}$, and an extra $u$ on $T_1$. Write $A(a)=\{x_0,w\}$ where $w$ is at $p_{-1}$. A short row through $a$ exists in $C_1$ as its special row survived. It cannot use a heavy site or another distinguished site. Thus $u$ is an ordinary low extra, $T_1$ is E, and the short row is
$$
 \{a,u,v\},\qquad A(u)=\{x_0,z\},\qquad A(v)=\{w,z\},
$$
where $z$ is at $p_2$. The low site $v$ lies off $V$ since its two labels are separated by the intervening vertices. Thus $z$ is a single label, saturated by $p_2$, the steps at $T_1,T_2$ and $v$.

Any additional special row at $p_0$ would need a new distinguished partner of $x_0$, impossible. An ordinary row cannot use $a$. If it used $u$, then $z$ would have to cancel on a partner of one of the two single labels of $p_0$. None of the other three sites of $z$ carries either label. If it uses $p_1$, the partner of $x_1$ must also match a single label of $p_0$. Of its three candidates $p_2$ and the two extras on $T_0,T_2$, only the $T_0$ extra can do so. The other extra is then fixed by its column, giving $T_0$. This argument also handles the reverse orientation.

**Two ordinary rows.** Use $A(p_0)=\{x_{-1},x_0,y_0\}$. No extra special row is possible. For either shared label its only possible distinguished partners are already assigned to their unique special rows elsewhere on the path. An extra ordinary row $S$ cannot use $p_1$, since the partner of $x_{-1}$ must then match a label at $p_1$, and among $p_{-1}$ and the extras of $T_{-2},T_0$ only the $T_0$ extra can do so. This forces the last extra and gives $T_0$. The same holds on the left.

The partners of $x_{-1},x_0$ must therefore be extras on $T_{-2}$ or $T_0$, and $T_{-1}$ or $T_1$, respectively. A special row as source is excluded since $S$ avoids distinguished sites. The labels matched to $x_{-1},x_0$ occur at positions
$$
                 s\in\{-2,1\},\qquad h\in\{-1,2\}
$$
respectively. They are different, as even in the adjacent cases the ordinary matched steps exclude the common label on the intervening edge when it could coincide. More explicitly the pair $(-2,-1)$ excludes $x_{-2}$ on the first match and the pair $(1,2)$ excludes $x_1$ on the second. Neither matched label is $y_0$. The remaining site $r$ of $S$ has exactly these three labels since any K decorations are outside the triples and must cancel. It cannot be a local heavy extra, which would have an outside label, or a local vertex, since only $p_0$ has $y_0$. Neither matched label can be shared by adjacent path vertices by saturation. Denote them by $y_s,y_h$. Each of $y_s,y_0,y_h$ is saturated by $r$, its path vertex, and its two incident extras.

At the time $r$ was tested in the first shortening, it was eligible. Indeed any distinguished partner for one of these labels was already used on the path by its unique special row, which does not contain $r$. The row $S$ and all the local path rows are present at that time.

If the three indices are consecutive, write them $a-1,a,a+1$. Both internal rows are ordinary by the choices above. On each internal row the two chosen single labels cannot match each other since this would share two labels with $r$. Thus the chosen single label at either outer vertex matches the other shared label at $p_a$, and $y_a$ matches the remaining label at that outer vertex. The remaining label can itself be single if the next edge out is special. Denote the internal extras carrying $y_{a-1},y_a$ on the left by $e_-,f_-$ and those carrying $y_a,y_{a+1}$ on the right by $f_+,e_+$. The three supports
$$
 \{r,p_{a-1}, f_-,e_+\},\qquad
 \{r,p_a,e_-,e_+\},\qquad
 \{r,p_{a+1},e_-,f_+\}
$$
include $S$ at position 0 and differ successively by the two internal ordinary rows. Hence all three are available by the restricted closure, since they avoid $D$ and contain $r$. They are connected by sharing a second site and use all possible partners of $y_a$ at $r$. This connects the entire row family at $r$.

If the indices are $-2,0,2$, any row at $r$ avoiding the other sites of $S$ must choose a partner at $p_{-2}$ or the extra of $T_{-3}$, one at $p_2$ or the extra of $T_2$, and a partner of $y_0$ from the extras of $T_{-1},T_0$. If the left choice is $p_{-2}$, it contributes a label other than $y_{-2},x_{-2}$ which is absent on both other choices. Otherwise that left step, necessarily ordinary, contributes a label from $p_{-3}$ absent on the other choices. These cannot cancel even with K decorations. Thus no such row exists, and again the family is connected. In both cases the shortening would have deleted $r$, a contradiction.

**Two special rows.** Each label $y$ of this vertex $p$ occurs on two distinguished steps. A short row through either step needs a non-distinguished low partner of $y$. The unique fourth site $u_y$ must therefore be such a partner and occur on both short rows. Consequently no additional special row at $p$ is possible. Any ordinary row there must consist of $p$ and the three low sites $u_y$. Even at a boundary of a stretch such a row causes no extra edge in $G$.

To check the singleton assertion, let $y_i$ for $1\le i\le3$ be the labels at $p$ and $z_i,w_i$ their respective matches on the left and right. These nine labels are all different by the no-repetition conclusion. Write $A(u_{y_i})=\{y_i\}+t_i$ with $t_i$ zero or a single label. The two short rows through the corresponding steps must also contain sites with columns $\{z_i\}+t_i$ and $\{w_i\}+t_i$, allowing a missing site if this is zero. If an ordinary row through $p$ exists we have $t_1+t_2+t_3=0$, so any nonzero $t_i$ has a matching $t_j$ for $j\ne i$. The common label is different from $y_i,z_i,w_i,y_j,z_j,w_j$ by X linearity with the two distinguished steps on each side and the definition of $t_i,t_j$. Therefore all six sites carrying it are distinct, exceeding the four-site bound. Thus such a row has only low singleton extras. Furthermore, at a vertex flanked by two special rows every $u_y$ has at least two distinct incidences, as its two short rows contain different distinguished steps. These low columns survive into $C_2$.

## 5. Counting steps with virtual labels

Work on any interval obtained in §§3–4. View a label as a vertex spanning its one or two consecutive positions. Across each path row the shared label, if present, continues unchanged, while each remaining match gives a directed step from the left label to the right label. The three directed paths so obtained are disjoint since every label occupies just one interval. Each step is a different physical extra, since the labels fix the transition, with K decorations outside the path triples. Non-distinguished low steps cannot be duplicated as extras and heavy steps cannot be reused by shortestness.

For a distinguished step $a$ matching $x$ to $z$, insert an auxiliary label $q_a$ and replace this step by two formal steps with columns $x+q_a$ and $q_a+z$, identifying symbols with unit columns. Do this in the projected row equations only, with no change to the code. A row outside $V$ that contains such a step must be a short row of length at most three, and after replacement it has length at most four. It contains both new steps. All other exterior rows keep their physical sites. Project onto the actual labels of the interval and the auxiliary labels. Each step now projects to the sum of its two endpoint labels.

For each step $e$ let $F_e$ be its nonempty set of exterior rows in $C_1$. This is nonempty by the second shortening and the distinctness of physical extras. Both halves of a distinguished step have the same exterior set. Write one word on each of the three directed paths, omitting its endpoint labels. Write 1 for an actual single label, 2 for a shared label or for any auxiliary label. At each 2 the two incident steps have identical exterior sets, either by saturation of a shared label and §4, or by construction. At each 1 with unequal exterior sets $F,F'$ there is a fourth site $u$ off $V$ with Z set $F+F'$ by commutation, subject to the following qualification. When the vertex has a third row as in the last case of §4, its three labels have two distinguished steps each, and their fourth sites are already surviving low singletons. The exterior equation then includes that third row. In particular, if the fourth site carries a *second* path label, no qualification is needed.

Here are the weight facts governing these formal rows. Any exterior row containing two successive steps is of length at most four, since a special row outside $V$ cannot use a distinguished step of $V$, and its two non-distinguished positions have disjoint label sets. Likewise any exterior row containing three distinct steps is of length at most four. These facts also hold for auxiliary steps by the short-row length bound. An exterior special row can never be the row used to equate the sets across a 2.

For clarity we give the spacing argument adapted from [#12410, projection §2](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9207d98d381a3e57b37522fa396d48d8e45c83/problems/quantum-information/PC-090155-one-sided/projection.md). A word cannot contain 222 since four successive steps in a common row leave their two distinct outer labels uncancelled. For $1,2,2,1$ with outer labels $a,b$, a common exterior row of the three middle steps must have a fourth site $s$ projecting to $a+b$. It cannot be a formal step, and it is outside $V$ since the three physical sites already used at each of $a,b$ are disjoint. In detail the two 1's are at different positions of the directed path, no vertex contains both, and the intervening steps include at least two different physical steps since no two auxiliary labels are adjacent. A K decoration cannot supply a path label. The fourth site is therefore forced for every row of their common exterior set $F$. It has two path labels, so neither endpoint has the qualification above. The two outside steps consequently have the same nonempty exterior set $J=B_{C_1}(s)+F$, where $B_{C_1}(s)$ denotes the set of rows through $s$. As $F\subseteq B_{C_1}(s)$ every row in $J$ contains $s$ and $J$ is disjoint from $F$.

If the next 2 on a side is separated by just one 1, a row of $J$ contains $s$, the two outside steps and a further step across that 2. Their projected sum is nonzero since the two outermost labels are distinct. When two such double runs have just two intervening 1's, a row through the joining step must also contain the two further outside steps and the two distinct forced fourth sites. This requires five positions in a row containing three steps. Both contradictions use only the weight facts just established.

In a word with $b$ runs of twos let $h$ count interior double runs, omitting the first and last runs from this count. There are at most $b+h+2$ twos and at least $b-1+2h$ ones, charging an additional one on each side of an interior double. Thus the surplus of twos over ones is at most $3-h$. The elementary endpoint argument also covers $b=0$. If the interval has $l$ rows of which $r$ are special, there are $l-r$ shared labels, $3(l+1)-2(l-r)$ single labels, and $3r$ auxiliary labels before omitting endpoints. Hence the total surplus is
$$
 (l-r)+3r-\big(3(l+1)-2(l-r)\big)=-3.
$$
Endpoint omission changes this by at most six. The upper bounds $3-h$ show that all three words have boundedly many 22 adjacencies and bounded absolute surplus. Counting runs of each letter then bounds all 11 adjacencies as well.

At an interface between an ordinary and a special row, the label shared by the ordinary row touches an auxiliary label across the special row. This is a 22 adjacency unless an endpoint was omitted. Each interface contributes its own adjacency. Consequently there are only boundedly many interfaces. In the ordinary stretches, except at boundedly many rows, the matching is the usual crosswise one, from shared to single and single to shared. Otherwise there would be an equal adjacency or a word endpoint. The count does not bound the *number* of special rows, which can form long uninterrupted stretches.

## 6. Recovering full columns

On a stretch of special rows, each interior vertex has a low fourth site $u_y$ for each of its three labels by §4. At a distinguished match $a$ between $y$ and $z$ on two interior vertices, the short row through $a$ must consist of $a,u_y,u_z$ by uniqueness of the available low partners. Those two sites differ, since a site carrying both labels would violate X linearity with $a$. Thus
$$
 A(u_y)+y=A(u_z)+z .
$$
The value is constant along each of the three directed paths. At five consecutive interior vertices any nonzero common label would occur at five distinct fourth sites, since the five labels are distinct and the common term never equals the corresponding label. This exceeds the four-site bound. Hence the three labels at every such vertex are given by surviving singleton columns. There is no additional heavy neighbor by §4.

On a stretch of ordinary crosswise rows write the triples as $\{x_{i-1},x_i,y_i\}$ and the K decoration on $T_i$ as $t_i$ (zero for E). The two steps at $x_i$ have full columns
$$
 x_i+y_{i-1}+t_{i-1},\qquad x_i+y_{i+2}+t_{i+1}.
$$
Their common nonempty exterior set $F_i$ contains no special row by the weight facts above. The $F_i$ are pairwise disjoint in this stretch, since a shared row would contain four steps with nonzero projected sum. As in [#12410, projection §3](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9207d98d381a3e57b37522fa396d48d8e45c83/problems/quantum-information/PC-090155-one-sided/projection.md), at $y_j$ the two disjoint nonempty sets $F_{j-2},F_{j+1}$ force a fourth site $s_j$ outside $V$ with Z set their union. These sites are distinct by the distinct unions and survive the last shortening. A row in $F_i$ must contain the two steps at $x_i$ and $s_{i-1},s_{i+2}$. With $z_j=A(s_j)+y_j$ this gives
$$
                 z_j+z_{j+3}=t_j+t_{j+2}.
$$
If $t_u$ has a label occurring at another $t$ in the stretch, all four of its sites are used by extras. Then the equations at $u-2,u$ force two further copies of that label at $t_{u-2},t_{u+2}$, impossible. If the label occurs only at $t_u$, the equations at $u-6,u-3,u,u+3,u+6$ require at least three additional occurrences on the distinct $s$ sites, also impossible. Thus after fixed trimming all $t$ vanish. Five equal consecutive values of $z$ at spacing three must be zero by the same four-site bound as on the special stretches. Each $y_j$ is now a surviving low singleton, and $x_i$ is supplied by a low step and such a singleton. Both incident rows are E and there is no further row at the vertex by §4.

All cuts, endpoint omissions and fixed margins cost only a bounded number of positions. In particular there are absolute constants $b,L$ such that any shortest path of $G$ has at most $b$ vertices of degree at least three, and at most $b$ vertices whose X columns are not sums of surviving low columns within $H$ distance $L$. The expressions just obtained use at most five such columns and only a bounded number of neighboring labels.

## 7. Distance

A breadth-first tree of any component of $G$ has boundedly many leaves. Each root-to-leaf path is shortest and has at most $b$ branching vertices apart from possibly the root, and $G$ has bounded degree. Thus in each component only boundedly many heavy vertices fail the local low-column test. Mark those failures. For every other heavy vertex add the chosen low columns to its X column, clearing it. Apply the inverse transpose change to Z. Sources and targets are disjoint, so these shears and their inverses have bounded row and column weight by locality and bounded degree of $H$. They preserve logical dimension and distort distances by at most a constant factor. The Z columns on all heavy targets and marked sites remain unchanged.

The resulting X columns are of weight at most two outside the marked blocks, one bounded block per component, and each Z row meets at most one block. The Z weights are bounded. Apply [Zhang and Cui, Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md), or the [bounded-block argument with unit costs](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/weighted.md). The squared distance is $O(n)$, hence so is the original squared distance. This proves the theorem.

## 8. Rows with only one heavy endpoint

The same proof allows extra special rows of weight at most five with at most two positions outside $D$, provided the following rules hold.

* The special rows with two heavy sites have the original form in §1. A special row with only one heavy site uses a distinct distinguished partner for every label at that site. Its other non-distinguished site, if present, shares no label with it. When there are two non-distinguished sites their label sets are disjoint.
* Each distinguished site is low and occurs on exactly one special row. Every non-special row through a distinguished site has weight at most three, hence has no heavy site. For a distinguished site on a special row with two heavy sites, each non-special row through it avoids all other distinguished sites.

Indeed the extra rows never witness edges of $G$. They are skipped at their heavy sites during the first shortening. The saturation arguments excluding extra special rows at path vertices and at the candidate pivot $r$ use only the necessity of a distinguished partner for each heavy label and the uniqueness of its special row. Exterior special rows obey both step weight facts of §5. The remaining rows through distinguished sites used in the path proof are exactly the original short rows of the active three matches. Positions with no labels can first be removed as fixed factors at distance above one, provided the model conditions are checked after removal.

## 9. Finite checks

[The diagnostic](connectors.py) and [its output](connectors.txt) are independent of the asymptotic proof. Run `python3 -IB -Werror connectors.py` on Python 3.10 or later. The recorded run used a remote CPU. It checks the surplus inequality on 18,709 words of length at most 16 obeying the stated spacing rules. It also checks 24,233 patterns of up to eight rows, recording which of the three directed paths continues through each ordinary row and inserting all three auxiliary labels on special rows. No shared label is allowed to continue through two consecutive rows. Every pattern has the predicted total surplus and enough equal adjacencies to charge the interfaces, with 2,807 patterns passing the trimmed spacing filter.

A second check constructs cyclic stabilizer **states** with lengths $7L$ for $L=5,9,17,33,65$. Use sites $p_i,a_{ij},u_{ij}$ indexed by $i$ modulo $L$ and $j=0,1,2$. Use the X rows $p_i+u_{ij}+a_{i-1,j}+a_{ij}$ and Z rows
$$
 p_i+p_{i+1}+\sum_j a_{ij},\qquad p_i+\sum_j u_{ij},\qquad a_{ij}+u_{ij}+u_{i+1,j}.
$$
These have a special row on each edge and an additional ordinary row at every vertex. The script checks commutation, X linearity, the absence of Z incidence one, the ranks $3L,4L$, and the singleton-column identity at each $p_i$. The finite tests do not verify the complete path proof or the reduction to its hypotheses.
