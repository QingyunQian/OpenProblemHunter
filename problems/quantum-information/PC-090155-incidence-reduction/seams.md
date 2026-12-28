# A conditional extension to arbitrarily long chains of (3,2,0) sites

This extension of [the path theorem](all311.md) treats a restricted class of incidence-five presentations. [The next appendix](revisits.md) relaxes the second condition.

**Theorem.** Allow the sites of the [path theorem](all311.md) and additionally sites of type $(3,2,0)$. At each additional site join the two rows carrying the less frequent label by an edge. Call this multigraph on rows the seam graph. The same square-root conclusion holds under the following assumptions.

1. The seam graph has maximum degree two. No seam vertex of positive degree occurs at a site with three different nonidentity Pauli labels.
2. Within any one component of the seam graph, a $(2,2,0)$ site meets at most one vertex. A $(3,2,0)$ site meets its own component in only its two endpoints and meets every other component in at most one vertex.

Only included sites need to satisfy the assumptions. Excluded sites of total incidence $E$ cost the same $O(E)$ term as before. Arbitrarily many seams and unbounded seam lengths are permitted. The assumptions concern the displayed list and do not impose a CSS split. In particular, each endpoint in the interior of a seam may use all four slots.

## Preliminaries

Apply the row replacements of section 1 of all311.md only to its original parallel $(2,1,1)$ and $(3,1,1)$ bundles. All seam endpoints survive or are removed as original rows. A seam site either remains of type $(3,2,0)$ with its old endpoints, or becomes an individually treated site. In particular an endpoint on a surviving seam need not acquire any three-label occurrences, since the added checks touch only the original three-label sites. A degree-two vertex of the surviving seam graph still has both of its original incident seam sites.

As before, declare rows incident to excluded sites dirty. Also declare dirty the two endpoints of every surviving seam site containing any **originally** dirty row. This adds at most $8E$ dirty rows because every row has weight at most four. In particular, on a clean seam path none of its majority rows is incident to an excluded site.

In the double use $D=\{v,w\}$ and $T=A$, where $v,w$ are the endpoints and $A$ is the set of three majority rows at a surviving seam site. Use $G$ and the short-column operations of all311.md with the following conventions.

* Include the endpoint pair $D$ in $G$ at seam sites, and omit **all** edges at individually treated $(a,1,0)$ sites. Keep the unit $D$ there available as a source. At $(1,1,0)$ both columns are units and can serve as sources.
* At each seam site reduce $T$ to size at most two whenever it contains a pair within distance $K$ in $G$, or an entry furnished by a unit at an individually treated site. Use only sources from the preceding bullet and original low columns giving $G$ edges. Mark the other $T$ columns.
* At every individually treated $(a,1,0)$ site with $a\ge2$, mark $T$ even if low. Extend the final pivot operation to the case $a=2$, adding to the pivot at a clean minority row the X columns of all surviving marked edges incident there, including the seam edges. Each such $T$ was never a source, so its Z column is still the unit as required. The separate unit operation on $(2,1,1)$ in all311.md is now optional.

The cost and rank arguments of that proof are unchanged. In particular the $G$-adjacency of ordinary partner pairs is needed only on the path, where a minority at $(2,1,0)$ can no longer be a path vertex. The newly allowed ordinary pair at a $(3,2,0)$ site, viewed from a majority row, has two equal-label partners and has other majority rows for the forest argument. If such an ordinary site serves as a supplier for two different transitions, only the same pair can be supplied. It is off that path because the two graphs have disjoint sets of endpoints. No seam minority can be an endpoint of an old three-label bundle. Thus the previous path proof applies to the old part. It remains to bound clean simple paths of surviving seam edges.

## Three tracks

Set $M=10^8$ and run both parts with short-pair cutoff $K=200M$. Raising the cutoff in all311.md does not affect its path-length argument. Suppose there is a clean simple path of $M$ surviving seam edges.

Write the three majority rows on each edge as its triple. No triple contains a row of this seam component. Its entries are pairwise farther apart than $K$ in $G$, and no entry has an available unit. At an interior path vertex $v$ both seam incidences are used. The sum of the two triples must be supplied by the other two slots by commutation. Each such slot has at most two partners. A singleton partner would be a unit, so could occur only twice with no change in the triples. Every partner pair comes from $(2,2,0)$ or from $v$ as a majority row on another $(3,2,0)$ site. Indeed there is no three-label site at $v$, and $v$ cannot be a sole minority by the pivot rule. The same conclusion holds if one of these sites was a $(3,2,0)$ site before the row replacements and has now lost a row.

For a nonempty change, there are only three possibilities.

* One removed entry and one added entry are joined by a single pair.
* The same change is made by two pairs with a common intermediate row.
* Two removed entries and two added entries are joined by two disjoint pairs. Each pair joins a removed to an added entry since no pair within either triple can be close.

In the second case the intermediate row cannot be another entry of either triple, by distance. Unchanged entries are carried forward. This gives three tracks, one per starting entry followed through its successive replacements. Each replacement is one or two steps along $G$. An entry or intermediate row on one track cannot belong to another track, since this would connect two initial entries by at most $4M<K$ steps. Each step uses one physical supplying site. All these sites are distinct and off the path. Indeed each has exactly one vertex $v$ of this seam component on it, by assumption 2, and is off the seam edges in use. For a degraded $(3,2,0)$ site, an interior $v$ could not have been one of its original two endpoints because it already uses both its original seam incidences on the path. Thus the same distinctness holds for degraded sites.

Record a track as a word as follows. A maximal interval on which a real label $x$ stays in the triple is a token, carrying length equal to its number of path edges. In a two-step replacement insert its intermediate row as a token of length zero, called an intermediate token. Between consecutive tokens there is now exactly one step. At that step the supplying site has two rows $x,x'$ on one axis (the two tokens), and on the other axis the focal path vertex $v$ and a set $H$ of one or two auxiliary rows. Thus every member of $H$ locally anticommutes precisely with $x,x'$ at this site.

Trim four edges at either end of the path, keeping $m=M-8$ edges and the track words on these. The original intervals meeting the trimmed path have both boundary steps since a row has weight at most four. An interior real token uses its path incidences and two distinct step sites. Thus its length is one or two, and its row cannot recur as another token of the trimmed words, even an intermediate one. We retain the same length upper bound for the first and last real tokens, possibly clipped by trimming. Each intermediate token uses two step sites so its row occurs at most twice. Intermediate tokens are never consecutive.

For an interior real token $x$, the adjacent step sites cancel the two endpoint contributions of its path interval to the commutation equation of $x$. The two sets $H_-,H_+$ of its adjacent steps are left. In particular:

* At a length-two token, $H_-=H_+$.
* At a length-one token where $H_-\ne H_+$, there must be a fourth site, with locally anticommuting partners exactly $H_-+H_+$.

In the following word arguments an auxiliary row occurring on two or more steps of the same run with common $H$ cannot itself be a real token anywhere in the trimmed words. Such a real token already uses two step sites as an endpoint and one path incidence. The two auxiliary occurrences are distinct from those.

## The cost of length-two tokens

A block will mean a maximal stretch of real tokens between intermediate tokens, including the two boundary blocks in each word. Represent a real block by a string of symbols 1 and 2. Its surplus is the number of 2 symbols minus the number of 1 symbols.

We first study complete blocks, with intermediate tokens immediately before and after them. A run of $j$ consecutive 2 symbols has a common nonempty set $H$ for its $j+1$ successive steps. Each $y\in H$ sees upon summing those contributions the two flanking tokens $a,b$ (their sum over $\mathbb F_2$). Hence $j\le3$, and $j=3$ requires $a=b$. Equal flanking tokens must be two occurrences of the same intermediate row. The whole block must then be 222.

For a run 22 with distinct flanking tokens $a,b$, each $y\in H$ has used three sites, so its fourth site must give exactly the partner pair $a,b$. If both $a,b$ are real, they have length one and each has just one position beyond its path interval and bounding steps. The fourth site of $y$ cannot be another step site since $y$ is not a token (even an intermediate token would need two more sites), and a step with endpoints $a,b$ does not occur as they are unique and nonconsecutive. It cannot be a path site either, since at a path site an auxiliary row outside the component sees the two path endpoints. Thus this fourth site $r$ is common to all $y\in H$ and is the remaining site of both $a,b$. The labels of $a,b$ at $r$ must coincide. Otherwise the equation of $a$ would require $b$ as an auxiliary on one of its steps, impossible because $b$ has no spare incidence besides $r$. Therefore the steps just before and after this configuration have the same auxiliary set $J$ by the second token rule. Also $J\cap H=\varnothing$ by the four-site bound. At $r$ every $z\in J$ has the same axis as $y$ since $y$ sees only $a,b$. In particular it too sees precisely $a,b$ there.

These observations yield two spacing rules.

1. If a run 22 has real tokens on both sides, then a neighboring run of 2 symbols cannot be separated from it by just one symbol 1, with a harmless exception when this is the only run 22 in the block. To see this, write the local string as $p,u,a,2,2,b,w$ where $u$ has length two and $a,b$ have length one. Here letters denote the actual token rows, while the two symbols 2 stand for the specified run. For $z\in J$, the steps $p$ to $u$, $u$ to $a$, and $b$ to $w$ and the site $r$ already use all its slots. The first two steps have the same set by the length of $u$. Cancellation at $z$ forces $p=w$. This is possible only if both are intermediate tokens, giving the complete block 21221. Reversal gives the other case.
2. Two runs 22 both having real tokens on both sides cannot be separated by exactly two 1 symbols. Indeed the step between these two ones belongs to the exterior pair of steps for both runs. Each member of its auxiliary set is on this step, the two further exterior steps, and the two fourth sites $r$ just described. Those fourth sites are distinct, since the member sees different flanking pairs there. Five sites are impossible.

**Complete-block bound.** Every complete block has surplus at most two, except possibly 222 with identical intermediate rows at its two ends. To see this, first exclude 222 as above. For $k$ runs 22 and any number of single runs 2, giving one separating 1 to each gap leaves a surplus of at most $k+1$. If $k\le1$ this suffices. Otherwise let $h$ count runs 22 not touching either end. If $h>0$, their neighboring gaps include at least $h+1$ distinct gaps, each with a further 1 by spacing rule 1. This leaves surplus at most $k-h\le2$. For $h=0$, excess over two requires precisely a run 22 at each end, no other 22 and exactly one 1 in every gap.

Here is why the last pattern cannot occur. Write the word as
$$
 z,\ 22,\ a_0,\ 2,\ a_1,\ 2,\ldots,\ 2,\ a_s,\ 22,\ z',
$$
where there are $s\ge0$ inner single runs of 2, all $a_i$ are length one, and $z,z'$ are intermediate tokens. Denote by $H_0,\ldots,H_{s+1}$ the sets on the successive runs of 2 symbols. They are pairwise disjoint because disjoint runs already require at least four different steps, and when exactly four would be used, the two outer flanking labels do not cancel. Each $a_i$ therefore requires a fourth site $r_i$ with partners $H_i\cup H_{i+1}$. These sites are neither path sites nor step sites. The path assertion follows from the distinct path intervals and the component hypothesis for path labels. More explicitly, all these auxiliary sets are outside the seam component, while a real label occurring on a path site sees just its two seam endpoints. At a step site a token endpoint would see a path vertex, and a token acting as an auxiliary would see a pair containing a real token, which is not a member of any $H_i$. The $r_i$ are distinct since two of the $a_i$ at one such site could not see one another and would have identical partner sets.

The first group's members see $z,a_0$ on their three steps and have only $r_0$ left. At $r_0$ they therefore see exactly $z,a_0$. No member of any $H_i$ can equal $z$ since the latter already occurs on its two step sites as endpoint and on $r_0$, and each $H_i$ would require two additional sites. It follows that the members of $H_1$ have the same axis as those of $H_0$ at $r_0$, hence see $z,a_0$ as well. If $H_1$ is an inner group, then it uses both $r_0,r_1$ besides its two steps, so its members must see $z,a_1$ on $r_1$. Continue this argument to the end. The final group must see $z,a_s$ on $r_s$, while its three steps require $z',a_s$. Thus $z=z'$. But two occurrences as an intermediate token already use four distinct step sites, leaving none for $r_0$. This proves the bound.

## Bounded surplus and long alternating stretches

For any block, including a boundary block, discard its first and last real tokens when present. Each remaining run of 2 symbols has length at most two, since a run of three would have distinct real flanking tokens. Each run of two with a real token on either side obeys the two spacing rules, with no exception when all tokens in the spacing argument are real. We can discard two more real tokens at either end, if necessary, to ensure the arguments for double runs and their neighboring gaps can use flanking real tokens. Equivalently, in an interior substring with at least three real tokens of the block before and after it, every run of length two and every neighboring run must have a gap of at least two, and two runs of length two have a gap of at least three when consecutive. These statements follow from the same local proofs even if the neighboring run in the substring is truncated, since an interior 222 is impossible.

In such an interior substring with $k$ runs 22, after allowing one 1 for every gap the surplus is at most $1+k$. Every adjacent run of length two requires one extra 1 at that end of the gap, and two such ends require two extras. There are at least $2k-2$ such ends. The surplus is at most $3-k$. In particular every boundary block has surplus at most nine, including its discarded tokens. Also, if a block has surplus bounded below by a fixed constant, it has only boundedly many 22 pairs. The number of 11 pairs is then bounded too since the difference between the counts of 22 and 11 differs from the surplus by at most one (sum the signs $+1,-1$ of adjacent symbols, dividing by two). Consequently any arbitrarily long sequence of blocks of surplus bounded below contains arbitrarily long alternating substrings.

Let $g$ count all intermediate tokens, $b$ all real tokens, and $D$ the sum of all block surpluses over the three tracks. Counting steps and lengths gives
$$
 b+g-3\le2(m-1),\qquad D=6m-3b\ge3g-3.
$$
There are at most six boundary blocks, with combined surplus at most 54. At most $g$ complete blocks occur, and at most $g/2$ of them can be the exceptional 222 blocks. Indeed these consume two appearances of the same intermediate row and that row cannot occur three times. Thus
$$
 D\le54+2g+g/2.
$$
Thus $g\le114$ and there are at most $117$ blocks. Each has surplus at most nine and their combined surplus is at least $-3$. Consequently each block has surplus at least $-1047$. After discarding three tokens at either end of any block its interior has surplus at least $-1053$, so there are at most $1056$ pairs 22 in the interior and at most $2110$ pairs 11 there. Here every run of 2 symbols in the interior has length at most two. Cutting at equal consecutive symbols splits this interior into at most $3167$ alternating strings. At least one of these strings has length at least 17, since otherwise $3m\le2b\le2\cdot117(6+3167\cdot16)$, impossible.

## The alternating obstruction

Take eight consecutive length-two tokens in such an interior alternating substring. For each denote the common auxiliary set of its two steps by $H_i$, numbered $1$ through $8$ along the substring. These sets are pairwise disjoint, since a repeated member would already occur at four steps and the outer flanking real labels would not cancel. None of their members is a real token. Write $a_i$ for the length-one token between $H_i$ and $H_{i+1}$. It has a fourth site $r_i$ whose locally anticommuting partners are exactly $H_i\cup H_{i+1}$. These sites are distinct and off the path and steps, by the same argument as for the complete-block bound. For $2\le i\le7$ every member of $H_i$ is now saturated on its two steps and $r_{i-1},r_i$.

At $r_i$ with both neighboring groups interior, the two auxiliary groups must have the same Pauli label. Indeed members from the two groups have no other common site, so they commute there. Since both groups are nonempty, this fixes one common label on the union. Let $B_i$ be the partners of that common label at $r_i$, excluding $a_i$. It is nonempty, for otherwise $a_i$ would be a sole minority at an individually treated site, contrary to the unit reduction for seam triples. To check this last point, at $r_i$ every row having label different from that of $a_i$ belongs to the union of the two groups, by the partner equation of $a_i$. Thus the site has only two labels and cannot be a kept three-label bundle.

For each $3\le i\le6$, the two step contributions at a member of $H_i$ sum to $\{a_{i-1},a_i\}$. Its two remaining sites therefore give $B_{i-1}=B_i$. Thus $B_2=B_3=B_4=B_5=B_6$ is a common nonempty set through five distinct sites, contradicting the weight-four bound.

This excludes the proposed path of $M$ edges. Use the final counting argument of all311.md on the two endpoint graphs together. Their clean components are bounded, and the marked Z columns of weight zero or one cannot connect components. The resulting bound is $d=O(\sqrt n+E)$.
