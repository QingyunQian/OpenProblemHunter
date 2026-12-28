# An incidence bound for weight-four stabilizer generators

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

Let a qubit stabilizer code of distance at least three have a generating set of weight at most four. There is a basis of its **same stabilizer group** with generator weights at most four and at most **18 generators per qubit**. For CSS input one can take a pure CSS basis with at most **11 generators per qubit**, including at most nine of either type. The argument here gives 12, and [the equality cases](css11.md) give 11.

Consequently [PC-90155](https://openrsi.foundation/openrsi-physics/commons/p/PC-090155/) is equivalent to its restriction to incidence at most 18. Indeed the code, length, dimension and distance are unchanged, and $d\le 2$ already implies $d\le 2\sqrt n$. The analogous restricted question for CSS codes only requires incidence 11. These reductions do not establish the square-root bound at either of the resulting cutoffs.

For CSS input of distance at least three, we also obtain the unconditional tradeoff

$$
k\big(\lceil\log_{10}(d/2)\rceil+\lceil\log_{10}d\rceil\big)\le n-k.
$$

## The basis

Ignore phases when doing binary linear algebra, and use the actual stabilizer signs for every chosen element. At a site carrying a weight-one stabilizer, clear the site from every other generator by this stabilizer. Set that single-site factor aside and restore its one generator at the end. Neither the check-weight bound nor the distance assumption is lost. On all remaining qubits no single-site Pauli commutes with the full stabilizer, since it could then only be a stabilizer. Hence at least two different nonidentity labels occur in the original checks at every remaining qubit.

First take a basis of the space spanned by the weight-two stabilizers with at most two such checks at any site. To see that this is possible, form a graph of the pairs supporting weight-two stabilizers. If a pair supports two different stabilizers, their labels differ at both sites. No other edge can touch that pair, and the two checks span its weight-two space. Otherwise all edges incident to a given vertex have the same label there by commutation. Multiplying along a simple path then gives the corresponding two-site stabilizer on its endpoints. In each such component take consecutive pairs along any ordering of its vertices. These are independent by leaf elimination, and every original edge is their path sum.

For CSS input one can start with pure weight-two checks. These span the same low-weight space, since the pure parts of any CSS stabilizer are themselves stabilizers supported within its support. On a pair with two independent checks take the pure ones. In all other components the path products above are pure, since consecutive pure edges have the same type.

Extend this low-weight basis to a basis of the whole stabilizer by checks from the given generating list. For CSS input first replace every mixed check by its two pure parts, which lie in the stabilizer, have at most the original weight and together generate the original check up to sign. Call the added checks *large*. They have weights three or four and are independent even modulo the span of the weight-two stabilizers.

## Counting the checks through a pair

Fix a check $h$ of weight at most four and two sites $q,x$ on it. Consider the large basis checks that anticommute locally with $h$ at **both** $q$ and $x$. At each of the two sites there are two possible labels. Arrange these checks in a $2\times 2$ table according to their labels at $q$ and $x$ respectively. Call the part of each check outside $\{q,x\}$ its tail. Each tail has support of size one or two.

**Each cell has at most three checks, with pairwise disjoint tails.** Indeed, suppose two checks in the cell had intersecting tail supports. Their labels at $q,x$ cancel in their product. If the tails agree in label at a shared site the product has weight at most two. If they disagree there, the tails must anticommute at another shared site because the checks commute. Then both tails are supported on the same two sites and again the product has weight at most two. Either possibility contradicts independence modulo the low-weight space.

For a nonempty cell, write $P$ for its two-site Pauli on $q,x$. If $P$ commuted with the whole stabilizer, it would itself be a stabilizer by $d\ge3$. The tail of every check in the cell would then also be a stabilizer, contradicting the choice of the large checks. Thus some original generator anticommutes with $P$. It must touch $q$ or $x$ and must also meet every one of the disjoint tails, since it commutes with each full check. Weight at most four leaves at most three sites for the tails.

**The table contains at most six checks.** Tails in distinct cells of a common row or column must intersect across the cells. The checks already have one local anticommutation on $q,x$, so their tails must anticommute. If a cell has three checks, both its neighboring cells are empty, since a tail of size at most two cannot meet three disjoint tails. The opposite cell has at most three checks too.

Otherwise each cell has size at most two. If the total were at least seven, at least three cells would have size two. Take two neighboring size-two cells. Each of the two disjoint tails in one cell meets both disjoint tails in the other. Hence both cells use the very same four sites for their tails. A third size-two cell is adjacent to one of the first two, so uses the same four sites. Each tail in the remaining cell also lies inside those four sites, because it must meet two disjoint tails of a neighboring size-two cell. All the checks of the table would therefore be supported on at most six sites including $q,x$. Commuting independent Paulis on six sites have rank at most six by symplectic isotropy. This is a contradiction.

We will also use that a single row or column of the table has size at most four. If both its cells are nonempty, each has at most two checks by the disjoint-tail argument. If only one is nonempty, it has at most three.

## Counting at one site

For a site $q$ and a nonidentity Pauli label $a$, let $m_a$ count the large basis checks using $a$ at $q$. Write $M=\sum_a m_a$. Whenever $a$ occurs at $q$ in a check $h$ of weight at most four, every large basis check with a different nonidentity label at $q$ must anticommute locally with $h$ somewhere else too. Taking the union of the tables over $x\in\operatorname{supp}(h)\setminus\{q\}$ gives

$$
M-m_a\le 6(\operatorname{wt}(h)-1)\le18.
$$

Also, for any fixed label $b\ne a$ one row of each table suffices, so $m_b\le12$.

First finish the sites with weight-two stabilizers. On an isolated pair with two independent weight-two checks every large check avoids both sites. Indeed its restriction there must be in the pair's own stabilizer by maximal isotropy. Clearing a nontrivial restriction would leave weight at most two, which is impossible for a large check. On any other weight-two component, refer to the labels of its path checks as the designated axes. By commutation with these checks a large check either anticommutes with the designated axes throughout the component or uses only designated axes there. At most six large checks are of the first kind by taking any path check as $h$.

A large check of the second kind uses at most one site in the component. Otherwise a two-site stabilizer would clear two sites, leaving weight at most two. By multiplying by the two-site stabilizers, move all such incidences to one chosen site. The result is still a basis with the same weights and independence modulo the low-weight space. It stays pure for CSS input. The single-label bound of twelve therefore applies to the total number of moved and stationary incidences of the second kind. Redistribute these incidences evenly between two sites. This can be done separately in all components. With the path checks included, all these sites now have incidence at most $6+6+2=14$.

In the CSS case the table for a pure witness has just one possible nonempty cell. Thus the first kind has at most three checks, and the concentrated second kind at most $3\cdot3=9$ by using a witness of the other type. After redistribution, the total is at most $3+5+2=10$, with at most seven of either type.

For the rest of the proof $q$ has no weight-two stabilizer and we count only large checks at $q$.

## A four-check configuration

Suppose some basis check $h$ through $q$ and $x$ has four large checks of the same label $A$ at $q$ which anticommute locally with $h$ at both $q$ and $x$. We claim that the total incidence at $q$ is at most eighteen.

These four checks occupy a row of the table. They split in two pairs by label at $x$. Their tails are the two rows and two columns of a square on a set $T$ of four sites, by the disjointness and intersection argument above. At each site in $T$ the two labels there differ, since the two checks meeting there must anticommute in their tails. Write $a$ for the number of large checks of label $A$ at $q$.

Consider a large check $f$ of another label at $q$.

* If it avoids $T$, it must meet $x$ in the third label, the one used by $h$, in order to commute with all four checks. There are at most four such $f$. To see this, their labels at $q$ have two possibilities, and the tails with a fixed label there are disjoint, with at most three per label. If both labels occur, tails from different labels must intersect, leaving at most two per label. The cell proof used only that two labels were fixed, so applies also to these tails.
* Suppose it avoids $x$ and uses at most two sites in $T$. It must meet all four checks on $T$. Each site there meets two checks, so it uses a diagonal of the square, and both local labels must be the third labels there. There are at most two such checks, since two checks on the same diagonal would agree there, and if their labels at $q$ differed they would need one more shared site with different labels. In either case their product would have weight at most two.
* All remaining $f$ are supported inside $\{q,x\}\cup T$. This includes the case of three sites in $T$. Indeed a check containing $x$ cannot meet $T$ at just one point. Its anticommutation pattern on $T$ against the four checks must be constant within each pair of equal labels at $x$. One point of $T$ meets only one member of each pair and must anticommute with at least one of these two members. By isotropy there are at most two remaining $f$, since the original four already lie on these six sites.

Thus there are at most eight checks of labels other than $A$. This suffices if $a\le10$. If $a\ge11$, use the original witness $h$. The $a$ checks of label $A$ must each anticommute with $h$ at least once away from $q$, and each of the three sites there accounts for at most four such anticommutations. If $h$ met $T$, at least one of the original four would anticommute with it at an extra site, hence at two extra sites by parity. This would give at least $a+2>12$ anticommutations. So $h$ has support $\{q,x,y,z\}$ with $y,z$ outside $T$.

In this case the third category above is empty. If such an $f$ existed, every check of label $A$ missing $x$ would have to meet $T$ to commute with $f$, and would need at least two sites there to commute with the four original checks. It also needs $y$ or $z$ to commute with $h$. A check of label $A$ using $x$ other than the original four must take the third label at $x$, since a new tail with either original label would have to avoid the whole square and also meet it. With the third label its tail must lie inside $T$ to meet the two disjoint tails of either original label. Thus all $a$ checks would be supported on the eight sites $\{q,x,y,z\}\cup T$, contradicting independence. It follows that $M\le a+6\le18$, as claimed.

## Counting when the four-check configuration is absent

For each large check through $q$, each other label at $q$ and each site $x$ of the check outside $q$, there are now at most three checks of that label anticommuting with the check at both $q$ and $x$. In the CSS case this holds from the outset, since the table for a pure witness has only one possible cell. Sort the three label counts as $a\ge b\ge c$. All counts are at most nine, by using a witness of another label.

We first show $b\le6$. Otherwise take only the first two label classes and let $U$ be their union of supports away from $q$. Each check needs all three sites outside $q$ for local anticommutations with the other class. Each $x\in U$ occurs $r_x\ge2$ times. The number of pairs of the two classes anticommuting at $x$ is at most

$$
\min(r_x^2/4,3r_x/2)\le 2r_x-3.
$$

The last inequality uses the quadratic bound for $2\le r_x\le6$ and the linear bound thereafter. Every pair needs at least one such site. By isotropy $|U|\ge a+b-1$. Thus

$$
ab\le 2\sum_{x\in U} r_x-3|U|\le 3(a+b)+3,
$$

contradicting $(a-3)(b-3)\ge16$.

Finally suppose $M=a+b+c\ge19$. Then $7\le a\le9$ and $s=b+c\ge10$. Let $U$ now be the union of supports of all $M$ checks off $q$. At $x\in U$ let $u,v$ be the respective counts from the first class and from the other two combined. Put $r_x=u+v$. Count pairs between these two sides anticommuting at $x$. Their number $p_x$ is bounded by

$$
p_x\le\min(uv,3v,6u).
$$

For $r_x\ge2$ this implies $7p_x\le17r_x-27$. Indeed for $r_x=2,3,\ldots,8$ the maxima of the minimum are $1,2,4,6,9,12,15$. For $r_x\ge9$ use $\min(3v,6u)\le2r_x$. For $r_x=1$ the inequality needs an extra ten on the right. There are at most $a$ such sites. Every check on the second side needs all three exterior sites to meet $a\ge7$ checks of the first side, and every check on the first needs at least two sites to meet $s\ge10$ checks on the second side.

Since $|U|\ge M-1$ and $\sum r_x\le3M$, summing gives

$$
7a(M-a)\le 7\sum_{x\in U}p_x\le24M+27+10a.
$$

At $M=19$ the left side exceeds the right by $35,53,57$ for $a=7,8,9$ respectively, and the excess increases with $M$. This proves the general bound.

## The CSS refinement

Use $X$ for the more frequent type at $q$ and $Z$ for the other. There are $a$ and $b$ checks of these types through $q$, with $a\le9$ and $b\le6$. All checks discussed here are among these $a+b$. We have already handled sites with weight-two stabilizers. Suppose $a+b\ge13$, so $a\ge7$.

Call sites other than $q$ exterior. Two checks of the same type share at most one exterior site. Indeed, if they shared two, their product would have weight at most two. At any exterior site at most three checks of each type occur by the cell bound. Each $Z$ check must therefore use three exterior sites to meet the $a$ checks of type $X$ an odd number of times each outside $q$. Every one of those three sites meets an $X$ check.

**First suppose every opposite-type pair has exactly one exterior intersection.** The exterior sites of each $Z$ check partition the $a$ checks of type $X$ into three blocks of size at most three, according to where they meet it. Blocks associated with distinct exterior sites, even from different partitions, intersect in at most one $X$ check by the same-type intersection property.

If two $Z$ checks share a site outside $q$, they share its block. Their two pairs of remaining blocks can cover at most four common indices, one per intersection. Thus $a\le3+4=7$. When $a\ge8$, all $Z$ checks are consequently disjoint outside $q$, giving $b\le3$ from the weight of any $X$ check. This contradicts $a+b\ge13$.

For $a=7$ a shared block has size three and all four intersections of the remaining blocks have size one. So the other two blocks in each of these partitions have size two and cannot themselves be shared. Each $Z$ check thus meets at least four $X$ checks on sites private to that $Z$ check among the $Z$ checks. The same holds if none of its sites are shared. Since $b=6$, this needs at least $24$ exterior $X$ incidences, exceeding $3a=21$.

**Now suppose an opposite-type pair meets three times outside $q$.** Write $X_0,Z_0$ for this pair, with common exterior set $T$. The $Z_0$ check has at least $a+2$ exterior intersections counted with multiplicity, at most nine. Hence $a=7$, $b=6$, and each site of $T$ meets $X_0$ and two further $X$ checks. These three pairs partition the other six $X$ checks, by the intersection property with $X_0$.

Each other $Z$ check meets $X_0$ in exactly one exterior site, since it cannot share two exterior sites with $Z_0$. Its two sites outside $\{q\}\cup T$ must meet all four $X$ checks from the other two pairs. Each of these sites can meet at most one member per pair, so each belongs to at least two $X$ checks. The five remaining $Z$ checks use ten incidences there, hence at least four distinct sites, since each site meets at most three $Z$ checks.

The $X$ checks have at most twelve incidences outside $\{q\}\cup T$, two per check other than $X_0$. The four repeated uses just proved leave at most eight distinct sites there. The $Z$ checks introduce no new sites, so all thirteen independent commuting checks are supported on at most $1+3+8=12$ sites. This is impossible and proves the CSS bound of twelve. On a nontrivial component of weight-two checks the pure one-cell estimates give at most three crossing checks and nine movable checks. Balancing the latter as above gives total incidence at most ten and at most nine of either type. The [remaining four equality cases](css11.md) on sites outside such components rule out incidence twelve.

## Relation to earlier bounds

The [QIQCOP Zoo entry](https://qiqc-op.com/problem/op_ad474bf3083462b6/) identifies the unrestricted weight-four conjecture of [Wei et al., Section IV](https://arxiv.org/pdf/2601.19848v2) and distinguishes the bounded-incidence case. The arguments above quantify the reduction to that case on the original physical code. The graph and block theorem of [Zhang and Cui, #2425](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) allows unrestricted incidence under additional structural conditions. [#11042](https://github.com/OpenRSI-Foundation/physics-commons/issues/11042) proves the square-root bound for arbitrary incidence up to four and certain further local patterns. The new cutoff of 18 still leaves patterns outside both criteria.

[Hsieh, Li and Lin, Theorem 7.2 and Appendix A.2, Theorem A.6](https://arxiv.org/pdf/2510.09601v2) give the CSS estimate $k\lceil\log_2 d\rceil\le8\Delta(n-k)$ for check weights at most four and bounded total qubit incidence $\Delta$. Applying it to the pure basis above gives $k\lceil\log_2 d\rceil\le88(n-k)$ without an incidence assumption on the input for $d\ge3$. We strengthen this numerical estimate by deleting all low-incidence sites in the same round.

## Simultaneous CSS shortening

Start with the CSS basis above and $k>0$. At every subsequent stage we keep an independent pure basis of check weights at most four and incidence at most nine per type. Denote the current length and distance by $N,D$. When $D>1$, clear and remove all one-site stabilizers as before. In an independent basis this can be done by dropping one row from an expression for the singleton, after clearing its site from the remaining rows. This does not increase any incidence or row weight, and preserves dimension and distance. Use $N$ for the resulting length. At every site both types occur.

Let $L$ count the sites of total incidence at most three. Counting incidences gives

$$
2L+4(N-L)\le4(N-k),
$$

so $L\ge2k$. The same count gives $N\ge2k$ whenever $D>1$.

Assume now $D\ge3$. At each of the $L$ sites choose one type with a unique incident check. Assign that site to its unique check of the chosen type. From the sites assigned to each check choose one representative. This matches the checks receiving assignments to distinct sites.

Delete every matched check and its matched site at once. Write $Q_X,Q_Z$ for the sets of sites matched to $X,Z$ checks, respectively. On each deleted site only one type can remain, so the projected rows still commute. The remaining $X$ rows vanish on $Q_X$. If some combination vanished on all retained sites, it would be supported on $Q_Z$. Its commutation with the original matched $Z$ checks forces every coefficient there to be zero, since on $Q_Z$ those checks form an identity matrix. The remaining $X$ rows thus stay independent after projection, and the same holds for $Z$. The number of rows and the length drop equally, preserving $k$. Neither row nor column weight increases.

Lift a pure $Z$ logical of the shortened code by extending it by zero on $Q_Z$ and taking its entries on $Q_X$ to satisfy the removed $X$ checks. These entries exist uniquely by the identity matrix on $Q_X$. The remaining $X$ checks are still satisfied. If this lift were a $Z$ stabilizer, its zero entries on $Q_Z$ would force the matched $Z$ checks to have zero coefficients, making the original shortened logical a stabilizer. Each retained support site touches at most nine matched $X$ checks, so the lift costs a factor at most ten in weight. The same proof works with the types exchanged. A CSS code has a pure minimum logical since the two components of a commuting Pauli commute separately and at least one component of a nontrivial logical must be nontrivial. Thus the new distance is at least $D/10$.

Every assigned site $r$ that was not a representative is now fixed by a one-site stabilizer. Indeed suppose $r$ was assigned to an $X$ check with representative $q$. Before projection $Z_rZ_q$ commuted with all checks, since the same check was the unique $X$ check at both sites. It was therefore a stabilizer by $D\ge3$. Its zero entries on $Q_Z$ force all matched $Z$ coefficients to vanish. After projection it gives the stabilizer $Z_r$. The argument for sites assigned to $Z$ checks is identical. Remove all these fixed sites as well. This brings the total deleted in the round to at least $2k$, retaining the factor-ten distance bound.

Set $T=\lceil\log_{10}(d/2)\rceil$. Before round $j+1$, for $0\le j<T$, the distance is at least $d/10^j>2$. We can thus do $T$ rounds, deleting at least $2kT$ sites, with at least $k$ remaining. If $d>10^T$, the final distance still exceeds one, so at least $2k$ sites remain by the incidence count. Since $\lceil\log_{10}d\rceil$ is $T+1$ in this latter case and $T$ otherwise, the two conclusions give

$$
k\big(\lceil\log_{10}(d/2)\rceil+\lceil\log_{10}d\rceil\big)\le n-k\quad(d\ge3).
$$

This excludes nonvanishing rate with growing distance in the CSS class. It does not establish the small-$k$ square-root conjecture.
