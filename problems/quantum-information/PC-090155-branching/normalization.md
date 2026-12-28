# Choosing a basis when the smaller incidence at each site is at most two

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Assume a CSS presentation with check weights at most four and write $A(p),B(p)$ for the X and Z row sets at site $p$. Impose just
$$
 \min\{|A|,|B|\}\le2.
$$
In particular the statement includes every presentation of total incidence at most five. No Z column bound is assumed where $|A|\le2$, and no X column bound where $|B|\le2$. Assume $d\ge3$. Remove fixed one-site stabilizer factors after clearing those positions from the other checks. If a singleton is in the group but absent from the list, drop a row involved in its expression and project all rows off its position. This preserves distance and logical dimension. At each remaining site both types occur since any commuting one-site Pauli would otherwise be a stabilizer.

Choose a pure basis minimizing the **total** check weight among all presentations of the same stabilizer satisfying the displayed conditions and the row bound. Such bases exist since taking independent sublists can only decrease the incidences. The following properties are simultaneous.

1. Each type has at most 39 checks per site.
2. If an X check is the disjoint union of two pairs with matching B sets within each pair, it can be excluded. In particular such a weight-four row does not occur in the chosen basis.
3. If two sites have the same B set of size at most two, the corresponding X pair is in the span of the weight-two X rows. Its expression may use only X pairs within that same class of B sets.

Indeed, a pair with equal nonempty B sets supports an X stabilizer by $d\ge3$. In item 2 at least one of the two pairs can replace the row in a basis because the two sum to it. No column weight increases and the total decreases. For item 3, if any basis X row of weight greater than two occurred in the expression of the X pair, it could be replaced by the pair. The only possible increases are in X incidences at sites with at most two Z checks, which are unrestricted. Every X pair itself lies in a single class of B sets, so terms in other classes may be discarded. The same argument applies to Z pairs on equal A sets of size at most two.

To prove item 1 it suffices first to bound $|B(p)|$ when $|A(p)|\le2$. No Z row of weight greater than two contains $p$ and another site $q$ with $A(p)=A(q)$. Clearing such a pair from the row would strictly lower its weight, preserving the basis since the pair is already spanned by weight-two rows. There are at most three weight-two rows at $p$, by using any X check through it. Each larger Z row there must meet one of the other at most three sites $q$ of that X check. For each choice with $A(p)\ne A(q)$ take an X check distinguishing the two sites. The Z row must also meet one of at most three other sites $r$ of this second X check. Once $p,q,r$ are fixed, the A set of a fourth site is forced by commutation. If the required A set is empty the only possibility is the triple itself. Otherwise there are at most four choices since all sites of a given nonempty A set lie in one X row. Thus $|B(p)|\le3+3\cdot3\cdot4=39$. The argument with X and Z exchanged bounds $|A(p)|$ for $|B(p)|\le2$ using item 3. All other counts are bounded already by the hypotheses.

## External pairs in the local count

The same normalization handles the following configuration. Fix a set $V$ of Z rows and a low pair site $e$ with $A(e)=\{x,y\}$ and exactly two members of $B(e)$ in $V$. Suppose each of the X rows $x,y$ contains $e$, two sites whose B sets lie within $V$, and one further site $q,q'$ respectively, with
$$
 B(q)=B(q')=B(e)\setminus V\ne\varnothing.
$$
Assume $q\ne q'$. Then the X pair on $q,q'$ is in the span of the weight-two X rows.

Item 3 covers common B sets of size at most two. Otherwise choose two Z rows $z,z'$ in the common B set. Both contain the triple $e,q,q'$. Their remaining sites $p,p'$ must both exist and be different by independence and the absence of empty A sets. Indeed the required A set at both sites is
$$
 A(p)=A(p')=A(e)+A(q)+A(q').
$$
If this common size were at most two, replacing $z'$ by $z+z'$ would strictly lower the total weight. The only possible increase in Z incidence would be at the low site $p$. Thus the common size is at least three.

But $q,q'$ have at least three Z incidences, so each has at most two X incidences. Row $x$ occurs at $q$ and not $q'$, while $y$ occurs at $q'$ and not $q$. The displayed set is therefore the symmetric difference of $A(q)\setminus\{x\}$ and $A(q')\setminus\{y\}$, of size at most two. This contradiction completes the proof. The weight-two X rows used in the conclusion meet no site in the support of $V$ because their common B set is disjoint from $V$.
