# Two additional reductions covering some (3,2,0) and (2,2,1) sites

Both statements are conditional extensions of the [path theorem](all311.md). Neither treats arbitrary sites of incidence five.

## Removing rows with a single-row syndrome

Choose any matching of sites $Q$ to distinct rows $h_q$ such that at each chosen site $q$ there is a single-qubit Pauli $P_q$ anticommuting with $h_q$ and commuting with every other row. If a site has local pattern $(1,1,0)$ we can choose either of its two rows but only one of them. Let $b$ be the maximum number of chosen rows incident to any one unchosen site. The chosen rows can be removed together with the chosen sites, preserving $k$, never increasing any row or column weight, and yielding distance $d'$ such that
$$
 d\le (1+b)d'.
$$

Indeed every unchosen row at a chosen site acts by $I$ or $P_q$. Restrict all unchosen rows to the unchosen sites, where they still commute. The chosen rows are independent modulo the span of the others by pairing with the $P_q$. No stabilizer in the span of the unchosen rows can be supported entirely on $Q$, because it would have the form $\prod_q P_q^{e_q}$, and commutation with each $h_q$ forces $e_q=0$. Thus rank and length decrease by $|Q|$, preserving $k$. A nontrivial logical on the remaining code extends by one $P_q$ for each chosen row it anticommutes with. These corrections work independently and are needed on at most $b$ times its support size many sites. If the lift were a stabilizer, its pairing with each $P_q$ would force the coefficient on $h_q$ to be zero, making the restricted logical trivial. This proves the distance comparison.

For example, at incidence at most five, if one such matching covers at least one incident row of every $(3,2,0)$ or $(2,2,1)$ site, the surviving sites all meet the [path theorem](all311.md). Each of these two types becomes either an incidence-four site or a site with at most one minority occurrence (or is removed itself). Here $b\le5$, giving an absolute constant. Any fixed number of rounds with uniformly bounded $b$ works as well, and the next reduction can be combined with them. In counting exceptional sites after several rounds one need pay only for the residual exceptional incidences.

## Repetition pairs at (3,2,0) sites

In the [path theorem](all311.md) additionally allow any number of $(3,2,0)$ sites whenever each row $r$ satisfies
$$
 \operatorname{wt}(r)+t_r\le4,
$$
where $t_r$ is the number of these additional sites at which $r$ belongs to the two-entry minority label. There is no restriction on how often a row occupies the majority label except its weight.

Choose local axes at every additional site so that the repeated three labels are X and the other two are Z. Encode the site in an X repetition pair $i,j$, with added stabilizer $X_i X_j$ and logical representatives $\overline X=X_i$ and $\overline Z=Z_i Z_j$. Assign one of the three X occurrences to $X_i$ and the other two to $X_j$. Assign the two Z occurrences to $Z_i Z_j$ and $Y_i Y_j$ respectively. These differ only by the added stabilizer up to sign. Choose signs consistently with the encoding. This preserves the code dimension, and the two sites now have types $(2,1,1)$ and $(3,1,1)$, with the same two endpoints. The only increases to the old row weights are exactly the $t_r$, and all new rows have weight two.

The distance does not decrease since a logical on the encoded code lies in the normalizer of every added stabilizer and decodes modulo those stabilizers to a nontrivial original logical. Each decoded nonidentity requires at least one site of its pair. Since the new length is at most $2n$, the stated extension follows, with the same asymptotic allowance for exceptional incidences.
