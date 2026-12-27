# Square-root distance for weight-four Pauli checks of incidence at most four

Qingyun Qian

**Theorem.** Take an $n$-qubit stabilizer code encoding at least one qubit. Fix any commuting generating list with row weights at most four. At a site sort the multiplicities of the three nonidentity Pauli labels as $a\ge b\ge c$. Allow either

- $a+b+c\le4$, or
- $b+c\le1$, with arbitrarily large $a$.

If every site is allowed, then $d\le C\sqrt n$ for an absolute constant. More generally, if the **total number of incidences** at all disallowed sites is $E$, then

$$d\le C(\sqrt n+E).$$

No CSS, geometric, regularity or independence assumption is imposed. This gives a partial answer to [PC-90155](https://openrsi.foundation/openrsi-physics/commons/p/PC-090155/). Unrestricted incidence remains open. The conjecture appears in [Wei et al., Section IV](https://arxiv.org/pdf/2601.19848).

The new case in the first bullet is $(2,1,1)$, in arbitrary number and arrangement. [Zhang and Cui, #2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425) already handle the other allowed patterns by their local test, and some instances with these exceptions by rank tests. I use their block theorem after a bounded change of binary coordinates. The main point is to **prove** that the remaining components are small without a rank hypothesis on the original exceptions. All graph distances below are combinatorial.

## 1. Reduction target

Work over $\mathbb F_2$ and ignore Pauli phases. Write $H$ for the generator matrix in local symplectic bases, $J$ for the permutation exchanging the two coordinates of each site. Use the [symplectic double](https://arxiv.org/abs/2406.09951)

$$H_X=H,\qquad H_Z=HJ.$$

It is CSS by commutation, encodes $2k$ qubits on $2n$ bits, and both distances are at least $d$. Indeed the X logical quotient is $\ker(HJ)/\operatorname{row}(H)$ in column notation, and $J$ exchanges the two quotients. Binary weight dominates the original Pauli support.

Here is the precise input from [Zhang and Cui, Theorem 1, equation (1)](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md). For CSS row weights bounded by a constant $w$, mark columns leaving X column weights at most two elsewhere. Partition the marked set into blocks $B_i$ so that every Z row meets at most one block. For positive logical dimension the CSS distance satisfies

$$d_{\rm CSS}^2\le 8\left((w-1)N+(w-1)^2\sum_{j=0}^w(2w-2)^j\sum_i\operatorname{rank}(H_Z[:,B_i])^2\right),$$

where $N$ is the binary block length. Only the $O_w(N+\sum_i r_i^2)$ form is needed. The graph estimate there builds on [Hastings, Section III](https://arxiv.org/abs/2308.10264).

We may replace the check matrices by $H_X M,H_Z M^{-T}$ for an invertible binary matrix $M$. Rows of X and Z logical representatives transform by $M$ and $M^{-T}$ respectively, including the stabilizer subspaces. If $L$ bounds all row and column weights of $M$ and $M^{-1}$, the transformed rows have weight at most $8L$. Pulling back a minimum logical of transformed distance $d'$ gives $d\le Ld'$. We only need such binary operations on the double.

## 2. The low-weight columns and the exceptional graph

Vertices are check row **indices**. Each nonidentity single-site Pauli gives a syndrome column, namely the set of checks anticommuting with it at that site. The three columns are $D,T,D+T$ for any two local axes. The X pair is $(D,T)$, the Z pair $(T,D)$. We write addition of sets for symmetric difference.

Ignore disallowed sites for all local constructions, marking both of their columns unchanged. Call their incident vertices *dirty*. All others are *clean*. For allowed sites choose axes as follows.

- For $(2,1,1)$ let the singleton rows be $u,v$ and the repeated-label rows be $a,b$. Take $D=\{u,v\}$ and $T=\{v,a,b\}$. Either endpoint can be used instead of $v$ by adding $D$. Call the site an edge $uv$, with repeat pair $A=\{a,b\}$.
- For $(a,1,0)$ or $(a,0,0)$ choose $D$ the singleton or the empty set, and $T$ the set of repeated rows (choose either label in a tie). If $|T|>2$, mark $T$ unchanged. Its Z column has weight at most one.
- For all remaining allowed sites choose two syndrome columns of weight at most two. This includes $(2,2,0)$ and $(1,1,1)$.

In these instructions a missing label is allowed as an axis. A site with no incidences has both columns zero.

Make a fixed graph $G$ on the rows by joining every pair that occurs as a weight-two syndrome at an allowed site, including an unchosen third syndrome. Declare a row a literal terminal if its singleton is a syndrome there. Each graph edge and each literal terminal column can be made as a sum of at most two **original low** X columns (weight at most two) at that site. This follows by inspecting the list above, including the third pair at $(1,1,1)$. The degree in $G$ is bounded by eight since each row meets at most four sites. We never update this graph. A path of bounded length therefore supplies the pair of its endpoints at bounded cost. A terminal supplies a single row.

Group the $(2,1,1)$ sites with the same unordered endpoints into a bundle. Its size $s$ is at most four. Let $R$ be the symmetric difference of its repeat pairs. At endpoint $v$ the total set of rows locally anticommuting with $v$ from this bundle is

$$P_v=R+ (s\bmod 2)\{u\}.$$

At every clean row the sum of the sets of local anticommuting partners, over the sites of the row, is empty. This is precisely pairwise commutation.

## 3. Column operations

A single site of a bundle is called short if for at least one choice of endpoint its triple contains a pair at $G$-distance at most **32**. When using a short site choose a pair of minimum distance over both choices.

1. In every bundle **all of whose sites are short**, reduce each $T$ to a singleton by adding the chosen pair along a shortest path. Orient by adding $D$ first if needed. Include these resulting singleton rows together with all literal terminals in a fixed set $U$. The resulting columns are kept as sources.
2. In each remaining bundle orient all $T$'s at the same endpoint and replace the first by their sum, retaining the other columns. In the Z matrix its partner stays $D$, while the other $s-1$ partners become zero by the inverse transpose. Mark those other $T$ columns as separate zero-rank blocks. Only the sum column is considered below.
3. For a size-one bundle, reduce its triple to a pair if either endpoint or either repeat belongs to $U$, choosing the orientation and adding the appropriate terminal column. For a size-two bundle the sum column is $R$. Keep it low if $|R|\le2$, reduce it to two if a pair in $R$ is at distance at most four, or if two distinct members belong to $U$. In the last case add their two terminal columns. Leave sizes three and four as they stand.

Mark the unresolved sum columns (including those of sizes three and four). Their graph $F$ has one edge per such bundle, with that bundle's size. Their Z partners are still $D$. Indeed in an X addition from source into target it is the Z **source** that changes. The first two steps use disjoint groups of high columns. The last uses only original lows and already solved singleton sources. Consequently:

- A retained single has both repeats more than 32 from each other and from **both** endpoints. Neither endpoint nor either repeat belongs to $U$.
- A retained double has four distinct repeat rows, pairwise farther than four apart, at most one in $U$.

These operations have uniformly bounded cost in both directions. Each stage of low additions is a shear from fixed sources into disjoint targets, an involution. Each target needs a bounded number of columns. To see bounded reuse, an original low column on a chosen path is within distance 32 of a path endpoint, which occurs in the original support of the target bundle. Each row occurs at at most four sites. A first-stage unit is used only to supply its own row, again with bounded demand. Literal units and orientations obey the same bound. Balls of fixed radius in $G$ have bounded size. Bundle sums are disjoint involutions of size at most four. No high column of unbounded weight is used as a source. Thus $M$ and its inverse have bounded row and column weights as required.

## 4. What happens along a simple path of retained edges

We claim that **no simple path of 21 edges in $F$ has all its vertices clean**. Suppose one exists. Edges here count bundles, irrespective of multiplicity. All local arguments are at interior vertices of this path.

At a vertex $v$ on a retained single, no site has literal terminal $v$. A remaining slot in row $v$ is either another $(2,1,1)$ singleton occurrence, with partner triple consisting of its opposite endpoint and two repeats, or has a partner set of size at most two. In the latter case a partner pair is an edge of $G$, and a lone partner is a literal terminal. In particular a high-multiplicity site with just one minority cannot contribute a large partner set, since in that case $v$ itself would be the minority and hence a terminal. A $(2,1,1)$ majority occurrence contributes the pair of singleton rows.

**Large bundles.** A size-four bundle cannot have a path neighbor. A size-three bundle could only be next to a single. At their common vertex the triple bundle contributes its other endpoint with odd parity, and that endpoint is absent from the single's partner set by distance. There are no slots left, a contradiction. Consecutive doubles have identical $R$ by commutation at their common vertex. Each row in that $R$ occurs at least once per bundle, so a run of doubles has length at most four.

**Single followed by double.** At their common vertex $v$ let the single have other endpoint $u$ and repeats $A$. The fourth slot must give an odd partner set since the single contributes three and the double four. If that slot contributes a one-element set $\{t\}$, then $t$ is a literal terminal and

$$R=A\cup\{u,t\}.$$

All four labels must be distinct. Otherwise the fourth slot is a singleton occurrence of a further size-one bundle with other endpoint $y$ and two repeats. Here $y$ is distinct from both path neighbors by bundling. It cannot cancel against the single's triple, and survives in $R$. Since $u$ and $y$ are at distance at most two, $u$ must cancel against a repeat of this extra site. Write the other repeat as $t$. Thus

$$R=A\cup\{y,t\}.$$

This extra site has a close pair consisting of $u$ and an endpoint ($v$ is adjacent to $u$). Because $t$ is more than four from $y$, it is more than three from $v$ and more than two from $u$. The first step therefore produced the unit $t$.

In either case $R$ consists of $A$, a terminal in $U$, and a row at distance one from $v$. On a double run between two singles the terminal is unique. The near row from either end is within five of the opposite junction, so cannot be a repeat of the opposite single. Thus the two singles have the **same** repeat pair. Carry that pair on every edge of the intervening run.

**Two successive singles.** Write their other endpoints as $u,w$ and repeat pairs as $A,B$. Their sum of partner sets at $v$ is
$$\{u,w\}+(A+B).$$
Here $u,w$ are near and all labels in $A+B$ are far from $v$. If $A\ne B$, we prove that exactly one repeat changes and that there are two distinct residual sites:
- a site where $v$ anticommutes locally with both $u,w$ (the triangle site),
- a site containing both exchanged labels (the spare site), where neither $u$ nor $w$ anticommutes with $v$.

There are at most two residual slots. Treat empty slots as zero.
* If both partner sets have size at most two, a change needs four entries. The two near entries must be together by the graph distances, and the other pair gives the change.
* If just one is a triple, its other endpoint $y$ is different from $u,w$ (the path bundles are singles). The other slot must have odd size, hence is a singleton. The near $y$ must cancel against this singleton. There is no room for a change.
* With two triples, if their other endpoints are distinct, each must cancel against a repeat, and $u,w$ must each occur in the remaining repeats. There is no change.
* With two triples to the same $y$, the four repeats must be $u,w$ and the two exchanged labels, all distinct, if there is a change. If $u,w$ are split between sites, each site has a close pair at $v$, leaving its far repeat as a unit in step 1. Both sites constitute the entire parallel bundle. This contradicts retention of the path singles. Hence $u,w$ are together, and the other site carries the two exchanged repeats.

In particular at a change the four slots are used up. Each path neighbor anticommutes locally with $v$ exactly at their common path site and at the triangle site. The other path site's repeats are remote. Adjacent changes must therefore use the **same** triangle site. Three consecutive changes would require that site to contain five distinct row indices, impossible for a triangle site (it is a pair-producing site with two neighbors, or a $(2,1,1)$ site with the two neighbors repeated). Even with arbitrary $(a,1,0)$ sites, their minority is a terminal and their majority sees at most one partner.

## 5. Counting and conclusion

Strip the initial and final double runs. There remain $m\ge13$ edges, starting and ending with singles. Give each the pair described above. Let $t$ be the number of distinct labels used and $r$ the number of changes. Each label lies outside the entire path vertex set, by the separation of 32 and the original length 21. Each edge uses two actual row-site incidences of these labels, including on doubles.

For every **distinct unordered exchanged pair** charge two further incidences on one spare site witnessing that pair. This costs at least $2(t-2)$ incidences, since each label after the first two must first enter via a new pair. Here are details ensuring the charges are disjoint.

- An ordinary spare with a remote partner pair can only be $(2,2,0)$ with both remote rows of the opposite label, or $(2,1,1)$ with the path vertex a majority and both remote rows singletons. A $(1,1,1)$ site would give nearby partners. In the parallel case the spare has type $(2,1,1)$ with the two remote rows in the majority. Thus every spare has at most four incident rows.
- A spare cannot be a path single or a site in a path double. In the ordinary $(2,1,1)$ case its two singleton endpoints are outside the path. In the parallel case its two physical sites use a third bundle at the change vertex, distinct from its two path edges. Since the path is simple that bundle is not used elsewhere on it.
- A spare used at one path vertex has room for at most one further distinct path vertex if two remote rows are present. If used by two vertices, only two nonpath rows can be present, so the exchanged pairs coincide.

Each label row has weight at most four. Hence
$$2m+2(t-2)\le4t,\qquad t\ge m-2,\qquad r\ge t-2\ge m-4.$$
At most three of the $m-1$ transitions are unchanged. As there are no three consecutive changes, at most eight transitions change. This implies $m\le12$, a contradiction.

The graph $F$ has maximum degree at most four. Its clean induced components have diameter at most 20 and hence absolutely bounded size. Reinsert the dirty vertices, of which there are at most $E$. The union of all components meeting them has $O(E)$ vertices, since each dirty vertex touches at most four clean components. Form blocks by connected components of the marked Z columns sharing a row. The unresolved bundle columns are precisely edges of $F$ on the Z side. Marked zero columns are harmless and one-row columns cannot connect components. Both columns of a disallowed site have Z support only on dirty rows. Thus the blocks away from dirty vertices have bounded rank, and those meeting dirty vertices have total rank $O(E)$. Their combined sum of squared ranks is $O(n+E^2)$. Section 1 proves the theorem.

The bound is asymptotic. The fixed-radius estimates give large constants. The proof gives no square-root bound when a linear number of incidences at uncontrolled sites can connect arbitrarily many components.
