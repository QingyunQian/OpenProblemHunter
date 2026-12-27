# A minimal-support AME on this diagonal would force a non-Desarguesian plane of prime order

Write $q=k+1$, $p=q-1=k$, and let $I$ consist of $2p$ positions. The alphabet has size $q$ and is only a set. A solution of PC-12181 gives an array $C$ projecting bijectively on each $p$-subset. Indeed the balanced flattenings are scaled unitaries with exactly one occupied cell in each row and column. Conversely an equal sum on such an array, with amplitude $q^{-p/2}$, works. See [the AME characterization](https://arxiv.org/abs/1603.06082).

**Theorem.** If such an array exists for $k\ge5$, then $p$ is prime and a non-Desarguesian projective plane of order $p$ exists. In addition there is a partition of the $(p-1)$-subsets of a $2(p-1)$-set into $p$ Steiner systems $S(p-2,p-1,2p-2)$. These are necessary conditions. No assertion that all prime-order planes are Desarguesian is used.

There is a local quantitative version. Fix any $Y\subset I$ of size $q+1$ and fix the coordinates outside $Y$ to arbitrary values. The resulting $q^2$ words form an affine plane of order $q$. For each word $r$ in that plane there are $\binom{q+1}2$ associated planes of order $p$ indexed by pairs of directions in $Y$, defined below. At all but at most one of the $q^2$ words, at least $q-2$ of the indexed planes are non-Desarguesian. We count indices, without asserting nonisomorphism.

The arithmetic input is $36\mid q$ from [Theorem 4.7, defect zero](https://arxiv.org/pdf/2604.03784). Its length-maximal hypothesis holds since $2p=q+p-1$, and the array is MDS with distance $q$ by the projection property. The proof below rederives the primality condition and needs the divisibility result only to ensure that $q$ is even, sufficiently large and not a power of two. At the first surviving $q=72$, one would need **at least 70 of 2628** indexed planes of order 71 at each of at least 5183 points of *every* such shortening.

## 1. Two orders of planes

A word is called a point of the shortening when it has the prescribed values off $Y$. Each remaining coordinate is a direction and fixing its value is a line. Two different directions specify a unique point because $|I\setminus Y|=p-2$. On each line there are $q$ points. The $(q+1)(q-1)$ other points accounted for by the lines through a given point exhaust the plane without repetitions. This gives the affine plane of order $q$.

Now take any word $r$ as root. Put $X_i$ equal to the alphabet in position $i$ with $r_i$ removed. For $U\subset I$ of size $q$, call the words agreeing with $r$ exactly off $U$ the shell on $U$. Fixing the $p-1$ coordinates off $U$ gives $q$ words including $r$. All others must differ from $r$ throughout $U$, and at any $a\in U$ they realize each of the $p$ values of $X_a$ once. For distinct $a,b\in U$ the shell therefore gives a bijection
$$
 f^U_{ab}:X_a\longrightarrow X_b.
$$
Inside one shell these bijections compose by cancelling the intermediate index.

For a $p$-set $S\subset I$ define $P(r,S)$ with points $(a,x)$ for $a\in S$, $x\in X_a$. The $p$ columns form one parallel class. For each $j\notin S$ the $p$ shell words on $S\cup\{j\}$ give another parallel class, by taking their graphs on $S$. They partition the point set. A graph in class $j$ and one in a different class $l$ already agree in $p-2$ positions off $S$ and cannot agree twice on $S$. Each graph meets every graph of the other class exactly once by partition and size. Each also meets every column once. There are $p+1$ classes of $p$ lines, each of size $p$, so these are affine planes of order $p$. This construction does not put a field structure on the original alphabet.

## 2. Complementary shells and a Steiner partition

Fix two positions $a,b$ and $x\in X_a$. In $D=I\setminus\{a,b\}$ color every $h$-set $B$, $h=p-1$, by
$$
 f^{B\cup\{a,b\}}_{ab}(x)\in X_b .
$$
Every $(h-1)$-set $A$ has all $p$ colors among its extensions. Indeed use the two columns $a,b$ of $P(r,A\cup\{a,b\})$. The lines through $(a,x)$ in the noncolumn directions hit all points of column $b$. Each color gives a Steiner system. This is also the rainbow problem in [Erdős 835](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/835.lean), now with $h=q-2$.

To see why $p$ must be prime, if a prime $\ell<p$ divided $p$, take any $(p-\ell-1)$-subset. Count the $(p-2)$-subsets extending it in the Steiner system incidence count. Each block through the subset accounts for $\ell$ such extensions, so $\ell$ divides $\binom{p+\ell-1}{\ell-1}$. But this binomial is $1$ modulo $\ell$ by the product formula.

For each fixed color let $w(B)$ be its indicator minus $1/p$. Sums over supersets of any $(h-1)$-set are zero and by double counting the same is true for any smaller fixed set. Thus inclusion-exclusion gives
$$
 w(D\setminus B)=\sum_{A\subseteq B}(-1)^{|A|}\sum_{B'\supseteq A,\ |B'|=h}w(B')=(-1)^h w(B)=w(B).
$$
Here $|D|=2h$ and $h$ is even. Varying $x$ and the color proves the identity of *maps*
$$
 f^U_{ab}=f^{(I\setminus U)\cup\{a,b\}}_{ab}. \tag{1}
$$

It follows that $P(r,S)$ and $P(r,I\setminus S)$ are Desarguesian simultaneously. In fact the noncolumn lines of the first plane, indexed by $(j,x)$ with $j\notin S$, are the points of the second. Its noncolumn incidences are exactly the transpose by (1). If the first plane is a field plane, put its columns vertically. A nonvertical line has parameters $(s,t)$ in $y=sx+t$. The transposed incidence at $(x,y)$ gives the line $t=y-xs$ on the parameters. The column classes in the second plane are just constant $s$. This proves the assertion in both directions.

## 3. Radial projections and a dense graph

Fix $Y$ and its shortened plane $F$, and take $r\in F$. The indexed planes in the theorem are $P(r,Y\setminus\{a,b\})$ for the unordered pairs in $Y$. Join $a,b$ by an edge when this plane is Desarguesian. Call the graph $G$. Put $v=|Y|=q+1$. Suppose at most $v-4$ edges are missing.

We use two elementary consequences.

* Deleting any one or two vertices leaves a connected graph. Disconnecting a complete graph on $v-2$ vertices requires at least $v-3$ deletions of edges.
* Outside any three specified vertices there is an edge, since $\binom{v-3}2>v-4$.

For $a,b,j$ distinct in $Y$ put $\phi^j_{ab}=f^{Y\setminus\{j\}}_{ab}$. In $F$ this reads the $b$ coordinate as a function of the $a$ coordinate on the line of direction $j$ through $r$, excluding $r$. In particular, for fixed $j$ the maps compose along any path avoiding $j$.

For an edge $ab$ of $G$, the $p$ bijections $\phi^j_{ab}$ as $j$ varies are exactly the parallel projections between columns $a,b$ of the field plane $P(r,(I\setminus Y)\cup\{a,b\})$. Indeed this is the complementary plane of the one in the edge definition, and (1) identifies each shell. In affine field coordinates on those columns, all these maps have the form $z\mapsto z+c$, once each. Consequently
$$
 H_{a|b}=\{(\phi^l_{ab})^{-1}\phi^j_{ab}:j,l\notin\{a,b\},\ j,l\in Y\}
$$
is a regular cyclic group of order $p$ on $X_a$. Conjugation by any $\phi^j_{ab}$ carries it to $H_{b|a}$ and induces the same isomorphism for every allowed $j$. This last assertion follows from commutativity of translations.

**Compatibility at each vertex.** For two incident edges $ab,ac$, take an edge $jl$ outside $\{a,b,c\}$. In $P(r,Y\setminus\{j,l\})$ the projections in classes $l,j$ from column $a$ to column $b$ are precisely $\phi^j_{ab},\phi^l_{ab}$, respectively. This follows from the shell indices, without taking complements. The same applies with $c$ in place of $b$. In coordinates of this single field plane, the two ratios
$$
 (\phi^l_{ab})^{-1}\phi^j_{ab},\qquad
 (\phi^l_{ac})^{-1}\phi^j_{ac}
$$
are nonidentity translations on the same column. As $p$ is prime each generates its whole translation group. The two ratios also generate $H_{a|b}$ and $H_{a|c}$, respectively. Thus the group is independent of the neighbor. Denote it by $H_a$. This step does not assume compatible choices of field coordinates between planes.

**Simultaneous generators.** We need generators $g_a\in H_a$ satisfying
$$
 \phi^j_{ab}g_a=g_b\phi^j_{ab} \tag{2}
$$
for every triple of distinct vertices, even for missing edges $ab$. For each fixed $j$, a generator at any vertex of $G-j$ transports uniquely to all other vertices of $G-j$ by conjugation along edges. It stays a generator by the edge property. The transport is independent of paths because the $\phi^j$ compose inside a single shell. This gives (2) throughout $Y\setminus\{j\}$ including all nonedges.

To impose the conditions simultaneously, choose a vertex $u$ and one generator there. Use it for each $j\ne u$. The assignments for $j,l\ne u$ coincide on their overlap, since they agree at $u$, the graph with $j,l$ deleted is connected and the edge transports do not depend on the excluded direction. They now specify one generator at every vertex. Choose $w\ne u$ and transport its assigned generator on $G-u$. This assignment agrees with the existing one on each overlap $Y\setminus\{u,j\}$ with $j\notin\{u,w\}$, by connectedness and agreement at $w$. These overlaps cover $Y\setminus\{u\}$. This proves (2).

## 4. Why only one center can pass

Extend each $g_a$ by fixing $r_a$. Applying all the permutations to a word of $F$ preserves $F$. Indeed every word other than $r$ lies on exactly one line through $r$, say in direction $j$. On this line it has coordinate $r_j$ and all other coordinates are related by the maps $\phi^j$. Equation (2) preserves those relations. The simultaneous map is injective, hence bijective on $F$. Since it acts coordinatewise it takes each line to a parallel line. It fixes $r$, and its powers act regularly on each line through $r$ with $r$ removed.

Suppose two distinct points $r,s$ pass the graph condition. On their common line $L$ the two cyclic groups just obtained act transitively on $L\setminus\{r\}$ and $L\setminus\{s\}$ respectively. They generate a transitive group on $L$, and a point stabilizer is transitive on the remaining points. The action is sharply doubly transitive. Indeed a direction-preserving collineation fixing two points fixes every point off their line by intersections of the two lines from the fixed points. It then fixes every point on their line by joining to an off-line fixed point. Thus a two-point stabilizer is trivial.

Here is a direct parity argument for this last permutation group on $q$ points. Its order is $q(q-1)$ and it has exactly $q-1$ derangements, by subtracting the identity and $q(q-2)$ elements fixing just one point. Involutions have no fixed point since $q$ is even and point stabilizers have odd order. Every pair is interchanged by a unique involution, by sharp double transitivity. Each involution interchanges $q/2$ pairs, so there are $q-1$ involutions. These exhaust the derangements. Two different involutions have fixed-point-free product, since otherwise they would interchange the same pair. Together with identity they form a group of exponent two and order $q$. This forces $q$ to be a power of two, contradicting $36\mid q$.

Thus at most one center has at most $v-4$ missing edges. Every other center has at least $v-3=q-2$. Completing a non-Desarguesian affine plane projectively preserves non-Desarguesianity, since deleting a line of a Desarguesian projective plane yields a field plane. This proves the theorem.

## Scope

The order-$q$ shortening alone is the familiar prime-power-order obstruction. The additional prime-order planes impose a different condition even if an order-$q$ plane is allowed. In particular, by [Moorhouse, Theorem 1.1](https://ericmoorhouse.org/pub/ranks_webs.pdf), the forced non-Desarguesian affine planes of prime order cannot even admit a point-transitive collineation group. The proof does not assume the truth of either finite-plane conjecture. It rules out all arrays with the indicated local field geometries. It neither constructs an array nor excludes every possible geometry.

See [the exact small case and proof checks](checks.md).
