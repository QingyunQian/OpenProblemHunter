# A winding obstruction for trace-closed 8 by 8 unitaries

Let $V=PU$ with $P$ maximizing the sum of diagonal moduli. By simultaneous relabeling and row phases write the diagonal as $a_1\ge\cdots\ge a_8\ge0$. Put

$$
X=\{z\in(S^1)^8:\sum_i a_i z_i=0\}.
$$

## 1. Two transversal bounds

For any square submatrix $B$ of size $m$, its nuclear norm is at most $\sqrt m$ times the maximum modulus transversal sum inside it. Indeed take a unitary polar factor $R$ so that $\operatorname{tr}R^*B=\|B\|_*$. The matrix $|R_{ij}|/\sqrt m$ has row and column sums at most one by Cauchy–Schwarz. It can be extended entrywise to a doubly stochastic matrix by adding the outer product of its row and column deficit vectors divided by the common deficit mass if positive. A convex combination of permutations gives the claimed estimate.

Write the leading $k$-square block of $V$ as $A$, the bottom complementary square as $B$, where $k\le4$. Their singular values agree up to $8-2k$ extra ones for $B$. Indeed, for the lower-left rectangular block $C$, we have $A^*A=I-C^*C$ and $BB^*=I-CC^*$. Maximality of the selected transversal also holds within $B$. Hence

$$
\sqrt{8-k}\sum_{i>k}a_i\ge\|B\|_*=8-2k+\|A\|_*\ge8-2k+\sum_{i\le k}a_i.
$$

For $k=2$, the final right side strictly exceeds $\sqrt6(a_1+a_2)$ since $a_1+a_2\le2$. Thus all pairs are short, meaning their sum is strictly smaller than that of the complement. For $k=4$, the bottom four sum to at least half the top four sum. Since $a_1$ is at least a quarter of the latter, $a_2+a_3+a_4\le a_1+\sum_{i>4} a_i$. Thus no triple missing index 1 exceeds half the total.

## 2. All windings come from coordinates

Suppose $F(z)=e_3(\operatorname{diag}(z)V)$ never vanishes on $X$. By compactness it remains nonzero for sufficiently small absolute trace. We show there is one vector $d\in\mathbb Z^8$ such that the winding of $F$ along any loop in $X$ equals $\sum_i d_i\operatorname{wind}(z_i)$, including degenerate length profiles.

Let $m$ be the number of positive diagonal moduli. Since all pairs are short, $m\ge5$. For now discard the remaining zero-length coordinates. Quotient the last $m-1$ active phases by simultaneous rotation to give a torus of dimension $m-2$. Set $R=\sum_{i=2}^m a_i z_i$. At $|R|>0$, rotating $R$ to the positive real axis defines a canonical lift to the last $m-1$ active phases. With $z_1=-1$, the trace then equals $|R|-a_1$. Choose a sufficiently small $\epsilon>0$ and put

$$
Y=\{|R|\ge a_1+\epsilon\},\qquad B=\{a_1-\epsilon\le |R|\le a_1+\epsilon\}.
$$

We require $a_1-\epsilon>0$ and $F$ nonvanishing for absolute trace at most $\epsilon$. Take $\epsilon$ smaller than the pair shortness margins and the gap from $a_1$ to every distinct other absolute signed sum of the last $m-1$ active lengths.

Use $f=-|R|^2$ on $Y\cup B$. At critical points all summands are collinear, since $R\ne0$ and each first derivative vanishes. In the normalized lift denote the signed lengths by $b_i$ and put $s=\sum b_i>0$. The quadratic part of $f$ in angle increments is

$$
s\sum b_i t_i^2-\left(\sum b_i t_i\right)^2.
$$

On the transverse slice $\sum b_i t_i=0$ it is nonsingular with index the number of negative $b_i$, since the all-ones vector is a positive line orthogonal to that slice for the diagonal form. The prescribed boundary levels are regular. Critical points in $Y$ have at least four positive $b_i$, since no triple of these lengths exceeds half the total of the original eight. Therefore $Y$ has handles only in indices at most $m-5$. There is one index-zero point, and there are exactly $m-1$ index-one points since every pair containing index 1 is short. Coincident critical levels admit disjoint handle neighborhoods.

By duality all relative handles of $Y$ from $\partial Y$ have index at least three. Consequently $\partial Y$ is connected and $H_1(\partial Y;\mathbb Z)\to H_1(Y;\mathbb Z)$ is an isomorphism. The latter group has at most $m-1$ generators. Its normalized lift to the $(m-1)$-torus induces a surjection on first homology. Indeed rotate just one of the last active phases, keeping the others at 1. This loop stays in $Y$, and its resultant has winding zero by the same pair inequality. The lifted loops thus supply all $m-1$ standard generators. The lift therefore induces an isomorphism on first homology.

Now pass from $\partial Y$ through the band $B$ by increasing $f$. There are no critical points of index zero or one in $B$, by pair shortness and the choice of $\epsilon$. Thus $H_1(\partial Y)\to H_1(B)$ is onto. The normalized lift of $B$ restricts on $\partial Y$ to the isomorphism already proved, so it too induces an isomorphism. This band argument permits signed sums equal to zero.

Restore a free common phase on the active coordinates and the discarded independent circles. The resulting space maps into the small-trace region, contains $X$ in its image, and induces an isomorphism on first homology to the full eight-torus. Indeed, the common phase supplies a unit winding in the first coordinate and the normalized lift supplies the remaining active basis. Every loop of $X$ lifts there by normalizing the first coordinate to $-1$. As $F$ has no zero there, its winding factors through the eight coordinate windings, as claimed.

## 3. A test involving seven splits

Under the same no-zero hypothesis, homogeneity gives $\sum_i d_i=3$.

Identify the eight indices with $\mathbb F_2^3$ in any order. For each nonzero $v\in\mathbb F_2^3$ consider the split $I=\{i:v\cdot i=0\}$ and $J=I^c$. Suppose each side closes separately, so there are phases satisfying $\sum_{i\in I}a_i z_i=\sum_{j\in J}a_j z_j=0$. Multiplying all phases in $I$ by $t\in S^1$ gives a loop in $X$. On this loop $F$ is a polynomial in $t$ of degree at most three. Its number of open-disk roots, counted with multiplicity, must equal $r_v=\sum_{i\in I}d_i$ by the argument principle. It is independent of the chosen closed shapes. Its constant and leading cubic coefficients are $e_3(\operatorname{diag}(z_J)V_{JJ})$ and $e_3(\operatorname{diag}(z_I)V_{II})$.

If for **each of the seven splits** one can obtain $r_v\in\{1,2\}$, then the no-zero hypothesis is impossible. Indeed the nontrivial Walsh coefficients of $d$ are $2r_v-3=\pm1$, whereas its constant coefficient is 3. Orthogonality would give $8\sum_i d_i^2=9+7=16$, contradicting $\sum_i d_i^2\ge\sum_i d_i=3$. The same conclusion follows when in each split the ranges of the two endpoint coefficient moduli overlap. Equal moduli preclude all three roots inside or all outside by their product, including the case where both endpoints vanish. Two choices of phases giving opposite strict inequalities also suffice, since $r_v$ must be independent of the shapes.

These are sufficient conditions for a solution with this ordering. If all quartets close, a second form of the obstruction is available. Every four-term sum of $d_i$ lies in $[0,3]$. If some $d_i<0$, the fourth smallest must be positive and the remaining four sum to at least four, a contradiction. Thus $d_i\ge0$, with support in some triple $T$. Every quartet containing $T$ must have its endpoint modulus strictly larger than that of its complement, for all separately closed shapes. Ruling this out for each of the 56 triples suffices.

The bounds in Section 1 alone do not yet guarantee the tests in Section 3.

## 4. An unconditional choice of seven or ten splits

Write $t,x,y,z,p,b,c,d$ for the eight diagonal lengths in decreasing order and $S_j$ for the sum of the last $j$. A digit string denotes the corresponding subset. A split is called admissible when both that subset and its complement can close separately. A set closes exactly when its largest length is at most the sum of the others.

**Necessary condition for failure.** For a maximum transversal the following list always consists of admissible splits. If no phases solve the problem in this ordering, at least one of the listed splits has winding zero or three for every choice of separately closed shapes.

* If $y\le p+b$, take the four triples in 3456 and the six quartets $12ij$ with $i<j$ in 3456.
* If $y>p+b$, take the seven quartets $1234,1256,1278,1357,1368,1458,1467$.

**Two length bounds.** We have
$$
t\le z+b+c,\qquad x\le b+c+d .
$$
For the first, otherwise $S_5\le 2z+3(b+c)/2<z/2+3t/2$. By Section 1,
$$
(4+t+y)/\sqrt6\le S_6<3(y+t)/2,\qquad
(2+t+2y)/\sqrt5\le S_5<y/2+3t/2.
$$
The first requires $y>4/(3\sqrt6/2-1)-1>0.49$, while the second requires $y<(3\sqrt5/2-3)/(2-\sqrt5/2)<0.41$. The second length bound follows from $S_4\ge(t+x+y+z)/2\ge x+p$. In particular every quartet omitting 1 closes.

**First case.** All triples from 3456 close since their longest length is at most $y$ and their remaining two sum to at least $p+b$. Each complement contains 1, 2, 7, 8 and one index from 3456. Its non-first lengths sum to at least $x+c+d+b\ge z+b+c\ge t$. The six quartets $12ij$ close since $x+p+b\ge z+b+c\ge t$, and their complements omit 1.

If all four triple windings are in $\{1,2\}$, set $s=d_3+d_4+d_5+d_6$. Adding the four counts gives $4\le 3s\le8$, so $s=2$. The counts $s-d_i$ force two of $d_3,d_4,d_5,d_6$ to equal one and the other two to equal zero. The six quartet counts $d_1+d_2+d_i+d_j$ therefore include two differing by two. They cannot all lie in $\{1,2\}$.

**Second case.** The only quartets on the list whose closure does not follow immediately from $t\le z+b+c$ are $1278,1368,1458$. If any one failed, we would have $S_5<t+y$. Indeed,
* if $x+c+d<t$, then $S_5<t+z-x+p+b<t+y$,
* if $y+b+d<t$, then $S_5<t+z-y+p+c<t+y$,
* if $z+p+d<t$, then $S_5<t+b+c<t+y$.

But Section 1 gives $\sqrt5 S_5\ge2+t+x+y\ge2+t+2y$. This contradicts $S_5<t+y$, since $(\sqrt5-1)t+(\sqrt5-2)y\le2\sqrt5-3<2$. All complements omit 1. The seven quartets are precisely the Walsh splits in Section 3 with indices 1 through 8 labeled in binary order from 000 to 111. That section supplies the contradiction if all seven counts are in $\{1,2\}$.

Thus for every maximum ordering, testing at most ten prescribed splits suffices whenever each admits a closed shape giving one or two open-disk roots. A unit-circle root solves the problem directly. The endpoint comparison from Section 3 applies also to a three-set and its five-element complement. The argument leaves open whether an extreme winding can be excluded on every selected split for arbitrary matrices.
