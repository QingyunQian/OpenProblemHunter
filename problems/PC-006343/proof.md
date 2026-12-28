# Reduction of all saturated nice families in dimensions 12 and 15 to known product cases

The reduction also permits arbitrary pairings. In dimension 15 a symplectic basis change takes any two omitted lines to the coordinate axes by rescaling one generator to normalize their pairing. Thus all four-subsets of the six five-level bases are equivalent as unordered sets, with the induced pairing retained. In dimension 12 the four isotropic planes extend to five by Section 2. One can normalize two complementary planes as coordinate planes, leaving three graphs of invertible symmetric binary 2 by 2 matrices with pairwise invertible differences. Among the four invertible symmetric matrices the alternating one has singular difference from each other one. The other three therefore form the unique triple. This gives the standard spread up to a change of basis. A symplectic basis change is implemented on the Hilbert space by the same clock and shift construction as in Section 1.

Prior results as reported in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10749#issuecomment-8138663848), which is my source for the following attributions. H.-J. Lim, Zenodo 20675929 (13 June 2026, later 25629438), Theorem 8.4, excludes an unbiased vector for four qutrit Weyl bases paired with any four of the five two-qubit stabilizer bases. Y. Yu, Zenodo 24803795 (3 December 2026), Theorem 1 at (3,5), gives the analogous exclusion in dimension 15, including all pairings up to the five-level change of basis. I could not access these records directly. Neither result is required as a premise of the proof below. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10749#issuecomment-8138663848).

**Theorem.** Let $D=12$ or $15$. In any nice error basis as in PC-6343, take any four commuting classes of size $D$ with pairwise intersection exactly the identity. There is no unit vector with uniform squared overlaps in all four eigenbases.

This settles both test dimensions specified in the entry point. In dimension twelve the relevant target is four classes. Knowing a statement about the particular cyclic triple $X,Z,XZ$ would not suffice. The argument includes index groups that are not assumed abelian and candidate vectors that are not assumed to be product states.

## 1. Forcing a product representation

Use the group lemmas in [Aschbacher, Childs and Wocjan](https://arxiv.org/pdf/quant-ph/0412066), Lemmas 4–7. We state the specific input. The indices of a class form an abelian subgroup $A_i$ of order $D$. In fact the operators span the diagonal algebra in their simultaneous eigenbasis, so products cannot have an index outside that class by trace orthogonality. Any two $A_i$ multiply as sets to all of $G$, of order $D^2$. The cited lemmas give solvability and, for each prime $p\mid D$, a common Sylow $S_p$ containing all the $p$-parts $L_{pi}$ of these subgroups. They intersect trivially in pairs and have order the full $p$-part $d_p$ of $D$. Furthermore the elements killed by $p$ in each $L_{pi}$ have cardinality at least the number of classes minus one.

For $d_p=3,5$ the Sylow group has order $p^2$ and more than one order-$p$ subgroup, so it is elementary abelian. For $d_p=4$, each of the four order-four groups is elementary by the last bound. At least $1+4\cdot3=13$ of the 16 elements of the Sylow group square to one. For any such element $x$, the set of these elements and its translate by $x$ overlap in at least ten elements. Every element in the overlap commutes with $x$. Its centralizer therefore has order greater than eight, hence sixteen. Thus all four subgroups are central in the Sylow group and two already generate it. It is elementary abelian too.

We next show that in this situation the **different** Sylow groups commute. This step is important since common Sylow subgroups alone do not assert normality.

On an elementary Sylow group $S_p$, the scalar commutator of the projective lifts is an alternating bicharacter with values in the $p$th roots. Regard it as a symplectic form by fixing a primitive root. It is nondegenerate. Otherwise in dimension $2a$, where $p^a=d_p$, an isotropic subspace of dimension at least $a+1$ exists by alternating normal form. Rephase lifts of its basis to have order $p$ and multiply them to get an ordinary commuting representation on $\mathbb C^D$. Its character vanishes off identity by trace orthogonality. Every character would then have multiplicity $D/p^{a+1}$, impossible. In particular each $L_{pi}$ is its own orthogonal complement in $S_p$.

Let $N=O_p(G)$ be the largest normal $p$-subgroup, contained in $S_p$. For another prime $q$ take $x\in L_{qi}$. Conjugation by $x$ on $N$ fixes its commutator pairing with every member of $L_{pi}$, since $x$ centralizes that subgroup and conjugation preserves the scalar commutator. Thus
$$
 (\operatorname{Ad}_x-I)N\subseteq N\cap L_{pi}.
$$
The right side is fixed pointwise by $x$. So the difference squares to zero on $N$, but $\operatorname{Ad}_x$ has order prime to $p$. It is the identity, by the binomial formula over $\mathbb F_p$. As these groups and $S_p$ generate $G$, every $O_p(G)$ is central.

For completeness, let $F$ be the product of these normal prime-power subgroups. If $G/F$ were nontrivial, solvability would give a nontrivial abelian normal subgroup there (take the last nontrivial derived subgroup). Its preimage would have central commutator subgroup and hence be nilpotent. Its unique Sylow subgroups would be characteristic in that preimage and normal in $G$, a contradiction to the definition of $F$. Hence $G=F$ is abelian.

Now the lifts from different Sylow factors commute exactly since their scalar commutator has order dividing two coprime prime powers. Each factor spans a full matrix algebra of size $d_p$ by nondegeneracy of its bicharacter. Explicitly choose a symplectic basis and rephase its lifts to have order $p$. The commuting clocks have joint eigenspaces permuted regularly by the shifts, giving the usual finite Weyl representation with multiplicity. The other factor acts on the multiplicity space. Since the dimensions multiply to $D$, this gives a single unitary identification with $\mathbb C^3\otimes\mathbb C^b$, $b=4,5$, in which all four eigenbases are products $E_i\otimes F_i$. The $E_i$ form the four qutrit Weyl bases and the $F_i$ are four mutually unbiased stabilizer bases on $b$ levels. No classification of product MUBs is needed.

## 2. Independent verification of the product cases

### What a putative vector implies

Suppose $\psi$ were unbiased to all of them. Its first marginal has uniform diagonals in all four qutrit bases, so equals $I_3/3$ by the orthogonal decomposition of traceless matrices into four diagonal spaces of dimension two. Therefore
$$
 \psi=3^{-1/2}\sum_{a=0}^2 |a\rangle\otimes V|a\rangle,\qquad V^\dagger V=I_3.
$$
For each $i$, the three columns $V\bar E_i$ form an orthonormal basis of the same three-plane, flat in $F_i$. These four triples are pairwise mutually unbiased inside that plane. Its projection $P=VV^\dagger$ has diagonal $3/b$ in each $F_i$.

The four $F_i$ extend to a full set of $b+1$ stabilizer bases. For $b=5$ use the six lines in the two-dimensional phase space. For $b=4$ the four disjoint isotropic planes in $\mathbb F_2^4$ leave three nonzero vectors. Their sum is zero since the sum in each plane and in the ambient space vanishes. Together with zero they form a plane. For a leftover vector $x$, its perpendicular contains seven nonzero points. It intersects each used plane in exactly one nonzero point, since each is self-orthogonal and does not contain $x$. Hence the remaining three are all orthogonal to $x$, proving isotropy.

## 3. A missing basis diagonalizes the projection

For $b=4$ there is just one missing basis. Orthogonality to all four used traceless diagonal spaces makes $P$ diagonal in that basis.

For $b=5$ choose the two missing bases as position and Fourier coordinates. This is possible by taking generators of the two complementary lines with commutator a fixed primitive root and using the clock-shift basis. We have
$$
 P=\tfrac35 I+D+C
$$
with $D$ traceless diagonal and $C$ traceless circulant, by the same orthogonal decomposition. If $C$ has a nonzero coefficient $C_h$ at shift $h\ne0$, compare entries $(x,x-h)$ of $P^2=P$. Since $C^2$ is circulant, $D_x+D_{x-h}$ must be independent of $x$. The shift has odd order five and cycles through all positions, so $D$ is constant and vanishes. Otherwise $C=0$. Thus one missing basis diagonalizes $P$ in either case. This odd-cycle argument also works for two missing Weyl bases in any odd prime dimension.

In these coordinates $P$ has exactly three ones. All four triples therefore live on the same three coordinate positions.

## 4. Flatness on three positions is impossible for the four triples

Relative to the diagonalizing missing basis, each used basis is a character table of $\mathbb Z_5$ or $\mathbb F_2^2$ up to row phases, group labelling and column conventions. To see this, a complementary isotropic subgroup acts by regular translations on the eigencharacters of the missing subgroup. Dividing common eigenvectors by one flat eigenvector cancels the monomial phases, giving all the ordinary characters.

A column flat in a used basis hence becomes a vector $v$ on the group, still supported on at most three positions, with flat Fourier transform after coordinate rephasing. Its periodic autocorrelation at every nonzero shift is zero by Fourier inversion.

* In $\mathbb Z_5$ a two-point support has a difference occurring once. A three-point set and each of its translates intersect in at least one point, and the four nonzero difference counts sum to six. At least one count is one. Its autocorrelation consists of one nonzero term, impossible. Thus every column is one-sparse.
* In $\mathbb F_2^2$ the three unordered differences of any three distinct points are distinct. With three nonzero entries, the correlations at those differences force all three pairwise real inner products of the entries, viewed in $\mathbb R^2$, to vanish. Three nonzero pairwise orthogonal planar vectors cannot exist. Each column is at most two-sparse.

An orthonormal triple on the three positions with each support of size at most two contains a coordinate vector. Otherwise two different two-point supports would meet in just one point, contradicting orthogonality, and one common support has dimension only two. Consequently each triple contains a coordinate vector. Between any two triples these two coordinate vectors have squared overlap zero or one, contradicting $1/3$. This excludes arbitrary entangled extensions.

For the general question see [the composite-dimension review](https://arxiv.org/abs/2410.23997). The theorem here does not settle all composite dimensions.
