# A dimension-only integer rank formula for the sharp exact word length

Qingyun Qian · PC-13090

**Claim:** **Partial result** — an explicit integer-rank decidability reformulation for $w(D)$ together with a sharp classification of the nilpotent-plus-rank-one two-letter subclass.

We express $w(D)$ via finite ranks of explicit integer matrices specified by $D$ alone, using ordinary matrix powering, determinants of order $D^2$, coefficient extraction, and rational linear algebra, alongside quantitative determinant comparisons at every universal length. While computability of $w(D)$ already follows from general elimination theory and the matrices in (1) are far too large to evaluate even at $D = 2$ ($U = 35$, $e = 4^{16}$, degree $m = sUe \approx 6 \times 10^{11}$), the formula gives an explicit rank-based decidability reformulation rather than a tractable evaluation; the sharp value of $w(D)$ (conjecturally $D^2 - D + 1$, known only for $D = 2$ and $D = 3$) remains open. For one nilpotent letter and one rank-one letter we prove an elementary closed conductor formula and classify all maximizers; we do not infer that this subclass realizes the worst case among all tuples.

## 1. The answer

Put $s=D^2$, $n=s^2$, $U=\binom{2s-1}{s}$. Use two independent lists $X,Y$ of $s$ generic $D\times D$ matrices, hence $n$ scalar variables each. Let $\mathcal R$ rearrange rows and columns of the entry array by $(a,c;b,d)\mapsto(a,b;c,d)$, so $\mathcal R(A\otimes B)=\mathrm{vec}(A)\mathrm{vec}(B)^t$. Define the integer polynomial kernels

$$
F_j(X,Y)=\det\mathcal R\left[\left(\sum_{i=1}^s X_i\otimes Y_i\right)^j\right],\qquad
L(X,Y)=\sum_{\ell=1}^n x_\ell y_\ell .
$$

For bidegree $(m,m)$ let $[G]_m$ be the matrix of coefficients of $X^\alpha Y^\beta$ indexed by all monomials of degree $m$ on each side. For $1\le j<U$ put

$$
e=(sj)^n,\qquad m=sUe,\qquad
A_j=[F_j L^{m-sj}]_m,\qquad B_j=[F_U^e]_m .
$$

Then the answer is

$$
\boxed{\displaystyle w(D)=1+\sum_{j=1}^{U-1}
\mathbf1\{\operatorname{rank}(A_j+B_j)>\operatorname{rank}(A_j)\}.} \tag{1}
$$

Take ranks over $\mathbb Q$. Any proved upper bound on the universal length can replace $U$ throughout, reducing the size. The chosen cutoff admits a short self-contained argument. Section 5 gives the exact value $D^2-D+1$ within the two-letter subclass, so in (1) the indicators below that length can be set to one without testing.

## 2. Cutoff and persistence

Passing from a finite family to a basis of its linear span does not change any word span by multilinearity. Pad this basis with zero matrices to length $s$. If a length is full, the letters have no common kernel, so the span of all their rows is the entire row space. Consequently multiplying the full matrix space on the right by the letters and adding gives the full space. Fullness persists.

For a tuple $X$ let $V_j(X)$ have as columns the vectorized words of length $j$. Expansion gives

$$
F_j(X,Y)=\det(V_j(X)V_j(Y)^t)
=\sum_I \Delta_{j,I}(X)\Delta_{j,I}(Y)
$$

by Cauchy–Binet, where the $\Delta$ are maximal minors. In particular $F_j(X,\bar X)$ is the nonnegative Gram determinant, positive exactly at full span.

For fixed $X$ set $M=\sum X_i\otimes\bar X_i$ of size $s$. The sequence $\det\mathcal R(M^j)$ satisfies a recurrence of order $U$ with leading coefficient one. Indeed it is a fixed linear functional of $(M^{\otimes s})^j$ by homogeneity of the determinant. The characteristic polynomial of the symmetric power $\operatorname{Sym}^s M$ annihilates $M^{\otimes s}$. For diagonalizable $M$ every eigenvalue product in the tensor power is present on the symmetric power, and the general identity follows by polynomial continuity. Thus vanishing at $j=1,\dots,U$ propagates forever. By persistence a tuple eventually spans if and only if it spans at $U$.

## 3. Sharpness of the rank test

Each coefficient matrix is a real positive semidefinite Gram sum. Its column space is the span of the coefficient vectors of the summands' polynomial factors, since the kernel of a real Gram sum is the common orthogonal complement. This holds after complexification as well. Hence, writing $I_j$ for the ideal of the length-$j$ maximal minors,

* the column space of $A_j$ is the full homogeneous degree-$m$ part of $I_j$, since the expansion of $L^{m-sj}$ carries every monomial of the required degree with positive weight,
* the column space of $B_j$ is the span of all products of $e$ length-$U$ minors.

Suppose $j$ suffices for every eventually spanning family. Then each length-$U$ minor vanishes wherever all length-$j$ minors vanish over $\mathbb C$. So does any complex linear combination $g$ of the former. Use [Kollár, Sharp effective Nullstellensatz, Theorem 1.5 and Corollary 1.7](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kollar/kollarnullstellen.pdf). In $n>1$ variables, with nonzero defining equations all of degree $h\ge3$, a polynomial vanishing on their common zeros has a power of exponent at most $h^n$ in their ideal. Here discard identically zero minors. There is at least one nonzero minor by using a full matrix basis as letters, and the common degree is $sj\ge4$. Multiplying by further powers gives $g^e\in I_j$. Polarizing in the coefficients of $g$ yields inclusion of every $e$-fold product, since the field has characteristic zero. Homogeneity gives precisely the required column inclusion.

Conversely, column inclusion puts the $e$th power of each length-$U$ minor in $I_j$. Evaluating at any tuple failing fullness at $j$ shows failure at $U$, so $j$ suffices universally. Since the matrices are positive semidefinite, inclusion is equivalent to equality of the two ranks in (1). Their entries are integers, hence rational ranks suffice. The failing lengths form the initial segment preceding $w(D)$ by persistence. This proves both inequalities for (1), including existence of a counterexample at the preceding length whenever the answer exceeds one.

## 4. Quantitative transfer

At any passing $j$ compute $C=\operatorname{Tr}(A_j^+B_j)$ with the Moore–Penrose inverse. Then for every complex letter tuple

$$
F_U(X,\bar X)^e\le C F_j(X,\bar X)
\left(\sum_i\|X_i\|_F^2\right)^{m-sj}.
$$

Indeed restrict to the support of $A_j$, conjugate $B_j$ by its inverse square root there and bound the largest eigenvalue by the trace. Evaluate the resulting matrix inequality on the degree-$m$ monomial vector. Conversely any finite constant in this inequality forces universality at $j$. The proof works also with any later comparison length in place of $U$, giving the analogous certificate for implication between two exact lengths.

## 5. A closed special case with its extremizers

Take two letters $A,B=uv^t$ with $A$ nilpotent and $B$ rank one. Let

$$
T=\{l\in\{1,\ldots,D\}: v^t A^{l-1}u\ne0\}.
$$

Then eventual spanning is equivalent to the column vectors $A^i u$ and row vectors $v^t A^i$, $0\le i<D$, each forming a basis on their side, and $T$ having gcd one. For these pairs the exact first length is

$$
2D-1+c(\langle T\rangle),
$$

where $c$ is the least nonnegative integer from which all integers lie in the additive monoid generated by $T$. It is at most $D^2-D+1$, with equality exactly for $T=\{D-1,D\}$ (for $D=2$ under the basis conditions this also holds).

Indeed at lengths $l\ge D$ the pure $A$ word vanishes. Every other word is a scalar multiple of $A^iuv^t A^j$, with scalar given by the intervening returns $v^t A^h u$. Thus the two bases are necessary by persistence, and when they hold the $D^2$ outer products form a basis. Its $(i,j)$ member occurs at length $l\ge D$ precisely when $l-1-i-j$ belongs to the monoid, including zero. This forces gcd one for eventual fullness. With gcd one, length $2D-1+c$ works, while one less misses $(D-1,D-1)$ because $c-1$ is absent even if $c=0$. This proves the first-length claim by persistence.

For the bound, $D\in T$ by the bases, since the last Krylov column is nonzero, killed by $A$ and cannot be annihilated by every row. With $a=\min T$ we have $a\le D-1$. Each residue modulo $a$ is reachable from zero by adding elements of $T$ because of the gcd, and a shortest path takes at most $a-1$ steps. Thus the largest of the least representatives in the monoid is at most $(a-1)D$. Adding multiples of $a$ gives $c\le(a-1)(D-1)$. Equality at the claimed extreme requires $a=D-1$, forcing $T=\{D-1,D\}$. In that case the least representatives are $0,D,\ldots,(D-2)D$, giving $c=(D-2)(D-1)$.

An attaining example is $A e_i=e_{i+1}$ for $i<D$, $A e_D=0$, $u=e_1$, $v=e_{D-1}+e_D$. Both bases follow by triangularity. This recovers the lower-bound mechanism of [Yi Yu, Theorem 1.2 and Section 3](https://zenodo.org/records/24562446/files/wielandt_lower_bound.pdf?download=1). The two-letter lower bound and the role of the semigroup generated by $D-1,D$ are prior work. The argument here allows arbitrary return sets in this subclass. The unrestricted part of the answer is (1).

## Scope and related work

See [Shitov's published quadratic bound](https://link.springer.com/article/10.1007/s00023-026-01728-6), [the size-three exact result](https://the-omega-institute.github.io/trureturing-mdbook/Blueprint/D5/S3/Quantum/Matrix/WordSpans/ShitovSizeThree.html), and [the generic question](https://arxiv.org/abs/2301.08241). Submitted as a **partial result**, this work provides an explicit integer-rank decidability reformulation (plus quantitative Gram-determinant transfer) together with the nilpotent-plus-rank-one subclass classification. Computability of $w(D)$ in principle already follows from general elimination theory, and the matrices in Formula (1) are far too large to evaluate even for $D = 2$ ($U = 35$, $e = 4^{16}$, degree $m \approx 6 \times 10^{11}$), so Formula (1) does not determine $w(D)$ for any dimension. The sharp value of $w(D)$ (conjecturally $D^2 - D + 1$ and known only for $D = 2$ and $D = 3$) therefore remains open, and it is not established that the two-letter extremal value holds universally.
