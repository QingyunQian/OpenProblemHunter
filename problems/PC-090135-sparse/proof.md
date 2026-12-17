# Seven losses in two modes. Sharp support threshold and rotation exclusions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

Partial result for [PC-90135, issue 1691](https://github.com/OpenRSI-Foundation/physics-commons/issues/1691). A weight $w$ means the vector $|N-w,w\rangle$ in a chosen orthonormal mode basis. It is occupied if some vector of the code has a nonzero coefficient there. This definition is independent of the logical basis.

**Theorem 1.** The minimum total number of photons for a code correcting losses through order seven with at most nine occupied weights is exactly 64. In particular every candidate at 47, 48 or 49 has at least ten occupied weights in **every** mode basis.

**Theorem 2.** At 47 and 48 no such loss-correcting code, with any support, is preserved by a physical mode rotation of projective order $q\ge7$. At 49 the same holds for $q\ge8$. Infinite order is excluded in all three cases. Order refers to the physical rotation modulo scalar phase, even if its action on the code has smaller order.

We allow arbitrary complex amplitudes and degenerate errors. Both proofs combine analytic restrictions with finite computations over integers or finite fields. Neither decides general existence at 47 or 48. The order-seven case at 49 is left out of Theorem 2.

## Moment identities

A change of modes preserves the linear span of the homogeneous loss operators of each order. Let the columns of an isometry be the two logical words and $u_x$ its row at weight $x$. Compression of $(b^\dagger)^j b^j$ to a scalar, for $0\le j\le7$, says
$$
\sum_x x^j u_x^\dagger u_x\ \text{is scalar},\quad 0\le j\le7,
$$
since falling factorials span polynomials of the corresponding degrees. For $1\le h\le7$ compression of $(b^\dagger)^{h+j}a^h b^j$ similarly implies
$$
\sum_{x=0}^{N-h} x^j R_h(x)u_{x+h}^\dagger u_x\ \text{is scalar},\quad
0\le j\le7-h,\qquad R_h(x)^2=\binom{x+h}h\binom{N-x}h .
$$
Indeed the shift contributes $h!R_h(x)$ with $R_h(x)>0$. The formulas require only necessary conditions. For the construction below, all loss products of equal order $t$ shift by at most $t$ and their diagonal entries in the zero-shift case are polynomials of degree at most $t$. Unequal totals give orthogonal output sectors.

For a set of distinct nodes $S$ set $D_S(x)=\prod_{y\in S\setminus\{x\}}(x-y)$ at each node. If $\sum_{x\in S}x^j z_x=0$ for $0\le j<L$, then $z_x=F(x)/D_S(x)$ with $\deg F<|S|-L$. A nonpositive degree bound means the zero polynomial. For $|S|>L$ this follows by taking the top interpolation coefficient of each $X^j F(X)$ and counting dimensions. Otherwise Vandermonde rank suffices. The same argument works entrywise for matrices.

## Proof of Theorem 1

Apply this interpolation fact with $L=8$ to the traceless parts of $u_x^\dagger u_x$ on the occupied set. None can vanish, since each matrix is nonzero of rank one. Thus at least nine nodes are necessary. With nine they have the form $H/D_S(x)$ with a fixed nonzero traceless Hermitian matrix $H$. Diagonalize $H$ in logical space. Because the signs of $D_S$ alternate, the nine rows are alternately supported on one and the other coordinate, with squared norms proportional to $1/|D_S(x)|$.

Let $h$ be the minimum gap. If $h\le4$, all pairs separated by $h$ are consecutive. Within each of the two orientations there are at most four starting nodes. Each orientation contributes to its own off-diagonal matrix entry and must satisfy $8-h\ge4$ vanishing moments. This forces all entries to be zero, a contradiction. Thus the minimum gap is at least five. Every shift $h=5,6,7$ again sees only consecutive pairs. Group starting indices by parity for each such $h$. Every nonempty group $X$ of starting weights has at least $9-h$ nodes and its entries have squared moduli proportional to
$$
A_x=\frac{\binom{x+h}h\binom{N-x}h}{|D_S(x)D_S(x+h)|}.
$$

The finite test in [verify.py](verify.py) uses two necessary conditions.

1. If $|X|=9-h$ then $A_xD_X(x)^2$ must be constant by interpolation.
2. For every polynomial $p$ of degree at most $7-h$, the entries multiplied by $p(x)$ must sum to zero. Test all products with roots on a subset of $X$ of allowed size, including the constant one. With $T_x=A_x p(x)^2$ and $M=\max T_x>0$, polygon closure requires $\sum_x\sqrt{T_x/M}\ge2$. Compute $z_x=\lfloor 2^{64}\sqrt{T_x/M}\rfloor$ by integer square root after integer division. At least one term is exact at the maximum. Reject only if $\sum_x z_x+|X|-1<2^{65}$. This gives a one-sided bound with no floating-point test.

For $N\le63$ the minimum gap must lie in $\{5,6,7\}$. The enumerator first truncates every gap at eight, filters the six orientation counts, and restores each truncated gap by a nonnegative increment. The increments sum to **at most** 63 minus the truncated span. It then enumerates every total from the restored span to 63 and every feasible starting offset. This is exhaustive, since each support has unique minimum gap, truncated pattern, increments and offset. Of 185,600 remaining pairs $(N,S)$, 161,808 fail test 1 before any rejection by test 2, and 23,792 fail test 2. None survive.

At $N=64$ take the binomial words of the [permutation-invariant code family of Ouyang](https://arxiv.org/abs/1302.3247),
$$
|j_L\rangle=\sum_{\substack{0\le i\le8\\i\equiv j\pmod 2}}\sqrt{\binom8i/128}\ |64-8i,8i\rangle.
$$
All nonzero shifts through order seven miss the support. Equality of all diagonal moments through degree seven follows by the eighth finite difference. This supplies the upper bound. The construction is included as a check, with no novelty claim.

## Proof of Theorem 2

Diagonalize the rotation on the two modes. Its eigenvalue ratio is a primitive $q$th root, so weight spaces group by residue modulo $q$. An invariant two-plane has an orthonormal eigenbasis. A single character gives at most $\lfloor N/q\rfloor+1\le8$ weights for $q\ge7$. Two characters for $q\ge13$ give at most eight weights. Infinite order gives at most two. These cases contradict Theorem 1. For the remaining orders enumerate each unordered pair $a,b$ of distinct residues, and let $S$ include **all** their weights, even those with zero amplitude. If $|S|\le9$ use Theorem 1. Otherwise let $k=|S|-8$. In the logical eigenbasis the signed difference of populations at weight $x$ is $F(x)/D_S(x)$ for a real polynomial $F$ of degree below $k$, by the diagonal moments. It is nonzero since the two logical words have disjoint supports.

For each $h=1,\dots,7$ and each orientation, take the set $X$ of all $x$ in the starting residue with $x+h$ in the opposite residue. Skip empty sets. The corresponding off-diagonal moment sequence has entries $G(x)/D_X(x)$ with $\deg G<d=|X|-(8-h)$. Because the two signed populations have opposite signs or are zero, taking squared moduli gives
$$
\frac{R_h(x)^2 F(x) F(x+h) D_X(x)^2}{D_S(x)D_S(x+h)}
=-|G(x)|^2 .
$$
On real nodes the right hand side evaluates a polynomial of degree below $e=\max(0,2d-1)$, with zero allowed. Consequently for every $0\le j< |X|-e$ the following homogeneous quadratic equation in the $k$ coefficients of $F$ is necessary:
$$
\sum_{x\in X}\frac{x^j R_h(x)^2 D_X(x)}{D_S(x)D_S(x+h)}F(x)F(x+h)=0.
$$
This follows by interpolation on $X$ again. No independence of the phases is assumed.

[rotate.py](rotate.py) constructs these quadrics and multiplies each by all monomials of degree $D-2$ for successive total degrees $D$ from 2 to at most 7. It checks full column rank in the degree-$D$ monomial basis modulo the prime 1,000,003 (trial division in the script). All denominator factors have absolute value between 1 and 49. A nonzero maximal minor modulo that prime proves the same rank over the rationals and hence over the complex numbers. Every degree-$D$ monomial would vanish at a common zero, including every pure power. This contradicts $F\ne0$.

For $N=47,48$ the replay covers $q=7,\dots,12$ and for 49 it covers $8,\dots,12$. The residue pairs left after Theorem 1 all reach full rank. See [checks.txt](checks.txt) for counts by degree. At $q=7$, one pair for 47 and three pairs for 48 use degree seven. The finite-field test concerns only rational coefficient matrices. It imposes no arithmetic restriction on physical amplitudes.

## Scope and provenance

For the reported bounds at 46 and 49 see [M. T. Short, sections of the minimum-length paper](https://github.com/sevenevesai/SymmetricCodes/tree/4f27deb94ac2210f546a69379b8e2af6c063a537/pi-six-bound/paper/sections). Short's [rotation-stabilizer theorem](https://github.com/sevenevesai/SymmetricCodes/tree/a0a2b821f9/pi-rotation-types) treats regular points at the square-system length 49. Our argument needs no regularity and applies at both unsettled lengths. It gives no exclusion of all rotations of lower order or of asymmetric codes.

OpenAI Codex assisted with the derivation, literature search, arithmetic checks and drafting. Text and data CC BY 4.0. Original code Apache-2.0.
