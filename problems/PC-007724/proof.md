# A quantitative copy lower bound on the rank-deficient canonical edge

Let $d\ge3$, $K=(d-2)/2$ and define
\[
 y(p)=\frac{(d-1)(2p-1)}{pK}\qquad (1/2\le p\le1).
\]
Here are two bounds for PC-7724.

1. For $n$ copies the state is undistillable from those copies whenever
\[
 p\le p_n=\frac{2n(d-1)}{4n(d-1)-(d-2)}.
\]
The proof permits different parameters $p_i\ge1/2$ on the copies whenever $\sum_i y(p_i)\le1$.
2. For fixed $d$ there exists $\delta_d>0$, independent of $n$, such that for all $n\ge2$ the identical-copy guarantee extends to $n y(p)\le1+\delta_d/2$. The improvement follows from a strictly positive two-copy variational constant. No claim that this interval stays away from $1/2$ as $n\to\infty$ is made.

In particular a distillation protocol as $p\downarrow1/2$ needs more than $(1+\delta_d/2)pK/[(d-1)(2p-1)]$ input pairs near the boundary. The method does not require full-rank NPT states on a different edge.

## 1. A separable comparison at the boundary

Use the unnormalized $\Omega=\sum_i |ii\rangle$ and $\Delta=\sum_i|ii\rangle\langle ii|$. Define
\[
 A=I+(d-1)\Delta-|\Omega\rangle\langle\Omega|,\qquad B=K\Delta.
\]
Direct partial transpose using $F^\Gamma=|\Omega\rangle\langle\Omega|$ gives
$\rho_p^\Gamma=p(A-y(p)B)/(d(d-1))$. Both comparison operators $A,B$ are positive separable. For $A$ sum over $r<s$ the four-phase average of the unnormalized product projectors on
\[
 (|r\rangle+z|s\rangle)\otimes(|r\rangle-\bar z|s\rangle),
 \qquad z\in\{1,-1,i,-i\}.
\]
The resulting summand is the projector outer product of $|rr\rangle-|ss\rangle$ plus the two diagonal projectors on $|rs\rangle,|sr\rangle$.

On a unit Schmidt-rank-at-most-two test, write the coefficients as a matrix $Z$ and set $T=|\mathrm{Tr}Z|^2$, $D=\sum_i |Z_{ii}|^2$. Then $T\le2$ by rank and $T\le dD$ by Cauchy–Schwarz. Thus
\[
 \langle A-B\rangle=1+dD/2-T\ge0,\qquad
 \langle A\rangle\ge1-2/d .
\]
The first bound is tight for the normalized projection onto two Fourier columns. Every nonzero equality matrix for the first bound is a scalar multiple of a rank-two orthogonal projector with constant nonzero diagonal. Indeed both inequalities on $T$ must saturate. Project onto the range of $Z$ and use equality in Hilbert–Schmidt Cauchy–Schwarz against that projection. Equality in the diagonal inequality fixes all diagonal entries.

The comparison can be tensored with any separable positive operator on the other copies when testing global Schmidt rank at most two. Contracting its product bras leaves rank at most two and the resulting inequalities add. This observation will be used only with separable spectator operators.

## 2. The finite-copy certificate

For such a unit test across $n$ copies write $H_S$ for its expectation of $B$ on sites $S$ and $A$ elsewhere. Section 1 gives
\[
 0\le H_{S\cup\{i\}}\le H_S\quad(i\notin S),\qquad
 H_\varnothing\ge(1-2/d)^n.
\]
The latter follows by replacing one $A$ at a time by $(1-2/d)I$. Put $a_k=\sum_{|S|=k}H_S\prod_{i\in S} y(p_i)$. Counting the last added index yields
\[
 (k+1)a_{k+1}\le \left(\sum_i y(p_i)\right)a_k .
\]
The alternating expansion is therefore at least $a_0-a_1\ge(1-\sum_i y(p_i))H_\varnothing$ when the sum is at most one. This proves the explicit bound using the Schmidt-rank criterion and also gives a positive margin in its interior. Below $p=1/2$ the original single-copy partial transpose is positive and the identical-copy case is immediate.

## 3. A strict two-site improvement

For a normalized rank-at-most-two test on two copies consider
\[
 D_2=A\otimes A-\tfrac12(B\otimes A+A\otimes B)+\tfrac18 B\otimes B .
\]
Its expectation is nonnegative by the two comparisons in Section 1 and positivity of the last term. We prove strict positivity.

Suppose equality holds. Write the coefficient matrix as $Z_{ab,cd}$ with the first and second letters on each side indexing the respective copies. It has rank at most two. Since $B\otimes B$ has zero expectation,
\[
 Z_{ab,ab}=0\quad\text{for all }a,b.
\]
Equality in $(A-B)\otimes A$ requires equality after contraction of the second site with **each** of the four-phase bras from Section 1. For a pair of distinct second indices $b,d'$ the diagonal of every contracted first-site matrix is constant. Fourier extraction in the four phases consequently shows that the off-diagonal blocks $Z_{\bullet b,\bullet d'}$ have constant diagonal. We need a stronger property of these blocks, obtained as follows.

Equality in $A\otimes(A-B)$ likewise forces every contraction on the first site to be a scalar times a constant-diagonal rank-two projector or zero. Applying just the constant-diagonal conclusion and extracting the two nonconstant Fourier modes now shows that
$Z_{ab,cb}$ is independent of $b$ for $a\ne c$. For $a=c$ it is zero already. Thus every diagonal block $Z_{\bullet b,\bullet b}$ is the same matrix $X$ with zero diagonal. Interchanging the sites gives the same fact on the other side.

In a second-site contraction the diagonal blocks therefore cancel. For each distinct $b,d'$ put $R=Z_{\bullet b,\bullet d'}$, $S=Z_{\bullet d',\bullet b}$. For each unit complex phase $z$ the contraction is, up to a sign convention, $zR-\bar z S$. All such contractions satisfy one-copy equality. One may use arbitrary phases because rotating all four phases by a common angle leaves the decomposition of $A$ unchanged.

We now justify the needed block conclusion without assuming that a Fourier coefficient of a projector-valued function is a projector. On a rank-two test matrix the identity
\[
 \langle A-B\rangle
 =\|Z\|_2^2-\tfrac12|\mathrm{Tr} Z|^2+
 \tfrac12(d\|\operatorname{diag}Z\|_2^2-|\mathrm{Tr}Z|^2)
\]
is nonnegative. Each of $R,S$ has rank at most two as a submatrix. Averaging the quadratic form on $zR-\bar z S$ over the four phases gives the sum of the two forms, so each vanishes. The same holds for the off-diagonal blocks with the site roles reversed. Consequently every off-diagonal block of either kind is zero or a nonzero multiple of a rank-two orthogonal projector with nonzero constant diagonal.

Some second-site off-diagonal block must be nonzero. If none is, every off-diagonal block in the opposite ordering is diagonal, incompatible with rank two and a nonzero constant diagonal in dimension $d\ge3$. All entries would vanish. Now pick a nonzero second-site off-diagonal block. Its projector has some nonzero off-diagonal pair $ac,ca$ for the same dimension reason. This makes both corresponding blocks in the opposite ordering nonzero, so $X_{ac}$ and $X_{ca}$ are both nonzero by their constant diagonals. Since $X$ has zero diagonal its rank is at least two, hence exactly two.

Factor the full rank-two matrix into block rows $L_b$ of width two and block columns $R_b$ of height two. Then $L_b R_b=X$ forces each factor to have rank two. Every $L_b R_{d'}$ has rank two and its range is $\mathrm{ran}(X)$. Thus every **off-diagonal** block is proportional to the same orthogonal projector onto this range. For distinct $b,e$ choose $d'$ different from both. Proportionality of $L_b R_{d'}$ and $L_e R_{d'}$ implies proportionality of $L_b,L_e$ by a right inverse. It follows that $L_b R_e$ is proportional to $X$, impossible since their diagonals are nonzero and zero respectively. This proves strictness.

## 4. Uniform gain in the leading constant

By compactness let $\delta_d$ be the smaller of one and the minimum of $\langle D_2\rangle/\langle A\otimes A\rangle$ over the two-copy tests. The denominator is at least $(1-2/d)^2$. Section 3 proves $\delta_d>0$. For $n\ge2$ let $h_k$ be the average of $H_S$ over $k$-subsets. This sequence is nonnegative and nonincreasing. Tensor the two-site comparison with $A$ on the other sites and average over all pairs to get
\[
 h_1\le (1-\delta_d)h_0+h_2/8 .
\]
For $s=ny\in[1,1+\delta_d/2]$ the identical-copy alternating sum is at least
\[
 h_0-s h_1+\binom n2 y^2 h_2(1-s/3)
 \ \ge\ h_0-s h_1+(s/8)h_2
 \ \ge\ [1-s(1-\delta_d)]h_0>0 .
\]
Indeed terms from degree four onward pair nonnegatively, the degree-three magnitude is at most $s/3$ times degree two, and $\binom n2 y^2\ge s^2/4$. This completes the strict improvement. The unrestricted all-copy question would require control beyond this inverse-copy scale.
