# Partial result for PC-12419: finite-setting qubit lower bounds and an algebraic reformulation of the depolarizing threshold

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

## 1. Main partial results for PC-12419

Write $\eta_{k,d}$ for the requested universal depolarizing compatibility threshold. This submission establishes a **partial result** consisting of two complementary components (`PC-12419` remains open in general):

1. **Main evaluated bounds — Qubit lower bounds at finite setting count (§5).**

2. **Algebraic reformulation & computability statement (§§2–4).** Using the quadratic lift of §2, the compact scaled dual of §3, and the finite real-root list $\mathcal A$ from §4, $\eta_{k,d}$ admits the finite real-algebraic characterization
$$
\boxed{\displaystyle
\eta_{k,d}=\frac1{k-\min_{\xi\in\mathcal A}u(\xi)^2},
\qquad E_{ia}=d\,p_{ia}(\xi_*)P_{ia}(\xi_*) ,}
$$
where $\xi_*$ is the lexicographically first minimizer in the finite list $\mathcal A$ (deleting zero effects). The list uses rational polynomial arithmetic, real roots of univariate polynomials of degree at most $5^h$ (where $h$ is the variable count of §2), and finite matrix signatures, and §3 gives a linear-matrix equality criterion for proposed families without assuming optimal bases or projective measurements. **Scope limitation:** Because $\mathcal A$ is not evaluated here for any $(k, d)$—not even the known qubit cases $k = 2, 3$—§§2–4 act as an exact algebraic reformulation and in-principle computability proof showing that $\eta_{k,d}$ is an algebraic number, without determining explicit numerical/closed-form threshold values or exhibiting new attaining POVM families.

For a directly evaluable consequence let $d=2$ and $N=(6k)(6k-1)+2$. We obtain
$$
\eta_{k,2}\ \ge\
\max\left\{\frac1{\sqrt{k}-\frac{k^2/3-k}{\sqrt{k}(k+\sqrt{k})^2}},
\ \frac1{\sqrt{k}},\
\frac1{2-2/((2k-1)N+2)}\right\}.
$$
Thus every finite $k$ has a gap above $1/2$ even for unrestricted POVMs. Four settings give at least $54/107$. For two and three settings the values are $1/\sqrt{2},1/\sqrt{3}$ with orthogonal Pauli axes. We use [Renner's spherical parent](https://arxiv.org/pdf/2309.12290) for the finite-setting gap. See [Designolle](https://arxiv.org/pdf/2509.10381) for the prior sum-of-squares bounds and [the fixed-family analysis](https://arxiv.org/pdf/2609.20728) for unbiased measurements. The finite-root result and the elementary bounds have distinct proofs after the same dual reduction.

## 2. Explicit list of quadratic equations

Let $b=d^2$. Indices $i=1,\ldots,k$ denote settings, $a=1,\ldots,b$ outcomes. Use Hermitian $d$-by-$d$ matrices below. All matrices are represented by real variables for real and imaginary parts, with Hermiticity imposed by construction. The following rules specify the list with just $k,d$ as inputs.

1. Use scalars $p_{ia}\ge0$ and rank-one projections $P_{ia}$ by imposing $P^2=P$, $\operatorname{Tr}P=1$. Impose $\sum_a p_{ia}=1$ and $\sum_a p_{ia}P_{ia}=I/d$ for each $i$.
2. Use $B_{ia}\succeq0$ and $M$ with $\sum_a B_{ia}=M$ for every $i$, $\operatorname{Tr}M=1$.
3. For every outcome tuple $a=(a_1,\ldots,a_k)$ impose
$$
Z'_a=\sum_i\left(\prod_{j\ne i}p_{j a_j}\right) B_{i a_i}
       -(k-1)\left(\prod_j p_{j a_j}\right)M\succeq0 .
$$
4. Include a scalar $u$ with $u^2=d\sum_{ia}\operatorname{Tr}(P_{ia}B_{ia})$.

Use $p=z^2$ for every nonnegativity condition and $B=YY^\dagger$, $Z'=WW^\dagger$ with square complex factors for the matrix inequalities. Compute each product of $p$'s in increasing index order by new scalar variables for successive multiplications. Each equality now has degree at most two, taking real and imaginary parts. With $h_0$ real variables so far, append a real variable $w$ and the sphere equation
$$
w^2+\sum_{\nu=1}^{h_0}x_\nu^2=h_0(kd+1)^2 .
$$
This adds no restriction: the probabilities, projections, $B,M$ and product variables have entries bounded by one, $Z'_a$ has trace at most $k$, Gram-factor entries are bounded by the square root of the corresponding trace, and $u^2\le dk$. Write $h=h_0+1$, and $f_1,\ldots,f_s$ for the resulting real quadratic or lower degree equations in $x$ including $w$. Their joint zero set is compact and nonempty (for example take identical bases, pad by zeros and put $B_{ia}=p_{ia}I/d$).

## 3. Dual reduction and control of vanishing weights

**Outcome cap.** Spectral refinement commutes with the noise and compatibility descends to a coarse graining. For a rank-one refinement keep its projectors fixed. Its weights form a bounded polytope by the normalization identity. Each vertex has at most $d^2$ positive entries by linear independence. Combine the convex decompositions for different settings by independent choices, retaining the original outcome labels by zero padding. Compatibility is convex at a common visibility. It therefore suffices to guarantee compatibility of families of the form in §2. Conversely each such family is allowed.

**Dual of compatibility.** For now keep just active labels and allow general effects $E_{ia}$, with $p_{ia}=\operatorname{Tr} E_{ia}/d>0$. The cone of all marginal lists of positive tuple matrices is closed: bounded marginal lists bound the sum of traces of all tuple matrices. Its dual consists of additive matrix functions
$$
Z_a=\sum_i H_{i a_i}\succeq0
$$
because pairing with an arbitrary positive tuple matrix tests this sum. At normalized marginals a parent automatically sums to identity. Thus separation is exact including the boundary.

Take expectation over independent outcomes of probabilities $p_{ia}$. Normalize any nonzero dual by $\operatorname{Tr}\mathbb E Z=1$. Write $M=\mathbb E Z$ and $R_{ia}=\mathbb E[Z\mid a_i=a]$. Additivity gives
$$
Z_a=\sum_i R_{i a_i}-(k-1)M.
$$
Conversely this expression is additive and has the required conditional averages whenever all $\sum_a p_{ia}R_{ia}=M$. Set $B_{ia}=p_{ia}R_{ia}$. The tuple inequalities are precisely §2 after multiplication by the positive product probabilities. The trace pairing at zero visibility is one. At visibility one it is $\sum_{ia}\operatorname{Tr}(E_{ia}R_{ia})-(k-1)$. Hence at visibility $\eta$ it equals
$$
1-\eta L,\qquad L=k-\sum_{ia}\operatorname{Tr}(E_{ia}R_{ia}).
$$
For the rank-one family $L=k-u^2$. For fixed active effects the normalized tuple cone slice is compact because each tuple has positive probability. The reciprocal threshold of any proposed family is therefore $\max(1,\max L)$. The floor at one accounts for the allowed endpoint of the visibility interval.

**Boundary check.** Let $R_*$ be the supremum of those reciprocal thresholds on active rank-one families under the cap. It exceeds one since two noncommuting sharp bases cannot have a parent (a parent would decompose each effect of the second basis into blocks under the first). The cap in §2 can include zeros, which could in principle create spurious solutions. For any solution put
$$
D_i=\sum_{a:p_{ia}=0} B_{ia},\qquad
m=1-\sum_i\operatorname{Tr}D_i .
$$
On active tuples $Z=\sum_i B_{i a_i}/p_{i a_i}-(k-1)M$ is positive and its mean has trace $m\in[0,1]$. The pairing at visibility one is $J_{\rm act}-(k-1)$, where $J_{\rm act}$ is the active part of $u^2$. At visibility zero it is $m$. For $m>0$ the slope after normalization is at most $R_*$. Hence
$$
k-u^2\le k-J_{\rm act}\le 1+m(R_*-1)\le R_*.
$$
For $m=0$ every active tuple matrix vanishes, so $J_{\rm act}=k-1$ and the conclusion persists. Conversely extend any active dual by $B=0$ at padded labels. All equations hold after the lift. By compactness the maximum $k-u^2$ is exactly $R_*$, is attained, and at every maximizer $m=1$. In particular no dual mass disappears at zero probability.

For any proposed family, even one with more outcomes or higher ranks, delete zeros and use the active dual above. The family is optimal if and only if a positive additive tuple function with normalized mean exists for which $L=R_*$. This is a linear matrix feasibility criterion once the number in §1 has been obtained.

## 4. The finite root formula, including optimizer coordinates

The following instructions define $\mathcal A$ without a continuum optimization, a hierarchy cutoff choice or a quantifier-elimination oracle. They are a direct critical-point construction using the small degree of §2.

With a formal parameter $t$ use
$$
F_t=\sum_\ell f_\ell(x)^2+t u^2+t^2\sum_{i=1}^h x_i^6 .
$$
Over $\mathbb Q(t)$ form the multiplication matrices $X_i$ of $x_i$ on the $5^h$ monomials with individual exponents below five. Compute their columns by the substitutions
$$
x_i^5\longmapsto -\frac{\partial_i(\sum_\ell f_\ell^2+t u^2)}{6t^2}.
$$
Each step lowers total degree. The leading monomials of the scaled gradient equations are relatively prime, so by the product criterion these are a Gröbner basis for a graded order. The matrices represent the gradient quotient, also after specialization at any positive real $t$.

For each coordinate take the characteristic polynomial of $X_i$ in $z$, clear denominators in $t$ and keep the coefficient of the **lowest** nonvanishing power of $t$. Denote the resulting nonzero polynomial in $z$ by $D_i$. Take all tuples $\xi$ of real roots of the $D_i$. Around each root choose a bounded rational open interval isolating that distinct root, with no roots on the endpoints and disjoint closures for different roots of the same polynomial. These choices can be made by ordinary univariate real-root isolation.

First discard tuples not satisfying the equations of §2 by exact real-algebraic arithmetic. For a remaining tuple let $b_i=(x_i-l_i)(r_i-x_i)$ for its isolating intervals $(l_i,r_i)$. In the gradient quotient define
$$
\mathcal H(q)_{\alpha,\beta}
=\operatorname{Tr}\big(q(X)X^{\alpha+\beta}\big)
$$
in the monomial basis. Keep the tuple in $\mathcal A$ just when
$$
2^{-h}\sum_{e\in\{1,2\}^h}
\operatorname{signature}\mathcal H\left(\prod_i b_i^{e_i}\right)>0
$$
with signatures for $t=0^+$. These require only rational functions: diagonalize the quadratic form by congruence over $\mathbb Q(t)$, taking a sum of two basis vectors for a pivot if only off-diagonal entries remain. Determine each nonzero diagonal sign by the lowest terms of numerator and denominator. This gives the signatures for every sufficiently small positive real $t$.

**Correctness.** At fixed positive $t$ the Hermite form signature is the sum of $\operatorname{sign}q$ on distinct real critical points. Indeed the trace algebra splits over the finitely many complex points into local factors. In a local factor of length $m$ the trace of multiplication is $m$ times evaluation since the difference is nilpotent. Real points give one signed square or zero, and each nonreal conjugate pair has zero net signature (a real part of a complex square). Polynomial interpolation permits independent evaluations respecting conjugation. Therefore the signature sum counts real critical points strictly inside the box, using $(\operatorname{sign} b+\operatorname{sign} b^2)/2$ for each open-interval indicator.

For $t>0$ a global minimizer of $F_t$ exists by coercivity and is a critical point. Comparison with any exact feasible point shows that $\sum f_\ell^2=O(t)$ as $t\downarrow0$. The sphere equation keeps these minimizers bounded. Every cluster point is feasible, and comparison after division by $t$ shows that its $u^2$ is minimal among all feasible points. Each of its coordinates is a root of the corresponding $D_i$, by the characteristic identity on the critical points and passage to the lowest power of $t$. Its isolating box contains a real critical point along a sequence tending to zero. The signature sum stabilizes, so that box passes. Thus the finite list includes a minimizer. All retained tuples are feasible, proving §1 and supplying actual attaining effects.

The signature filter may even be omitted if size is unimportant: all feasible tuples of coordinate roots already include a genuine minimizer. The filter enforces joint realizability as a critical limit and can prune spurious combinations. In either version the formula contains only finite root and matrix operations. The univariate degree bound does not bound the degree of the field generated by a whole tuple.

## 5. Qubits, quantitative strictness at finite setting count

Take active rank-one effects $p_{ia}(I+n_{ia}\cdot\sigma)$ with unit Bloch vectors. Under the independent outcome law the random vectors $n_i$ are centered. Put $S=\sum_i n_i$ and write
$$
Z_a=(t_a I+v_a\cdot\sigma)/2,\qquad
\mathbb E t=1,\quad t_a\ge |v_a|.
$$
Both scalar and vector are additive on tuples. From the conditional averages of §3,
$$
L=-\mathbb E(v\cdot S)\le\mathbb E(t|S|).
$$
Decompose $t=c+\sum_i t_i(a_i)$ by subtracting the minimum of each single-setting function, with $c=\min_a t_a\ge0$ and each $t_i\ge0$ of minimum zero.

**A variance deficit.** The law weighted by $t$ is a mixture of the original law and laws obtained by tilting just one setting. In each component the vectors are independent and at most one is not centered. With $A_i=\mathbb E[n_i n_i^\top]$ in that component,
$$
\mathbb E|S|^2=k,\quad
\mathbb E(|S|^2-k)^2=4\sum_{i<j}\operatorname{Tr}(A_i A_j)
\ge 2(k^2/3-k).
$$
Different unordered pairs have zero cross moment because at least one unpaired index is centered. For the bound use $\operatorname{Tr}A_i=1$, $\operatorname{Tr}A_i^2\le1$ and the three-dimensional trace inequality on $\sum_i A_i$. These bounds pass to the mixture. Then
$$
2\sqrt{k}(\sqrt{k}-\mathbb E[t|S|])
=\mathbb E[t(|S|-\sqrt{k})^2]
\ge \frac{2(k^2/3-k)}{(k+\sqrt{k})^2}.
$$
Jensen also gives $L\le\sqrt k$. For two or three orthogonal Pauli axes take $t=1,v=-S/\sqrt k$ to get equality. For $k=4$ the improved upper bound on $L$ is $2-1/54$.

**A gap above one half even for large $k$.** For $z$ uniform on the unit sphere put $F(z)=\max_a(-z\cdot v_a-t_a)$. By the [uniform spherical parent at visibility one half](https://arxiv.org/pdf/2309.12290), for each setting there are response probabilities with integrals $p_{ia}$ and first vector moments $p_{ia} n_{ia}/2$. Draw the labels conditionally using those responses. Additivity and centering give
$$
\mathbb E_z F(z)\ge -1+L/2 .
$$
Indeed decompose $v$ as a sum of single-label vectors. Only the same-setting terms contribute to $\mathbb E(v\cdot S)$.

The maximum is obtained by maximizing separately at each setting. Since each setting has at most four active labels, changes in the maximizing tuple lie on at most $6k$ circles given by pairwise affine ties. Resolve identical functions deterministically and ignore measure-zero ties. There are at most $N=(6k)(6k-1)+2$ regions, by adding one circle at a time and counting at most two intersections with each earlier distinct circle. Each region has a fixed maximizing tuple. Assign it a unit direction $w=-v_a/|v_a|$ or any direction for a zero vector. Then
$$
-F(z)=t_a+z\cdot v_a\ \ge\ c\,\min(1,1-z\cdot w).
$$
For $0<s<1$ a cap $1-z\cdot w\le s$ has probability $s/2$. By the union bound and integration up to $2/N$, the mean of the minimum over all assigned directions, truncated at one, is at least $1/N$. Thus $L\le2-2c/N$.

Finally, take a tuple at which $t=c$ and change just label $i$ to $a$. The vector increment has norm at most $2c+t_i(a)$, by positivity at both tuples. Since $v$ is additive and $n_i$ centered, these increments suffice in $-\mathbb E(v\cdot S)$, so $L\le 2kc+1-c$. Optimizing these two affine bounds in $c$ gives $L\le2-2/((2k-1)N+2)$ as claimed. The outcome cap is essential in counting regions and was justified for the unrestricted optimum in §3.
