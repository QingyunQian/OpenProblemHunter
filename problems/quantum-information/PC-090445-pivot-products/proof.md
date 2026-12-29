# A lower bound for factoring an expanding Tanner pivot

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445).** Consider the square pivot $M$ of the line encoder in [Zhu, Lin, Zheng and Wang, §§3–4](https://arxiv.org/abs/2612.26879v1). One way to seek a linear-size inverse is to factor $M$ into a bounded number of sparse matrices and use a fast inverse for each factor. We rule out two broad classes of factors, even mixed together, for pivots with the expansion and distance properties proved below.

* If each factor has inverse column weights at most $n^{1-\epsilon}$, at least $\Omega_\epsilon(\log n)$ factors are needed. For a constant number of factors, even an unspecified $o(n)$ bound suffices to preclude the factorization.
* In addition to the $n^{1-\epsilon}$ class, allow group matrices with bounded inverse column weights after projection modulo a normal abelian 2-subgroup of bounded exponent. Their actual inverse columns may have linear weight. One still needs $\Omega(\log\log n)$ factors, with no restriction on the number of registers. If the binary dimensions of the quotient blocks are all at least $h_*$, the bound is $\Omega(\min\{\log n,\log h_*\})$.

Here $n$ is the binary dimension of the square pivot. Forward column weights are uniformly bounded. The group, kernel, quotient, register organization and wire ordering may all change between factors. Permutations, direct sums and adjoining an identity on $O(n)$ wires are allowed. In particular **there need not be a common quotient map** for the product. The obstruction in [#12481](https://github.com/OpenRSI-Foundation/physics-commons/issues/12481) used a quotient of the entire line system. It did not apply to products with unrelated quotients.

Section 4 treats a direct computation of the rectangular map $M^{-1}W_f$, including a sparse bypass, under explicit assumptions on its input and output maps. The proof gives no bound on unrestricted encoders or on the number of gates in a circuit for an arbitrary single factor.

## 1. A gap for short solutions

All vector spaces and matrix products are binary unless indicated otherwise. Write $|x|$ for Hamming weight and $\|A\|_c$ for maximum column weight. Thus $|Ax|\le\|A\|_c|x|$, also for rectangular matrices. Consider an invertible $n$ by $n$ matrix $M$ with fixed constants $0<\delta,\alpha\le1$ and $C\ge1$ such that

$$
 |z|\le\delta n\ \Longrightarrow\ |z|\le C|M z|,
 \qquad \|M^{-1}\|_c\ge\alpha n.                                  \tag{1}
$$

The first property separates short solutions of $M z=x$ from long ones when $x$ is short. For $\widehat M=M\oplus I_a$, both properties hold with the same $n,\delta,C,\alpha$ by adding the weights on the two summands.

### Why the line pivots have (1)

Use the notation of [Zhu et al., Eqs. (9)–(11) and (15)–(20)](https://arxiv.org/pdf/2612.26879v1#page=12). Fix $r,\Delta$ with $0<2r<\Delta$. A line has $\Delta$ labels at each of $g$ group addresses. Write $F$ for the local $r$ by $\Delta$ check matrix, using $J$ for $F$ on the other line. Its kernel has minimum nonzero weight at least $\rho\Delta$, as follows by putting one codeword on one line in the relevant local product-expansion test. The second endpoint uses a coordinate permutation. Let $\lambda$ be the norm on mean-zero vectors of the normalized bipartite transition between endpoints, including multiplicities. We need only

$$
                         \lambda\le\rho/4 .
$$

For example $\lambda\le\rho^2/(\rho+4)$ suffices for $0<\rho\le1$. This is implied by the mixing requirement used for the good family in the cited paper.

Reorder the labels, eliminate the first $r$ local pivots of the first endpoint, and write $C_0$ for the resulting invertible, address-local change of coordinates. The endpoint stack becomes

$$
 \begin{pmatrix}I&0&0\\W_0&M&W_f\end{pmatrix}.
$$

The second register has $n=rg$ coordinates. For $z$ there put $c=C_0(0,z,0)$, $w=|c|$. The first endpoint vanishes, the second reads $M z$, and

$$
                  |z|\le w\le\Delta |z|.
$$

The lower bound uses the triangular elimination leaving the second and free labels intact. Each nonzero coordinate of $c$ selects an edge of the labeled bipartite multigraph. Write $X,Y$ for its two sets of incident vertices. Every member of $X$ has selected degree at least $\rho\Delta$. The same holds for $Y$ except at vertices with nonzero second syndrome, of which there are at most $|M z|$. If $w>0$ and $|M z|\le w/(\rho\Delta)$ then

$$
 |X|\le w/(\rho\Delta),\qquad |Y|\le 2w/(\rho\Delta).
$$

Mixing the two indicator functions after subtracting their means gives

$$
 w\le e(X,Y)\le\Delta\left(\frac{|X||Y|}{g}
       +\lambda\sqrt{|X||Y|}\right)
 \le w\left(\frac{2w}{\rho^2\Delta g}
                +\frac{\sqrt2\lambda}{\rho}\right).
$$

This is impossible for $|z|\le \rho^2g/8$. Hence the first part of (1) holds with $\delta=\rho^2/(8r)$ and $C=\max(1,\rho\Delta)$. Normalizing the pivot on the left by an invertible $r$ by $r$ matrix at every address changes the constant by at most a factor $r$.

For the second part take a free unit vector $u$ and put $c=C_0(0,M^{-1}W_f u,u)$. This nonzero vector satisfies both endpoints. The very same mixing argument rules out $0<|c|\le\rho^2\Delta g/8$. Since

$$
 |c|\le\Delta\left(1+\|M^{-1}\|_c\|W_f\|_c\right)
$$

and $\|W_f\|_c$ is bounded, (1) follows for sufficiently large $g$. This derivation uses just the classical line. It does not identify the rectangular matrix $(M\ W_f)$ with a square pivot or require a particular choice of logical Pauli representatives.

## 2. Detecting a short solution by parity projections

Let $A\triangleleft G$ be elementary abelian of dimension $d$ and $H=G/A$, $h=|H|$. A square matrix $F$ over $\mathbb F_2[G]$ acts by left multiplication on register vectors. We count all group terms in each column, equivalently the binary column weight of the regular representation. Identify $A$-cosets by representatives $t$ and positions $t a$, $a\in A$. For $V\le A$, define $\pi_V$ by summing coefficients modulo two within each coset $gV$, separately in each register. Then

$$
 |yN_V|=|V|\,|\pi_V y|,\qquad N_V=\sum_{v\in V}[v].
$$

Each left translation sends cosets $gV$ to cosets of the same form. Therefore $\pi_V F=F_V\pi_V$ for the induced matrix $F_V$. We make no normality assumption on $V$ in $G$.

**Lemma 1.** Assume $F$ invertible, $\|F\|_c\le s$, $x$ a unit vector, $y=F^{-1}x$, and $B\ge1$ an integer. Set

$$
 k_0=\lceil\log_2(B^2+1)\rceil,\qquad
 k_1=\lceil\log_2((sB+1)^2+1)\rceil,\qquad K=k_0+k_1 .
$$

If $|\pi_V y|\le B$ for every $\operatorname{codim}_A V\le K$, then $|y|\le B$.

**Proof.** Choose a projection attaining the largest such weight $m$. It can be coarsened to a projection $\pi_U$ of codimension at most $k_0$ still of weight $m$. In fact, in the quotient of $A$ label the at most $B$ occupied positions by a random linear map to $k_0$ bits. For each pair of distinct positions in the same register and $A$-coset the collision probability is $2^{-k_0}$. The union bound is strictly below one.

Every further refinement $V\le U$ with $\operatorname{codim}_U V\le k_1$ still has weight $m$, since refinement cannot decrease parity weight. Thus each occupied $U$-coset gives exactly one occupied $V$-coset and all other $U$-cosets remain empty in parity. Form a vector $z$ of weight $m$ by putting one point in each occupied $U$-coset. Its $A$-coordinate is the XOR of the $A$-coordinates of the original points of $y$ there, using the fixed representative $t$. This belongs to the specified coset because the multiplicity is odd. Modulo any such $V$, the XOR is the location of the unique occupied refined cell. Consequently $\pi_V z=\pi_V y$ throughout these refinements.

Now $F z+x$ has weight at most $sB+1$ and vanishes under every one of the indicated projections. If it were nonzero, a random linear map from $U$ to $k_1$ bits would separate its positions inside each $U$-coset simultaneously with positive probability, by the same union bound. Its kernel would give a nonzero projection. Hence $F z=x$, and invertibility implies $z=y$. $\square$

**Lemma 2.** Suppose additionally the inverse of $\bar F$ over $\mathbb F_2[H]$ has column weight at most $b$. For every $V\le A$ of codimension $p$,

$$
              |\pi_V F^{-1}x|\le b(2+sb)^p.                    \tag{2}
$$

**Proof.** Lift $\bar F^{-1}$ term by term to $P$ of column weight at most $b$, and let $T=I+F P$. Each entry of $T$ maps to zero in $\mathbb F_2[H]$, so it belongs to $\mathbb F_2[G]I_A$ for the augmentation ideal $I_A$ in $\mathbb F_2[A]$. Normality of $A$ allows these ideal factors to pass any group term by conjugation. Thus every entry of $T^{p+1}$ belongs to $\mathbb F_2[G]I_A^{p+1}$. Acting on $xN_V$, the ideal sees only $A/V$, whose augmentation ideal has $(p+1)$st power zero. Indeed it is generated by $p$ commuting square-zero elements $1+[a_i]$ from a basis of the quotient. To see the assertion for a unit vector at an arbitrary address, move its group term left through $I_A^{p+1}$ by conjugation, preserving the ideal.

It follows that

$$
                 (F^{-1}x)N_V=P\sum_{j=0}^p T^j xN_V.
$$

Bound the right side by $b\sum_{j=0}^p(1+sb)^j |V|$ and divide by $|V|$. The binomial theorem gives (2). $\square$

Both lemmas allow nonsplit extensions. Right translations instead of left are handled by inverting all group addresses.

### Extension to bounded exponent

The two lemmas extend from elementary abelian kernels to finite abelian $A$ of exponent dividing $E=2^e$ for a fixed $e\ge1$. In the statements replace codimension by $\log_2$ of the index. Use $K=e(k_0+k_1)$ in Lemma 1 and $b(2+sb)^{(E-1)p}$ on the right of (2). Here are details of the changes.

* A uniform homomorphism from any such finite abelian group to $\mathbb Z/E$ kills each fixed nonzero element with probability at most $1/2$. Decompose the group into cyclic factors of orders dividing $E$. A character of a single factor separates a nonzero coordinate, so evaluation at a nonzero element has image of order at least two. Using $k_i$ independent homomorphisms costs log-index at most $e k_i$ and gives the same two union bounds.
* In an occupied $U$-coset fix an origin. For a homomorphism $\chi:U\to\mathbb Z/E$, let $f(\chi)$ be the value of $\chi$ on its unique odd cell, measured relative to the origin. For two homomorphisms the joint refinement has index at most $E^2$ in $U$ and still has one odd cell there, since $k_1\ge2$. Its location shows that $f(\chi+\psi)=f(\chi)+f(\psi)$. Consequently $f$ is evaluation at one element of $U$. Indeed the evaluation map into the double dual is injective by separation, and both groups have the same size by the cyclic decomposition. Use that element relative to the origin in place of the XOR. It projects correctly in every permitted refinement, since characters of $U/V$ separate its cells. This proves the modified Lemma 1.
* The quotient $A/V$ of order $2^p$ is a product of at most $p$ cyclic groups of orders at most $E$. The augmentation ideal has at most $p$ commuting generators whose $E$th powers vanish by repeated squaring. Hence power $(E-1)p+1$ of that ideal is zero, proving the modified Lemma 2.

## 3. A product theorem

Let $n+a\le D n$, with $D$ constant, and suppose

$$
             \widehat M=M\oplus I_a=F_1\cdots F_t .
$$

Every $F_i$ is invertible, $\|F_i\|_c\le s$ for a fixed integer $s\ge2$. Allow independent row and column permutations of each factor. After these permutations it is a direct sum of square invertible blocks of either of the following types.

1. The inverse column weights are at most $u$.
2. The block is as in Lemma 2, including the bounded-exponent extension, with uniform $b\ge1$ and $E=2^e$. Write $q=r' h$ for the binary dimension of its quotient matrix, where $r'$ is its register count and $h=|G/A|$. These parameters may depend on the block.

Take $B=\lceil C s^t\rceil$, $k_0,k_1$ as in Lemma 1 with this $B$, and $K=e(k_0+k_1)$. The following four conditions are incompatible:

$$
 \begin{aligned}
 B&<\alpha n, & Bu&\le\delta n,\\
 B^2&\le\delta n,&
 q&\ge D B b(2+sb)^{(E-1)K}/\delta\quad\text{on every block of type 2}.
 \end{aligned}                                                  \tag{3}
$$

**Proof.** Work from the right, maintaining $\|R^{-1}\|_c\le B$ for the suffix $R$ already treated, starting at the identity. Write $\widehat M=L F R$ for the next factor. Permutations around its direct sum can be absorbed into $L$ and $R$ for this step without changing the relevant norms. In particular $\|L\|_c\|R\|_c\le s^{t-1}$ and each is at most $s^{t-1}$.

For a unit $x$ in the output coordinates of one block, set $y=F^{-1}x$. In type 1, $|R^{-1}y|\le Bu\le\delta n$. In type 2, first use a subgroup $V\le A$ of index $2^p$ with $p\le K$ in that block alone. Extend vectors by zero elsewhere. Put $z_V=R^{-1}(yN_V)$. Since the block has $q|A|$ binary coordinates, the extended (2) gives

$$
 |z_V|\le B b(2+sb)^{(E-1)K} |V|
       \le B b(2+sb)^{(E-1)K} Dn/q\le\delta n.
$$

Since $\widehat M z_V=L(xN_V)$, (1) gives

$$
 |yN_V|\le \|R\|_c |z_V|
 \le C\|R\|_c\|L\|_c |V|\le B|V|.
$$

Lemma 1 now forces $|y|\le B$. Hence $|R^{-1}y|\le B^2\le\delta n$ in type 2 as well.

In both cases apply (1) to $R^{-1}y$ to obtain

$$
                |(F R)^{-1}x|\le C|Lx|\le B .
$$

This proves the induction. At the end $\|\widehat M^{-1}\|_c\le B$, contrary to (1). $\square$

### Consequences

For type 1 alone the condition $B^2\le\delta n$ can be dropped. This gives the first bound in the introduction. If $u=n^{1-\epsilon}$ and $q\ge h_*$ on all blocks of type 2, then $B=2^{O(t+1)}$, $K=O(t+1)$, and the required threshold on $q$ is $2^{O(t+1)}$. Taking $t$ smaller than a sufficiently small fixed multiple of $\min\{\log n,\log h_*\}$ contradicts (3) for growing $n,h_*$. This proves the second bound with a prescribed quotient dimension.

For the version allowing arbitrary $q$, the subgroup $J$ generated by the group terms of a block has at most $s r'$ generators. Its image in $H$ has size at most $h$. The subgroup $J\cap A$ has at most $2s r'h=2s q$ generators. Indeed choose representatives of the image elements, with the identity representing itself, and rewrite a word along consecutive representatives, using one kernel increment per representative and generator or inverse. A word with trivial image becomes a product of these increments. Since the kernel is abelian of exponent dividing $E$,

$$
                 |J|\le h\,E^{2s q}.
$$

Every column of the inverse stays in one $J$-orbit with the register labels, since the original matrix preserves those blocks. Its weight is at most $r' |J|\le q E^{2s q}$. For $q\le c\log_2 n$ with sufficiently small fixed $c>0$, this is at most $n^{1/2}$ for all large $n$. Treat such blocks as type 1 with $u=\max(n^{1-\epsilon},n^{1/2})$. The remaining blocks have $h_*=c\log_2 n$, proving the $\Omega(\log\log n)$ bound. For bounded $t$ the conclusion also holds with arbitrary $u=o(n)$.

In particular the branching matrices in [#12481](https://github.com/OpenRSI-Foundation/physics-commons/issues/12481) have $b=1$. Permuting the wires between their inverse applications cannot by itself circumvent the theorem in this product model. An isolated example of a large inverse column and an isolated example of a small inverse image would not imply this conclusion.

## 4. Direct computation of a rectangular line correction

There is a version that does not require computing the whole square inverse. Suppose $M$ has the short-solution property of (1), $W$ is rectangular with $\|W\|_c$ bounded, and $Y=M^{-1}W$ satisfies $\|Y\|_c\ge\beta n$ for some fixed $\beta>0$. Section 1 actually proved this last inequality for $W=W_f$ and hence also for $W=(W_0\ W_f)$.

Consider the realization

$$
              Y=S+P\,D_0^{-1}\,Q,\qquad D_0=F_1\cdots F_t,       \tag{4}
$$

where $S,P,Q$ are rectangular. Suppose there are rectangular $J,T$ such that

$$
              J P=I,\qquad Q T=I .
$$

Assume all five context matrices and $W$ have column weights bounded by some fixed $b_0\ge1$. For example, $Q$ may select distinct wires, $P$ may inject on distinct output wires, and $S$ can add any fixed bounded-column-weight map in parallel. No sparsity of rows is required here. The intermediate dimension $m$ is at most $n$ because $P$ is injective. It is also $\Omega(n)$, since

$$
        \beta n\le \|S\|_c+\|P\|_c\|D_0^{-1}\|_c\|Q\|_c
                 \le b_0+b_0^2 m .
$$

Thus $D_0^{-1}$ has a column of weight $\Omega(m)$.

For a vector $z$ with $|z|\le \delta m/(2 b_0)$ put $v=D_0 z$. If $|v|>\delta n/(2b_0^2)$ then already $|z|\le b_0|v|$. Otherwise set $u=T v$. The vector

$$
         y=Y u=S T v+P z
$$

has weight at most $\delta n$ and solves $M y=W T v$. Therefore $|y|\le C b_0^2|v|$ and

$$
           |z|=|J(y+S T v)|\le (C+1)b_0^3 |v|.
$$

This proves both parts of (1) for $D_0$ in dimension $m$, with changed constants. All the bounds of Section 3 apply to (4), including the version with a stable identity summand for $D_0$. This argument uses a short preimage for each input of the inverse computation and a short recovery of its intermediate output. It would not justify assuming these properties for general rectangular maps.

## 5. Scope of the lower bounds

Section 3 concerns a product implementing the **whole square inverse**, with a uniform bound on forward column weights. For a stable implementation the equality required is $M^{-1}\oplus I_a$ on all inputs, allowing arbitrary initial contents in the identity register. A stable identity register need not be clean.

The line encoder actually needs a shear adding $M^{-1}(W_0u+W_f z)$ into a target. A circuit may realize just this map, use rectangular intermediate maps, or compute one part of a larger transformation while returning clean ancillas to zero. None of these automatically supplies the product equality or the hypotheses of Section 4. In particular a shear with a dense inverse block as its off-diagonal block is its own inverse in characteristic two and may have dense **forward** columns. A product of such shears is outside this theorem. Even an unbounded number of factors need not cost a linear number of gates per factor. These distinctions leave the full question about linear-size logarithmic-depth Clifford encoders open.
