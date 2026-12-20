# A four-pair reduction for eight-output cubic distillation

**Theorem.** Under the hypotheses of [PC-90503](https://github.com/OpenRSI-Foundation/physics-commons/issues/3750), no binary 55-column triorthogonal matrix has eight logical rows and Z-distance at least three. Consequently the minimum input count is **56**.

The lower bound is computer-assisted. We use the following two consequences of [Wills, Jain and Singh, arXiv:2609.30860v1](https://arxiv.org/html/2609.30860v1), abbreviated WJS. Their classification through length 54, at Z-distance at least three, has no pure seven-T output and no nondegenerate generalized output on eight or more logical coordinates. See the classification table in the Supplement, Section IV, especially Table 2. A generalized output is specified by its logical triple-overlap tensor. Nondegeneracy means its contraction with any nonzero vector is a nonzero bilinear form. We use this qualification because trivial logical factors can be removed. The argument does **not** assume a bound on the dimension of spaces of degenerate outputs.

The known upper bound is independently checked at the end. All vectors and ranks below are binary. Fourier coefficients and counts use ordinary integers.

## 1. Normalize the logical part

Suppose a 55-to-8 matrix exists. A zero stabilizer column must have zero logical column, and equal stabilizer columns must have equal logical columns, by distance. Deleting such a zero column or equal pair preserves all overlap parities and cannot lower the distance. Any dependencies among stabilizer rows can be removed. Logical independence modulo the stabilizers follows from the identity logical Gram matrix. The result would contradict WJS after retaining seven logical rows. Hence the 55 stabilizer columns are distinct and nonzero.

Append the logical row $\mathbf1+\sum_{i=1}^8 g_i$. It has odd weight and is orthogonal to every old row. Its triple overlap with two distinct old rows vanishes by expanding the sum, including terms with a repeated row. Distance is still at least three by the same distinct nonzero columns. Thus we have nine logical rows whose sum is the all-ones row. Conversely retaining eight of nine rows always suffices. Write $s$ for stabilizer rank and choose a solution of minimum $s$. Put

$$Y=\{0\}\cup X\subseteq\mathbb F_2^s,\qquad |Y|=56,$$

where $X$ is the stabilizer column set. Let $\lambda(x)$ be its nine-bit logical column, and set $\lambda(0)=0$. Each nonzero site has odd logical column weight. On the space of all rows, the triple-overlap tensor factors through the nine logical coefficients, where it is $\tau(a,b,c)=\sum_i a_i b_i c_i$. The dot product on those coefficients is the identity form.

The sum on $Y$ of every square-free monomial of degree zero through three is zero modulo two. We will use the elementary consequence that in an ambient seven-dimensional space its indicator is a Boolean polynomial of degree at most three. Indeed the orthogonal complement of degree-at-most-three evaluation vectors contains all degree-at-most-three evaluations, since any product misses a variable. Both spaces have dimension 64 by the unique multilinear expansion. This also applies to a lower-dimensional set embedded linearly in seven dimensions.

## 2. Project along a direction

For each $v\ne0$, let $t(v)$ count the **unordered pairs** in $Y$ differing by $v$. The projection to the quotient by $v$ has singleton fibers and $t=t(v)$ double fibers. Singleton images $Y'$ retain the four moment conditions, because double fibers cancel. A direction with $t=0$ would give a solution with fewer stabilizers by keeping the original logical rows and using only the projected stabilizer coordinates. Minimality excludes this case.

For a double fiber $P=\{x,x+v\}$ put $\delta_P=\lambda(x)+\lambda(x+v)$. Let

$$D=\langle\delta_P+\delta_Q:P,Q\text{ double}\rangle,\quad r=\dim D\le t-1,\quad R=D^\perp\subseteq\mathbb F_2^9.$$

For each $a\in R$, the row $a\cdot\lambda$ has a constant difference across all pairs. Add that difference times a stabilizer coordinate $b$ with $b(v)=1$. This makes the new row constant on every double fiber and is linear in $a$. These adjusted rows, together with the $s-1$ projected stabilizer coordinates, will be called the common rows. Restrict them to the singleton fibers, omitting the zero point if present. The logical tensor on these projected rows is precisely $\tau|_R$. Indeed stabilizer additions do not affect the tensor, and double fibers contribute twice. The Gram rank is

$$\dim R-\dim(R\cap D)\ge9-2r.$$

If $D$ contains an odd vector, the lower bound improves by one since then $D$ is not totally self-orthogonal. Any projected row dependency modulo projected stabilizers lies in the tensor radical. Every nondegenerate restriction therefore yields a generalized protocol, after removing dependent stabilizer rows. The singleton columns are distinct and nonzero after the omission, giving distance at least three.

We must have $t\ge3$. When $t=1$ or $r=0$ the projection preserves all nine logical coordinates at a length at most 54. When $t=2,r=1$, write $D=\langle d\rangle$. A nonzero tensor radical vector on $R$ must be $d$ by the dot product, hence $d$ must be even. If its weight is at least four, two indices in its support give a vector $a$ of weight two in $R$ with $d\star a\notin D$, contrary to being in the radical. For weight two the other seven coordinate units belong to $R$ and give seven pure T outputs. In all cases WJS rules out the projected result.

## 3. Force a small quotient

We have $\sum_{v\ne0} t(v)=\binom{56}{2}=1540$. Thus $s\le9$. For a nonzero character $a$, set $F_a=\sum_{y\in Y}(-1)^{a\cdot y}$. It is divisible by four by the first moments. If $t(v)\ge b$ for every nonzero direction, then

$$F_a^2=56-2b+2\sum_{v\ne0}(t(v)-b)(-1)^{a\cdot v}.$$

At $s=9,b=3$ the excess sum is 7, so every nontrivial square lies in $[36,64]$, hence is 64. This violates Parseval, $\sum_a F_a^2=56\cdot2^s$, since $F_0=56$.

At $s=8$ the projected singleton support is a seven-variable cubic. Its weight $56-2t$ is a multiple of four, as checked for the entire cubic catalogue in Section 4. Thus every $t$ is even. If all are at least six then $b=6$ gives excess 10 and $F_a^2\in[24,64]$, again forcing 64 and contradicting Parseval. We have proved that **at rank eight some direction has exactly four double fibers**. Its singleton support has size 48. For $s\le7$ the original support of size 56 is itself covered by the cubic catalogue.

## 4. Exhaustive cubic catalogue

The supplied table gives one polynomial per line, with its weight followed by its monomial masks. Mask zero is the constant one. [catalog.py](catalog.py) checks all degrees and weights, canonicalizes supports and obtains stabilizer orders with the pinned WJS point-hyperplane incidence graph tool and Bliss with GMP. We use the exact orbit-mass method described in [their cubic seed documentation](https://github.com/AWillsQuantum/magic-state-distillation-classification/blob/8f618400d072d15669abc53e82ea905aefdf43e1/theory/cubic_seed_completeness.md). The supplied polynomials were generated independently.

Vertices distinguish support points, other points and affine hyperplanes. Isomorphisms preserve affine planes as intersections of hyperplanes, so preserve zero sums of four distinct points. After translating the image of the origin to zero they are additive. Conversely affine maps preserve incidence, and point images determine all hyperplane images. Thus the graph group is precisely the affine stabilizer. All 3,486 canonical masks are distinct and

$$\sum_f\frac{128\prod_{j=0}^6(128-2^j)}{|\mathrm{Stab}(f)|}=18\,446\,744\,073\,709\,551\,616=2^{64}.$$

This is the entire polynomial space. Completeness does not rely on the generator's random choices. Each canonical transport and each symmetry used to reduce origins is replayed on the full point set. It suffices to take one origin per orbit, since translating a chosen point to zero turns affine equivalence of pointed sets into linear equivalence. At weight 56 the origin must lie on the support. At weight 48 it may lie anywhere.

| Weight | Affine dimension | Supports | Pointings |
|---|---|---|---|
| 56 | 7 | 402 | 7,869 |
| 48 | 7 | 98 | 1,772 |
| 48 | 6 | 1 | 3 |

In particular rank below seven is impossible. The exceptional dimension-six case is dealt with in Section 5.

## 5. Possible loss of dimension in the four-pair projection

We first record a fact about eight distinct points on which every polynomial of degree at most two sums to zero. Affine-linear evaluations there are self-orthogonal, hence have dimension at most four. Eight distinct points require affine dimension at least three, so the points form an affine three-flat and the affine evaluations form a self-dual space. The same dimension argument rules out a nonempty such set of size two, four or six.

Suppose a nonzero logical combination from $R$ becomes a stabilizer on the singletons. Subtract that projected stabilizer upstairs. The resulting row is supported only on pairs, constant on each, with value zero at the artificial origin. Its support is nonempty by the original Gram matrix. Its size is even and all its first and second moments vanish by the mixed overlaps. Thus it covers all eight pair points and these form an affine three-flat. This can lose at most one dimension since there is only one such support. This flat must contain zero. Otherwise the original linear coordinates on it span all affine functions, including the constant one. Every logical row on the flat is orthogonal to these coordinates by the mixed triple overlaps with the supported row. In particular the supported row is orthogonal to all original logical rows, which is impossible by its nonzero logical coefficient. If zero is one of the eight pair points, the supported row cannot cover it. Thus **in fact no dimension is lost**.

Now suppose the 48 singleton images lie in an affine hyperplane of the quotient. The inverse hyperplane in the original space contains every singleton. The points of $Y$ on the other side are nonempty since $Y$ has full affine span. They are a union of at most four pairs with zero moments through degree two, by multiplying each moment test by the affine indicator of that side. They therefore form an eight-point affine three-flat containing all four pairs.

For any logical row, its restriction to that flat is orthogonal to all original linear coordinates there. This follows by multiplying the logical row by the affine indicator and a linear coordinate and summing. If the flat excludes zero, those coordinates span the affine functions, so self-duality makes the row affine on the flat. If it contains zero, they span the three-dimensional space of linear functions on the flat. The orthogonal complement then consists of affine functions plus a possible unit at zero, by dimension and self-duality. Hence all pairs except possibly the origin pair have the same difference vector. This gives $r\le1$, excluded by the same WJS argument as in Section 2 since the length is at most 48. This disposes of the exceptional case.

## 6. Common-row enumeration

The remaining cases all have seven linearly independent coordinate rows $H$ on the nonzero points of a pointed support. Write $n'$ for that length, either 55, 47 or 48. A projected logical space modulo $H$ lies in

$$V=\langle h_i\star h_j:i\le j\rangle^\perp/\operatorname{row}(H)$$

and is simultaneously isotropic for the seven alternating forms $(u,w)\mapsto(h_i\star u)\cdot w$. These facts are exactly the mixed triple conditions, as in WJS Supplement II.3. Ordinary dot products also descend. At odd length the all-ones row belongs to the required space. For 55 this follows from Section 1. For 47 no pair contains zero, all pair differences have even parity and the sum of the original logical rows is unchanged by the adjustment. We take this row explicitly and search its even orthogonal complement. The total dimension and Gram rank each drop by one in the search.

At length 55 we need dimension nine with Gram rank nine. In the four-pair case $r\le3$. If $r\le2$ we need a seven-dimensional subspace of Gram rank at least five at length 47, or six at length 48. In the latter case the pair through zero has odd difference and the other three have even differences, so $D$ contains an odd vector. At length 47 the seven-space must contain the all-ones row. These thresholds follow from Section 2 and injectivity in Section 5. If the available dimension is larger, a subspace of the requested dimension retains at least the claimed rank by choosing a nonsingular part and extending as needed. For the odd-length case do this on the even complement. More explicitly, a nonsingular alternating part has nonsingular subspaces of each smaller even dimension, and a nonsingular nonalternating symmetric form over the binary field has an orthonormal basis. At $r=3$ the common space has dimension six and required ranks at least three or four respectively.

[spaces.cpp](spaces.cpp) enumerates the required subspaces. The first step fixes zero on pivot sites of $H$ to choose unique representatives and intersects with the product constraints. At any search node the remaining ordered basis parametrizes rows with zeroes on chosen pivots and satisfying all current mixed equations. The next row has a new largest pivot, preceded by an arbitrary subset of available smaller entries. All those subsets are visited in Gray order. Remove its pivot and intersect with the seven new kernels. Each intersection eliminates the first basis vector on which the functional is nonzero, adding it to later vectors as needed. This preserves the surviving leading positions. Induction gives exactly the usual reduced-echelon choices with increasing largest pivots. Pruning requires enough larger pivots remaining. When the final form must be nonsingular, the already chosen rows must give independent functionals on their span plus all still available vectors. The rank on the initial space must also be sufficient.

| Length | Required dimension including any fixed row | Required Gram rank | Spaces found |
|---|---|---|---|
| 55 | 9 | 9 | 0 |
| 47 or 48 | 7 | 5 or 6 | 0 |
| 47 or 48 | 6 | 3 or 4 | 926,277 total |

This settles every case except $s=8,t=4,r=3$. We deliberately retain degenerate six-spaces.

## 7. Lifting four pairs

Fix a surviving six-space with representative rows $u_1,\ldots,u_6$. On a double fiber their six constant values form a column $a$. On the full 17-dimensional row space of the original code the map taking the four pair differences has rank four. Indeed one stabilizer has difference vector $\mathbf1_4$, and modulo that vector the rank is $r=3$. Its kernel consists precisely of the seven projected stabilizers and six common rows. Complete these to a basis by four rows $f_i$ whose differences are the four unit vectors.

For each possible pair image $p$ absent from the translated singleton support, solve for a six-bit column $a$ and the singleton restriction $f$ of the row whose unique difference is at $p$. The equations are

$$f\cdot(h_j\star h_k)=p_jp_k,\qquad f\cdot(h_j\star u_l)=p_j a_l.$$

These are the mixed triple conditions involving that extra row and at least one projected stabilizer. Only its own double fiber contributes on the right. For $p=0$ the common values must all be zero. At length 47 the last common row is the constant one, so $a_6=1$. Fix zero on 13 pivot sites of the common rows and projected stabilizers for $f$. Adding those rows to an extra row is allowed, preserves its difference vector and gives this normalization. The six representatives in the search can themselves be chosen upstairs by basis changes and projected stabilizer additions. At length 47 we choose the actual all-ones row as the last one.

Collect one such local choice for each of four distinct missing points. The zero point must be among them at length 48. For rows belonging to distinct pairs $p,q$, let $\alpha$ be the common value of the $q$-row on the $p$-pair and $\beta$ the reverse value. Necessarily

$$\left((f_p\star f_q)\cdot h_j\right)_{j=1}^7=\alpha p+\beta q.$$

This determines the bits uniquely for nonzero distinct points. On the origin pair the constant row value is necessarily zero, also giving uniqueness. Test every compatible quadruple. Within the $i$th pair name the endpoint where $f_i$ is one first. For the origin pair keep only the nonzero endpoint. Thus all 55 positions of the six common and four extra rows are now specified, up to irrelevant permutations.

These ten rows together with the projected seven stabilizers form a basis upstairs. The latter seven are in the dot-product radical, so **the ten-row Gram rank must equal nine**. [lift.cpp](lift.cpp) checks the mixed equations again on reconstructed rows and computes the Gram rank both by elimination and by counting all 1,024 possible null vectors. Its totals are

| Quantity | Count |
|---|---:|
| Normalized local choices across all six-spaces | 300,573 |
| Compatible quadruples | 746,248 |
| Gram rank 3 | 13,465 |
| Gram rank 5 | 732,783 |
| Every other rank, including 9 | 0 |

This contradiction exhausts the four-pair case. No 55-to-8 solution exists.

## 8. Upper bound and controls

The upper bound is prior work. See [Jain, Wills and Singh](https://arxiv.org/abs/2610.06535) and the public [QArena distill entry 4](https://qarena.ai/b/distill/s/4). [positive.py](positive.py) uses the eight block bases of that entry, up to within-block permutations. Each block consists of all seven nonzero sums of its three basis vectors. Its logical row is the block indicator. We check the full rank 15, all triple moments including repeated indices, distinct nonzero stabilizer columns and 224 zero-sum triples. Each such triple is a logical error because three sites cannot meet every block evenly. The same subspace search used for the exclusion finds a rank-eight eight-space on this positive input.

Together with the WJS result through 54, these arguments give $n_{\min}^{\rm tri}(T^{\otimes8},3)=56$.
