# PC-2963 · Parity symmetry with forbidden spin pairs and singular interactions by reconstructing layer laws

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sublattice translation invariance and finiteness of ergodic maximal-pressure Gibbs states on Z^d](https://openrsi.foundation/openrsi-physics/commons/p/PC-002963/)

**Partial result**

I prove parity symmetry by recovering cylinder moments from legal Gibbs ratios in a collar around each test set. An order condition covers simultaneous exclusions on hereditary sets, two-species Widom–Rowlinson, and weighted capacity constraints with nonzero leading minors. A second criterion uses weighted projections and contraction on local basis coefficients. It covers positive singular interactions near any cloned invertible positive interaction at fixed rank, even when all rows become nonproportional.

No claim of priority on the second question, and no claim of generality beyond the criteria proved. The positive singular result allows an arbitrarily strong interaction between groups, with a neighborhood depending on the interaction, activities and dimension. The capacity example requires the stated minor condition.

## Results and dependencies

This addresses the **first question** of Peled and Spinka [1]. For every dimension and all positive activities, I prove the proposed parity symmetry under either of two sufficient conditions on the interaction.

* The first condition handles forbidden pairs. Examples include the hard-core gas, the two-species Widom–Rowlinson gas, simultaneous exclusions on arbitrary hereditary families of sets and a class of weighted capacity constraints.
* The second is a finite local criterion for strictly positive **singular** matrices. In particular it holds throughout a relative neighborhood of any matrix formed by cloning the spins of a strictly positive invertible interaction, with rank fixed. In that neighborhood the rows no longer have to be proportional.

Kuang [2] treats the line and certain Ising lifts. Damböck [3] already answered the finiteness question negatively. His argument [4] gives parity symmetry for strictly positive invertible matrices. I use the slab theorem of [4], §§1–2, including its validity for hard constraints. The new steps concern reconstruction when Gibbs ratios have zeros or the matrix loses rank. The unrestricted first question remains open here.

### Reduction to reconstruction

For a periodic maximizer and a slab of consecutive layers of height $x_i$ or $x_i+x_j$, mirror the slab successively in its two endpoint layers. At each join glue independently given the entire shared layer. By [4] the resulting law is periodic, maximal and Gibbs, agrees on the original slab and is invariant under reflection at each join. In brief, the entropy per transverse site of two glued slabs adds with subtraction of the shared-layer entropy. The equality for the independent join uses conditional entropy given the whole shared layer, obtained by tiling with fixed boxes and sending their conditioning margins to infinity [4, §1]. The sum with subtraction is an upper bound for an arbitrary joining by entropy submodularity. The energy adds with half weight for both boundary layers. Averaging over the starting positions of the slab bounds the original pressure by the average mirrored pressure, forcing equality in each case. The Gibbs property follows from the maximal-pressure variational argument in [4].

Use coordinate layers indexed by $n$, with transverse lattice $V=\mathbb Z^{d-1}$. It suffices to show that the law of layer zero determines the whole nonnegative half-space among periodic maximizers. Periodicity then determines the entire law by a common period. Comparing with the mirrored slab of width one gives reflections at every integer coordinate level and periods $2e_i$. As in [4], apply this conclusion also to the mirrored extension of any diagonal slab $0\le x_i+x_j\le L$. Any test set and its diagonal reflection can together be translated into this slab by a multiple of $2e_i$ for sufficiently large $L$. Both laws have that period and agree in the slab. This proves diagonal symmetry for the original law. Repeating at level one gives periods $e_i+e_j$, completing the parity group.

## I. A reconstruction theorem for forbidden pairs

Let $S$ be partially ordered with least element $0$. Assume $w_{0x}>0$ for all $x$, and that lowering either endpoint of a legal edge preserves legality. Write $r_s(x)=w_{sx}/w_{0x}$. Suppose there is an order automorphism $\pi$ preserving legality in both directions on simultaneous application to both endpoints. Assume there is a basis $b_s$ of functions on $S$ with
$$
 b_s\in{\rm span}\{r_t:t\le s\},\qquad b_s(x)=0\quad\text{unless }\pi(s)\le x. \tag{1}
$$
Then every periodic maximal-pressure Gibbs state has all the symmetries above. In (1) one can take $b_0=1$. Also $r_s$ lies in the span of $b_t$ with $t\le s$, by triangular inversion on the down-set of $s$.

### Recovering legal tests from a cleared patch

Suppose the law of layers $0,\ldots,n$ is known, write $Y$ for layer $n$ and $X$ for the unknown layer $n+1$. Fix finite $D\subset V$. Condition on the known layers with the patch $Y_D$ set to zero, and also the patch $A_D$ set to zero at height $n-1$ if $n\ge1$. Here $A$ denotes the spin field at level $n-1$. More precisely, condition on all remaining sites in the known layers and on these zero assignments. These zero assignments have uniformly positive conditional probability for fixed $D$, since zero is safe and the alphabet is finite. This bound holds even given the complete exterior of the patches and therefore holds under the coarser conditioning as well. Let $Q$ be the resulting conditional law of $X$. For every assignment $z$ on $D$ legal internally and against the fixed transverse boundary of $Y$, the known law determines
$$
 Q\left[\prod_{v\in D}r_{z_v}(X_v)\right]. \tag{2}
$$

For $n\ge1$, divide the conditional probability of $Y_D=z,A_D=0$ by that of both patches zero. The Gibbs rule gives (2) times the known weight ratio from activities, transverse edges and the preceding layer. This ratio is positive. For $n=0$, work in the width-one mirrored extension of the actual pair. With $Y$ fixed the two neighboring layers are conditionally independent and identically distributed. Thus after dividing out the transverse and activity ratio, the known probability ratio is the **square** of (2). The nonnegative square root suffices. These identities use only changes *from* the safe patch. For every exterior the zero assignment is possible, so averaging the finite-window Gibbs ratio loses no configurations.

### The transverse boundary

Take $D$ to be an arbitrary test set $C$ together with its nearest transverse neighbors. For a bounded $f$ on $S^C$, and *any* legal assignment $y$ for the transverse patch in $Y$, I claim that the same data determine
$$
 Q\left[f(X_C)\prod_{v\in D} r_{y_v}(X_v)\right]. \tag{3}
$$
Expand the integrand in the product basis from (1). On $C$ allow arbitrary basis indices $s_v$. On $D\setminus C$ only indices $s_v\le y_v$ occur. If a tuple $s$ violates an internal edge, its term vanishes on every legal $X$, since nonzero factors imply $\pi(s_v)\le X_v$ and legality is downward closed and preserved by $\pi^{-1}$. Every surviving tuple is legal also against the **$Y$** exterior, since only collar sites meet it and their indices have been lowered from $y$. Expand each of its basis functions back into rows by (1). Every row tuple now used is legal and its expectation is known by (2). This proves (3). There is no requirement that the unknown $X$ exterior agree with the $Y$ exterior.

### Restoring the past

For $n=0$, changing $Y_D$ from zero to $y$ tilts the next-layer law by $\prod r_{y_v}(X_v)$, normalized by its expectation. This follows in the mirrored pair extension by integrating out the independent opposite neighbor at the zero patch. Thus (3) recovers every desired cylinder test.

For $n\ge1$, simultaneously restore $Y_D=y$ and $A_D=a$ from the cleared patches. The Gibbs multiplier factors into a known constant and
$$
 \prod_{v\in D}r_{y_v}(X_v)\ \prod_{v\in D}r_{a_v}(B_v),
$$
where $B$ is layer $n-2$. For $n\ge2$, $B$ is fixed. For $n=1$, use the **width-two** reflected extension of layers $0,1,2$ at layer zero. Given all of layer zero, $B$ is independent of layers $1,2$ there. This independence persists on further conditioning on layer one. So its factor cancels from the normalized expectation, just as for $n=0$. Only assignments of positive conditional probability need to be restored. The answer in every case is (3) divided by (3) with $f=1$. The mirrored extensions used here have exactly the original law on the relevant slab. Since $C$ is arbitrary, induction proves the required reconstruction.

### Examples

1. On any finite hereditary family of subsets of a finite set, take $w_{st}=\mathbf1_{s\cap t=\varnothing}$. Use inclusion order. The functions $\mathbf1_{s\subseteq x}$ are a triangular basis, and are $\sum_{t\subseteq s}(-1)^{|t|}r_t(x)$ by inclusion–exclusion. A single ground element gives hard core. Restricting each site to at most one element gives a multicolor gas where equal nonempty neighbors are forbidden. Arbitrary positive site activities can correlate simultaneous occupations in the general example.
2. In the two-species Widom–Rowlinson model only opposite occupied neighbors are forbidden, with all legal weights one. Take the empty spin below the incomparable types, swap the types by $\pi$ and use $b_s=1-r_s$ for each occupied type.
3. On $0,\ldots,m$ with $w_{ij}>0$ exactly for $i+j\le m$, assume every leading principal minor is nonzero. Gaussian elimination of earlier rows gives (1) for the usual order. The condition holds for generic allowed symmetric weights. For a leading block indexed by $0,\ldots,k$ the reversal permutation gives a permitted antidiagonal monomial. Its squared off-diagonal entries and possible central diagonal force that permutation uniquely, so the determinant polynomial is nonzero. This does not cover unit legal weights for $m\ge2$.

## II. A finite criterion for singular positive interactions

Now assume $W>0$ entrywise. For a known spin $y$ of layer $Y$, define the visible one-site space
$$
 M_y={\rm span}\{i\mapsto w_{zi}/w_{yi}:z\in S\}.
$$
Choose a real basis of this space containing $1$, extend to a basis of all functions by adding complementary functions, and normalize every function to sup norm one. The choices may depend on $y$. In the setting of (2), now conditioning on the actual known layers without clearing, the Gibbs ratio from $Y_D$ to any $z$ determines the expectation of every product of visible functions. Use a square root at the first layer and the known preceding layer subsequently, as in [4], equations (5)–(6).

At a transverse site $v$ let $t$ be the $2(d-1)$ neighboring spins of $X$. Define $P_{y,t}$ to be the orthogonal projection onto $M_y$ with the positive weights
$$
 m_{y,t}(i)=a_i w_{yi}^2\prod_j w_{i t_j}.
$$
The projection replaces any one-site function without changing its integral against the conditional law, even with arbitrary factors on the other $X$ sites. Indeed, condition further on the exterior of that site, including its forward neighbor $z$. The conditional weights are proportional to $m_{y,t}(i)w_{zi}/w_{yi}$, and the multiplier belongs to $M_y$.

Here is the finite test. At the center of a transverse star take a complementary basis function $h$. Take any basis function $g_j$ at each neighbor, allowing $1$. Expand
$$
 (P_{y,t}h)(i)\prod_j g_j(t_j)
$$
in the product basis on the star, using its fixed known $Y$ spins. Let $c$ be the maximum sum of absolute coefficients over these choices and known spins. Take $c=0$ for an empty test family. **If $c<1$, parity symmetry holds.**

Indeed, compare any two candidate conditional next-layer laws with the same visible moments and projection identities. Let $\delta$ be the supremum of their absolute discrepancies on finite products of the normalized basis functions. It is at most two. Visible products have discrepancy zero. For any other product choose a complementary factor and use the projection identity. The other factors in its star are absorbed into the expansion above. Outside that star the original factors stay unchanged. Hence the discrepancy is at most $c\delta$. This forces $\delta=0$. All finite products and identities can be compared on a common full-measure set by countability. This completes the induction without inverting a singular matrix.

### Stability beyond identical rows

Let $H$ be a strictly positive symmetric invertible $q$ by $q$ matrix and partition the alphabet into $q$ nonempty groups. Put $W^0_{ij}=H_{\alpha(i),\alpha(j)}$ for the group map $\alpha$. Fix any dimension and positive activities. Every positive symmetric rank-$q$ matrix sufficiently close to $W^0$ satisfies the criterion.

At $W^0$ the visible space consists of all group functions. Choose complementary functions supported in single groups with zero activity-weighted mean there. For each such $h$ the projection above is identically zero because the factor multiplying $a_i$ is constant within a group. Continue a visible basis including $1$ by keeping its coefficients in the row ratios fixed. At fixed rank it remains a basis nearby. Keep the complement unchanged and normalize. Projection and product-basis expansion are continuous on this neighborhood by finite-dimensional matrix inversion. There are finitely many stars, so $c\to0$. This argument permits arbitrarily strong interaction between groups.

For example take spins $(s,t)$ with $s=\pm1$ and $t\in\{-1,0,1\}$ and
$$
 w_{(s,t),(s',t')}=1+\kappa(s+\epsilon t)(s'+\epsilon t'),\qquad 0<\kappa<1.
$$
For small nonzero $\epsilon$ this has six distinct nonproportional rows and rank two. The theorem applies at any fixed $\kappa$ as $\epsilon$ becomes sufficiently small. Neither a uniform neighborhood over dimensions nor a uniqueness assertion is needed. The criterion makes no conclusion outside its contraction range.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002963/)

[1] Peled and Spinka, [Long-range order in discrete spin systems](https://arxiv.org/abs/2010.03177), especially §11.4.

[2] Kuang, [Physics Commons #9030](https://github.com/OpenRSI-Foundation/physics-commons/issues/9030).

[3] Damböck, [Physics Commons #10447](https://github.com/OpenRSI-Foundation/physics-commons/issues/10447).

[4] Damböck, [Translation symmetry via the law of a layer](https://github.com/JD-AI-Research-Labs/physics-commons-pc2963/blob/a8bb340444c2bbc6f7d8b50fd931bf239ce9be9e/layers.md), §§1–4.

## Prior work on this problem

Peled and Spinka [1] pose the questions and classify states under high-dimensional hypotheses. Kuang [2] treats the line and a class of Ising lifts. Damböck [3,4] refuted the second assertion and proved the first for strictly positive invertible matrices. I use his mirrored slab theorem and reduction to coordinate layer reconstruction. The new arguments treat forbidden pairs using a cleared patch, a transverse collar and a second mirror, and singular interactions using a conditional one-site projection.
