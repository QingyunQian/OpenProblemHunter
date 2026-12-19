# Equal local spectra above three quarters of Singleton capacity

Qingyun Qian and Huai-Ming Yu  
Research note for [PC-90412](https://github.com/OpenRSI-Foundation/physics-commons/issues/3635) · Partial result

## Theorem 1

Suppose an $n$-qubit code with $n\ge 3$ detects every one-site error and has dimension $K>3\cdot2^{n-4}$. Then all one-site marginals have the same unordered spectrum. For every pair of sites there is a subspace of the remaining qubits of dimension at least $4K-3\cdot2^{n-2}$ with the simultaneous saturation property below.

In particular a $((7,25,2))_2$ code must either be pure or have strictly positive, identical Bloch lengths at all seven sites. The dimension in the pair statement is at least four.

### Proof

Let $V$ be an isometric encoder. The compression of every one-site matrix is its expectation in a fixed density matrix times $I_K$. First all local densities are nonsingular. A rank-one marginal factors that site off the entire encoder. If another site has full rank, cutting there gives two orthogonal $K$-dimensional images inside dimension $2^{n-2}$, impossible. If every site has rank one, the code is one-dimensional, also impossible.

Fix any pair $i,j$. In local eigenbases let the single-site probabilities be $p_a,q_b$, respectively. Write $V=\sum_{ab}|ab\rangle V_{ab}$ with $V_{ab}$ mapping into dimension $D=2^{n-2}$. The two sets of compression identities read
$$
\sum_b V_{ab}^\dagger V_{cb}=\delta_{ac}p_a I_K,\qquad
\sum_a V_{ab}^\dagger V_{ad}=\delta_{bd}q_b I_K.
$$
Consequently the two maps $u\mapsto\sum_b|b\rangle V_{ab}u/\sqrt{p_a}$ have orthogonal isometric images, indexed by $a$. Let $Q_i$ be the complementary orthogonal projection in dimension $2D$. Its rank is $h=2D-2K$. Define $Q_j$ by interchanging the two sites.

On the common remaining space put
$$
T=\sum_{a,b}\frac{V_{ab}V_{ab}^\dagger}{p_aq_b}.
$$
Taking diagonal blocks of both complementary projections gives the two **operator** identities
$$
\left(\sum_b q_b^{-1}\right) I_D-T
=\sum_b q_b^{-1}\langle b|Q_i|b\rangle,\qquad
\left(\sum_a p_a^{-1}\right) I_D-T
=\sum_a p_a^{-1}\langle a|Q_j|a\rangle .
$$
Both right sides are positive semidefinite with rank at most $2h<D$. It follows that both prefactors equal $\lambda_{\max}(T)$. Since $p_0+p_1=q_0+q_1=1$, this gives $p_0p_1=q_0q_1$, proving the spectral assertion. The same top eigenspace $Z$ has dimension at least $D-2h=4K-3D$. For $z\in Z$, every nonnegative summand has zero quadratic form on $z$. Hence $Q_i(|b\rangle z)=Q_j(|a\rangle z)=0$ for both choices of each index. This is simultaneous saturation.

The proof uses arbitrary complex encoders and makes no stabilizer or orbit assumption. The strict inequality matters. For seven qubits at $K=24$ we have $2h=32$, so a kernel is no longer forced.

## Theorem 2

For an **impure** $((7,25,2))_2$ code, the local product symmetry group modulo local scalar phases is trivial, cyclic of order two, or cyclic of order three. A nonidentity involution can have support only five or seven. An order-three symmetry of support six must have three positive and three negative marginal signs after orienting its six nonzero exponents to $+1$.

For the group conclusion we use the finite-order restriction in C. Xiang, [Seven-qubit error detection, v2](https://aixiv.online/pdf/2612.07093), Theorem 2, Sections 6–8. The local product group is finite, the possible orders are $1,2,3,4,8$, order eight implies purity, and order three requires support at least six. Here the group is a subgroup of $PU(2)^7$, excluding qubit permutations. The deductions below exclude order four in the impure branch and restrict involutions independently of that sieve.

### Bias estimate

Let $P=VV^\dagger$, $F=128P/25$, $t=128/25$, and $A_w$ be the sum of squares of the weight-$w$ Pauli coefficients of $F$ under the normalized trace. Write $R=A_1$. Then
$$
\sum_w A_w=t,\quad
\sum_w(21-4w)A_w=tR,\quad S=\sum_w(-1)^wA_w\ge0.
$$
The middle equality follows by summing the normalized traces of $FEFE$ over the 21 single errors. The last follows from the overlap of $F$ with $Y^{\otimes7}F^T Y^{\otimes7}$. Subtracting $-5+2(-1)^w$ from the middle multiplier gives
$$
(24-t)R=5t-24-2S-16(A_2+A_3)-8(A_4+A_5).
$$
Thus $R\le5/59$. By Theorem 1 all local lengths equal $r$, with $0<r\le\sqrt{5/413}<1/9$ in the impure case. Every symmetry preserves the nondegenerate marginals, so all its factors are diagonal in their eigenbases. The group is abelian. In any orientation of these bases the signed means are $c_i=\pm r$.

### Involutions

After dropping scalar phases an involution is a product of $Z$ on its support. On a support of size at most six, erasing an inactive qubit embeds two orthogonal copies of each parity sector into dimension 32. Each sector therefore has dimension between 9 and 16. Support one would fix a local bit in a sector. On support two, equality of the two bit signs in one sector and opposition in the other force both means to vanish.

For support three each of the four patterns $s$ in a parity sector has compressed probability $p_s=(1+s\cdot c)/4>0$, by the tetrahedral sign identity. Its encoder block is $\sqrt{p_s}U_s$ for an isometry into dimension 16. Raising bit $j$ from 0 to 1 between the two sectors gives two terms whose sum vanishes. Each is a scalar times $U_{s'}^\dagger U_s$. Both unscaled products have norm one because the two image dimensions sum to 25. Equating squared scalar factors gives $(1+u)^2-c_j^2=(1-u)^2-c_j^2$ where $u$ is the signed sum of the other two means. Taking both source parities forces both the sum and the difference of those two means to vanish.

For support four or six choose a sector of dimension at least 13. Choose sign vectors $s$ so that the weight after sign flips is even for support four and odd for support six. For every such choice the operator $\sum_i s_i Z_i$ has both positive and negative inertia at most 8 or 12, respectively, on that physical sector. Indeed for four positions the nonzero layers have weights 0 and 4 with multiplicity $2^3$ each. For six they have weights 1 and 5 with multiplicity $6\cdot2$ each. A nonzero scalar compression to dimension 13 would violate inertia. Hence $s\cdot c=0$ for all these sign vectors. A fixed parity class spans the full real coordinate space for length at least three, as its uniform second moment is the identity. This contradicts impurity.

### Order four

Normalize the exponents modulo four so the odd entries are $1$ and the even entries are $0,2$. The square is an involution, so the number $m$ of odd entries is five or seven. The Hamming weight $W$ of these $m$ positions has common scalar compression $s$ with $|s-m/2|\le mr/2$. Let $d_t$ be the code dimension in charge $t$ modulo four.

For $m=7$, $3<s<4$. In each charge the positive and negative weight layers relative to $s$ must both have dimension at least $d_t$. The four layer pairs are $(0,4),(1,5),(2,6),(3,7)$, giving upper bounds $1,7,7,1$.

For $m=5$, $2<s<3$. With two inactive sites charges 2 and 3 are impossible, and charges 0 and 1 have dimension at most four each. With one exponent 2 and one inactive site, consider an even charge and let $D_0$ project onto the bit value at exponent 2 allowing weights 0 and 4. In that sector $W=2I+2D_0-4\Pi_0$, where $\Pi_0$ selects weight zero. The scalar compression of $\Pi_0$ is at least $(3-r-s)/4>0$ since $r<1/9$. Its ambient rank is two. Complementing all bits proves the same dimension bound for odd charges.

With two exponent-2 sites, in an even charge let $D_0$ select the parity of these two sites allowing weights 0 and 4. Again $W=2I+2D_0-4\Pi_0$. The compression of $D_0$ is at least $(s-2)I/2$. Its two bit patterns have compressed projectors differing by a scalar of magnitude at most $r$, by taking a half sum or half difference of the two $Z$ operators. Each pattern thus has compression at least $((s-2)/4-r/2)I>0$ since $9r<1$. Its ambient rank is $\binom50+\binom54=6$. Complementing all bits gives the same bound for odd charges. This gives $\sum d_t\le24$, excluding order four.

### Group conclusion and order three

Two independent involutions would yield three nonzero binary masks of total weight at most $2\cdot7=14$, contradicting minimum weight five. Two independent elements of order three would yield eight nonzero ternary vectors of total weight at most $6\cdot7=42$, contradicting minimum weight six. Commuting elements of orders two and three would give order six, excluded by the cited theorem.

For support six at order three, orient exponents to 1. If the common mean weight differs from three, the weight-$0\bmod 3$ sector has rank at most two by inertia on layers $0,3,6$. Erasing an active site embeds the other two sectors, with suitable opposing values of that bit, orthogonally into the weight-$1\bmod3$ space of five active sites and one inactive site, dimension $2(5+5)=20$. This contradicts total dimension 25. Thus the six signed biases sum to zero.

## Scope

Theorem 1 also forces global purity as soon as one marginal is maximally mixed. Neither theorem rules out a pure code with trivial symmetry. They do not decide the unrestricted maximum. A separate [computational note](certificates.md) treats particular order-eight profiles.
