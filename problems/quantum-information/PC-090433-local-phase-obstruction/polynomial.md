# Passing from tensors to functions on the local cocycles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the eight-dimensional tower and the center complexes of [the tensor calculation](multi/box.md). The coefficient field is $E$ of order $2^a$. Denote the algebraic closure of $E$ by $K$. All maps of cochains are $E$-linear. We extend scalars to $K$ only in the linear algebra of the proof. All functions on the original finite sets of cochains still take their arguments over $E$.

## 1. Scalar characters

Let $Q=2^a-1$. Use exponents $e$ modulo $Q$. A list of indices $j_1,\ldots,j_t\ge0$ has character $e$ when
$$
                        \sum_{b=1}^t 2^{j_b}=e\pmod Q .
$$
Call a character **excluded** if for every list of length $1\le t\le4$ with that character the following holds. For each of the eight axes $i$ there are two slots whose indices have cyclic distance at least $\nu+1$ modulo $m_i=2\nu(M+2i)$. The two slots may depend on $i$. Here $M$ is the odd walking-place parameter. It is allowed that no list of length at most four gives $e$.

For a product box $P$ let $Z(P)$ be its space of degree-two cocycles. Put
$$
            U(P)=Z(P)^*\ \subseteq\ C_1(P)\ \subseteq\ C_1(B)
$$
using the identification by $\partial_2$ in [the tensor calculation](multi/box.md), with $B$ the base. Thus pullback of a linear functional on $Z(P)$ along $\delta:C^1(B)\to Z(P)$ is this very inclusion. Boxes and the global chain group here use the same pushed-forward sheaf. For inclusions of boxes, the maps on duals of cocycle spaces are compatible inclusions of chains.

Consider functions $h_P:Z(P)\to E$ with $h_P(0)=0$ and
$$
                       h_P(\lambda z)=\lambda^e h_P(z)
                    \qquad(\lambda\in E^\times).
$$
These are covariant under inclusion of boxes, by pulling functions back along restriction of cocycles. Denote the functor by $\mathcal A_e$ and its global target by the functions of the same type on $C^1(B)$, using $z=(\delta x)|_P$. For the center complexes we use the notation of [Section 1 of the tensor calculation](multi/box.md).

**Local relation theorem.** Fix an excluded character $e$ and an initial radius $R$. For some finite $S\ge R$ independent of the growing tower parameter, the image at radius $S$ of
$$
 \ker\!\left[H_0(R;\mathcal A_e)\longrightarrow
                  \operatorname{Fun}(C^1(B),E)\right]
 \tag{1}
$$
is zero, for all sufficiently large members of the tower. Equivalently, if the sum of the local functions vanishes on global coboundaries, the tuple at center vertices becomes a center boundary after a bounded increase of support radius. In particular the sum vanishes on all global cocycles. The last implication follows by evaluating on restrictions of any one cocycle. The two ends of a center edge then evaluate the same function on the same restricted cocycle.

The proof must allow repeated Frobenius indices. Simply dividing a polarized expression by a factorial can fail in characteristic two.

## 2. Natural polynomial maps and a detection lemma

For finite-dimensional $K$-spaces $V$ consider the tensor functors
$$
               T_J(V)=\bigotimes_{j\in J} V^{[j]}
$$
for nonempty lists $J$ of nonnegative integers. A map $A$ acts on the $j$th type of factor by raising its matrix entries to $2^j$. We work with functors on all finite-dimensional $K$-spaces and all linear maps. Equivalently, use coordinate spaces $K^n$ and all rectangular matrices. Subfunctors are subspaces at each object preserved by all these maps. Kernels, images, quotients and exact sequences are taken pointwise.

Fix a positive integer $b$ with $b=e\bmod Q$. Allow subquotients $F$ of finite direct sums of the $T_J$ with **ordinary** degree $\sum_{j\in J}2^j=b$. In bases fixed for the source and target, the entries of $F(A)$ are homogeneous polynomials of degree $b$ in the entries of $A$. This holds on tensors and passes to a subquotient by taking linear sections and projections for those two spaces. In particular $F$ takes zero maps to zero. This class is closed under taking subfunctors and quotients.

**Detection lemma.** Each nonzero such $F$ has a nonzero natural linear map into one $T_J$ of the same degree. Each $F$ has a finite filtration whose successive quotients are subfunctors of such tensors.

First, a nonzero functor of this type is detected on $K^b$. For a coordinate space of dimension $n$, expand
$$
             F(\operatorname{diag}(t_1,\ldots,t_n))
                          =\sum_\mu t^\mu P_\mu .
$$
Since $K$ is infinite, comparing coefficients in the composition of two diagonal maps shows the $P_\mu$ are disjoint idempotents summing to the identity. Every $\mu$ has total weight $b$ and thus at most $b$ occupied coordinates. Projection to its occupied coordinates followed by inclusion acts as the identity on $\operatorname{im}P_\mu$, by setting the other diagonal entries to zero. Every nonzero such weight can therefore be detected in dimension at most $b$ and hence in dimension $b$ by a split inclusion.

Choose the maximum number $h$ of occupied coordinates of a nonzero weight, over all spaces. Project and reorder to find such a weight $(m_1,\ldots,m_h)$ on $K^h$, all $m_i>0$. Choose a linear functional $\lambda$ on $F(K^h)$ supported on this weight and nonzero there. In particular $\lambda F(\operatorname{diag}(t_i))=(\prod_i t_i^{m_i})\lambda$. To $u\in F(V)$ associate the polynomial of $h$ covectors of $V$
$$
        (\ell_1,\ldots,\ell_h)\longmapsto
              \lambda F\!\left(\begin{smallmatrix}
                        \ell_1\\ \vdots\\ \ell_h
                     \end{smallmatrix}\right)u .
 \tag{2}
$$
It has degree $m_i$ in row $i$, is natural under precomposition on the covectors, and depends linearly on $u$.

This polynomial is additive in each row. Replace the row by $t\ell+t'\ell'$ and factor the matrix through $K^{h+1}$ by listing the two new rows separately, applying a diagonal scaling on all $h+1$ rows, then merging the two rows by addition. A mixed term with positive powers of both $t,t'$ would have positive powers also on each unchanged row's scaling variable, because each other $m_i>0$. It would come from a weight occupying $h+1$ coordinates. This is impossible. The two pure terms give additivity on setting $t=t'=1$.

A nonzero homogeneous additive polynomial in one row of variables is a linear combination of $2^j$ powers of individual coordinates for a single $j$. Indeed additivity splits the row into coordinate directions. In one scalar variable only powers of two give nonzero additive monomials, by the expansion of $(1+t)^m$ as the product of $1+t^{2^j}$ for the binary digits of $m$. Apply this in each row. The map (2) is nonzero by testing the identity matrix. Thus $m_i=2^{j_i}$ and its coefficient tensors belong naturally to $T_{(j_1,\ldots,j_h)}(V)$, proving the first assertion.

Apply this construction to the kernel each time. The dimension on $K^b$ decreases strictly, because every nonzero image is itself detected there. The resulting finite filtration proves the second assertion. This argument uses polynomials over the infinite extension only to separate their coefficients. It imposes no condition that a degree be smaller than $|E|$.

## 3. Center homology for subquotients

Apply $F$ to $V=U(P)\otimes_E K$ on boxes, with global target $F(C_1(B)\otimes_E K)$. We claim that, for every initial radius and after some fixed radius increase, all positive center homology and the kernel of the center augmentation in degree zero die. The bound can depend on $F$ and on the initial radius. Every use of zero after enlargement below is uniform for all sufficiently large members of the tower. A finite sequence of these enlargements and tower thresholds is therefore allowed.

For tensors this is precisely [Section 2 of the tensor calculation](multi/box.md) extended to $K$. For $|J|\le4$ use the condition on $e$. For $|J|\ge5$ use $2|J|>8$. The ordinary degree is kept equal to $b$ in the detection lemma, so every tensor used satisfies one of these alternatives.

Prove the positive-degree assertion for all subquotients by descending induction on the center degree $p$, starting above eight where all center chains are zero. Suppose the assertion at $p+1$ holds for all functors in the class. For a subfunctor $I\subset T_J$, first enlarge the radius enough to kill its class's image in $H_p(T_J)$. Now this class in $H_p(I)$ comes from $H_{p+1}(T_J/I)$ by the exact sequence of center complexes. A further enlargement kills the latter by induction. Naturality proves the assertion for $I$. For a general $F$ use the filtration in Section 2. In a short exact sequence first kill the projection to the quotient, then lift to the subobject and kill the lift. This proves the induction step for all $F$, as the filtration is finite.

In degree zero apply the same argument to the kernel of the augmentation. For a subfunctor the image in $H_0(T_J)$ is in its augmentation kernel, so the tensor statement and the positive-degree assertion for $T_J/I$ suffice. For an extension $0\to F_1\to F\to F_2\to0$, the lift to $H_0(F_1)$ after killing the projection still has zero global image, since $F_1\to F$ is injective also at the global space. This proves the degree-zero claim. No exactness of taking coinvariants by permutations of tensor slots was used.

## 4. The polynomial filtration of functions

On any finite binary vector space, functions with values in $E$ have unique multilinear polynomials in the binary coordinate bits. For instance the square-free monomial coefficients are obtained by inclusion-exclusion on the vectors supported in each subset. Filter by total degree $d$. Linear changes of binary variables preserve the filtration. Modulo lower degree the square of each binary linear variable is zero, so the graded piece is the $d$th exterior power of the space of $E$-valued binary linear functions. This follows on a basis from the square-free monomials, with the identification natural for all binary linear maps. The zero-at-zero requirement removes the degree-zero term.

For an $E$-space $Z$, its $E$-valued binary linear functions are naturally
$$
                      \bigoplus_{j=0}^{a-1}(Z^*)^{[j]} .
$$
Indeed on one coordinate the maps $t\mapsto t^{2^j}$ are linearly independent over $E$ by the polynomial root bound, and there are $a$ of them. The coordinate expression shows the displayed twists under linear substitution. Consequently the degree-$d$ piece for $\mathcal A_e$ is the direct sum of
$$
              \bigotimes_{j=0}^{a-1}\bigwedge^{d_j} U(P)^{[j]},
       \qquad \sum_j d_j=d,\qquad
              \sum_j d_j2^j\equiv e\pmod Q .
 \tag{3}
$$
Taking this scalar character commutes with passing to the graded piece. One can project to it by averaging the pullbacks by $\lambda\in E^\times$ with coefficients $\lambda^{-e}/Q$. Here $Q$ is odd. The same formula gives the graded global target, with $U(P)$ replaced by $C_1(B)$, by the description of the map to $C^1(B)$ in Section 1.

Each summand of (3) extends to a quotient of a tensor functor over $K$ with ordinary degree $b=\sum d_j2^j$. Section 3 thus applies. Since all original spaces and maps in (3) are defined over $E$, vanishing after scalar extension implies vanishing over $E$, by elementary linear algebra. All degrees involved at the initial radius are bounded by a constant independent of the tower parameter, since the boxes have bounded size and coefficients for that fixed radius. Use the filtration by functions of degree at most this bound throughout the argument, even at larger radii.

To prove (1), take the highest degree still present in the tuple. The graded image has zero global sum and hence becomes a center boundary by Section 3. Lift that edge chain to functions of the same degree bound and character. Subtract its boundary. The resulting tuple has lower degree and still has zero global sum. Repetition ends at the zero tuple, proving (1). This proof also explains why growing boxes cannot cause an infinite descent in the degree argument.

## 5. A lift to higher powers of two

Use the unramified coefficient ring $\mathcal O_h=W_h(E)$ of characteristic $2^h$, with multiplicative lifts $[\lambda]$ of nonzero scalars. Only the following elementary properties are required. Its residue field is $E$, the kernel of reduction is $2\mathcal O_h$, and multiplication by two identifies the additive group of $\mathcal O_{h-1}$ with this kernel. For a direct construction, quotient $(\mathbb Z/2^h)[T]$ by any monic lift of a degree-$a$ irreducible defining $E$. The monomial basis gives these additive facts. Every nonzero residue lifts uniquely to a root of $X^Q-1$ by successive binary corrections, since its derivative is a unit. Uniqueness gives multiplicativity and compatibility under reduction. Units include every element of nonzero residue, by inversion modulo two followed by a finite geometric series.

Replace the values by $\mathcal O_h$ and use character $[\lambda]^e$. Fix $h$ independently of the growing member of the tower. If a tuple of local functions of this character, zero at zero, sums to zero on all global coboundaries, it also sums to zero on all global cocycles.

Indeed reduce the tuple modulo two. Section 4 expresses it after enlargement as a center boundary. Lift the edge functions to $\mathcal O_h$ with the specified character and value zero at zero. For example, lift values on one representative per nonzero scalar orbit and extend by the character. Use oriented incidences with opposite signs at the two endpoints. Subtracting this boundary does not change the sum on any global cocycle, and makes each vertex function divisible by two at **every local cocycle**. Divide by two into $\mathcal O_{h-1}$ and apply induction. Each stage starts with a fixed finite radius and therefore with a finite local degree bound. There are only $h$ stages. This proves the lift. It is important here that the mod-two argument produces local relations, in addition to vanishing on global cocycles.
