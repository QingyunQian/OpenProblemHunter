# Central blocks and minimal replica junctions for chiral Ising fermion-pair noise

The center as local induction is due to Fröhlich, Fuchs, Runkel and Schweigert, Proposition 3.14(i). The additional calculations here are the cycle multiplicities, algebra identification and minimal junction dimensions for the stated Ising example.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9836#issuecomment-8113989994) suggested the sign automorphism and pointed out [Fröhlich, Fuchs, Runkel and Schweigert, Prop. 3.14(i)](https://arxiv.org/abs/math/0309465). For the junction convention and distinct doubled example see [Cai and Cheng](https://arxiv.org/abs/2602.16597).

## Inputs and output

Let $M=(C\boxtimes C^{\rm rev})^{\boxtimes n}$ for a unitary modular category. For a permutation $\pi$ let $L_\pi$ be the tensor product of canonical diagonal algebras between ket $i$ and bra $\pi(i)$. Use the canonical full-center multiplications, including all fusion channels. Use the forward cycle and the backward cycle for the two gluings of [Cai and Cheng](https://arxiv.org/abs/2602.16597), reversing conventions together if desired. The prescription also works with identity gluing for normalization.

Specify a connected condensable algebra $B$ in $M$ for the noise strip. For example for a fusion subcategory $D\subset C$, use in every same-copy pair the diagonal algebra restricted to $D$. Its multiplication is closed by fusion and duality, with the usual diagonal separability normalized by $\dim D$. This includes noninvertible noise. A bare list of particles without channel multiplication is insufficient.

Here is a construction when the strong boundary is **composition with this condensation strip**, with elementary sector specified or all sectors retained. Form
$$
 T=B\otimes L_\pi,\quad m_T=(m_B\otimes m_L)(1_B\otimes c_{L,B}\otimes1_L).
$$
The crossing orders the two layers. Return the connected components of the following subobject with the induced product
$$
 R=\{z:Z\to T\mid m_T(1_T\otimes z)=m_T(z\otimes1_T)c_{T,Z}\}.
$$
In other words take the kernel of this linear difference on each $\mathrm{Hom}(Z,T)$ for simple $Z$. This is the center seen from the noise side. The two tests with $T$ on the incoming leg replaced by the generators $B,L$ suffice by associativity and the hexagon. The $L$ test is automatic. The $B$ test actually moves a noise line through a gluing line and back before fusion. Keeping the whole central subspace allows superpositions in multiplicity spaces. Restricting the list of simple summands of $L$ first would discard such data.

## Proof of maximality

The product is the positive braided product of unitary Q-systems. In normalized special conventions the adjoint multiplication splits multiplication up to the product of the two specialness constants. Associativity follows by moving both crossings past a product by naturality and the hexagons. The Frobenius identities follow by the same moves past a coproduct, canceling the middle crossing with its adjoint, then using the two factor identities. Thus this is a separable unitary algebra. Decompose by minimal central projections in $\mathrm{End}_{T|T}(T)$, equivalently in the ordinary algebra of central vacuum vectors. Both categorical centers split on precisely those projections since the braiding with the tensor unit is trivial.

On each simple block the **opposite** center contains $L$. Indeed for $l$ on the left, multiplying $l$ into $b\otimes l'$ already uses $c_{L,B}$ and commutativity with $l'$. Projection to a block gives a unital map, injective since the regular $L$-module is simple by connectedness. Similarly $B$ embeds into $R$ on each block. Both centers on that block are connected commutative separable algebras (unitary centers carry the standard special normalization). As $\dim L=\sqrt{\dim M}$, the opposite center equals $L$.

By [Fröhlich et al., Thm. 5.20](https://arxiv.org/abs/math/0309465) the two categories of local modules are ribbon equivalent. The one for $L$ is Vec. Equivalently use the dimension formula $\dim M_A^0=\dim M/(\dim A)^2$ for connected étale algebras [Davydov et al.](https://arxiv.org/abs/1009.2117). Hence each returned algebra is Lagrangian. This proves maximality even if the product splits or $B$ is non-pointed.

For a pointed theory, in the summand $b\otimes l$ the remaining test is the scalar monodromy of $l$ with every element of $B$. The resulting support is $B+(L\cap B^\perp)$. Each support label occurs $|B\cap L|$ times before projection. The common subgroup acts freely on these decompositions, and its central vacuum algebra is commutative of dimension $|B\cap L|$. Each summand orbit is its regular module (act on one decomposition). Each block therefore gives one copy. This recovers the two versions of Eq. 18.

## A non-pointed calculation at all replica numbers

Take Ising with simples $1,\psi,\sigma$, dimensions $1,1,\sqrt2$, and same-copy noise pairs $\psi\boxtimes\psi$. Label $L$ by the $n$ ket entries $a_i$. The test for generator $j$ gives the sign
$$
 (-1)^{[a_j=\sigma]+[a_{\pi^{-1}j}=\sigma]} .
$$
This follows since the monodromy of $\psi$ with $\sigma$ is $-1$ and with $1,\psi$ is 1. For either cycle all entries are invertible or all are $\sigma$. In the invertible case the two binary graphs of the identity and $\pi$ span the even-parity subspace of $2n$ bits (intersection the two constant strings). Each string there has two decompositions. In the other case all $2^n$ noise choices lead to the same object $\sigma^{\boxtimes 2n}$. The two vacuum channels give two blocks. The nonidentity central vacuum exchanges the noise label with its bitwise complement, with nonzero phases and square normalized to one. This is a free pairing **even for the fixed object**. Thus on each block and for either direction the result as an object is
$$
 \bigoplus_{|v|\ {\rm even}}\psi^v
 \quad\oplus\quad 2^{n-1}\,\sigma^{\boxtimes 2n}.
$$
The product is inherited by the kernel and the vacuum projection above, so equality of these lists alone is not used to identify two boundaries. The dimension is $2^{2n-1}+2^{n-1}2^n=4^n$. For $n=2$ the two gluings are identical and a matched boundary has the dimension-one identity junction. For full diagonal noise $D=C$ the embedding of $B$ is already maximal, so every returned boundary is $B$, independently of permutation.

## Extracting junction data and scope

Write $M=Z(F)$ with $F=C^{\boxtimes n}$ as a fusion category. For each projected algebra forget to $F$, split into indecomposable algebra factors and take a representative $P$ whose full center is that projected algebra. This is the module-category/Lagrangian correspondence (equivalently take the internal end of a simple object in the associated indecomposable module category). The action of $F$ on its module category supplies a finite construction. For two representatives $P,Q$ take simple $P$–$Q$ bimodules in $F$ as in the boundary theory of [Kitaev and Kong](https://arxiv.org/abs/1104.5047). For such $X$ the dimension in the unit-normalized junction convention is
$$
 d_X=\dim_F X/\sqrt{\dim_F P\,\dim_F Q}.
$$
Indeed relative tensoring over the middle simple algebra divides the ordinary dimension product by its dimension, by the separability projector trace, and the units $P,Q$ have normalized dimension one. Equivalently extract the growth by powers of the fusion matrix of $X\otimes_Q X^\vee$. This uses boundary categories in $F$, not all bimodules in the doubled bulk.

## Ising algebras and the two junctions

For the forward and backward cycles take the positive central idempotent $(1+z)/2$ in each, with $z$ the normalized complementary vacuum above. Changing the sign on the nontrivial noise generator in any one copy is an algebra automorphism of $B$ and hence of the braided product, preserving its center and sending $z$ to $-z$. Thus either sign gives isomorphic algebras if the marking by $B$ is forgotten. The identity gluing contains $B$ already, so use the usual diagonal boundary there.

Here is why the directions agree as **algebras**. In $F=\mathrm{Ising}^{\boxtimes n}$ let $E$ be the even binary words and $P=\bigoplus_{x\in E}\psi^x$. Work in the ordinary fermionic pointed gauge with trivial associator on the bits and braiding $(-1)^{x\cdot y}$. Give $P$ the multiplication cocycle $(-1)^{\sum_{i<j}x_i y_j}$, whose commutator on even words is the braiding. It is connected, commutative and separable by finite group averaging.

In $Z(F)$ let $H$ denote the corresponding even-word algebra on **all** $2n$ bits. Every cycle block above contains $H$. Indeed invertible summands in a connected unitary étale algebra multiply nontrivially with their inverses by the nondegenerate Frobenius pairing, hence with every summand by associativity. Their commutator fixes the cocycle class since the quotient of two such cocycles is symmetric and the corresponding abelian extension by complex scalars splits (lift a binary basis and rescale its squares). The full center $Z(P)$ also contains $H$. For bits $(a,b)$ of even total parity the underlying object is $\psi^{a+b}$ in $P$. Its half-braiding on an even word $v$ is $(-1)^{(a+b)\cdot v}$, exactly the multiplication commutator. Thus its inclusion is central and lifts to the full center by its universal property. Connectedness and the pairing give the same subalgebra.

Any such Lagrangian extension of $H$ has leftover dimension $2^{2n-1}$. Locality with every even word requires the pattern of spin labels to be orthogonal to every even word, hence empty or full. Odd invertible words have twist $-1$ and even ones already occur once (multiplication by their inverses identifies their multiplicity with that of the unit). The rest must therefore be $2^{n-1}$ copies of the all-spin object. The action of $H$ on its multiplicity space is projective with commutator $(-1)^{x\cdot y}$. To see this, choose isomorphisms $\psi\sigma\to\sigma$ in each factor. Their stabilizer cocycle on each single bit is a coboundary by the square-root choice, so the only alternating part comes from the multiplication of $H$. The radical consists of zero and the all-ones word. Diagonalizing its central generator gives two irreducibles of dimension $2^{n-1}$, since each symplectic pair in the quotient generates a two-by-two matrix algebra. A character of $H$ interchanges them by reversing the central sign. Hence any two such extensions agree as $H$-modules after changing the embedding by a character.

For completeness, in local $H$-modules the remaining simple object has dimension one (divide by $\dim H$). In the extension its square pairs nontrivially with the unit by Frobenius duality, so that square is the unit. The multiplication on this summand is unique up to scaling by a square root. Indeed multiplication of the extension factors through the relative tensor product over $H$ by associativity, with the right action fixed by commutativity. This proves uniqueness as an unmarked algebra. Both directions are therefore represented by the same $P$.

The junction between these two copies can be the regular bimodule of dimension one. No simple junction has smaller dimension, since its product with its dual contains the unit. Against identity gluing use simple right $P$-modules (or their duals). For an underlying simple word with $r$ spin positions the orbit under $E$ has size $|E|/|K|$ where $K$ is the group of even words supported on those positions. The action maps are invertible, so every orbit component has equal multiplicity. A simple module uses one orbit and an irreducible projective stabilizer representation, since a proper invariant subspace transports along the orbit to a submodule. The same cocycle computation on $K$ gives dimension $2^{\lfloor(r-1)/2\rfloor}$ for $r>0$, as the alternating form has radical of dimension one for even $r$ and zero for odd $r$. When $r=0$ both the stabilizer size and multiplicity are one. Dividing by $\sqrt{|E|}$ gives dimension
$$
 \sqrt{|E|}\,\frac{2^{r/2}2^{\lfloor(r-1)/2\rfloor}}{2^{r-1}}\quad (r>0).
$$
This is $\sqrt{|E|}$ for even $r$ and $\sqrt{2|E|}$ for odd $r$. The zero-spin orbit attains $\sqrt{|E|}=2^{(n-1)/2}$ as well.

Using the **minimal** unmarked junction prescription of [Cai and Cheng, Eqs. (21), (24)](https://arxiv.org/pdf/2602.16597), insert the log dimensions divided respectively by $n-2$ (even $n>2$) and $n-1$ ($n>1$). This gives zero TEN and $\frac12\log 2$ TMI at each such index. It is consistent with the surviving chiral centralizer $\{1,\psi\}$ being entirely transparent. The source's Sec. IV.A instead starts from doubled Ising and proliferates $\psi\bar\psi$, giving $\log 2$ and $\frac32\log 2$. In that model the centralizer includes $\sigma\bar\sigma$ and this binary-word proof does not apply. The chiral calculation is no derivation of those doubled values.

These are sector-resolved integer replica data. A specified physical junction or mixture must still be chosen for an entropy. Neither uniqueness of the selected sector under arbitrary microscopic noisy RG nor a replica continuation follows from the condensation algebra alone.
