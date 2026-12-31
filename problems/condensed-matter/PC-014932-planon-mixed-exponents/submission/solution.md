# PC-14932 · Classifying perfect planon statistics with arbitrary layer groups

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physically realizable braiding at fixed fusion and mobility in Abelian fracton orders](https://openrsi.foundation/openrsi-physics/commons/p/PC-014932/)

**Partial result**

For any finite Abelian group $A$, the perfect statistics on $A[t^{\pm1}]$ up to translation-preserving isometry correspond bijectively to the nonsingular homogeneous quadratic maps on $A$ up to isometry. No splitting of the statistics is assumed. The proof works for mixed exponents including even orders, without enlarging the translation cell. For $A=(\mathbb Z/4)^2$ there are eight classes, three of which admit a Lagrangian and hence a twisted-double Hamiltonian construction.

The module assumption is substantive. The result does not classify modules with nontrivial relations between translates, general subdimensional mobility, or arbitrary phase equivalences. Failure of the Lagrangian test is not an impossibility proof for a local realization.

## 1. The fixed fusion data and the invariant

Fix an oriented lattice normal and a finite Abelian group $A$. The sectors are $S=\bigoplus_{i\in\mathbb Z}t^i A$ with translation $t$ shifting the layer and in-plane translations acting trivially. Work with the local homogeneous quadratic statistic $q:S\to\mathbb Q/\mathbb Z$ of [1], in additive turns. Thus $q(nx)=n^2q(x)$, its polarization $b$ is biadditive, $t$ is an isometry and $b(x,t^j y)$ vanishes for large $|j|$. The associated Hermitian pairing is
$$B(x,y)=\sum_j b(t^j x,y)t^j,\qquad B(tx,y)=t^{-1}B(x,y).$$
Perfection means the induced map to the Laurent dual is an isomorphism as in [1]. This is the detector condition used in the classification. Merely having no finite-support radical is weaker.

**Theorem.** The complete invariant up to translation-preserving isometry is the isometry class of the following quadratic form on $S/(t-1)S=A$,
$$q_1([x])=q(x)+\sum_{j>0} b(x,t^jx). \tag{1}$$
Its range is exactly the nonsingular finite quadratic forms on $A$. In particular the answer can be listed by finite operations even if no interaction range for the statistics is supplied.

Indeed polarization of (1) gives the full sum $\sum_j b(x,t^j y)$. This kills $(t-1)S$. The right side of (1) is translation invariant and homogeneous quadratic, so its value on $tx-x$ is zero as well, by the polarization identity and equality of the two classes in the bilinear quotient. This proves descent and functoriality. On a layer sum it recovers the form on a single layer. Any finite nonsingular form gives a perfect theory by the orthogonal sum of translates. What requires proof is that arbitrary perfect interlayer statistics can always be put in this form.

## 2. Separate the exponents

Primary summands are orthogonal by coprime orders. Work at a prime $p$ and write $R_r=(\mathbb Z/p^r)[t^{\pm1}]$. Split the module as $U\oplus W$ where $U=R_r^d$ collects all cyclic factors of maximal exponent $p^r$ and $p^{r-1}W=0$. This is only a fusion splitting.

The Laurent dual of a cyclic summand of order $p^i$ is a cyclic Laurent summand of the same order, using the generator with value $1/p^i$ on the original generator. Apply $p^{r-1}$ to both sides of the perfect isomorphism. Only the maximal summands remain. Thus the Hermitian matrix $G=p^r B|_U$ in numerator notation (a coefficient $a/p^r$ is recorded as $a\bmod p^r$) is invertible modulo $p$. Here and throughout one can conjugate the source module to make a sesquilinear map linear. Invertibility lifts to $R_r$ since $(p)$ is nilpotent.

Consequently each $w\in W$ has a unique Laurent-linear correction $u(w)\in U$ with $B(U,w-u(w))=0$. The graph $W'$ of this correction splits off orthogonally, is isomorphic to $W$, and is perfect because the full isomorphism is now block diagonal. Quadratic maps are additive on orthogonal summands. Iterate on $W'$. This step uses the given fusion module structure and requires no structure theorem for nonsplit modules.

## 3. Lift the prime-order reduction without division by two

It remains to treat an invertible Hermitian matrix $G$ over $R_r$. The prime-order matrix argument of [1, §9.B, Theorem 9.8] supplies an invertible Laurent change of basis making $G$ constant modulo $p$. Lift the change entrywise. It is still invertible by nilpotence. Let $C$ be the resulting invertible constant reduction over $\mathbb F_p$.

Suppose $G$ is constant modulo $p^j$, $1\le j<r$. Let $E$ be the nonconstant coefficient part divided by $p^j$ and reduced modulo $p$. Thus $E=E_++E_+^\dagger$ where $E_+$ contains strictly positive powers only. Put $X=-C^{-1}E_+$ over the residue ring and choose any lift. The invertible change $I+p^jX$ adds
$$p^j(X^\dagger C+CX)=-p^j E\pmod {p^{j+1}}$$
under congruence. This eliminates all nonconstant coefficients at the next precision. The constant term was deliberately left free. In particular the step works at $p=2$. After finitely many steps distinct layers are orthogonal and the whole quadratic statistic is the sum of its restrictions to them. The unit-cell restriction is precisely (1), proving the theorem. This reduction never blocks several lattice periods together.

The same classification applies independently to finitely many distinct unoriented plane directions with these modules. A translation in one plane that moves the other makes a cross mutual statistic vanish by locality and invariance under arbitrarily many such translations. A translation-equivariant map between the two modules vanishes for the same reason, since a nonzero finitely supported sequence cannot equal a nonzero shift of itself.

## 4. Explicit list and realization

For $A=\bigoplus_i\mathbb Z/n_i$ enumerate the values $q(e_i)$ annihilated by both $2n_i$ and $n_i^2$, and $b(e_i,e_j)$ annihilated by $\gcd(n_i,n_j)$ for $i<j$. Extend by
$$q(x)=\sum_i x_i^2 q(e_i)+\sum_{i<j}x_ix_j b(e_i,e_j).$$
These conditions are exactly what is needed for descent. Keep trivial-radical polarizations and quotient by the finite automorphism group of $A$. This handles both mutual and self statistics. In (1) different quadratic refinements are retained until an actual isometry identifies them.

For example on $(\mathbb Z/4)^2$ use $q(x,y)=(a x^2+2bxy+c y^2)/8$ with $a,c$ modulo eight and $b$ modulo four. Perfection requires $ac-b^2$ odd. Representatives from the exhaustive verifier are

| $(a,b,c)$ | orbit size | subgroup of order four with zero spin |
|---|---:|---|
| $(0,1,0)$ |24| second axis |
| $(0,1,1)$ |24| first axis |
| $(1,0,1)$ |12| none |
| $(1,0,3)$ |24| none |
| $(1,0,5)$ |12| none |
| $(2,1,2)$ |8| $2A$ |
| $(2,1,3)$ |12| none |
| $(3,0,3)$ |12| none |

For every list entry with an isotropic subgroup $L$ satisfying $|L|^2=|A|$ the metric group is a Lagrangian extension. The pointed modular category of this metric group is a twisted double for $\widehat L$ by [2,3]. Thus there is a local bosonic realization. For an algorithm to pick a twist one can enumerate normalized 3-cocycles of $\widehat L$ with values in roots of unity of order $|L|$. This suffices since group cohomology in positive degree is killed by the group order and the power map on $U(1)$ is onto. Compute the finite twisted doubles and match the fusion and spin tables up to bijection. The Lagrangian-extension result ensures termination.

Place the same twisted-double commuting-projector model [3] on each plane with the same translated triangulation. Edge group registers are finite, and the Hamiltonian sums the penalties for failed triangle flatness and twisted vertex gauge averaging. The common zero space exists on periodically closed layers, and a nonzero energy costs at least one in projector units, independently of the stack height. Strings within a layer give its prescribed statistics. Distinct layers commute and carry independent superselection charges, so the finite excitations have exactly the stated sum of modules. The inverse Laurent basis changes used above relabel each generating excitation by a finite cluster of existing particles and preserve locality of the statistical description. For several directions tensor the corresponding stacks. This realizes all the metabolic entries, including the example $(2,1,2)$ whose order-four cyclic generators all have nonzero spin. The other entries need a separate realization argument.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014932/)

[1] [Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders](https://arxiv.org/pdf/2506.21773), §§4–5 and 9, in particular the matrix argument in Theorem 9.8.

[2] [Third Cohomology and Fusion Categories](https://arxiv.org/abs/1704.02401), on Lagrangian extensions and pointed modular extensions.

[3] [Twisted Quantum Double Model of Topological Phases in Two Dimensions](https://arxiv.org/abs/1211.3695), for local realizations. See also the center criterion recalled in [Lagrangian subcategories and braided tensor equivalences of twisted quantum doubles of finite groups](https://arxiv.org/abs/0705.0665).
