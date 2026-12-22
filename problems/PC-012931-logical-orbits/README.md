# PC-12931 | An orbit classification for mixed ground-space states of 3D abelian gauge codes

We give necessary and sufficient **finite phase data** in a subclass of the question. This includes arbitrary coherences, mixed-state ranks and logical weights for odd-order groups. The comparison uses actual global density operators on cubic three-tori of increasing size, with fixed spatial axes, product ancillary systems and vanishing global trace-norm errors. It is also valid if exact conversion is required. Classification of arbitrary decohered bulk orders remains open.

## Statement

Take the untwisted three-dimensional toric gauge code of a finite abelian group $A$. Use the usual edge basis of $A$-valued 1-cochains. The commuting terms enforce flatness on faces and invariance under vertex gauge transformations. Each logical basis ket $|x\rangle$, $x\in A^3$, is the normalized uniform sum of flat configurations having holonomies $x=(x_1,x_2,x_3)$ along the three coordinate directions. Consider the physical encodings of any fixed density matrix $\rho$ in this basis. Use $B,\sigma$ for a second such family.

**Theorem.** If $A,B$ have odd order, the two families are equivalent under the channels of PC-12931 precisely if $\sigma=U\rho U^\dagger$ for a matrix of the form

$$
 U|x\rangle=\exp(2\pi i f(x))\,|b_1+\phi(x_1),b_2+\phi(x_2),b_3+\phi(x_3)\rangle,
$$

where $b\in B^3$, $\phi:A\to B$ is a single group isomorphism and, up to a constant,

$$
 f(x)=\sum_i l_i(x_i)+\sum_{i<j} b_{ij}(x_i,x_j)+c(x_1,x_2,x_3)
 \quad\text{in }\mathbb R/\mathbb Z.
$$

Here $l_i$ are characters in additive notation, the $b_{ij}$ are alternating biadditive forms and $c$ an alternating triadditive form on $A$. These choices form a finite list. **For both matrices diagonal the same test without phases works for every finite abelian group**, including even order. No full-support assumption is needed.

In particular, even for a single $\mathbb Z_2$ gauge code, diagonal probability vectors are classified by translation on the eight holonomies. This gives continuously many inequivalent families with identical bounded-region marginals and the same underlying local code. The statement depends on retaining global logical data, as opposed to classifying only bulk theories on infinite space.

### Relation to earlier work

The passage from a local channel on a state to a constraint on logical information is closely related to [arXiv:2310.08639, Theorem 2 and the separated-logical proof around Eqs. (75)–(76)](https://arxiv.org/pdf/2310.08639). We adapt this mechanism to two possibly different codes and asymptotically small global errors by using the compressed adjoint channel. For locality-preserving unitaries see [Webster and Bartlett](https://arxiv.org/abs/1709.00020), and for the cup-product construction of logical gates see [cup-product logical gates in PRX Quantum](https://doi.org/10.1103/wcxs-w69t). The additional restrictions here come from oblique cycles and membranes. The resulting criterion is about two-way conversion of specified mixed states. Compare the broader [3D mixed-order framework](https://arxiv.org/abs/2610.03864) and [strong-symmetry classification proposal](https://arxiv.org/abs/2612.02573).

## 1. Code properties and admissibility

We recall the relevant code facts to specify the argument. Edge Weyl operators consist of translations by group elements and multiplication by characters. They form an operator basis. Any such monomial that fails to commute with a local gauge shift or flatness character compresses to zero on the code by its nontrivial commutator phase. The remaining monomials consist of translations by flat cochains and characters along cycles. Modulo stabilizers these are classified by cohomology and homology, respectively. This follows directly by summing the cochain along paths from a root after removing its three periods, and by reducing a cycle by face boundaries. In particular a monomial supported in a contractible box compresses to a scalar.

Write $P$ for the input code projector. For operators $M,N$ on two sets with separation exceeding the check diameter,

$$
 PMNP=PMPNP. \tag{1}
$$

Indeed in the Weyl expansions of the two operators a check meeting one set cannot detect the other. Nontrivial syndromes therefore cannot cancel across the two sets. This proves (1) regardless of the topology or size of the sets.

Each of our states has a gapped purification by taking a second copy of the code and any logical purification in the product ground space. The normalized doubled vector likewise belongs to the code times its conjugate. The commuting projectors have a uniform gap. Equation (1) together with scalar compression in local boxes gives exact factorization for separated bounded local probes of both states, as required for rapid local clustering.

## 2. From state conversion to a logical automorphism

Suppose a channel $\mathcal E_L$ converts the given state with trace-norm error $\epsilon_L\to0$. Its causal radius is $o(L)$. Write $Q$ for the target projector. Cover the target checks by a **constant** number of contractible boxes with side smaller than $L/3$, assigning checks by their centers and including their full supports. The projector testing any violation in one box has expectation at most $\epsilon_L$ in the output. Its pullback has support in a still contractible enlargement and hence has this same expectation for **every** code input, even when the original density matrix has deficient rank. A union bound for the commuting tests gives

$$
 \sup_{\tau=P\tau P}\operatorname{Tr}[(1-Q)\mathcal E_L(\tau)]=o(1)
$$

where the supremum is over states. Thus the induced map on logical matrices, obtained by compressing the output to $Q$, is trace preserving up to vanishing error. Take a subsequential limit in these fixed finite dimensions. Its adjoint $\Psi$ is unital completely positive, and the Schrödinger limit sends $\rho$ to $\sigma$.

A bounded physical representative of a logical observable gives this same limiting pullback after compression to $P$. Indeed output leakage $u$ changes expectations of norm-one tests by at most $2\sqrt{u}+u$ on removing the off-code blocks and the complementary diagonal block, by Cauchy–Schwarz. This holds uniformly over input code states and therefore controls the compressed operators by polarization.

Choose a target logical Weyl generator $W$ on a coordinate loop or dual membrane, with unitary parallel representatives $W_1,W_2$ separated by order $L$. Their product $W_1^\dagger W_2$ is identity on the code. On pulling back, the channel adjoint factors on this product because the backward cones are disjoint and the ancillas are product. Equation (1) then factors its compression. Passing to the limit gives

$$
 I=\Psi(W)^\dagger\Psi(W).
$$

The reverse product gives the other equality. Thus these generators lie in the multiplicative domain of $\Psi$. Explicitly, in a Stinespring compression the two equalities state that the isometry range is invariant under the generator and its adjoint, permitting multiplication through the compression. As they generate the target matrix algebra, $\Psi$ is a unital star homomorphism, necessarily injective. The reverse channel forces the reverse dimension inequality, so $|A|=|B|$ and $\Psi$ is conjugation by a logical unitary, written $\Psi(O)=U^\dagger O U$.

## 3. What local geometry permits

We use primitive directions consisting of individual coordinate vectors and their pair sums.

**Loops.** A target character on a straight loop of winding $r$ pulls back into a tube of sublinear width. The compressed input operators there are functions only of $r\cdot x=\sum_i r_i x_i$. Indeed any supported cycle in that solid torus has winding a multiple of $r$, and any supported flat translation is logically trivial since representatives of every coordinate curve can avoid the tube. These support statements apply on the cubic grid by taking bounded-width staircase representatives in the corresponding continuous tube. The same linear-space restrictions persist in the limit.

The three coordinate tests thus send the target diagonal algebra into the input diagonal algebra. Equal dimensions make this onto. Consequently $U$ is monomial, with its basis permutation of the form $(f_1(x_1),f_2(x_2),f_3(x_3))$, each $f_i$ a bijection. Pair-sum loops imply $f_i(a)+f_j(b)$ depends only on $a+b$, since the target characters separate points. Setting either variable to zero and subtracting constants proves $f_i(a)=b_i+\phi(a)$ with a common additive bijection. This proves necessity for diagonal states without any parity restriction on the group.

**Membranes.** The permutation just obtained is implemented by group relabeling and addition of a fixed flat cochain, both on-site. Undo it and work with a diagonal unitary of phase $f$. A membrane normal to primitive $r$ implements a shift $x\mapsto x+r h$ for any $h\in A$, by the cocycle counting oriented crossings. Use a parallel level torus of $r\cdot z$ in continuous spatial coordinates $z$ modulo $L$, shifted to avoid vertices. Its sublinear neighborhood retracts onto the torus. Every input cycle there has winding perpendicular to $r$, and so its characters are unchanged by $x\mapsto x+r u$ for all $u\in A$. The translation parts of Weyl monomials commute with all shifts. Thus the compressed pullback commutes with every shift by $r u$. For our diagonal phase this says, in additive notation,

$$
 \Delta_{r u}\Delta_{r h} f=0,\qquad \Delta_v f(x)=f(x+v)-f(x). \tag{2}
$$

For coordinate $r$ this means $f$ is separately affine. Expanding by inclusion-exclusion at the three zero coordinates yields exactly a constant, three characters, three biadditive forms and a triadditive form. For $r=e_i+e_j$ first set the remaining coordinate to zero. Equation (2) gives $b_{ij}(u,h)+b_{ij}(h,u)=0$. Subtracting this identity at general remaining coordinate gives skew symmetry of the corresponding two slots of $c$. For odd order all these values have odd order, so skew symmetry gives alternation even on the diagonal. This is the sole use of oddness in the necessity argument.

## 4. Every listed phase has a local implementation

It remains to realize the phases. Write $A$ as a sum of cyclic groups with generators $g_j$ of orders $n_j$. An alternating $k$-additive form ($k=1,2,3$) expands as a sum over increasing indices $j_1<\cdots<j_k$ of determinants of the corresponding components of its arguments times the coefficient on $(g_{j_1},\ldots,g_{j_k})$. Each coefficient is killed by the gcd $d$ of these orders. Reduce those edge components modulo $d$, so they are ordinary $\mathbb Z/d$-valued flat cochains.

On the coordinate $k$-torus specified by the arguments, evaluate the cup product of these $k$ cochains on its oriented fundamental cycle. Its value is that determinant modulo $d$. Indeed in cohomology each cochain is the sum of its periods times the coordinate generators, whose products on a torus form the exterior algebra. Multiply by the coefficient and exponentiate. This is a physical bounded-depth diagonal circuit. Triangulate the cubes with consistent vertex ordering, extending values to diagonals along fixed local paths. On each ordered simplex use the product of the cochains on successive edges, with the simplex orientation sign. This is the simplicial cup formula, depends on boundedly many nearby edges, and the resulting gates have bounded overlap so can be colored in constantly many layers. Flat configurations give path-independent extensions inside each cube, and the summed phase depends only on the logical class. The gates are well defined on other configurations by the same path choices.

Composing these phases and the on-site permutation realizes the specified $U$ exactly on code, with its inverse equally local. For diagonal inputs only the permutation is needed. This proves both criteria. We leave the extension to arbitrary coherences at even order and to mixed states outside these ground spaces open.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text under CC BY 4.0. Third-party materials retain their original terms.
