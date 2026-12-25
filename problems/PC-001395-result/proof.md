# No connected interactions for any number of seven-balls with local G2 symmetry

Every connected reversible transformation in the stated representation is a product. The argument works for every finite number of factors, without assuming the full rotation group or an axiom on subspaces.

A commutator varied at one site separates all multiplicity patterns on the other sites. In the vector sector an interaction would require two nonproportional octonionic and ordinary rotation brackets to be proportional.

## The tangent space and its parity

Write $`E=\mathbb R e_0\oplus V`$, with $`V`$ the imaginary octonions. The gate group is compact. A basis can be chosen from product states, whose images under every gate and inverse stay in the compact state body. Hence all matrices and inverses are bounded, and closedness gives compactness.

For a generator $`X`$, test $`\exp(tX)`$ on product states with one local input $`(1,x)`$ and effect proportional to $`(1,-x)`$, $`|x|=1`$. The probability has a minimum at zero. As states and effects elsewhere independently span, every matrix slice at this site satisfies

```math
(1,-x)^T M(1,x)=0 .
```

Here both displayed vectors are interpreted as columns before transposition. Odd and even parts in $`x`$ give the local space

```math
L=\mathbb R I\oplus\mathfrak{so}(V)\oplus B(V),\qquad B(u)=e_0u^T+ue_0^T ,
```

with rotations extended by zero. Intersecting these tensor restrictions gives $`X\in L^{\otimes n}`$.

Average the Euclidean metric over the group. On each sector $`E_S`$ with vector factors exactly at $`S`$ it has weight $`w_S>0`$, without cross terms, by independent local actions and absolute irreducibility. Recall that the compact simple group $`G_2`$ acts transitively on the imaginary unit sphere (extend a unit to a Cayley basis), so its real seven is irreducible and of real type by odd dimension.

Expand in local bases of the three summands of $`L`$. Only terms with an odd number of rotations occur. Indeed on a block from $`E_T`$ to $`E_S`$ the boosts must be exactly on the symmetric difference. Rotations can occur only on $`S\cap T`$, where the identity and skew matrices are linearly independent subspaces. With fixed rotation locations the block of $`X^T`$ is that of $`X`$ times the parity sign. Thus the even piece satisfies $`(w_S+w_T)X^{\rm even}_{ST}=0`$ by infinitesimal metric invariance. This kills every even block, hence the entire even piece.

## Equivalent copies cannot support an interaction

Under local conjugation the skew part splits as the adjoint fourteen and $`A(V)`$, where $`A(u)x=u\times x=\operatorname{Im}(ux)`$ on $`V`$. Indeed these are invariant irreducibles of distinct dimensions summing to 21, with the adjoint absolutely irreducible by simplicity of the complexified Lie algebra. The Lie algebra of gates is invariant under the product group. Suppose it contains a component nontrivial on at least two sites. Complete reducibility and Schur's lemma give an included irreducible copy, with disjoint sets $`D,J`$ of adjoint and vector sites. Its elements include, for arbitrary independent $`D_i\in\mathfrak g_2`$ and unit $`u_j`$,

```math
X=\bigotimes_{i\in D}D_i\otimes
 \sum_{S\subseteq J} c_S\bigotimes_{j\in J} C_j(S),\quad
 C_j(S)=\begin{cases} A(u_j)&j\in S,\\ B(u_j)&j\notin S .\end{cases}
```

Unused sites carry identity. In detail the outer tensor product is absolutely irreducible, and each embedding into a specified pattern is a scalar multiple of the displayed one. The same real coefficients work for all inputs, some nonzero, with $`|D|+|S|`$ odd.

Take the bracket of two such elements changing only one active site $`i`$. At every other vector site

```math
AB=BA=0,\qquad A^2=-P_{V\cap u^\perp},\quad B^2=P_{\operatorname{span}(e_0,u)} .
```

These follow by alternativity. Cross terms between patterns vanish since agreement away from $`i`$ forces agreement at $`i`$ by parity. Every surviving term is the local bracket times $`c_S^2`$ and the squares elsewhere. At every other site the slice is symmetric and block diagonal, hence must be a multiple of identity by $`L`$. Thus the whole bracket has form $`K_i\otimes I_{\ne i}`$.

If there is an adjoint site, choose $`i`$ different from one such site. That other site's square kills $`e_0`$, forcing the bracket to vanish. But choose all unchanged adjoint matrices nonzero, and vary the changed site by noncommuting adjoint elements or by the two imaginary units below. Distinct patterns away from $`i`$ have orthogonal nonzero projector supports on the vector sites, so at least one nonzero term survives. This is a contradiction.

With only vector sites, fix any active $`i`$. The complementary projectors on each other active site give every binary pattern a nonempty block. On each block $`K_i`$ must equal the signed squared coefficient times either $`[A(u),A(v)]`$ or $`[B(u),B(v)]`$, with zero for missing patterns. Choose quaternionic units $`u=i_{\mathbb H},v=j_{\mathbb H}`$ and an orthogonal Cayley unit $`\ell`$. The second bracket is $`uv^T-vu^T`$, nonzero and killing $`\ell`$. The first sends $`\ell`$ to $`-2k_{\mathbb H}\ell`$ since $`a(b\ell)=(ba)\ell`$ for quaternions. Consequently some nonzero coefficient forces $`K_i\ne0`$, hence all blocks must occur. Flipping any one other pattern bit changes the required local type by parity, contradicting nonproportionality.

Only single-site rotations remain. Their exponentials are products and generate the connected group. No such transformation can take a product state outside the product locus.

## Context and sources

The tangent restriction is the product-positivity method of the ball circuit and bipartite papers. I address the exceptional local subgroup at arbitrary arity by retaining *both* equivalent seven-dimensional summands and testing their Lie brackets. For octonion conventions see Baez. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1395) · [arXiv 1804.05736](https://arxiv.org/abs/1804.05736) · [arXiv 1111.4060](https://arxiv.org/abs/1111.4060) · [arXiv math/0105155](https://arxiv.org/abs/math/0105155)


## Revision of 25 December 2026

The new derivation spells out why each projector block selects a single multiplicity, including a changed adjoint site.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
