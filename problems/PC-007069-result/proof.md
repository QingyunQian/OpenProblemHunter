# Two unequal balls cannot interact continuously

**Answer to PC-7069.** No such composite and group exist. In fact even joint pure-state transitivity can be dropped. The argument works for intermediate composites, without inferring anything about their automorphisms from automorphisms of the maximal composite.

## Product tests constrain the Lie algebra

Use real coordinates $`W_j=\mathbb R\oplus V_j`$, $`V_j=\mathbb R^{d_j}`$, and $`p(x)=(1,x)^T`$. Local tomography gives tensor coordinates in which a product of binary outcomes is the row $`\bigotimes_j p(y_j)^T`$ divided by $`2^n`$. Indeed the identity and the differences of antipodal outcomes give a local coordinate basis. Products span the ambient space. Write $`e_0=p(0)`$.

For any generator $`X`$, any unit inputs $`x_j`$ and any unit outcomes $`y_j`$ with at least one $`y_i=-x_i`$, this product probability on $`\exp(tX)\bigotimes_j p(x_j)`$ has a minimum at zero. Thus its contractions with $`X,X^2`$ are respectively zero and nonnegative. These follow from two-sided time evolution. The first derivative constraint and the local tensor decomposition also appear in the [full rotation group treatment](https://arxiv.org/abs/1804.05736).

Contract all slots other than $`i`$ against arbitrary input and output directions. They span the spaces needed to extract every matrix coefficient on those slots. The remaining local matrix $`M=\begin{pmatrix}a&b^T\\c&D\end{pmatrix}`$ satisfies $`a+(b-c)^Tx-x^TDx=0`$ on the sphere. Therefore $`b=c`$ and the symmetric part of $`D`$ is $`aI`$. Intersecting these subspace conditions on all slots gives a word expansion of $`X`$ in the letters


```math
I,\qquad A(K)=\begin{pmatrix}0&0\\0&K\end{pmatrix},\quad K^T=-K,\qquad B(u)=\begin{pmatrix}0&u^T\\u&0\end{pmatrix}.
```


Use Frobenius-orthonormal skew matrices and orthonormal vectors as bases for the two variable letters. **Every surviving word contains at least one $`A`$.** The all-temporal row of $`X`$ vanishes by normalization, and words made solely of $`I,B`$ have independent rows there.

The algebra is a linear subspace invariant under conjugation by each local group. Thus it is preserved by averaging conjugates, taking differences and projecting onto real isotypic components. For the latter, decompose the subspace and its invariant orthogonal complement separately. We can take the closure of any local group.

## Exclusion by averaging the second derivative

Fix slot $`i`$. Suppose a generator has only $`B`$ letters there. More generally allow $`B(u)`$ with $`u`$ in a subspace $`L`$ of dimension $`m\ge2`$, together with letters $`A(K)`$ annihilating $`L`$, and no $`I`$ there. We show its $`B`$ part vanishes. The first version uses $`L=V_i`$.

Set $`x_i`$ uniform on the unit sphere in $`L`$, $`y_i=-x_i`$. Elsewhere choose independent uniform unit $`x_j`$ and $`y_j=\sigma_j x_j`$ with independent random signs of mean $`s`$. Consider the expectation $`P(s)`$ of the contraction with $`X^2`$, omitting the positive power-of-two normalization.

At $`s=0`$ the averaged input-output outer product at every other slot is $`e_0e_0^T`$. But $`X`$ kills the input with those other slots temporal and slot $`i`$ equal to $`p(x_i)`$. Every word has an $`A`$, and every possible location for it kills this input. Thus $`P(0)=0`$. For every individual pattern of signs the expectation over directions is nonnegative. Fair signs give positive weight to each pattern, so every such expectation vanishes. Consequently $`P(s)`$ vanishes identically.

At another site of dimension $`d`$, averaging $`p(y)^TEFp(x)`$ for the two letters in a product of words gives


```math
\begin{aligned}
(I,I)&\longmapsto 1+s,\\
(A(K),A(K'))&\longmapsto -s\,\mathrm{tr}(K^TK')/d,\\
(B(u),B(v))&\longmapsto (1+s/d)\,u^Tv.
\end{aligned}
```


Mixed pairs give zero by the first two spherical moments and skew symmetry. At $`i`$ either occurrence of $`A`$ gives zero, and the $`B,B`$ factor is $`(1-1/m)u^Tv`$. Thus $`P`$ is a sum over words having $`B`$ at $`i`$, each contribution the square of its coefficient times these diagonal factors. If such words occur, let $`r`$ be their minimum number of other $`A`$ letters. The coefficient of $`s^r`$ has strict sign $`(-1)^r`$. This contradiction proves the exclusion.

## Which rotations separate the letters?

Use the classification of connected compact groups acting transitively on a real unit sphere in their defining orthogonal action, as listed in [Masanes et al.](https://arxiv.org/abs/1111.4060). A transitive vector representation is irreducible.

* If the group contains $`-I_V`$, the odd part under its conjugation isolates precisely the $`B`$ terms at this site. The exclusion applies. This covers even-dimensional orthogonal rotations $`SO(d)`$, unitary, symplectic and extended symplectic groups, $`SU(k)`$ with even $`k`$, and the spin representations of $`\mathrm{Spin}(7)`$ and $`\mathrm{Spin}(9)`$.
* The other even-dimensional case is $`SU(k)`$ on $`\mathbb C^k`$ with odd $`k\ge3`$. Under the center, complexification of the real vector has weights $`\pm1`$ modulo $`k`$. The skew matrices transform as the exterior square, with weights $`0,\pm2`$. For $`k\ge5`$ the projection onto the pair of weights $`\pm1`$ isolates $`B`$.
* For $`SU(3)`$ first subtract the center average. This keeps all $`B`$ and only the complex-antilinear skew matrices among the $`A`$ letters. Indeed the complex-linear part commutes with the center, and multiplication by a central cube root conjugates the antilinear part by its square. If a vector coefficient is nonzero, take $`v`$ to be its unit direction and average over the $`SU(2)`$ fixing $`v`$. The chosen coefficient survives, and all vector coefficients now lie in $`L=\mathbb C v`$, the real two-dimensional fixed space. Each surviving skew map preserves $`L`$ by equivariance. A skew operator on this plane is a multiple of its complex structure, so antilinearity forces its restriction to vanish. Apply the plane version of the exclusion. This rules out the exceptional vector copy without trying to separate equivalent representations.

* In odd dimension the list is $`SO(d)`$ and, for $`d=7`$, compact $`G_2`$. For $`SO(d)`$ with odd $`d\ge5`$, no vector copy lies in the skew matrices. An equivariant map from vectors to skew matrices at a unit vector would have to be fixed by $`SO(d-1)`$, which has neither a fixed vector nor an invariant skew matrix on its standard space. Projection onto the vector type isolates $`B`$ and excludes it as before.

## Pure marginals

If one marginal is a unit vector, the state factors across that site. To see this, measure the other sites along any product of binary settings. The subnormalized conditional vectors at this site have spatial norm bounded by their temporal component, by positivity against every local direction. They sum to the marginal. Extremality of the unit vector forces every nonzero conditional vector to be proportional to that marginal, and zero weight gives the zero vector. Product effects span the remaining dual space, proving factorization.

## One excluded site suffices

Assume the first site has no $`B`$ letter in any generator. The time row on that site kills $`A`$ and retains only the identity. Consequently the **second** marginal evolves autonomously by a rotation $`R_t`$. The time row at the second site need not kill $`B`$, so the analogous assertion for the first site requires proof.

Fix a first-site input $`a`$ and a time. Write the first output marginal on product inputs as $`f_a(b)=d_a+L_ab`$, suppressing the trace coordinate. It is affine in the second input. The correlation matrix $`C_a(b)`$ is also affine in $`b`$. For unit $`b`$ the second marginal is pure. The pure-marginal lemma gives

```math
C_a(b)=f_a(b)(R_tb)^T.
```

Average at $`b`$ and $`-b`$. Then

```math
C_a(0)=(L_ab)(R_tb)^T\quad\text{for every unit }b.
```

Every row of the fixed left side is parallel to each of two orthogonal directions $`R_tb_1,R_tb_2`$. It is zero. Hence $`L_ab=0`$ on the sphere and $`L_a=0`$. This proves independence of the first marginal from the other input. Affinity now extends $`C_a(b)=d_a(R_tb)^T`$ from the sphere to the whole ball. This proof works for every $`a`$, including mixed inputs.

The affine map $`a\mapsto d_a`$ takes the ball onto itself since the inverse flow has the same product form. It fixes the center by uniqueness of the center of symmetry and thus is orthogonal, with positive determinant along the continuous flow. Products span the tensor space. Exponentials generate the connected group, and the same argument applies with the sites exchanged.

## The only remaining unequal pair

We are left with $`SO(3)`$ and $`G_2`$ on dimensions 3 and 7. Use $`C_d(u)=A(K_u)`$ where $`K_uz=u\times z`$ is the ordinary or imaginary-octonion cross product. For background on the latter realization see [Baez](https://math.ucr.edu/home/baez/octonions/node14.html). The skew spaces are respectively a single vector copy, and a vector copy plus the 14-dimensional adjoint. Indeed $`u\mapsto K_u`$ is equivariant and injective (on the orthogonal complement of a unit $`u`$ it squares to $`-I`$ by alternativity). The compact simple Lie algebra of $`G_2`$ itself gives an irreducible 14-dimensional submodule of the skew matrices. These disjoint modules exhaust dimension 21.

First remove all $`A\otimes A`$ terms. Average an inner product over the compact joint group. Under the independent local groups the four sectors (scalar, two singles, correlations) are pairwise inequivalent irreducibles of real type. In fact each vector representation is real irreducible of odd dimension, so its commutant is real scalar by real Schur theory, and the tensor product for independent groups has the same property by taking commutants successively. The invariant metric is therefore a scalar on each sector and has no cross terms. In particular the diagonal correlation block of any generator is skew in ordinary coordinates. Its $`A\otimes A`$ contribution is symmetric, whereas local rotations are skew and terms containing $`B`$ have zero diagonal block. Therefore the entire $`A\otimes A`$ component vanishes by independence on the correlation space.

If a $`B`$ on site 7 occurs, project onto the joint vector-by-vector type. This keeps that nonzero $`A\otimes B`$ component, since all skew matrices on site 3 are vector type. The only possible letters after projection are now $`C_3\otimes B`$ and $`B\otimes C_7`$. Inside these two copies the Lie algebra must contain a full irreducible copy with nonzero first projection. Schur's lemma then gives fixed real $`a\ne0,b`$ with


```math
X(u,v)=a C_3(u)\otimes B(v)+b B(u)\otimes C_7(v)
```


in the algebra for **all** vectors $`u,v`$. Here the first factor always has dimension $`1+3`$.

Take $`u`$ unit and form $`[X(u,v),X(u,w)]`$. The mixed terms vanish because $`B(u)C_3(u)=C_3(u)B(u)=0`$. Since $`C_3(u)^2=B(u)^2-I`$, the result is


```math
B(u)^2\otimes\left(a^2[B(v),B(w)]+b^2[C_7(v),C_7(w)]\right)
-a^2 I\otimes[B(v),B(w)].
```


The first-site matrix $`B(u)^2=\mathrm{diag}(1,uu^T)`$ lies outside the allowed local span. Closure under brackets forces the entire parenthesis to vanish. Set $`v=i,w=j`$ in a quaternion subalgebra and take the imaginary unit $`\ell`$ in its orthogonal complement. The first bracket kills $`\ell`$. The second sends it to $`-2k\ell`$ in the convention


```math
(p+q\ell)(r+s\ell)=(pr-\bar s q)+(sp+q\bar r)\ell.
```


Indeed $`i(j\ell)=(ji)\ell`$ and $`j(i\ell)=(ij)\ell`$. Thus $`b=0`$, and the nonzero first bracket on the $`i,j`$ plane forces $`a=0`$, impossible. Site 7 is excluded and the one-site argument finishes the proof.

The even-site exclusion is shared with the companion argument for PC-9197. The reduction to one site and the unequal exceptional pair above are specific to this problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


## Revision of 25 December 2026

The corrected proof uses the second marginal when the first slot has no mixing letter. Antipodal input pairs then prove independence of the other marginal and extend factorization to mixed products.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
