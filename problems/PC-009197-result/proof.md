# Even-dimensional ball systems admit no continuous reversible interaction

**Answer to PC-9197.** No. For every number of wires in the question, the connected gate group acts by products of rotations. No hypothesis of transitivity on joint pure states is needed. We use only product input and measurement tests. The key point is that a zero average of nonnegative second derivatives at fair signs remains zero under *every* bias of those signs.

## Product tests constrain the Lie algebra

Use real coordinates $`W_j=\mathbb R\oplus V_j`, $`V_j=\mathbb R^{d_j}`, and $`p(x)=(1,x)^T`. Local tomography gives tensor coordinates in which a product of binary outcomes is the row $`\bigotimes_j p(y_j)^T` divided by $`2^n`. Indeed the identity and the differences of antipodal outcomes give a local coordinate basis. Products span the ambient space. Write $`e_0=p(0)`.

For any generator $`X`, any unit inputs $`x_j` and any unit outcomes $`y_j` with at least one $`y_i=-x_i`, this product probability on $`\exp(tX)\bigotimes_j p(x_j)` has a minimum at zero. Thus its contractions with $`X,X^2` are respectively zero and nonnegative. These follow from two-sided time evolution. The first derivative constraint and the local tensor decomposition also appear in the [full rotation group treatment](https://arxiv.org/abs/1804.05736).

Contract all slots other than $`i` against arbitrary input and output directions. They span the spaces needed to extract every matrix coefficient on those slots. The remaining local matrix $`M=\begin{pmatrix}a&b^T\\c&D\end{pmatrix}` satisfies $`a+(b-c)^Tx-x^TDx=0` on the sphere. Therefore $`b=c` and the symmetric part of $`D` is $`aI`. Intersecting these subspace conditions on all slots gives a word expansion of $`X` in the letters


```math
I,\qquad A(K)=\begin{pmatrix}0&0\\0&K\end{pmatrix},\quad K^T=-K,\qquad B(u)=\begin{pmatrix}0&u^T\\u&0\end{pmatrix}.
```


Use Frobenius-orthonormal skew matrices and orthonormal vectors as bases for the two variable letters. **Every surviving word contains at least one $`A`.** The all-temporal row of $`X` vanishes by normalization, and words made solely of $`I,B` have independent rows there.

The algebra is a linear subspace invariant under conjugation by each local group. Thus it is preserved by averaging conjugates, taking differences and projecting onto real isotypic components. For the latter, decompose the subspace and its invariant orthogonal complement separately. We can take the closure of any local group.

## Exclusion by averaging the second derivative

Fix slot $`i`. Suppose a generator has only $`B` letters there. More generally allow $`B(u)` with $`u` in a subspace $`L` of dimension $`m\ge2`, together with letters $`A(K)` annihilating $`L`, and no $`I` there. We show its $`B` part vanishes. The first version uses $`L=V_i`.

Set $`x_i` uniform on the unit sphere in $`L`, $`y_i=-x_i`. Elsewhere choose independent uniform unit $`x_j` and $`y_j=\sigma_j x_j` with independent random signs of mean $`s`. Consider the expectation $`P(s)` of the contraction with $`X^2`, omitting the positive power-of-two normalization.

At $`s=0` the averaged input-output outer product at every other slot is $`e_0e_0^T`. But $`X` kills the input with those other slots temporal and slot $`i` equal to $`p(x_i)`. Every word has an $`A`, and every possible location for it kills this input. Thus $`P(0)=0`. For every individual pattern of signs the expectation over directions is nonnegative. Fair signs give positive weight to each pattern, so every such expectation vanishes. Consequently $`P(s)` vanishes identically.

At another site of dimension $`d`, averaging $`p(y)^TEFp(x)` for the two letters in a product of words gives


```math
\begin{aligned}
(I,I)&\longmapsto 1+s,\\
(A(K),A(K'))&\longmapsto -s\,\mathrm{tr}(K^TK')/d,\\
(B(u),B(v))&\longmapsto (1+s/d)\,u^Tv.
\end{aligned}
```


Mixed pairs give zero by the first two spherical moments and skew symmetry. At $`i` either occurrence of $`A` gives zero, and the $`B,B` factor is $`(1-1/m)u^Tv`. Thus $`P` is a sum over words having $`B` at $`i`, each contribution the square of its coefficient times these diagonal factors. If such words occur, let $`r` be their minimum number of other $`A` letters. The coefficient of $`s^r` has strict sign $`(-1)^r`. This contradiction proves the exclusion.

## Which rotations separate the letters?

Use the classification of connected compact groups acting transitively on a real unit sphere in their defining orthogonal action, as listed in [Masanes et al.](https://arxiv.org/abs/1111.4060). A transitive vector representation is irreducible.

* If the group contains $`-I_V`, the odd part under its conjugation isolates precisely the $`B` terms at this site. The exclusion applies. This covers even-dimensional orthogonal rotations $`SO(d)`, unitary, symplectic and extended symplectic groups, $`SU(k)` with even $`k`, and the spin representations of $`\mathrm{Spin}(7)` and $`\mathrm{Spin}(9)`.
* The other even-dimensional case is $`SU(k)` on $`\mathbb C^k` with odd $`k\ge3`. Under the center, complexification of the real vector has weights $`\pm1` modulo $`k`. The skew matrices transform as the exterior square, with weights $`0,\pm2`. For $`k\ge5` the projection onto the pair of weights $`\pm1` isolates $`B`.
* For $`SU(3)` first subtract the center average. This keeps all $`B` and only the complex-antilinear skew matrices among the $`A` letters. Indeed the complex-linear part commutes with the center, and multiplication by a central cube root conjugates the antilinear part by its square. If a vector coefficient is nonzero, take $`v` to be its unit direction and average over the $`SU(2)` fixing $`v`. The chosen coefficient survives, and all vector coefficients now lie in $`L=\mathbb C v`, the real two-dimensional fixed space. Each surviving skew map preserves $`L` by equivariance. A skew operator on this plane is a multiple of its complex structure, so antilinearity forces its restriction to vanish. Apply the plane version of the exclusion. This rules out the exceptional vector copy without trying to separate equivalent representations.

## Pure marginals

If one marginal is a unit vector, the state factors across that site. To see this, measure the other sites along any product of binary settings. The subnormalized conditional vectors at this site have spatial norm bounded by their temporal component, by positivity against every local direction. They sum to the marginal. Extremality of the unit vector forces every nonzero conditional vector to be proportional to that marginal, and zero weight gives the zero vector. Product effects span the remaining dual space, proving factorization.

## Conclusion for an arbitrary number of wires

Every site is even-dimensional, so every $`B` is excluded. Words made of $`I,A` preserve the decomposition by which tensor factors are spatial. On the subspace with only site $`j` spatial, $`X` restricts to a skew matrix $`K_j`. Hence $`\exp(tX)` rotates each marginal autonomously by $`\exp(tK_j)`. For an input product of unit vectors all marginals remain pure. Repeated factorization forces the entire output to be precisely the product of those rotated states. These inputs span the tensor space, so the linear gate itself is the tensor product of the rotations with temporal coordinate fixed. A connected matrix Lie group is generated by its one-parameter subgroups. This completes the proof, including proper transitive groups and arbitrary mixed product inputs.

The conclusion concerns the action on joint states. The proof does not require each effective marginal rotation to have been separately postulated for an isolated system. It covers intermediate composites regardless of the amount of entanglement admitted kinematically.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
