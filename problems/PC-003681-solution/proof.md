# Projector crossing beyond fundamental matter

I give the color matrix under the four-point crossing prescription of [Mehta et al., Secs. 3–4](https://arxiv.org/pdf/2210.07272). The answer includes a dimension formula for orthogonal and symplectic vectors, a discrete orthogonal-polynomial formula for **all** single rows and columns of $`SU(N)`$, and a matrix-unit construction for adjoints with multiplicity. These are color coefficients for the analytic amplitudes. I take the proposed identification with recoupling as input.

Use positive integer affine levels, long roots of length squared two and the unitary WZW fusion category. For $`SO`$ use its vector-generated affine sector. If a global-form choice gauges additional lines, one must use the actual simple objects and resolved fusion spaces in the resulting theory. I display a planar phase convention. Coherent rephasings of source and target states multiply columns and rows. For a specified extra braid compose with its ribbon representation, which need not be a scalar for a general transport.

## 1. Normalization

Let $`X`$ label the particle. Bend the legs of the source $`X X`$ and target $`X\bar X`$ projectors to the same ordered four-point space. I use the adjacent pairing change $`(12)(34)\to(23)(41)`$ for legs $`X,X,\bar X,\bar X`$. Order dual legs by reversing the order in a pair. In either two-particle product, choose isometric embeddings $`v_{ia}:i\to X X`$ or $`i\to X\bar X`$ and use **all** matrix units

```math
P_{iab}=v_{ia}v_{ib}^\dagger .
```

Their squared norms are $`d_i=\dim_q i`$, by closing the trace. Write $`Q_{jcd}`$ for target units and $`e_j=\dim_q j`$. For the unitary overlap $`F`$ of the bent units divided by their norms (the unitary quantum $`6j`$ convention), the crossing of coefficients is

```math
\boxed{\ C_{jcd,iab}=\frac{\langle Q_{jcd},P_{iab}\rangle}{e_j}
  =\sqrt{d_i/e_j}\ F_{jcd,iab}.\ } \tag{1}
```

Thus $`C^\dagger D_t C=D_s`$ for diagonal dimension metrics repeated once per matrix unit. In a multiplicity-free tetrahedral-symbol convention with $`F_{ji}=\sqrt{d_i e_j}\,\{6j\}_{ji}`$, this gives $`C_{ji}=d_i\{6j\}_{ji}`$. Normalized Racah matrices without the square-root conversion generally give different scattering coefficients.

Let $`d=\dim_q X`$. The target vacuum row in the positive trace convention is

```math
C_{0,iab}=d_i\,\delta_{ab}/d .
```

Indeed the target cap-cup projector bends to $`I/d`$ in the source. This fixes a useful convention and tests the direction of the dimension ratio.

## 2. Orthogonal and symplectic vectors

Write $`\sigma=+1`$ for the vector of $`SO(N)`$, $`N\ge5`$, and $`\sigma=-1`$ for the defining representation of $`USp(2N)`$, $`N\ge2`$. At $`k\ge2`$ the order in both channels is vacuum, nontrivial symmetric, nontrivial antisymmetric. Remove the trace in the sector containing the invariant form. Denote the last two dimensions by $`s,a`$. Then

```math
\boxed{
 C=\begin{pmatrix}
 1/d&s/d&a/d\\
 1/d&\sigma-\sigma s/B&-\sigma a/B\\
 1/d&-\sigma s/B&\sigma-\sigma a/B
 \end{pmatrix},\qquad B=d(d-\sigma).} \tag{2}
```

For explicit inputs let $`[m]_t=\sin(mt)/\sin t`$, and put

```math
d(t)=\begin{cases}
 1+[N-1]_t,& SO(N),\quad t=\pi/(k+N-2),\\
 [2N+1]_t-1,& USp(2N),\quad t=\pi/[2(k+N+1)] .
 \end{cases}
```

Writing $`d=d(t)`$ and $`d_2=d(2t)`$, the two numbers are

```math
s=(d^2+d_2-1-\sigma)/2,\qquad
 a=(d^2-d_2-1+\sigma)/2.
```

These follow from evaluating the vector character on the Weyl element $`\exp(2\pi i\rho/(k+h^\vee))`$, then using the ordinary symmetric and exterior square character identities at that element. In particular $`1+s+a=d^2`$. All ordinary summands here lie in the alcove for $`k\ge2`$.

**Derivation.** Identify $`X`$ with its dual by its invariant form. A quarter-turn exchanges $`I`$ and $`E=dP_0`$ in the chosen bending convention. A half-turn dualizes the channels, so fixes these three projectors. The quarter-turn in the orthonormal basis is a unitary involution sending $`e_0=(1,0,0)^T`$ to $`u=(1,\sqrt s,\sqrt a)^T/d`$. It exchanges these two vectors, leaving just one sign on their orthogonal complement.

That sign is $`\sigma`$. At the classical point let $`J`$ be the orthogonal or standard symplectic form. Explicitly bend by $`T_{ijkl}=P_{ij}^{mn}J_{ml}J_{nk}`$. Since $`J^T=\sigma J`$ and $`J^T J=I`$, this sends the identity to $`J_{14}J_{23}`$ and $`E=dP_0`$ to $`\sigma J_{12}J_{34}`$. Cyclic rotation exchanges these two tensors with no residual sign. It sends the third tensor $`J_{13}J_{24}`$ to $`\sigma J_{13}J_{24}`$. Hence its trace, equivalently the complementary eigenvalue, is $`\sigma`$. The sign persists under quantum deformation. For detail, in the three-channel vector algebra one can use $`I,E`$ and the crossing $`G`$, with eigenvalues in our order

```math
(r_0,r_s,r_a)=(v^{1-N},v,-v^{-1})\quad\text{or}\quad
 (-v^{-2N-1},v,-v^{-1}),\qquad v=e^{it}.
```

These are the vector ribbon eigenvalues (see [Tuba and Wenzl](https://arxiv.org/abs/math/0301142) for the three-eigenvalue algebra). The basis is regular all the way from $`t=0`$ since $`r_s\ne r_a`$. The projectors are obtained by subtracting the vacuum part of $`G`$ and solving the remaining two-eigenvalue problem. Turning the crossing gives the inverse crossing up to the self-duality convention, so the turning operation is continuous in this basis. Equivalently these are identities of the generic three-dimensional tangle algebra specialized where all three projectors survive. Its involution trace cannot jump. Hence

```math
F=\sigma I-\sigma\frac{(e_0-\sigma u)(e_0-\sigma u)^T}{1-\sigma/d},
```

and (1) gives (2). This also proves the metric orthogonality directly. A separate algebraic check is $`C(r_0,r_s,r_a)^T=\sigma(r_0^{-1},r_s^{-1},r_a^{-1})^T`$. Substitute $`r_0+s r_s+a r_a=\sigma d/r_0`$ and $`(r_0-r_0^{-1})/(d-\sigma)=-\sigma(v-v^{-1})`$, both immediate from the sine formulas.

As a pseudoreal check, $`USp(4)_2`$ gives $`t=\pi/10`$, $`d=\sqrt5`$, $`d_2=-1`$, $`s=a=2`$. Put $`b=2/(5+\sqrt5)`$. The lower block of (2) is

```math
\begin{pmatrix}-1+b&b\\b&-1+b\end{pmatrix}.
```

Its difference vector has eigenvalue $`-1`$. On the vacuum and the equal combination the two diagonal entries are $`1/\sqrt5`$ and $`-1+2b=-1/\sqrt5`$, as required by the exchange of the vacuum and normalized identity.

At level one the orthogonal vector square has only the vacuum, giving $`(1)`$. The symplectic square has the vacuum and the traceless exterior square. In any such two-channel self-dual case the same exchange of $`e_0,u`$ gives

```math
C=\frac1d\begin{pmatrix}1&d^2-1\\1&-1\end{pmatrix}. \tag{3}
```

Here the missing highest weights lie on the first shifted affine wall. For $`USp(2)`$ use the $`SU(2)`$ doublet. For the $`SO(3)`$ vector use spin one in the corresponding $`SU(2)`$ affine normalization. For $`SO(4)`$ in the product affine description take the Kronecker product for the two doublets, since the two summands of the two-form sector must be distinguished.

## 3. All symmetric and exterior powers of the $`SU(N)`$ fundamental

The following finite formula uses only quantum dimensions and simple trigonometric nodes. It avoids singular factorial expressions at small levels. Higher symmetric quantum Racah coefficients have been studied extensively, for example by [Nawata, Ramadevi and Zodinmawia](https://arxiv.org/abs/1302.5143) and [Mironov, Morozov and Sleptsov](https://arxiv.org/abs/1709.02290). Here the formula follows from the support of a fundamental Wilson loop in the crossed pairing.

Let $`L=k+N`$, $`[b]=\sin(\pi b/L)/\sin(\pi/L)`$, and $`X=S^r V`$ or $`\Lambda^r V`$ for fundamental $`V`$. Write $`\omega_i`$ for fundamental weights, $`\theta=\omega_1+\omega_{N-1}`$ for the highest root, and let partitions denote row lengths, with determinant columns immaterial. Use the following source and target labels for $`0\le i,j\le m`$.

| Matter | $`m`$ | Source $`A_i`$ | Target $`B_j`$ |
|---|---|---|---|
| $`S^r V`$, $`1\le r\le k`$ | $`\min(r,k-r)`$ | $`(r+i,r-i)`$ | $`j\theta`$ |
| $`\Lambda^r V`$, $`1\le r<N`$, $`k\ge2`$ | $`\min(r,N-r)`$ | $`(2^{r-i},1^{2i})`$ | $`\omega_j+\omega_{N-j}`$ for $`j>0`$, vacuum for $`j=0`$ |

These products are multiplicity free. For a single row with $`2r\le k`$ or a single column with $`k\ge2`$, the ordinary Pieri decompositions fit in the alcove. For $`2r>k`$ use $`S^r V=J(S^{k-r}V)^*`$ where $`J=k\omega_1`$ is the simple current cycling the affine labels forward. Dualizing and cycling twice gives exactly the indicated source weights. The target currents cancel. At $`k=1`$ exterior powers are simple currents so there is a single coefficient, one up to phase.

Compute $`d_i=\dim_q A_i`$ and $`e_j=\dim_q B_j`$ by

```math
\dim_q\lambda=\prod_{a<b\le N}\frac{[\lambda_a-\lambda_b+b-a]}{[b-a]}.
```

Define nodes $`z_i=[i][i+1]`$. Take the orthonormal polynomials $`p_j`$ of degrees $`j=0,\ldots,m`$ with positive leading coefficients for the measure $`\sum_i d_i\delta_{z_i}`$. The answer, up to row phases, is

```math
\boxed{ C_{ji}=\frac{d_i}{\sqrt{e_j}}p_j(z_i). } \tag{4}
```

This specifies every entry by finite sums and ratios. Explicitly, put $`\mu_b=\sum_i d_i z_i^b`$. The monic degree-$`j`$ polynomial has coefficients $`c_j=1`$ with $`c_0,\ldots,c_{j-1}`$ obtained from $`\sum_{b<j}\mu_{a+b}c_b=-\mu_{a+j}`$ for $`0\le a<j`$. Divide by the positive square root of $`\sum_{a,b=0}^j c_a c_b\mu_{a+b}`$. All leading moment matrices are positive definite.

**Proof.** Insert a closed fundamental Wilson loop around the pair $`(12)`$ in the source identity diagram. It acts on $`A_i`$ by the Hopf-link ratio $`S_{V A_i}/S_{0 A_i}`$ of the modular matrix. Indeed the linked trace divided by the open-channel dimension gives this scalar. The WZW Weyl character formula gives the eigenvalue, up to complex conjugation for the other orientation,

```math
\sum_{a=1}^N w^{\lambda_a-|\lambda|/N+(N+1)/2-a},\qquad w=e^{2\pi i/L}.
```

For a single row product the first two summands contain all the $`i`$ dependence, proportional after addition to $`\cos((2i+1)\pi/L)`$. For the column product, the exponents $`\lambda_a-a`$ are all integers from $`-N`$ to $`1`$ except $`1-r+i`$ and $`-r-i`$. Their missing pair gives the same cosine with a different constant factor. Thus in both cases the eigenvalue is a nonconstant affine function of $`z_i`$ by the cosine difference identity. The nodes are distinct since $`2m+1<L`$.

What happens after re-pairing? Cut the four-point disk between $`(23)`$ and $`(41)`$. The source identity connects 2 to 3 and 1 to 4. Only the added loop crosses the cut, in one fundamental and one dual strand. With $`b`$ parallel copies the intermediate charge must therefore occur in $`(V\otimes\bar V)^{\otimes b}`$. No $`B_j`$ with $`j>b`$ occurs. In fact the highest weight is bounded in dominance order by $`b\theta`$. For $`j\theta`$ this requires $`j\le b`$. For $`\omega_j+\omega_{N-j}`$ use zero-sum weight coordinates, with $`j`$ entries $`+1`$, $`j`$ entries $`-1`$ and the rest zero. Its largest $`j`$ entries sum to $`j`$, compared with $`b`$ for $`b\theta`$. Fusion cannot introduce a channel absent from ordinary tensor product.

Consequently source coefficient vectors $`(z_i^b)_i`$ cross into rows $`0,\ldots,b`$. By distinctness these vectors through degree $`b`$ span dimension $`b+1`$. Their images therefore exhaust those rows. Orthogonalizing this nested sequence in the source metric $`\sum_i d_i|f_i|^2`$ gives exactly the inverse images of the individual normalized target units, up to phase. This proves (4), including all allowed level truncations. In the limit $`k\to\infty`$ the measure has ordinary dimensions and nodes $`i(i+1)`$, recovering classical crossing by continuity.

**Analytic checks.** For $`S^1 V`$ reorder columns to symmetric, antisymmetric. The two nodes give the rows

```math
([N+1]/[2], [N-1]/[2]),\qquad (1/[2],-1/[2])
```

for $`k\ge2`$ using $`[N]^2-1=[N+1][N-1]`$. For a higher check $`\Lambda^2 V`$ of $`SU(4)_4`$ is the $`SO(6)`$ vector. Here $`d=2+\sqrt2`$, $`a=3+2\sqrt2`$ and $`s=2+2\sqrt2`$. The columns in (4) are symmetric traceless, antisymmetric, vacuum. After dividing the antisymmetric row of (2) by its column dimensions, its values are

```math
-1/B,\quad 1/a-1/B,\quad 1/d .
```

The last-minus-first difference divided by the middle-minus-first difference is $`a/(d-1)=1+\sqrt2=[3]`$, precisely the spacing ratio of $`0,[2],[2][3]`$. Thus this row is the required degree-one polynomial. The vacuum and metric orthogonality fix the other two rows up to sign. This checks the two distinct derivations on a three-channel finite-level example.

## 4. Adjoint and multiplicity

For an adjoint one must in general keep a pair of vertex indices. For a concrete example, $`SU(3)_k`$ adjoint matter for $`k\ge4`$ has

```math
8\otimes 8=1\oplus 8^{\oplus2}\oplus 10\oplus\overline{10}\oplus 27 .
```

There are **eight** rows and columns, including four units of the adjoint block. At $`k=3`$ the $`27`$ is on the shifted affine wall, leaving seven. In order $`1,8_{11},8_{12},8_{21},8_{22},10,\overline{10}`$ the level-three vacuum row is $`(1,3,0,0,3,1,1)/3`$. The two zeros are enforced by the trace. In particular the norm test on that row is $`1/9+2/3+2/9=1`$ in the inverse source metric. A rotation of the two adjoint embeddings preserves every dimension while mixing the four units by conjugation. Even the choice of basis therefore requires information beyond dimensions. At $`k=2`$ the two tens drop and the reflected $`27`$ cancels one $`8`$, giving (3) with $`d=(1+\sqrt5)/2`$.

For completeness the following finite construction evaluates **all** adjoint entries in (1) without a library of multiplicity $`6j`$ symbols. It uses the [Jones–Wenzl path representation, Sec. 2 of Freedman, Larsen and Wang](https://arxiv.org/pdf/math/0103200). Take $`N\ge3`$, $`k\ge2`$.

1. Use $`N`$ fundamental strands per adjoint. In them use the idempotent $`p=A_{N-1}\otimes I-A_N`$, with $`A_b`$ the quantum antisymmetrizer. This is the adjoint because $`\Lambda^{N-1}V\otimes V=1\oplus\mathrm{Adj}`$. Each $`A_b`$ is the orthogonal projector onto the joint $`-v^{-1}`$ eigenspace of the internal Hecke generators, now $`v=e^{i\pi/L}`$.
2. For $`2N`$ and $`4N`$ strands use paths adding one box at a time to at most $`N`$ rows, always with first-minus-last row length at most $`k`$ (pad with zeros). In a fixed final shape use orthonormal path vectors. For adjacent steps let $`c`$ be the second box content minus the first, with content column minus row. The generator has diagonal $`v^c/[c]`$ and off-diagonal $`\sqrt{1-1/[c]^2}`$ to the swapped path if admissible. Omit the off-diagonal otherwise. These are the seminormal matrices with braid eigenvalues $`v,-v^{-1}`$.
3. For each $`2N`$-box final shape $`i`$, choose an orthonormal basis $`f_{ia}`$ of the image of $`p\otimes p`$. Form $`T_{iab}=f_{ia}f_{ib}^\dagger`$ on that shape and zero elsewhere. On $`4N`$ paths lift these units by acting on the first $`2N`$ steps, leaving their common suffix untouched. This works because the suffix depends on the intermediate shape only.
4. Restrict $`4N`$ paths to the rectangle $`(4^N)`$ and the image of $`p^{\otimes4}`$. This is the invariant space. Let $`R`$ be the cyclic braid moving a whole bundle past the other three, for example the $`N`$th power of the elementary cyclic braid on $`4N`$ strands. On invariants it gives the planar cyclic change up to a common scalar because the other three bundles fuse to the dual adjoint, so moving past them is the same as moving past a single dual in the vacuum channel.
5. Choose a vector of norm $`d`$ on the line with the first two bundles fusing to vacuum. Rotate it by $`R`$ to obtain $`\Omega`$ with bundles 2 and 3 fusing to vacuum. This is the bent identity on the first two bundles, up to phase. Form columns $`U_{iab}=T_{iab}\Omega`$. Closing the two cups gives $`U^\dagger U=D_s`$. The required matrix is

```math
C=D_s^{-1}(RU)^\dagger U
```

with the common phase set by $`C_{00}=1/d`$. Indeed the columns of $`RU`$ are the adjacent pairing of precisely the same units. Reversing the cyclic direction chooses the other pairing convention.

This provides a finite algebraic matrix even when the adjoint occurs more than once. Changes of vertex basis are ordinary unitary changes in (1). There is no basis-independent prescription replacing each classical integer separately. For the vectors the entire answer reduces to dimensions and the real or pseudoreal sign. For a row or column it reduces to dimensions and the quantum character nodes, equivalently a quantum Racah transform. With multiplicities it is the matrix of quantum $`6j`$ symbols with the dimension factors in (1) that replaces the scalar rule.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
