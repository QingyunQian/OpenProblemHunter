# An explicit intertwiner and independent rotations for neutral Myers–Perry gravitational modes

In a circle reduction along the Hopf fibre, m = 0 selects the fields independent of that coordinate. The fibre metric gives the radius scalar, the mixed metric the Kaluza–Klein vector and the horizontal metric the four-dimensional graviton. Their physical bulk towers correspond by spherical spin and weight. In the notation of the cited paper the geometric j is our κ, its h is our Δ₊, and the spin k before recoupling in the global-supercharge description is our orbital j = h − 1. At fixed κ ≥ 2 this gives h = κ − 1 through κ + 3 with multiplicity 2κ + 1 each, at κ = 1 just h = 2, 3, 4 and at κ = 0 just h = 3. This identifies the representations. No identification of gauge-dependent field components or boundary modes is required.

[Black Hole Spectroscopy and AdS₂ Holography](https://arxiv.org/pdf/1811.01288), Secs. 3.4 and 6.2, already derives the KK spectrum and explains its spin-two tensor product through global supercharges. Here the maps act directly on gravitational master amplitudes and require no supersymmetry generators. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9019#issuecomment-8103127989).

There is a rotation symmetry of the **reduced linear equations**. In a moving polarization basis the angular operator is a coupled-spin Casimir on a zero-weight space. In a fixed polarization basis it becomes the ordinary unit-sphere scalar Laplacian with five components. The geometric base rotation acts diagonally on orbital and polarization indices. The equations allow those rotations independently.

The construction below uses the angular matrix before diagonalizing it. In particular the polarization symmetry is obtained without assuming the five eigenvalues.

## The gravitational input

Use the variables of [Durkee and Reall, Eqs. (3.9)–(3.14), (3.22), (B.39) and (B.58)](https://arxiv.org/pdf/1012.4805). For $`m=0`$, $`N=1`$ and zero cosmological constant put

```math
K=\kappa(\kappa+1),\quad r=\sqrt{\lambda^S_{\kappa,0}}=2\sqrt K,\quad
L^2/r_+^2=1/4,\quad B^2/r_+^2=2,\quad L^2/E^2=1/2,\quad
\xi=(-1+i)/(2\sqrt 2).
```

Here $`r`$ is only a harmonic normalization. At fixed base magnetic label $`M`$, order the components as

```math
(h^{--},g^-,f,g^+,h^{++})\quad\longleftrightarrow\quad q=-2,-1,0,1,2 .
```

These are the two horizontal helicity-two parts, the mixed parts, and the scalar part of a traceless symmetric tensor, arranged in helicity order. The trace-free $`(1,1)`$ tensor is absent on $`\mathbb{CP}^1`$. Only $`|q|\le\min(2,\kappa)`$ occur. This also follows by decomposing each helicity line over $`S^2=SO(3)/SO(2)`$ into rotation matrix elements with fixed right weight. Thus there are no additional neutral vector or tensor families missing from this basis.

Write $`A`$ for the dimensionless angular matrix. Substitution in (B.58) gives

```math
A_{qq}=K+6-2q^2 .
```

For example the common shift is $`K-2`$, with additional diagonal terms $`8,6,0`$ for $`|q|=0,1,2`$. The only off-diagonal pairs, in the ordering $`(A_{q,q+1},A_{q+1,q})`$, are

```math
\begin{array}{c|cc}
q& A_{q,q+1}& A_{q+1,q}\\ \hline
-2&4\bar\xi r &(r^2-8)\xi/r\\
-1&3\bar\xi r &2\xi r\\
0&2\bar\xi r &3\xi r\\
1&(r^2-8)\bar\xi/r&4\xi r
\end{array}
```

Delete absent helicities **before** using the table. The $`\kappa=0`$ block just has diagonal 6. Interchanging the two helicity conventions conjugates the coefficients.

The crucial invariant under changes of normalization is the product across an edge. Since $`|\xi|^2=1/4`$, it is

```math
A_{q,q+1}A_{q+1,q}=(K-q(q+1))(6-q(q+1))=:b_q^2 .
```

Every retained edge has $`b_q>0`$. Set $`d_0=1`$ and determine both sides recursively by $`d_{q+1}/d_q=A_{q,q+1}/b_q`$. In coefficients $`c_q=d_q a_q`$ for the original amplitudes $`a_q`$, the matrix has both off-diagonals $`b_q`$. This fixes the map on the actual gravitational components, including relative phases.

## The algebra fixing the weights

Take spins $`\kappa`$ and 2 with generators $`\mathbf J,\mathbf S`$. Use the orthonormal product vectors

```math
|\kappa,-q\rangle\otimes|2,q\rangle
```

of total magnetic weight zero. Their count and range coincide with the retained components. The diagonal of $`(\mathbf J+\mathbf S)^2`$ on these vectors is $`K+6-2q^2`$, and $`J_-S_+`$ gives precisely $`b_q`$ from the ladder coefficients. The opposite ladder gives the transposed edge. This proves an operator identity including the low harmonics.

Spin addition gives one copy of each spin $`j=|\kappa-2|,\ldots,\kappa+2`$. For instance this follows directly by multiplying the two Laurent characters $`\sum_{m=-l}^{l}z^m`$ and peeling off the longest string of weights successively. Every such integer spin contains exactly one weight-zero vector. Therefore

```math
\lambda=j(j+1),\qquad \Delta_+=j+1.
```

The exceptional weights are 3 alone at $`\kappa=0`$ and $`2,3,4`$ at $`\kappa=1`$. The two-site spin identity explains the whole sequence at once. The full coupled-spin ladders do not themselves preserve the weight-zero subspace. To see a true symmetry of the mode equations we must restore the base label $`M`$.

## The independent rotations acting on modes

Let $`D^l_{mn}(g)=\langle l,m|g|l,n\rangle`$ be ordinary rotation matrices and $`n=g\hat z`$ a point on the unit sphere. With normalized invariant measure on the sphere define the following explicit transform $`U`$ to a spin-two-valued function:

```math
(Ua)_b(n)=
\sum_{\kappa,M,q}
\sqrt{2\kappa+1}\, d_q a_{\kappa M q}
\,D^\kappa_{M,-q}(g)\,D^2_{bq}(g),
\qquad b=-2,\ldots,2 .
```

Use a base harmonic convention with functions $`D^\kappa_{M0}`$, changing the magnetic basis if necessary. The right phases from rotations about $`\hat z`$ cancel. The transform is invertible. Multiply the vector at $`g\hat z`$ by $`D^2(g)^{-1}`$ and project each $`q`$ onto the orthogonal functions $`\sqrt{2\kappa+1}\,D^\kappa_{M,-q}`$ with the required right phase, then divide by $`d_q`$. Completeness follows from the rotation matrix expansion on $`SO(3)`$ with that right weight. Equivalently these are ordinary spin-weighted spherical harmonics. The construction already works on finite harmonic sums, and the normalizing ratios have at most polynomial growth with polynomially bounded inverses on retained modes.

On the product of the two matrix elements the right rotation Casimir acts on the column pair $`(-q,q)`$ by exactly the coupled matrix just derived. On right-invariant functions of $`g\hat z`$ the same Casimir is $`-\Delta_{S^2}`$ (unit radius), since it equals the left Casimir and kills the vertical derivative. Thus

```math
U A U^{-1}=-\Delta_{S^2}\otimes I_5 .
```

Consequently independent rotations $`R,P\in SO(3)`$ act on gravitational amplitudes by transforming to $`F=Ua`$, applying

```math
F(n)\longmapsto D^2(P)F(R^{-1}n),
```

and transforming back. These commute with the angular operator. For $`P=R`$ the factor $`D^2(P)`$ cancels the left rotation of the moving frame, leaving the geometric rotation of $`M`$. For independent $`P`$ the action in general mixes several $`\kappa`$ at common $`j`$. For example the constant vector fields in this description form the five $`j=0`$ modes, all at $`\kappa=2`$, with the ordinary spin-two action on polarizations. For $`j=1`$ the orbital triplet times those five polarizations decomposes under geometric rotations into $`\kappa=1,2,3`$.

This is also an action on solutions of the separated gravitational master equation. For fixed boost weight two and Hopf number zero the two-dimensional charged wave operator in [Sec. 2 of Durkee and Reall](https://arxiv.org/pdf/1012.4805) is common to all these amplitudes, with the angular eigenvalue entering as the separation parameter. The transformations act only on angular variables, preserving that parameter and the radial falloff. The claim is a symmetry in this linear sector, with no inference of extra spacetime Killing vectors, an interacting dual symmetry, or persistence away from the equal-spin neutral throat.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
