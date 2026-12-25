# Generic controlled dual unitaries are singular in every size q ≥ r ≥ 3

Local dimension and smoothness at generic controlled points, with a dimension loss growing at least as the three-halves power of the smaller local dimension.

At generic controls with $`q\ge r\ge3`$, the local dimension is at most $`qr(q+r-1)-4\lfloor r/3\rfloor`$. A second bound subtracts $`\Omega(r^{3/2})`$. At $`q=r=3`$ the generic controlled local dimension is exactly 41. The span of velocities of actual curves still has the full linearized dimension.

## Tangent directions and actual curves

Remove the wire crossing and write $`Z`$ as an $`r`$ by $`r`$ array of $`q`$ by $`q`$ blocks. Both $`Z`$ and its block transpose must be unitary. Start at $`\operatorname{diag}(U_1,\ldots,U_r)`$. For any chosen pair $`i,j`$ left multiply all blocks by $`U_i^\dagger`$ and denote the new diagonal blocks by $`I,W=U_i^\dagger U_j`$ at this pair. Use $`A`$ for the variation in this frame. Linearization gives

```math
A_{ij} W^\dagger + A_{ji}^\dagger=0,\qquad
 W^\dagger A_{ij}+ A_{ji}^\dagger=0.
```

Thus the directed coordinate $`A_{ij}`$ commutes with $`W`$ and its reverse is fixed. The conditions suffice by the square-unitary equations. The relative spectra are simple on an open dense set of full Haar measure. There are $`q`$ complex parameters per unordered pair and $`q^2`$ real parameters per diagonal block, yielding $`D_0=qr(q+r-1)`$.

Every direction supported on just one pair is integrable. Diagonalize $`W`$ by common conjugation. For each eigenline use a separate two-by-two unitary path through $`\operatorname{diag}(1,w)`$ with the prescribed off-diagonal derivative (multiply by an exponential of a skew-Hermitian matrix). Its transpose remains unitary. Other control sectors remain unchanged. The diagonal variations are also integrable. Consequently the span of actual velocities has dimension $`D_0`$ even if some sums cannot be integrated.

## A second-order obstruction

Subtract the two off-diagonal unitary equations after the same frame change. In degree two the term linear in the unknown second coefficient is a commutator with $`W^\dagger`$. Taking trace against $`W^2`$ kills it. Equivalently the following necessary quadratic equation holds **exactly** on displacements from the controlled point in this frame, since the constant and linear terms cancel:

```math
\sum_k \operatorname{tr} W^2[A_{ik},A_{jk}^\dagger]=0 .                 \tag{1}
```

Indeed the unsubtracted equations are $`\sum_k Z_{ik}Z_{jk}^\dagger=0`$ and $`\sum_k Z_{jk}^\dagger Z_{ik}=0`$. Below we use the leading quadratic equations on the linearized space.

For three distinct controls $`i,j,k`$ choose just the two pairs meeting $`k`$. In the $`i`$ frame let $`U_k`$ become $`V`$, and take $`A_{ik}=V^2`$, $`A_{jk}=W(W^\dagger V)^2`$. These are valid pair directions. For diagonal $`W`$ and $`V`$ the cyclic shift on $`q`$ letters, the commutator in (1) is

```math
[V^2,V^\dagger W V^\dagger]=V W V^\dagger-V^\dagger W V.
```

The test is $`\sum_a w_a^2(w_{a-1}-w_{a+1})`$, a nonzero polynomial for every $`q\ge3`$, as the two neighbors are different. The monomials remain independent on the unit torus. The test for the specified directions is real analytic in the original controls, so nonvanishing holds generically for every ordered triple simultaneously. Degeneracies in an example used to show nonvanishing are immaterial.

Choose one complex line of pair variations for each unordered pair, with the reverse block determined conjugate-linearly. These lines can be chosen simultaneously so every individual triple coefficient in (1) is nonzero. Each condition excludes a proper real polynomial zero set of the line generators by the preceding example and there are finitely many. In complexified real coordinates the two oriented scalar variables $`x_{ij},x_{ji}`$ are independent, since before complexification they record a complex scalar and its conjugate. Use a common generator per unordered pair so the reverse generator incorporates the sign and unitary factors. The product contributed through $`k`$ is a nonzero constant times $`x_{ik} x_{kj}`$.

## Obtaining local dimension bounds

For precision about singularities we work with complexified real polynomial equations, including the conjugates of (1). The tangent cone of the complex germ lies in the common zeros of their lowest homogeneous parts and the linearized constraints. We use the elementary dimension facts that an algebraic germ and its algebraic tangent cone have equal dimension, intersecting with a linear subspace of codimension $`c`$ lowers dimension by at most $`c`$, and the real local dimension is bounded by the complexified one. Equivalently the first fact follows by passing to the associated graded local ring, whose cumulative graded dimensions are the same lengths of the successive maximal-ideal quotients as for the local ring. The argument needs no equality of real dimension with the dimension of a real tangent cone.

In the linearized space retain only the selected lines on edges of a graph $`G`$ on the controls, setting everything else to zero. Assume $`G`$ has no cycle of length four. Any two distinct vertices then have at most one common neighbor. The quadratic equations and their conjugates force

```math
x_{ik}x_{kj}=0 \quad (i\ne j)
```

on each two-step path. Thus in a nonzero support there is no directed nonbacktracking path of length two. Two-way edges must be isolated, and on the remaining vertices each is a source or a sink. The solutions lie in a finite union of coordinate subspaces with these supports.

* For $`\lfloor r/3\rfloor`$ disjoint triangles the maximum is two oriented edges per triangle, either a two-way edge or a star with two arrows. Of six complex coordinates at most two remain. The dimension inequality gives the loss $`4\lfloor r/3\rfloor`$ in the ambient $`D_0`$.
* For a general such graph with $`E`$ edges at most $`E+\lfloor r/2\rfloor`$ of $`2E`$ coordinates remain. For large $`r`$ choose a power of two $`p`$ maximal with $`2p^2\le r`$. Use two copies of the affine plane over the field with $`p`$ elements, indexing points $`(x,y)`$ and nonvertical lines $`(a,b)`$, with an edge for $`y=ax+b`$. Two distinct points determine at most one such line. There are $`p^3`$ edges and $`p>\sqrt{r/2}/2`$. The loss is at least $`p^3-\lfloor r/2\rfloor`$.

Both estimates apply to the entire germ. Since its possible curve velocities span a strictly larger space, the generic controlled point is singular even as a real set.

## Sharp local dimension for the qutrit pair

Take arbitrary diagonal controls, arbitrary left and right rotations of the small wire and independent pair mixing on controls one and two only, as in the first construction. This is a smooth multiparameter family through a simple-spectrum point: eigenlines for that pair can be selected smoothly locally. On each off-diagonal pair the wire rotations alone span the two complex directions $`I,W`$ in the normalized frame, independently for different pairs. They are linearly independent for simple nonscalar $`W`$. The additional mixing on the first pair spans its entire $`q`$-dimensional complex commutant. Hence the differential rank is at least

```math
r q^2 + 4\binom r2 +2(q-2).
```

Restriction to a nonsingular minor yields a local submanifold of this dimension. For $`q=r=3`$ it is 41 and the triangle upper bound is $`45-4=41`$. The larger global dimension 43 in the cited classification does not give the local dimension at these generic points.

## Finite tests

The regression uses exact Gaussian-integer entries to check the directed commutator and both linearized equations. It also enumerates the allowable triangle supports and checks affine incidence examples.

## Context and sources

The recent classification in arXiv:2612.13676, Sec. VI, already gives global dimension 43 rather than 45 for two qutrits, refuting the universal conjecture. Deschamps, Nechita and Pellegrini and Prosen provide the original dimension context. My result addresses generic controlled points in all sizes by a local quadratic obstruction, without using the classification to calculate the local dimension.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4563) · [arXiv 1509.06543](https://arxiv.org/abs/1509.06543) · [arXiv 2105.08022](https://arxiv.org/abs/2105.08022) · [arXiv 2612.13676](https://arxiv.org/abs/2612.13676)
