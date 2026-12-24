# A finite inradius formula, the four and six line optimizers, and the sharp asymptotic deficit

Exact convergent geometric formula for any input list with relative error control. I solve the maximizing problem for four and six observables and give the sharp order of the deficit from the spherical average for general size. Other finite sizes are left open.

Writing $`M_N=\max B`$, one has $`M_4=\sqrt8`$, $`M_6=\sqrt{20}`$, and $`\pi N/4-M_N=\Theta(N^{-1/2})`$. The two finite optimizers are exactly the real equiangular tight frames, up to rotations, line signs and order.

## A formula without a search over states

For each axis $`a_i`$ form the unit disk perpendicular to it. Their Minkowski sum has centered inradius $`B`$, because its support function at unit $`n`$ is $`\sum_i|a_i\times n|`$. The reduction to pure states follows from concavity. For two axes the triangle inequality on projective angles, or the cross product expansion along and orthogonal to $`n`$, gives $`|a_1\times a_2|\le |a_1\times n|+|a_2\times n|`$, sharp at $`n=a_1`$.

Replace each disk by an inscribed regular $`2m`$-gon, $`m\ge2`$, and let $`E`$ contain one vector from each opposite pair of directed polygon edges, across all polygons. For nonparallel input lines put

```math
B_m=\frac12\min_{e,f\in E:e\times f\ne0}
 \frac{\sum_{g\in E}|\det(e,f,g)|}{|e\times f|}.
```

Indeed the polygon is the sum of centered segments of its selected edge vectors by matching cyclic edge lists. Every facet of the resulting three-dimensional zonotope has normal perpendicular to two independent generators, since its free segments span the facet. The formula measures the nearest supporting facet. The inclusions between the disk and polygon give

```math
B_m\le B\le B_m\sec(\pi/(2m)).
```

Parallel lines give zero directly. This gives a two-sided instance formula even near degeneracy.

## A finite ceiling

Testing at the input axes, averaging, then applying concavity of $`f(x)=\sqrt{1-x}`$ to the off-diagonal squared inner products gives

```math
B\le (N-1)f\left(\frac{\operatorname{tr}(\sum_i a_i a_i^T)^2-N}{N(N-1)}\right)
 \le\sqrt{2N(N-1)/3}.
```

The trace denotes the trace of the square. Equality requires all squared off-diagonal inner products equal to $`\alpha=(N-3)/(3(N-1))`$ and frame operator $`NI/3`$. Such frames are unique up to line signs, rotation and order for the two sizes. For four, the scaled Gram projector has one-dimensional kernel with equal coordinate magnitudes. For six, write the Gram matrix as $`I+S/\sqrt5`$ with zero-diagonal sign matrix $`S`$. Tightness gives $`S^2=5I`$. Switch signs to make the first off-diagonal row positive. In the remaining five vertices the positive edges have degree two by orthogonality to the first row, hence form a five-cycle.

These conditions suffice in both cases. With $`x_i=(a_i\cdot n)^2`$, the quadratic $`q`$ interpolating $`f`$ at $`1`$ and matching its value and slope at $`\alpha`$ is a minorant with negative quadratic coefficient. In fact writing $`y=\sqrt{(1-x)/(1-\alpha)}`$ the error is $`\sqrt{1-\alpha}\,y(y-1)^2(y+2)/2`$. Thus the sum is bounded below by its axis value if $`\sum x_i^2`$ is maximal there, since $`\sum x_i=N/3`$.

For the four body diagonals of the cube the fourth sum is $`4(3-2\sum n_j^4)/9`$, maximal on those axes. For the six lines through opposite icosahedral vertices use cyclic permutations of $`(0,1,\pm\varphi)`$ divided by $`\sqrt{1+\varphi^2}`$ with $`\varphi^2=\varphi+1`$. Expanding gives constant fourth sum $`6/5`$, using $`1+\varphi^4=3\varphi^2`$. Both sets meet the frame conditions by direct inner products. At an axis the minorant is exact at every entry, proving the claimed values.

## Universal obstruction of order inverse square root

Write $`1-\sqrt{1-z}=\sum_{k\ge1}c_k z^k`$, with $`c_k=\binom{2k}{k}4^{-k}/(2k-1)>0`$ of order $`k^{-3/2}`$. For any probability measure $`\nu`$ on the sphere,

```math
\iint (a\cdot b)^{2k}d\nu(a)d\nu(b)\ge 1/(2k+1).
```

The difference is the squared tensor norm of $`\int a^{\otimes 2k}d(\nu-\sigma)(a)`$ with $`\sigma`$ uniform probability, by rotational invariance. For the empirical measure there is also the diagonal lower bound $`1/N`$. The spherical mean of the sine is $`\pi/4`$. Comparing to the empirical average of the axis tests, discarding nonnegative errors below $`k=N`$, gives

```math
N\pi/4-B\ge N\sum_{k\ge N}c_k(1/N-1/(2k+1))\gtrsim N^{-1/2}.
```


## Matching construction for every sufficiently large size

Here $`x`$ denotes the signed inner product. For $`m\ge3`$ let $`U=U_{m-1}`$ be the second-kind Chebyshev polynomial, $`U(\cos\theta)=\sin(m\theta)/\sin\theta`$. Use

```math
\sqrt{1-x^2}=\frac2\pi\int_0^\infty\frac{1-x^2}{1+s^2-x^2}\,ds .
```

Inside the integral multiply by $`1-U(x)^4/U(\sqrt{1+s^2})^4`$. The resulting integrand is a polynomial in $`x`$ of degree at most $`4(m-1)`$, by cancellation at both roots of the denominator. Integrating gives a polynomial minorant. Indeed the integrand is between zero and the original since $`|U(x)|\le m`$ on the interval and $`U(\cosh t)=\sinh(mt)/\sinh t\ge m`$. Coefficientwise integrability follows by interpolation at finitely many fixed interior points. Endpoint values follow by continuity or direct evaluation.

The mean error under uniform $`x\in[-1,1]`$ is bounded by a constant times

```math
\int_{-1}^1 |U(x)|^4 dx \ \int_0^\infty U(\sqrt{1+s^2})^{-4}\,ds=O(m^{-3}).
```

For the first integral use $`\min(m,1/\sin\theta)^4`$ with measure $`\sin\theta\,d\theta`$, splitting at $`1/m`$ from either endpoint to get $`O(m^2)`$. For the second substitute $`s=\sinh t`$. The exponential sum $`U(\cosh t)=\sum_{j=0}^{m-1}\exp((m-1-2j)t)`$ contains at least $`m/4`$ terms with exponents at least $`(m-1)t/2`$ (round up). Thus the second integral is $`O(m^{-5})`$ including the Jacobian $`\cosh t`$.

By spherical design existence on $`S^2`$ take exactly $`N`$ points of strength $`4(m-1)`$ with $`m`$ a sufficiently small constant times $`\sqrt N`$ rounded down. For **every** test direction the average minorant equals its spherical integral. Hence $`B\ge N(\pi/4-O(m^{-3}))`$, as required.

## Context and sources

The question originates with Kechrimparis and Weigert. I use the qubit deviation framework and the spherical-design existence theorem of Bondarenko, Radchenko and Viazovska. The argument treats an even projective kernel, related to spherical polarization, with an explicit one-sided polynomial and a matching diagonal obstruction. No prior Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15926) · [arXiv 1703.06563](https://arxiv.org/abs/1703.06563) · [arXiv 2110.14134](https://arxiv.org/abs/2110.14134) · [arXiv 2207.08807](https://arxiv.org/abs/2207.08807) · [arXiv 1009.4407](https://arxiv.org/abs/1009.4407)
