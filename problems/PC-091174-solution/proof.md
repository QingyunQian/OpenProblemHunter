# Edgewise Stokes drag by a contractive spline formula

**Answer.** I give a limit characterization. It uses finite lists of positive definite matrices. The sharp minimum is the number in (3) below, and an attaining plate is the particular convex body (6). The bounds (4) give a stopping rule for the number. The shape formula uses ordered limits to resolve potential ties. There is also a single-sequence randomized construction of an attaining plate with almost sure Hausdorff convergence.

The main estimate is an energy contraction for a local, mass-preserving grid operation on **vector** tractions. It gives a uniform two-sided error without any regularity estimate for the true force at a plate edge. This matters even if one approximates shapes by polygons. Simply restricting a dual maximization to a finite basis would only give one side of the estimate.

I use the duality and geometric compactness ideas from Zhang and Cui's [proposal note](https://github.com/DelicateNorman/edgewise-stokes-plates/blob/3ad4479aa9d69cbdf2722df4ea08124925962465/proof.md). In particular they already proved existence and excluded ellipses. I include the arguments needed for the constants here.

## 1. The answer in terms of fixed data

Let $`b`$ be the threefold convolution on the plane of the indicator of $`[-1/2,1/2]^2`$. Define the following universal table, with $`i,j\in\mathbb Z^2`$, $`a,c\in\{1,2\}`$:

```math
G_{ia,jc}=\iint b(x-i)\,b(y-j)
\left(\frac{\delta_{ac}}{|x-y|}+
\frac{(x-y)_a(x-y)_c}{|x-y|^3}\right)\,dx\,dy .
\tag{1}
```

Only $`i-j`$ matters. Appendix A gives elementary formulas for every entry.

For $`m=1,2,\ldots`$ take $`h=2^{-m-10}`$. Form the finite list $`\mathcal P_m`$ of convex hulls of subsets of $`h\mathbb Z^2\cap[-34,34]^2`$ of area at least $`\pi`$ and diameter at most $`36`$. The area and diameter tests are on the hulls. For each hull $`P`$ retain **all** the indices $`i`$ with $`hi\in P`$ and both components. Denote that principal submatrix by $`G[P]`$ and put $`l_{ia}=\delta_{a1}`$ on those indices. Define

```math
M_m(P)=8\pi h\, l^\top G[P]^{-1}l .
\tag{2}
```

Use an approximation $`r_m(P)`$ within $`h`$ of (2), for example the midpoint of a rational interval of length at most $`h`$ obtained by increasing precision. Take the smallest entry $`r_m`$ of this list. Then the answer for the value is

```math
\boxed{\displaystyle D_*=\lim_{m\to\infty} r_m.}
\tag{3}
```

More specifically, for **every** admissible plate $`K`$,

```math
D(K)\ \ge\ \frac{r_m-h}{1+400h},\qquad
 \frac{r_m-h}{1+400h}\ \le\ D_*\ \le\ \frac{r_m+h}{1-240h}.
\tag{4}
```

A polygon giving the smallest list entry, scaled to area $`\pi`$, achieves at most the rightmost bound. One may intersect the intervals at successive stages. This is a finite computation at each requested value accuracy, potentially very large. No continuum variational problem occurs in the table or the stopping rule.

Here are the data specifying **one plate**. Keep all entries with $`r_m(P)\le r_m+8000h`$. Scale each retained polygon to area $`\pi`$ and translate its area centroid to zero. Call this finite collection $`\mathcal C_m`$. In the following $`p_Q(v)=\max_{x\in Q}x\cdot v`$ is just a maximum over vertices for a polygon. Enumerate primitive nonzero integer vectors by increasing squared length, breaking ties lexicographically, and normalize them to unit length to get $`v_1,v_2,\ldots`$. Compute real numbers successively by

```math
a_i=\lim_{b'\to+\infty}\ \lim_{m\to\infty}
 \min_{Q\in\mathcal C_m}
 \left(p_Q(v_i)+ b'\sum_{j<i}|p_Q(v_j)-a_j|\right)
 \qquad (b'\text{ a positive integer}).
\tag{5}
```

The plate is

```math
\boxed{\displaystyle K_*=\bigcap_{i\ge1}\{x:x\cdot v_i\le a_i\}.}
\tag{6}
```

In particular the recipe involves neither the unknown $`D_*`$ nor any test of whether a proposed continuum shape is optimal. The answer is independent of the allowed roundings. For the shape, (5) is an exact ordered-limit prescription. I do not claim an effective tie-breaking rate or geometric uniqueness. Section 6 also describes the full set of optimizing shapes and a way to avoid iterated limits if an almost sure selection is preferred.

## 2. Drag and a finite search box

For a real smooth compactly supported two-component force $`f`$ define

```math
\mathcal I(f)=\iint f(x)^\top \frac{I+\hat r\hat r^\top}{|r|} f(y)\,dx\,dy,
 \qquad r=x-y,\quad \hat r=r/|r|.
```

For any convex plate $`K`$ with interior,

```math
D(K)=8\pi\sup_{0\ne f\in C_c^\infty(\operatorname{int}K;\mathbb R^2)}
 \frac{(\int f_1)^2}{\mathcal I(f)} .
\tag{7}
```

For clarity, in the solenoidal homogeneous energy Hilbert space, the trace constraints are closed by the local trace theorem and the Sobolev inequality. The curl of a smooth cutoff times $`(e_1\times X)/2`$, with cutoff one near $`K`$, is feasible. The minimum norm solution lies in the closed span of Riesz representers of pairings of the trace with smooth vector tests supported in the plate interior. Indeed the orthogonal complement consists exactly of zero-trace fields there, and the boundary is planar-null. Taking the squared norm by duality gives the supremum over such tests. With Fourier convention $`\exp(-ik\cdot X)`$ the solenoidal inverse has symbol $`(I-kk^\top/|k|^2)/|k|^2`$. Integration in $`k_3`$ with factor $`1/(2\pi)`$ gives zero tangential-normal block, positive normal block and tangential block $`(2I-\hat\xi\hat\xi^\top)/(4|\xi|)`$. The normal test cannot help. Equivalently the free-space tensor is $`(I+\hat X\hat X^\top)/(8\pi|X|)`$, by applying the projection to the Newton potential, or by differentiating $`-|X|/(8\pi)`$ for the inverse bi-Laplacian. This proves (7) and gives

```math
\mathcal I(f)=\frac{1}{2\pi}\int \widehat f(\xi)^* W(\xi)\widehat f(\xi)\,d\xi,\qquad
 W(\xi)=\frac{2I-\hat\xi\hat\xi^\top}{|\xi|}.
\tag{8}
```

Compactly supported bounded tests vanishing off $`K`$ are allowed by $`L^2`$ approximation inside $`K`$, since the truncated spatial kernel is integrable. In particular constant and spline trials are allowed. Translation preserves drag, inclusion increases it weakly, and $`D(\lambda K)=\lambda D(K)`$ by scaling.

For the unit disk $`D\le32/3`$. Indeed with $`R_n f`$ the integral over lines $`x\cdot n=t`$, (8) and one-dimensional Plancherel give

```math
\mathcal I(f)=\tfrac12\int_{S^1}\int_{\mathbb R}
 (R_n f)^\top(2I-nn^\top)R_n f\,dt\,d\theta.
```

Every projection has length two, so Cauchy–Schwarz gives $`\mathcal I(f)\ge(3\pi/4)|\int f|^2`$. Equality in the supremum for the disk follows as well by using the projection onto the disk of uniform probability on the unit sphere times $`e_1`$. Its one-dimensional projections are uniform. For the energy approximation truncate the positive planar density $`1/(2\pi\sqrt{1-|x|^2})`$ increasingly. Its line integrals increase to $`1/2`$ on the interval, so the energy identity passes to the limit by dominated convergence.

A plate of area $`\pi`$ and diameter $`L\ge32`$ has drag strictly above $`32/3`$. Its width perpendicular to a diameter is at most $`2\pi/L`$ by the two triangles on that diameter. For any point of the plate, the integral of inverse distance over the plate is at most the integral on $`[-L,L]\times[-\pi/L,\pi/L]`$ centered at the point, since centering the vertical interval can only increase the integral. This is at most

```math
(4\pi/L)(2+\log(L^2/\pi))
```

by splitting the integral in the first coordinate at the absolute value of the second. Using $`f=e_1/\pi`$ on the plate and the kernel norm $`2/|r|`$ in (7) gives

```math
D(K)\ge \frac{\pi L}{2+\log(L^2/\pi)}>32/3.
```

The last expression increases for $`L\ge32`$ and the inequality follows already at $`32`$ from $`\pi>3`$ and $`\log(1024/\pi)<6`$.

Every convex body of area at least $`\pi`$ and diameter $`L\le36`$ contains a disk of radius $`r_0=1/80`$. In fact its width normal to a diameter is at least $`\pi/L`$ by the enclosing rectangle. One of the two triangles therefore has area at least $`\pi/4`$, hence inradius at least $`\pi/(6L)>1/80`$. For a body centered at the center of such a disk, parallel enlargement by radius $`t`$ is contained in $`(1+t/r_0)K`$, and $`(1-t/r_0)K`$ has distance at least $`t`$ from the exterior for $`t<r_0`$, by convexity. These comparisons also prove drag continuity for Hausdorff convergence to a convex body with interior, by comparing support functions. The diameter bound, translation, compactness of bounded convex bodies and continuity of area thus give attainment.

## 3. A contraction for vector Stokes energy

Put $`b_i^h(x)=h^{-2}b(x/h-i)`$. For smooth compactly supported $`f`$ set

```math
Q_h f=h^2\sum_{i\in\mathbb Z^2} b_i^h\int b_i^h(x) f(x)\,dx .
```

The sum is finite. The translates of the unit box partition unity almost everywhere, and the same identity holds everywhere after convolution with two more boxes. Thus $`\int Q_h f=\int f`$. A contributing center is within $`3h/\sqrt2<3h`$ of the support. The essential assertion is

```math
\boxed{\mathcal I(Q_h f)\le \mathcal I(f).}
\tag{9}
```


It suffices by dilation to work at $`h=1`$. For $`\xi\in[-\pi,\pi]^2`$ away from zero and $`k\in\mathbb Z^2`$ write

```math
\xi_k=\xi+2\pi k,\quad W_k=W(\xi_k),\quad F_k=\widehat f(\xi_k),\qquad
 s_k=\prod_{j=1}^2\frac{\sin((\xi_k)_j/2)}{(\xi_k)_j/2}.
```

Use the continuous values at vanishing arguments. The transform of $`b`$ at $`\xi_k`$ is $`s_k^3`$. Fourier series of the samples of $`b*f`$ on the lattice give

```math
\widehat{Q_1 f}(\xi_k)=s_k^3 Y,\qquad Y=\sum_j s_j^3 F_j.
```

Indeed periodizing $`\widehat b\,\widehat f`$ gives the series with coefficients $`(b*f)(j)`$ multiplying $`\exp(-i j\cdot\xi)`$ for $`j\in\mathbb Z^2`$. Equivalently this follows by integrating the periodization against each lattice character. Parseval on the unit square applied to the exponential with frequency $`\xi`$ gives $`\sum_k s_k^2=1`$.

For $`k\ne0`$ put $`R_k=|\xi_k|/|\xi|\ge1`$. The following three elementary estimates handle the frequency shifts:

```math
|s_k|\le 2/\pi,\qquad R_k|s_k|\le1,\qquad 2R_k |s_k|^6\le s_k^2 .
```

The first uses a shifted coordinate of absolute size at least $`\pi`$. For the second, in each coordinate $`|(\xi_k)_j s_k|\le|\xi_j|`$ by the sine identity and the other factor being at most one. The third follows from $`2(2/\pi)^3<1`$. Both $`W_k\preceq 2R_k W_0`$ and $`W_k^{-1}\preceq 2R_k W_0^{-1}`$ follow from the two eigenvalues in (8). Hence

```math
\sum_k s_k^6 W_k\preceq W_0,\qquad
 \sum_k s_k^6 W_k^{-1}\preceq W_0^{-1}.
```

The unshifted term just uses $`s_0^6\le s_0^2`$. For every vector $`u`$, weighted Cauchy–Schwarz yields

```math
|u^*Y|^2\le (u^*W_0^{-1}u)\sum_j F_j^*W_j F_j .
```

Taking the supremum after normalization gives $`Y^*W_0Y\le\sum_j F_j^*W_j F_j`$. Thus

```math
\sum_k (s_k^3Y)^*W_k(s_k^3Y)
 \le Y^* W_0Y\le\sum_k F_k^*W_k F_k .
```

Integration over the frequency square proves (9). Both matrix inequalities are important here since the longitudinal and transverse eigenspaces rotate between frequencies.

## 4. Finite matrices give both sides

Use the spline space spanned by the $`b_i^h`$ for $`hi\in P`$, with vector coefficients. Its energy matrix is $`h^{-1}G[P]`$ by scaling. This matrix is positive definite by (8) and linear independence of the translates. For the latter, a finite trigonometric polynomial times $`\widehat b`$ cannot vanish identically unless its coefficients vanish, as $`\widehat b`$ is nonzero near zero. The first-component integral on the space is the functional $`l`$. Maximizing the ratio in (7) over this space gives exactly (2).

Write $`P^{+t}`$ for enlargement by a closed disk of radius $`t`$, and $`P^{-t}`$ for the set of centers of radius-$`t`$ closed disks contained in $`P`$. For $`t=3h`$,

```math
D(P^{-t})\le M_m(P)\le D(P^{+t}).
\tag{10}
```

The upper bound follows from the support of the basis functions. For the lower bound take **any** smooth dual force in the interior of $`P^{-t}`$. Every center used by $`Q_h`$ belongs to $`P`$. Its image has the same numerator and no larger denominator by (9). Taking the supremum gives the assertion. This proof requires no limiting edge traction, and it permits signed force components of arbitrary amplitude.

By the inball estimate, (10) implies

```math
(1-240h)D(P)\le M_m(P)\le(1+240h)D(P).
\tag{11}
```

Every listed polygon scales down to an admissible plate, so $`D(P)\ge D_*`$. This proves the upper bound on $`D_*`$ in (4) and the claim there for a polygon realizing $`r_m`$.

Conversely take **any** minimizer $`K`$, translate an incenter to the origin and take the convex hull $`P`$ of all corners of the closed grid squares meeting $`K`$. Then

```math
K\subset P\subset K^{+2h}.
```

In particular $`P`$ lies in the search box, has diameter less than $`36`$ and belongs to the list. By (10),

```math
M_m(P)\le D(K^{+5h})\le (1+400h)D_* .
```

The minimum of the rounded scores is at most this number plus $`h`$. This proves the other half of (4). The bounds close because $`D_*\le32/3`$ and the mesh tends to zero.

## 5. Which polygons survive?

Let $`\mathcal K`$ be the set of all minimizing plates with area centroid zero. It is nonempty and compact. Equip sets of plates with Hausdorff distance using the Hausdorff distance on individual bodies. Then

```math
\mathcal C_m\longrightarrow\mathcal K .
\tag{12}
```


In one direction, if $`P`$ is retained then

```math
D\!\left(\sqrt{\pi/|P|}\,P\right)
 \le\frac{r_m+8001h}{1-240h}.
```

The right side tends to $`D_*`$. Centered normalized polygons lie in a fixed bounded box by their diameter. Every subsequential limit is convex with area $`\pi`$ and centroid zero, and minimizes by continuity. This proves the uniform outer inclusion up to a vanishing Hausdorff error.

In the other direction, the outer grid construction of Section 4 for each minimizer gives

```math
r_m(P)-r_m\le (640D_*+2)h <8000h .
```

Hence all such approximants survive. Scaling to area $`\pi`$ and recentering makes them converge to the corresponding centered minimizers, uniformly over those minimizers. For instance the area added is at most $`\pi((1+160h)^2-1)`$ by the inball comparison, so both the scale and the centroid corrections are uniformly $`O(h)`$ in the fixed box. This proves (12).

## 6. Selection and attainment

For fixed $`b'`$ and preceding coordinates, the expression being minimized in (5) is continuous on the compact family of centered convex bodies of area $`\pi`$ and diameter at most $`36`$. Thus the inner limit equals its minimum over $`\mathcal K`$ by (12). Inductively assume that the preceding coordinates can be realized together on $`\mathcal K`$. The outer limit then exists and equals the smallest $`i`$-th coordinate subject to those preceding equalities on $`\mathcal K`$. Indeed the penalized minima increase and are bounded above by this constrained minimum. A sequence of minimizing points has a cluster point, and the nonnegative sum of absolute errors must tend to zero because the support coordinates are bounded. This gives the reverse bound and realizes the new coordinate as well.

The resulting nested nonempty compact families have nonempty intersection. Support functions are continuous on the circle, so agreement at all $`v_i`$ fixes the entire support function. A closed convex body is the intersection of its supporting half-planes, and a dense list of normals suffices. Thus the intersection of the families consists of exactly the plate (6). In particular it is admissible and attains the universal lower bound (3)–(4).

There is an alternative with only **one** sequence of finite choices. Independently sample $`u_i`$ uniformly on $`[0,1]`$ once, and at stage $`m`$ take a polygon in $`\mathcal C_m`$ within $`1/m`$ of minimizing

```math
\sum_{i=1}^m 2^{-i} u_i p_Q(v_i).
```

Only finitely many bits at each stage are needed for that accuracy. These plates converge almost surely to an attaining plate. To see this, the infinite sum is uniformly convergent and almost surely has a unique minimizer on $`\mathcal K`$. Conditional on all but $`u_i`$, its minimum as a function of $`u_i`$ is concave Lipschitz and therefore differentiable almost everywhere. At differentiability all minimizers have the same $`i`$-th support coordinate, since each supplies a supporting slope $`2^{-i}p_Q(v_i)`$. Apply this to all indices simultaneously. Now use (12) and uniform convergence to see that every cluster point of the selected polygons is that unique minimizer. This argument does not assert that the physical objective itself has a unique optimum.

## Appendix A. Scalar evaluations and finite procedure

Each block depends on the integer displacement $`z=i-j`$. Its spatial integral in (1) is the tensor

```math
F_{ac}(x,y)=\frac{\delta_{ac}}{\rho}+\frac{x_a x_c}{\rho^3},
 \qquad (x_1,x_2)=(x,y),\quad \rho=\sqrt{x^2+y^2},
```

integrated against $`B_6(x-z_1)B_6(y-z_2)`$ by autocorrelation, where

```math
B_6(t)=\frac1{120}\sum_{k=0}^6(-1)^k\binom6k(t+3-k)_+^5 .
```

This is the sixfold convolution of the centered unit interval (the formula follows by integrating successive interval differences). It is supported on $`[-3,3]`$. Split at integer knots. For each monomial $`x^p y^q`$ on a cell $`R`$, homogeneity and the divergence theorem give

```math
\int_R x^p y^q F_{ac}
 =\frac1{p+q+1}\int_{\partial R}((x,y)\cdot n)\,x^p y^q F_{ac}\,d\ell .
```

A small arc cutting out zero contributes $`O(\epsilon^{p+q+1})`$ and edges on a coordinate axis contribute zero. For an edge with nonzero fixed coordinate $`c`$ and variable $`u`$, write $`r=\sqrt{c^2+u^2}`$. The required primitives of $`u^j/r`$ and $`u^j/r^3`$ are respectively

```math
I_0=\operatorname{arsinh}(u/|c|),\quad I_1=r,\quad
 I_j=(u^{j-1}r-(j-1)c^2I_{j-2})/j\quad(j\ge2),
```


```math
J_0=u/(c^2r),\quad J_1=-1/r,\quad
 J_j=(j-1)I_{j-2}-u^{j-1}/r\quad(j\ge2).
```

They follow by differentiation. Thus all matrix entries reduce to arithmetic, square roots and logarithms. Arbitrarily tight rational enclosures follow, for instance by bisection and the series for $`\operatorname{arctanh}`$ after range reduction. The finite positive definite matrix can be inverted with increasing interval precision, since all leading pivots are strictly positive. Area comparisons with $`\pi`$ terminate by irrationality, and all squared diameter comparisons are rational. The rounded list comparisons use rationals only.

In summary, at each mesh enumerate the hulls, make the scores from these scalar functions, take a finite minimum and retain its stated neighborhood. Equations (3)–(6) specify the sharp value and a particular minimizing outline. The matrix tests supplied with the proof check the kernel and scaling. They are independent of the proof of global convergence.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
