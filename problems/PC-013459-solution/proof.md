# PC-13459 · Quadratic approximation loss can miss a fixed fraction of a mixed product

**Answer.** No. In $`\mathbb C^3`$ there is a strongly approximable woven current of plaque dimension two and a product of two positive closed $`(1,1)`$ currents with Lipschitz potentials such that **every** subordinate uniformly geometric approximation misses at least a fixed positive fraction of the product. One can also place the example in complex codimension two.

We use geometric in the sense including woven currents, with analytic plaques without interior boundary in the approximation boxes, as in [Dujardin, Sections 1.1–1.3 and Question 1.3](https://arxiv.org/pdf/2109.04185). The argument will be local on every open set where an approximating current admits a web. In particular it will not depend on which grid was chosen.

The [supplement](threshold.md) proves the sharp mass exponent for Lipschitz potentials in every allowed dimension and identifies the largest fraction captured by a nested web in these examples.

## 1. The real convex input

For a finite even measure on the unit sphere in $`\mathbb R^3`$ write

```math
C\mu(x)=\int |u\cdot x|\,d\mu(u).
```

Here a zonoid support function means a function of this form with $`\mu\ge0`$. Use an even convex degree-one homogeneous function $`h`$ with the following properties.

* It is smooth away from zero, positive on the unit sphere, and has a signed representation $`h=C\mu_0`$ with smooth density.
* Near each direction, on an open cone, $`h`$ agrees with some zonoid support function.
* It is not a zonoid support function globally.

The local versus global phenomenon is due to W. Weil, see the [Oberwolfach account, p. 43 of the PDF](https://publications.mfo.de/bitstream/handle/mfo/2986/OWR_2006_56.pdf?isAllowed=y&sequence=1#page=43). We give the needed construction including smoothness in Section 6. Put $`m_0=\mu_0(S^2)>0`$. Twice the spherical probability average of $`C\mu`$ is $`\mu(S^2)`$.

There is a number $`\tau<1`$ such that

```math
\mu\ge0,\quad h-C\mu\text{ convex}\quad\Longrightarrow\quad
\mu(S^2)\le\tau m_0 .
\tag{1}
```

Indeed the even convex difference vanishes at zero and is nonnegative. Thus the masses are at most $`m_0`$. If they approach $`m_0`$, take a weakly convergent subsequence, symmetrizing measures if necessary. The limiting continuous nonnegative difference has mean zero. It vanishes everywhere, contrary to the last property. This strict gap is important because approximations can vary with scale.

## 2. The current and the approximations

In a bounded product box about zero write $`z=x+iy`$, $`x,y\in\mathbb R^3`$. Set

```math
E=\{x=0\},\qquad T=dd^ch(x),\qquad B=dd^c|x|,\qquad S=B^2.
```

All products use continuous psh potentials. Convexity of real profiles gives positivity. The Hessian of $`h`$ off zero is $`O(|x|^{-1})`$ and is its distributional Hessian, with no extra term at zero (the gradient is bounded and boundary areas tend to zero).

For a real unit vector $`u`$ put $`H_{u,b}=\{u\cdot z=ib\}`$ for real $`b`$. There is a fixed positive constant $`c_1`$, depending only on normalization, such that

```math
dd^c|u\cdot x|=c_1\int_{\mathbb R}[H_{u,b}]\,db .
\tag{2}
```

This follows in one variable from the second derivative of the absolute value and then by pullback. Thus on each cone from Section 1 the current is uniformly woven by affine hyperplanes, with uniformly bounded plaque volumes on bounded boxes.

Take any nested dyadic grid of mesh $`r`$. On cells at distance greater than $`Lr`$ from $`E`$ retain $`T`$, on the other cells retain zero. For $`L`$ large the real directions of each retained cell lie in one cone, by a Lebesgue number on the sphere. Children of a retained cell stay retained. Cube faces have zero trace mass for $`T`$. The approximants thus increase to $`T`$, and their discarded mass is at most

```math
C\int_{|x|\le (L+\sqrt6)r}|x|^{-1}\,dx=O(r^2).
```

This construction allows arbitrary translations of the grid. The same bounds hold for rotated grids by the diameter estimate. Equivalently one can use the open sets away from a shrinking tube, with local webs on the indicated scale. In particular there is no alignment of a branching wall with the grid in the argument.

## 3. Where the product lives

For three real unit vectors $`u_i`$ one has

```math
\bigwedge_{i=1}^3 dd^c |u_i\cdot x|
=c_2\,|\det(u_1,u_2,u_3)|\,\delta_0(dx)\,dy
\tag{3}
```

with a fixed $`c_2>0`$. In independent directions this is the product in three scalar coordinates, followed by the linear change of variables. The squared determinant from the forms loses one absolute determinant in the real delta functions. For dependent directions use smooth convex regularizations in each linear coordinate and the determinant is identically zero. Local uniform convergence of the potentials justifies the products. The formula can be integrated against finite measures in all directions by discrete approximation and uniform convergence on compact sets, with signed measures handled by linearity.

Let $`\sigma`$ be spherical probability, so $`|x|=C(2\sigma)(x)`$. Integrate (3) in the last two variables against $`2\sigma`$. Rotational invariance gives the same strictly positive constant $`c_3`$ for every first direction. In particular

```math
T\wedge S=c_3 m_0\,\delta_0(dx)\,dy .
\tag{4}
```


## 4. Rigidity of every subordinate web

Suppose $`0\le R\le T`$ is uniformly woven in an open neighborhood of a point of $`E`$. We claim that locally all its contributing hypersurfaces are pieces of the hyperplanes in (2).

Off $`E`$ the Hermitian form of $`T`$ annihilates the vector $`x`$ by homogeneity. In the positive web integral for $`R`$ the corresponding nonnegative contraction is therefore zero. Explicitly on the regular part of a hypersurface this contracts its complex normal form with $`x`$, giving a positive multiple of the squared modulus of the normal evaluated at $`x`$, times surface volume. Testing on a countable exhaustion shows that for almost every plaque the vector $`x`$ is tangent at almost every point, hence everywhere there by continuity. No complex surface is contained in the totally real $`E`$.

Let $`a(z)`$ be a local nonvanishing holomorphic conormal along such a regular patch. We have

```math
a(z)\cdot(z+\bar z)=0 .
```

Differentiate in a conjugate tangent direction to get $`a(z)\cdot\bar v=0`$ for every $`v`$ in the complex tangent plane. Thus the tangent plane equals its conjugate and the projective conormal belongs to $`\mathbb{RP}^2`$. Its holomorphic dependence forces it to be constant on the patch. The patch is in $`u\cdot z=ib`$ for a real unit vector $`u`$ and real $`b`$, as claimed. The same argument works on regular loci of analytic chains, followed by analytic continuation on each component.

Shrink to a convex product box $`X\times Y`$ about the chosen point, with $`X`$ a real ball centered at zero. Since the plaques have no boundary in the web neighborhood, their hyperplane components crossing the smaller box give full hyperplane sections there, up to sets immaterial to integration. This follows also by the identity principle for analytic chains restricted to the connected hyperplane section. Use a slightly larger box to absorb boundary issues. Consequently on the smaller box

```math
R=c_1\int [H_{u,b}]\,d\lambda(u,b)
\tag{5}
```

for a positive measure, symmetrized under $`(u,b)\mapsto(-u,-b)`$. It is finite on the parameters meeting an interior box, since each such hyperplane has a uniform positive volume in a larger box. The representation follows by sending the components with their multiplicities to their normal and offset. These parameters are measurable, for example by using the tangent plane and a point on the regular part, constant on each component. Alternatively weight the regular-part volume by a cutoff in the larger box and divide by the corresponding section integral of that cutoff for each hyperplane meeting the smaller box.

## 5. A bound uniform over all representations

Choose a nonnegative smooth test function $`\psi`$ compactly supported in $`Y`$ with $`\int\psi(y)\,dy=1`$. Define an even positive measure

```math
\int a\,d\nu_\psi=
\int a(u)\left(\int_{u\cdot y=b}\psi(y)\,d\mathcal H^2(y)\right)d\lambda(u,b).
```

Average the **coefficient distributions** of $`R`$ in $`y`$ against $`\psi`$. The result, extended constantly in $`y`$, is $`dd^c C\nu_\psi(x)`$ on $`X`$. Indeed the coefficient matrix of a hyperplane current is a fixed constant times $`u u^{\mathsf T}\delta(u\cdot x)\delta(u\cdot y-b)`$ in the standard Hermitian form convention. Formula (2) fixes the normalization in (5).

The same averaging preserves $`T`$ and the positive order. It follows that the distributional real Hessian of $`h-C\nu_\psi`$ is positive semidefinite on $`X`$. This is convexity there by convolution, hence globally by homogeneity and $`0\in X`$. By (1),

```math
\nu_\psi(S^2)\le\tau m_0 .
```


Averaging the top product $`R\wedge B^2`$ in $`y`$ gives exactly the product for this averaged current. To check this, first replace $`|x|`$ by $`\sqrt{|x|^2+\varepsilon^2}`$. The smooth wedge factors are independent of $`y`$ and commute with the coefficient average. Pass to the limit against compactly supported tests by local uniform convergence, on both the original and the averaged closed positive currents. Apply (3) to the average. The result against $`\phi(x)\psi(y)`$ is

```math
c_3\,\nu_\psi(S^2)\phi(0)
\ \le\ \tau c_3 m_0\phi(0)
```

for nonnegative smooth $`\phi`$ compactly supported in $`X`$. The same bound extends by scaling to arbitrary nonnegative $`\psi`$. In particular the product is supported on $`E`$ in this box, and as measures

```math
R\wedge S\ \le\ \tau\, T\wedge S .
\tag{6}
```


The argument applies to every local web at every point of $`E`$. Away from $`E`$ the mixed product is zero also for subordinate closed pieces by positivity. The plaque products on the open approximation boxes, taken with their usual zero extension, therefore satisfy (6) globally. The same bound holds if one uses other neighborhoods across cell faces: wherever there is a local subordinate web the proof applies. Adding a measure on an artificial cut with no representing plaques there is not a plaque product. In particular no choice of approximants can give the requested increasing limit. Taking $`R=T`$ near a point of $`E`$ would itself contradict (6), proving lack of uniform geometry there.

For actual higher complex codimension embed the box as $`z_4=0`$ in a product in $`\mathbb C^4`$ and push forward $`T`$, taking the same two potentials independent of $`z_4`$. One may use nested product grids with the supporting plane off the grid faces in the new coordinate. The loss estimate is unchanged. Every subordinate positive web must lie in that plane by its trace measure. The mixed product is the pushforward of (4) by smooth regularization, and (6) applies within the plane. Thus this gives $`p=q=2`$ also in complex codimension two.

## 6. Construction of the convex input

Here $`dA`$ denotes ordinary sphere area. Fix a pole $`e`$. Use the signed density

```math
w_\epsilon(u)=1-(u\cdot e)^2-\epsilon,\qquad h=C(w_\epsilon dA)
```

for a sufficiently small fixed $`\epsilon>0`$. We give the details ensuring the local positive representations.

For a smooth density $`w`$ on the sphere,

```math
(\Delta_{S^2}+2)C(w\,dA)=2\mathcal F w,
\qquad
\mathcal F w(v)=\int_{u\cdot v=0} w(u)\,d\mathcal H^1(u).
```

This follows from the derivative jump of $`|u\cdot v|`$ on the equator. By the spherical harmonic addition formula the equator operator on degree $`l`$ has eigenvalue $`2\pi P_l(0)`$, as is also seen by rotating a zonal harmonic to the pole. Thus on degree $`2j`$ the cosine eigenvalue is

```math
\frac{4\pi P_{2j}(0)}{2-2j(2j+1)},\qquad
P_{2j}(0)=(-1)^j\binom{2j}{j}/4^j .
```

It never vanishes and its reciprocal grows only polynomially. Consequently the cosine transform is injective on even finite signed measures by harmonic testing, and every smooth even spherical function has a smooth even inverse density by rapid decay of its harmonic expansion. In particular no positive measure gives $`h`$ since $`w_\epsilon`$ is strictly negative near the poles.

Fix any direction $`v`$. Choose a nonpositive smooth even bump $`b`$ not identically zero supported away from $`\pm v`$ and from the equator perpendicular to $`e`$. Let $`g`$ be its inverse density. We verify $`g(e)>0`$. Average azimuthally about $`e`$ and denote the resulting functions by bars, with argument the pole coordinate $`z`$. If $`F=\mathcal F g`$ then

```math
\bar F(\sqrt{1-x})=
4\int_0^{\sqrt x}\frac{\bar g(t)}{\sqrt{x-t^2}}\,dt
=2\int_0^x\frac{\bar g(\sqrt u)}{\sqrt{u}\sqrt{x-u}}\,du .
```

Multiply by $`(s-x)^{-1/2}`$ and integrate from zero to $`s`$. The inner beta integral is $`\pi`$, giving $`2\pi\int_0^s\bar g(\sqrt u)du/\sqrt u`$. Since $`\bar F`$ vanishes near $`z=0`$, differentiation at $`s=1`$ gives

```math
g(e)=-\frac1{4\pi}\int_0^1\frac{\bar F(\sqrt{1-x})}{(1-x)^{3/2}}\,dx
=-\frac1{4\pi}\int_0^1 z^{-2}(\Delta_{S^2}+2)\bar b(z)\,dz .
```

For zonal functions the Laplacian is $`((1-z^2)\partial_z)'`$ in divergence form. Integration by parts replaces the last integrand by $`6z^{-4}\bar b(z)`$ under the integral, with zero boundary terms. This proves the positive sign.

Now $`w_0+\delta g`$ is strictly positive on the sphere for some sufficiently small $`\delta>0`$: $`g`$ is positive near both zeros of $`w_0`$, and $`w_0`$ has a positive minimum off those neighborhoods. Its transform agrees with $`C(w_0\,dA)`$ near $`v`$ since $`b`$ vanishes there. Choose finitely many such neighborhoods covering the sphere and take $`\epsilon`$ smaller than all the resulting positive minima. Subtracting the same constant $`\epsilon`$ from each modified density gives the required positive representations of $`h`$ on these cones.

The function $`h`$ is smooth off zero, positive on the sphere by these representations, and locally convex off zero. On every line through zero it is a positive multiple of absolute value by even homogeneity. Hence it is convex everywhere. This completes the construction and the counterexample.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
