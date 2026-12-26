# A global chart criterion and the role of the exterior ends

The chart follows if the completed orbit space has a compact core and a regular conformal end with timelike symmetry orbits at infinity, in the precise sense below. This includes the usual global AdS end with the standard supersymmetric time and rotations. The intrinsic criterion is properness of the **completed** moment map. No prior common chart for the rods is needed.

There is a distinction in the meaning of “a single asymptotically (locally) AdS end.” If this only counts ends of the specified asymptotic type, the listed conditions do not suffice. A slit example at the end of the proof explains why. If regularity of the full exterior includes an exhaustion by the indicated end, the compact core and the specified horizon collars, no such example is relevant. We give a direct falloff test for that interpretation, including locally AdS ends.

## Local geometry, including the missing horizon points

Write $`B`$ for the smooth quotient by $`V`$, $`Q=B/T^2`$, and $`X=(x_1,x_2)`$. The torus on $`B`$ is effective. Indeed an element acting trivially downstairs translates each $`V`$-line. As an isometry it preserves the connection $`V^\flat/g(V,V)`$, so the translation is constant. Effectivity of the product action then gives the claim. The contractions defining the $`x_i`$ are closed and simple connectivity gives primitives. Their derivatives along the torus are constants by invariance, and periodicity makes those constants zero. Hence orbits are isotropic and $`X`$ descends.

On each ordinary orbit the local image in the quotient is a disk, a half-disk or a convex corner. Here is a local justification. At an orbit with stabilizer $`H`$, the tangent to the orbit is isotropic. Pair it with its complex rotation under the invariant Kähler structure. Both are fixed by $`H`$. The orthogonal complement is a complex slice of dimension $`\dim H`$, on which $`H`$ acts faithfully, since isometries fixing a point with identity derivative are trivial. Simultaneous diagonalization embeds $`H`$ in a torus of the same dimension, so the image is the entire torus and $`H`$ is connected. In particular there are no exceptional finite stabilizers.

At free points the two differentials are independent and the kernel is the orbit tangent. At a fixed point equivariant Darboux coordinates give two positive squared radii times independent weights, up to translation and linear coordinates on the target. One can obtain these coordinates by linearizing with the invariant exponential map and applying the radial Poincaré homotopy and Moser deformation between the two invariant symplectic forms near the origin. At a circle stabilizer use a tubular slice with one real coordinate along the rod and one complex rotating coordinate. The stabilizer Hamiltonian is constant on the rod and has nonzero transverse quadratic coefficient by its linear rotation. Thus in the quotient it is a smooth defining function in the squared normal radius. The other Hamiltonian has nonzero derivative along the rod by the symplectic pairing. This proves the stated local models without global injectivity.

For a horizon use the **local** Gaussian-null formulas [Lucietti and Ovchinnikov, Section 2.4, Eqs. (47), (59), (62)](https://arxiv.org/pdf/2208.00896). The two adjacent axis generators give independent real linear coordinates even for a finite lens quotient. After subtracting the horizon value and making that linear change, the moments satisfy

```math
X_1=\frac{C\lambda(1-\eta)}{A^2 D(\eta)}+O(\lambda^2),\qquad
X_2=\frac{C\lambda(1+\eta)}{B^2 D(\eta)}+O(\lambda^2).
```

Here $`\lambda`$ is outward affine parameter, $`-1\le\eta\le1`$, $`C=\ell\kappa/4>0`$, and $`D=\Delta_2>0`$ in that paper. These formulas come from contraction of the smooth horizon bilinear, independent of any assumption of a single global symplectic chart. In invariant collar coordinates the expansions are smooth up to the axes, using squared polar radius at an axis. The invariant interval coordinate can be extended along the transverse null geodesics. Each component vanishes identically on its own axis after translation, so its error has the corresponding factor $`1\mp\eta`$.

Blow up the target corner using

```math
s=A^2X_1+B^2X_2,\qquad
u=(B^2X_2-A^2X_1)/s .
```

Then $`s=2C\lambda/D+O(\lambda^2)`$, $`u=\eta+O(\lambda)`$ smoothly. First solve uniquely for $`\lambda`$ for each small $`s`$ uniformly on the compact interval. At fixed $`s`$, $`u`$ is strictly increasing and fixes the two endpoints. Thus the punctured collar covers a punctured convex corner once. Collapsing the horizon interval to one point gives a local homeomorphism onto that corner. Write $`\bar Q`$ for the resulting space and $`\bar X`$ for the extension.

## Local convexity to global convexity

Suppose $`\bar X:\bar Q\to\mathbb R^2`$ is proper. Measure curve length by Euclidean length of its image and use the associated path distance. In each convex chart this distance locally equals Euclidean distance, since the straight segment lifts there and every path has at least the chord length. The distance separates different points in a common fiber as well. A path leaving a sufficiently small chart about one point must traverse a fixed positive image radius before it can reach another point over the same value. This follows by choosing a smaller closed model ball inside the chart. These observations also give the original topology.

Closed distance balls are compact by properness, since they are closed subsets of inverse images of closed Euclidean balls. Every two points admit a minimizing path by constant-speed parametrization of a minimizing sequence, compactness and lower semicontinuity of length. In every local convex chart its image is straight at constant speed. Overlapping intervals make it a single straight segment. It follows simultaneously that the image is convex and that two distinct points cannot have the same image. Properness makes the image closed and the inverse continuous. Conversely a homeomorphism onto a closed polygonal region is proper.

There are only finitely many rods and corners. Their images lie on finitely many supporting lines by the local description and convexity. Intersecting the corresponding closed half-planes gives exactly the image, since a segment from an interior point to any point outside first exits at one of these edges or corners. On the interior the inverse is smooth by the rank calculation. This proves also the required injectivity between different rods and different horizons.

## A spacetime test that supplies properness

A sufficient global hypothesis, with no reference to the moment image, is the following.

* After adding the horizon points, the part away from a single conformal collar is compact in orbit space.
* Use an invariant defining function $`z`$ for infinity with $`\bar g=z^2g`$ regular and nondegenerate up to the timelike boundary. The collar has compact transverse section modulo the symmetries. The Killing fields extend smoothly and $`V`$ is nonzero there. The physical Maxwell two-form $`F`$ is bounded in smooth compactified coordinates. It suffices that all these bounds hold uniformly on a transverse compact section.
* At each boundary point the span of the nonvanishing symmetry directions contains a timelike vector, including on axes. Equivalently for the following estimate one may require directly that the pair $`\bar g(V,m_i)`$ never vanish simultaneously.

To prove the test, use the differential bilinear identities [Gauntlett and Gutowski, Eqs. (2.15), (2.18) and Sec. 3](https://arxiv.org/pdf/hep-th/0304064). Up to signature and normalization conventions they read

```math
df=c_0\iota_VF,\qquad dV^\flat=c_1 fF+c_2 *_g(F\wedge V^\flat)+c_3 J,\qquad c_3\ne0 ,
```

where $`f^2=|g(V,V)|`$ and $`J`$ is pulled up from the base. The first identity gives bounded $`f`$ by radial integration. Hence $`V`$ is null at the conformal boundary. Its nonzero null direction cannot be orthogonal to a timelike vector, proving the nonvanishing-pair condition from the orbit assumption.

The star on three-forms in dimension five contributes one power of $`z`$ and $`V^\flat=O(z^{-2})`$. Thus the two Maxwell terms are at most $`O(z^{-1})`$. Contract the second identity with $`m_i`$ and use $`\mathcal L_{m_i} V^\flat=0`$ to obtain

```math
c_3\,dx_i=d(g(V,m_i))+O(z^{-1})
```

in compactified components. Uniform radial integration gives

```math
c_3\, x_i=z^{-2}\bar g(V,m_i)+O(1+|\log z|).
```

The norm of the boundary pair has a strictly positive uniform minimum. Therefore $`|X|\to\infty`$ uniformly down that end. With the stated compact core this is properness. At the round Einstein-static boundary the standard supersymmetric time is a nonzero combination of time translation and the two rotations with a time-translation component. Their span contains time translation also on the axes. The same argument applies on regular finite quotients.

## Why control of all ends matters

Here is the limitation of hypotheses that specify only the number of AdS ends. Start with the regular rotating [Gutowski–Reall black hole](https://arxiv.org/abs/hep-th/0401042). In the exterior its timelike base has closed first-quadrant moment image with the origin omitted, as seen directly from [Eq. (69)](https://arxiv.org/pdf/2208.00896). In this sentence the two positive axes are included. The Killing-time slices in the exterior are spacelike, and the supersymmetric generator is strictly timelike there. Remove the full invariant inverse image in the exterior of the closed slit

```math
X_2=1,\qquad 0\le X_1\le1
```

in fixed units. The remaining open spacetime still solves the equations smoothly, inherits the time function and isometries, and has exactly the original AdS collar and smooth horizon collar. Each remaining exterior orbit can still communicate with infinity in both time directions. Indeed take a spatial path around the slit, lift it and add a sufficiently large future or past stationary drift along the timelike $`V`$ on the compact path. Thus the removal does not create a new black-hole horizon.

The principal quotient is simply connected. Moving every point horizontally to $`X_1=2`$ stays off the slit, then the vertical line contracts. The principal torus bundle there is trivial. Its two circle generators are killed on the remaining regular axes, and any loop in the base can be displaced off those axes by general position since they have codimension two. Hence the smooth Kähler base remains simply connected. There are only finitely many rods. Yet the midpoint of $`(1/2,1/2)`$ and $`(1/2,3/2)`$ is missing, so even the interior image is nonconvex.

This last example has an extra incomplete, non-AdS end. It is excluded if an exhaustive regular exterior is part of the definition of a black hole. Stable causality and smooth field equations on the open exterior alone do not supply that exclusion. The properness criterion and falloff test give the affirmative chart result with the global assumptions explicit.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
