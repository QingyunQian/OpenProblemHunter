# Charge fluctuations at the three-dimensional spinon–rotor Mott point

For one unit-charge critical complex rotor the variance has a **positive** cube logarithm and a **negative** circular-cone double logarithm. Use natural logs, measure charge in units of the rotor charge, and put $`\ell=\log(L/a_0)`$ with $`L`$ the overall size and $`a_0`$ a fixed microscopic length. The results, after the local area and edge powers, are

* For a cube, $`+\ell/(4\pi^4)+o(\ell)`$, summed over all eight vertices.
* For one sharp circular tip of half-angle $`\alpha`$, $`-\cos^2\alpha\,\ell^2/(128\pi^2\sin\alpha)+o(\ell^2)`$. Here $`2\alpha`$ is the full opening. The macroscopic end of the cone may be closed smoothly.
* A straight dihedral edge of fixed angle between flat faces has a cutoff-dependent length term and no universal logarithm per unit length. Its endpoints must be included separately.

Below I give angle formulas also for general simple polyhedra and noncircular smooth conical profiles. The coefficients refer to the variance. For $`\log|\langle e^{i\theta Q_A}\rangle|`$ multiply by $`-\theta^2/2`$ at second order. The dual Wilson surface measures exactly this cumulant.

## Prior results and the physical step

The box and circular-tip coefficients have precedents. [Herviou, Le Hur and Mora](https://arxiv.org/abs/1809.08252), in their discussion of the isotropic three-dimensional Weyl node, use Heisenberg spin fluctuations there. Their Eq. (80) prints the same $`-\cos\alpha\cot\alpha/(128\pi^2)`$ for the squared logarithm up to their $`q_e`$ factor. Their Eq. (81) gives the same skew-box magnitude, including the cube at $`\alpha=\pi/2`$, with the opposite overall sign from the **electric charge variance** used here. This comparison concerns the printed coefficients for the indicated observables. [Estienne, Stéphan and Witczak-Krempa](https://arxiv.org/abs/2102.06223) give the cone function for general three-dimensional CFTs with full angle $`2\alpha`$ (their discussion uses a log of area). [Wu et al.](https://arxiv.org/pdf/2605.13971), Eqs. (9)–(12) and the following paragraph, already give the parallelepiped variance including its normalization once one inserts $`C_J=1/(4\pi^4)`$.

The question at the Mott point is why this value of $`C_J`$ applies despite a gapless metal of neutral particles and the internal gauge constraint. I compute the physical equal-time response under explicit infrared assumptions in Sec. 1. I also give a local face formula for unequal trihedral vertices, evaluate a tetrahedral amplitude, and derive a general angular integral for a curved conical tip.

## 1. What the physical charge sees

I work in the continuous parton critical regime of the question, with the Gaussian infrared limit of the upper-critical XY sector, screened short-range physical interactions, a regular compressible neutral Fermi surface and no extra gapless charged species. The velocity metric of the rotor is taken isotropic. For a fixed anisotropic quadratic form, first use the coordinates that make the spatial kinetic term isotropic, transforming the region as well. The density Jacobian cancels the volume Jacobian in $`Q_A`$. I consider the universal long-wavelength charge fluctuations, allowing microscopic averaging of boundary positions to suppress lattice and finite-wave-vector oscillations. A microscopic proof that a particular Hamiltonian flows to this continuous critical point is outside this prediction.

The distinction between rotor and physical current is important. [Podolsky et al.](https://arxiv.org/pdf/0811.2218) describe the 3D parton action, screened time component of the internal gauge field and critical rotor scaling. Their argument for marginal irrelevance of a spinon-induced density interaction uses a large-flavor limit. Here the stated XY critical regime, including flow to zero of such residual marginal couplings, is a physical input. The analysis does not assume conformal invariance of the *entire* critical metal. [Wu](https://arxiv.org/abs/2404.04331) discusses the corresponding use of charge composition at critical Fermi surfaces in two spatial dimensions.

First ignore the internal constraint. In time units with rotor velocity one, write the free complex field in terms of canonically normalized real fields. The electric density is $`\rho=\phi_1\pi_2-\phi_2\pi_1`$ up to overall sign. For each field and $`r>0`$,


```math
\langle\phi(x)\phi(0)\rangle=\frac{1}{4\pi^2 r^2},
 \qquad \langle\pi(x)\pi(0)\rangle=-\frac{1}{2\pi^2 r^4}.
```


The second identity follows by applying $`-\nabla^2`$ to the first. Mixed equal-time contractions are contact terms. Wick contraction thus gives


```math
S_b(r)=-\frac{C}{r^6},\qquad C=\frac{1}{4\pi^4}.
```


The velocity cancels between the two factors for any constant velocity. Equivalently the nonlocal term in the static structure factor (equal time, Fourier transform without prefactor) is $`-|k|^3/(48\pi^2)`$. This follows from $`\nabla^4 r^{-2}=24r^{-6}`$ away from zero and $`\mathcal F[r^{-2}]=2\pi^2/|k|`$. Analytic terms such as $`k^2`$ depend on short-distance matching.

### Checking the internal constraint in the equal-time limit

At quadratic response level integrating out the longitudinal gauge variable, with the applied scalar potential on the rotor, gives the Schur complement


```math
X=X_b-\frac{X_b^2}{X_b+X_f}.
```


Here $`X_f`$ may include a regular gauge stiffness. This follows by minimizing $`X_b|V-a|^2+X_f|a|^2`$ over $`a`$. Isotropy separates transverse response. Under rotor scaling the transverse gauge interaction is screened dynamically by the Fermi surface. Its static singular region is narrow: with damping proportional to $`|\omega|/k`$, the integral of $`(k^2+|\omega|/k)^{-1}`$ over $`|\omega|\lesssim k`$ is $`O(k\log(1/k))`$. Current vertices carry derivatives. This is consistent with the infrared rotor fixed point used here.

The equal-time problem requires integrating over frequency. Merely setting $`\omega=0`$ could give the wrong logarithm. At the Gaussian fixed point with velocity $`c`$ the rotor singularity is


```math
X_b=\frac{k^2}{48\pi^2 c}
       \log\frac{\Lambda^2}{k^2+\omega^2/c^2}
       +\text{regular terms}.
```


Indeed transversality and spacetime scaling in four dimensions give the transverse quadratic tensor times a log, whose density component has the spatial $`k^2`$ prefactor. Its normalization follows from the Wick result by integrating the difference of the logs, using $`\int \log(1+c^2 k^2/\omega^2)d\omega/(2\pi)=c|k|`$. Thus a momentum-space log here does **not** multiply the equal-time $`|k|^3`$ term.

For a regular Fermi surface the free spherical polarization at small momentum is proportional to $`1-x\arctan(1/x)`$ with $`x=|\omega|/(v_F k)`$, from averaging $`\mu^2/(\mu^2+x^2)`$ over the direction cosine $`\mu`$. Only its scaling bounds are needed. Write $`b=X_b/k^2,\ f=X_f/k^2`$. Up to analytic UV terms the constraint correction divided by $`k^2`$ is the integral of $`d=b^2/(b+f)`$.

* At $`|\omega|\lesssim k`$, $`f\gtrsim k^{-2}`$, so the contribution to this integral is $`O(k^3\log^2 k)`$. Its $`k=0`$ counterpart on the same interval is of the same order.
* For $`k\lesssim|\omega|\ll\Lambda`$, $`f(0,\omega)\asymp\omega^{-2}`$ and its relative change is $`O(k^2/\omega^2)`$, with $`f`$ comparable to its limit. Here $`|b|\lesssim 1+|\log|\omega||`$ in fixed units and the change in $`b`$ is $`O(k^2/\omega^2)`$. Differentiating the rational expression then bounds $`|d(k,\omega)-d(0,\omega)|`$ by a constant times $`k^2(1+\log^2|\omega|)`$, integrable at zero.

Consequently the correction to the structure factor is a regular $`k^2`$ term plus $`O(k^4)`$ at this order. In particular the neutral Fermi surface supplies neither the charged-metal $`|k|`$ singularity nor an independent $`|k|^3`$ coefficient. The calculation assumes regular matching at frequencies above the scaling regime. It explicitly checks the fixed-point response of the constrained theory.

The conserved current has protected charge normalization. At separated points the RG-improved dimensionless coefficient is consequently a function of the running couplings tending to $`C`$, without a field-strength power of $`\log r`$. This uses regularity of the current correlator at zero coupling, as seen already in its nonzero Gaussian limit. Write the infrared tail as $`-[C+\delta(r)]/r^6`$, $`\delta(r)=o(1)`$. For a purely local XY quartic the first-order tadpole is removed at criticality and the two lines from a current into one scalar quartic vertex cancel by antisymmetry. The first correction is then of order the squared running coupling. This stronger rate is unnecessary and should not be assumed for a general marginal nonlocal interaction. In particular the answer below does not require ruling out smaller logarithms.

## 2. From charge to geometry

Total-charge conservation gives $`\operatorname{Var}Q_A=-\langle Q_A Q_{A^c}\rangle_c`$. Put


```math
D(r)=\int_{S^2}\left[|A|-|A\cap(A+r\omega)|\right]d\Omega_\omega .
```


There is no $`1/(4\pi)`$ in this definition. The long-range contribution is


```math
\int_{a_0}^\infty \frac{C+\delta(r)}{r^4}\,D(r)\,dr. \tag{1}
```


At $`r\gtrsim L`$ this is $`O(1)`$. In the small-$`r/L`$ expansion, an $`r^3`$ coefficient gives $`C\ell`$ times that coefficient. An $`r^3\log(L/r)`$ coefficient gives $`C\ell^2/2`$ times that coefficient. Bounded changes on microscopic scales cannot change either leading singular coefficient in its respective geometry. The error $`\delta=o(1)`$ gives $`o(\ell)`$ and $`o(\ell^2)`$ respectively by splitting the integral at a fixed large radius. A bound $`O(1/\log r)`$ gives at most $`O(\log\ell)`$ and $`O(\ell\log\ell)`$ respectively. Lower powers of $`r`$ give local area and length coefficients, to be subtracted with their full microscopic contributions.

This also gives a prescription for piecewise shapes without symmetry. An equivalent surface identity is


```math
(r^2D'(r))'=\int_{\partial A}\int_{\partial A}
 (n_x\cdot n_y)\,\delta_{\rm D}(r-|x-y|)\,dS_xdS_y. \tag{2}
```


To obtain it take the displacement Laplacian of the overlap, integrating by parts once and using $`\nabla 1_A=-n\delta_{\partial A}`$. Angular integration leaves just the radial Laplacian. The identity holds distributionally away from zero and the local terms are fixed by $`D(0)=0`$ and bounded $`D'`$.

### Faces and straight edges

The leading term in $`D`$ is $`\pi |\partial A|r`$, by integrating the positive normal component over a hemisphere. A straight edge of length $`l`$ and interior angle $`\beta`$ adds


```math
-\frac23 l[1+(\pi-\beta)\cot\beta]\,r^2.
```


For example in (2) truncating each infinite plane at the edge removes $`2r^2`$ per unit length from its same-plane integral. This follows by integrating the positive in-plane component of displacement on a radius-$`r`$ circle. The two cross integrals have normal factor $`-\cos\beta`$. In coordinates along the edge and along each face perpendicular to it, the two half-lines of perpendicular coordinates map to a sector of angle $`\pi-\beta`$ with area Jacobian $`\sin\beta`$ for $`0<\beta<\pi`$. The spherical shell gives $`2r^2(\pi-\beta)/\sin\beta`$ per ordering before the normal factor. This gives the coefficient above by (2). Complementation gives the reflex case. Away from endpoints there is no further scale, so there is no $`r^3`$ edge term. In a radial hard-cutoff continuum model (1) would give the length contribution proportional to $`Cl/a_0`$, which illustrates its UV dependence.

### Trihedral vertices

For a convex polyhedron with three faces at each vertex, write $`D=\pi |\partial A|r+D_2 r^2+D_3 r^3`$ for sufficiently small $`r/L`$. The following formula uses just the incident outward unit normals. It allows different angles at different vertices.

At a vertex with normals $`n_i,n_j,n_k`$, let $`b_i=(\omega\cdot n_i)_+`$ and


```math
h_{ij}=\frac{b_j-(n_i\cdot n_j)b_i}{\sqrt{1-(n_i\cdot n_j)^2}}.
```


Let $`\alpha_i`$ be the interior angle of the face polygon at that vertex. Then sum over vertices the contribution


```math
\frac13\int_{S^2}\sum_{i\ {\rm incident}}
 b_i\left[
 \frac{h_{ij}h_{ik}}{\sin\alpha_i}
 +\frac{h_{ij}^2+h_{ik}^2}{2}\cot\alpha_i
 \right]d\Omega \tag{3}
```


to get $`D_3`$. The other two incident indices in each summand are $`j,k`$. For instance $`\cos\alpha_i`$ is minus the dot product of the normalized projections of $`n_j,n_k`$ into face $`i`$.

To prove (3), intersect with $`A-r\omega`$, equivalent under angular averaging. Each supporting plane moves inward by $`r b_i`$, and the combinatorics stays fixed for small $`r`$ by simplicity. The derivative of volume lost is the sum of $`b_i`$ times the moving face areas. Within face $`i`$, translated normally, the edge with $`j`$ shifts inward by $`r h_{ij}`$. A polygon with adjacent inward edge speeds $`h,h'`$ and interior angle $`\alpha`$ has quadratic area coefficient at this vertex


```math
hh'\csc\alpha+(h^2+h'^2)\cot\alpha/2.
```


Indeed the endpoint of the edge with speed $`h`$ retreats along the edge by $`r(h'+h\cos\alpha)/\sin\alpha`$. Differentiate the area once via the negative sum of speeds times edge lengths and insert the endpoint changes. Integrating the moving face areas over $`r`$ gives the factor $`1/3`$ in (3). The local expression applies also to an isolated such trihedral germ by closing its faces far away. Complementation leaves (1) invariant.

For orthogonal normals (3) is $`1/8`$. Alternatively for a cube $`D=6\pi L^2r-8Lr^2+r^3`$ follows from expanding $`\prod_i(L-r|\omega_i|)`$. For a parallelepiped with one pair of edges at angle $`\beta`$ and third direction perpendicular, the total $`D_3=1+(\pi/2-\beta)\cot\beta`$. This follows by using fractional lattice coordinates in the product overlap and integrating the absolute product of the three dual projections. In particular the azimuthal integral of $`|\cos\varphi\cos(\varphi-\beta)|`$ is $`2[\sin\beta+(\pi/2-\beta)\cos\beta]`$. These special cases agree with the general parallelotope results of [Wu et al., Eqs. (9)–(12)](https://arxiv.org/pdf/2605.13971). The important extra step at the Mott point is establishing which physical current coefficient enters them.

### A tetrahedral shape prediction without a parallel-face construction

For a regular tetrahedron the coefficient in (1) multiplying $`C\ell`$ is

```math
D_3=\tfrac12+\frac{5\sqrt3\,\pi}{12}.
```

In particular the ratio of the logarithmic amplitudes for a regular tetrahedron and a cube is about 2.76725 in the isotropic rotor coordinates. It is independent of the velocity and the normalization of the conserved charge. For this ratio take the limit of the power-subtracted variances divided by $`\ell`$ separately for each shape.

Here is an independent derivation. Take the inradius to be one. The four outward normals have mutual dot product $`d=-1/3`$. When the four supporting planes move in by $`r b_i`$, the new tetrahedron is a translate of the original scaled by $`1-r\sum b_i/4`$. Indeed the normals sum to zero and their projections of translations span the space of four-vectors of sum zero. The original volume is $`8\sqrt3`$. Thus the cubic loss is $`\sqrt3/8`$ times the angular integral of $`(\sum b_i)^3`$.

For clarity denote the three distinct integrals by $`T_{111}=\int b_1^3`$, $`T_{112}=\int b_1^2 b_2`$, $`T_{123}=\int b_1 b_2 b_3`$, with measure $`d\Omega`$. Their values are

```math
T_{111}=\pi/2,\quad T_{112}=\pi(1+d)^2/8,\qquad
T_{123}=\sqrt3/18-\pi/36.
```

To see the last two, replace the direction by a standard three-dimensional Gaussian $`g`$, with $`X_i=g\cdot n_i`$. A homogeneous cubic expectation is converted back into the angular integral by $`4\pi/\mathbb E|g|^3`$. In combination with the one-dimensional density at zero this factor is $`\pi/4`$. Use Gaussian integration by parts $`\mathbb E[X_i F]=\sum_j(n_i\cdot n_j)\mathbb E[\partial_j F]`$ on the variables actually involved. Indicators differentiate to boundary densities, equivalently one can smooth them first. Writing $`H_i=1_{X_i>0}`$, apply the formula to $`X_2 H_2(X_1)_+^2`$. The boundary term is $`(1-d^2)/2`$ in units of that density, and the other term is $`d(1+d)`$ since $`\mathbb E[(X_1)_+ H_2]=(1+d)/(2\sqrt{2\pi})`$ by the same identity.

For the distinct triple apply it to $`X_1 H_1 (X_2)_+(X_3)_+`$. Conditional on one coordinate vanishing the other two have variance $`1-d^2`$ and correlation $`c=d/(1+d)`$. With $`\lambda=\pi-\arccos c`$, their positive quadrant has probability $`\lambda/(2\pi)`$ and their positive-part product has expectation $`(1-d^2)(\sqrt{1-c^2}+c\lambda)/(2\pi)`$. Both follow by integrating the two projections of a planar Gaussian over their common positive sector. The two remaining terms are each $`d`$ times $`\mathbb E[X_3 H_1 H_2 H_3]`$, up to relabeling. A second integration by parts gives this expectation as $`(1+2d)\lambda/(2\pi\sqrt{2\pi})`$. Hence

```math
T_{123}=\frac{(1-d^2)(\sqrt{1-c^2}+c\lambda)+2d(1+2d)\lambda}{8}.
```

Substitute $`c=-1/2`$ and combine $`4T_{111}+36T_{112}+24T_{123}`$ with the volume factor. The tetrahedron tests a geometry with no parallel faces.

## 3. Smooth patches and a conical tip

At a smooth point $`x`$ use polar coordinates $`(\rho,\varphi)`$ on its tangent plane. The height is $`\kappa(\varphi)\rho^2/2+O(\rho^3)`$ with normal curvature $`\kappa=k_1\cos^2\varphi+k_2\sin^2\varphi`$. In (2) the dot product of normals converts the partner's surface measure to projected area. The chord length is $`\rho+\kappa^2\rho^3/8+O(\rho^4)`$. Thus $`\rho\,d\rho/dr=r-\kappa^2 r^3/2+O(r^4)`$ locally. For a smooth scaled closed surface this gives


```math
D_3=-\frac{\pi}{96}\int_{\partial A}
 [3(k_1+k_2)^2-4k_1k_2]\,dS . \tag{4}
```


For a sphere it gives $`-\pi^2/3`$, also obtained from the exact overlap of two balls.

For a tip $`x=s\,v(t)`$, $`v`$ a smooth simple closed unit-speed curve on the unit sphere, the principal curvatures are zero and $`\kappa_g(t)/s`$, with $`\kappa_g`$ its geodesic curvature. The area element is $`s\,ds\,dt`$. At chord scale $`r`$, use the smooth expansion for $`s`$ from a sufficiently large constant times $`r`$ up to a fixed fraction of $`L`$. The local error in (2) is $`O(r^4/s^3)`$ per area by scaling, hence $`O(r^3)`$ integrated. The core $`s=O(r)`$ contributes $`O(r^3)`$ by dilation of the surface pair integral. Finiteness follows also by using the common scale of the two points as a radial variable, since on the unit-chord shell at least one point stays away from the origin. The macroscopic closure is assumed smooth on scale $`L`$.

It follows from (2), or (4) with the lower limit proportional to **chord scale**, that


```math
D(r)-\pi|\partial A|r
 =-\frac{\pi}{32}\left(\oint \kappa_g^2\,dt\right)r^3\log(L/r)+O(r^3).
```


Equation (1) now gives a tip contribution


```math
-\frac{C\pi}{64}\left(\oint \kappa_g^2\,dt\right)\ell^2+o(\ell^2).
```


For the latitude at half-angle $`\alpha`$ the integral is $`2\pi\cos^2\alpha/\sin\alpha`$. The result vanishes in the flat limit and is invariant under exchanging inside and outside. Using the microscopic cutoff as the lower slant radius for *all* chords would erroneously double the coefficient. A polyhedral tip instead has straight generators separating planar faces. One cannot square delta functions at the angular kinks in (4). Its sharp-corner logarithm follows from the polyhedral calculation.

## 4. Numerical cross-checks

[check.py](check.py) and [output.txt](output.txt) test three parts independently.

1. I integrate the composed frequency response with $`\log(1+1/(k^2+\omega^2/c^2))`$ as a smooth UV completion and the spherical spinon function above. The difference of $`S(k)/k^2`$ and $`S(2k)/(2k)^2`$, divided by $`k/(48\pi^2)`$, tends to one. At $`k=10^{-5}`$ I get 0.999985 and 0.999944 for two different choices of rotor and Fermi velocities and spinon density of states.
2. I integrate the face formula for a cube, a skew box and the tetrahedron $`x_i\ge0,\sum x_i\le1`$. The latter's shifted intersection has volume $`(1-r d)^3/6`$, $`d=\sum_i(\omega_i)_++(-\sum_i\omega_i)_+`$. Its cubic coefficient from direct overlap agrees with (3) at each quadrature order. At order 384 the cube gives 0.999989 and the skew box at $`\beta=\pi/3`$ gives 1.302292 versus 1.302300.
3. For a circular cone the code integrates (2) directly at fixed chord radius $`r`$. Use partner slant coordinate $`s+r\cos t`$ and eliminate its azimuth by the chord constraint. With $`z=r/s`$, $`p=1+z\cos t`$, $`d=z^2\sin^2t/(4p\sin^2\alpha)`$, the inner shell integral is


```math
2r\int_0^\pi \sqrt p\,(1-2d\cos^2\alpha)(1-d)^{-1/2}\,dt .
```


Subtract $`2\pi r`$, integrate between $`s/r=n`$ and $`4n`$, and divide the result including the outer area element by $`24r^3\log 4`$. The 24 combines the 12 in (2) acting on the cubic term and the factor two from the log integral. At $`\alpha=\pi/4,n=512`$ the result is $`-0.21808956`$ versus $`-0.21808951`$ for the predicted double-log coefficient divided by $`C`$.

4. For the regular tetrahedron the direct support-shift integral and the sum over face corners both give 2.767249252 at order 512 versus 2.767249205 analytically. The electric variance coefficient is about 0.00710213.

These are checks of critical theory and geometry. They do not assign an empirical amplitude to a specific material, or assume every three-dimensional interacting gapless metal has this coefficient.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
