# A smooth critical-tension counterexample with a marginal minimum

Bulk NEC and minimality do not imply strict positivity. Here is a four-dimensional static bulk with a smooth cap and an exactly locally AdS outer collar. The cutoff brane satisfies the pure-tension Neumann equation with $`T=2/L`$. The relevant surface is globally minimizing on the static slice and least-area among extremal surfaces, but sits at a first conjugate point. Its cooperative Dirichlet operator has principal eigenvalue **zero**.

## Geometry

Use $`0\le y\le R`$, $`R\ge32`$, with $`\theta`$ of period $`2\pi`$ and $`z`$ periodic of period $`P`$. The circle $`\theta`$ collapses at zero. Write

```math
ds^2=dr^2+A^2d\theta^2+B^2(dz^2-dt^2),\qquad
dr=\frac{h(y)}{B(y)}dy,\quad A=y/B,\quad
B=\exp\!\left(\int_0^y p(v)\frac{dv}{v}\right).
```

Choose $`p=(1-\exp[-y^2/(1-y^2)])/2`$ for $`y<1`$ and $`p=1/2`$ thereafter.

The positive smooth profile $`h`$ is an average of the following continuous profiles indexed by $`1<a<2`$. Set

```math
Y=R/a,\quad D=\tfrac23(1-Y^{-3/2}),\qquad C=\frac{1-D}{1+D},\quad 0<C<1/4,
```

and, writing $`v=y/a`$, put

```math
h_a(y)=
\begin{cases}
1+C v^2,& v\le1,\\
(1+C)v^{-1/2},&v\ge1 .
\end{cases}
```

Use any nonnegative smooth probability density compactly supported in $`(1,2)`$ for the average over $`a`$. Splitting the integral at $`a=y`$ proves smoothness, including at the ends of the transition. Near zero $`h=1+c y^2`$ for a constant $`c>0`$. Thus $`B`$ is smooth even there with value 1, $`A=r+O(r^3)`$ is odd, and the axis is regular.

For $`y\ge2`$, $`B=b\sqrt y`$ and $`h=H/\sqrt y`$ for positive constants $`b,H`$. Hence $`dr=(H/b)d\log y`$ and both warp factors grow as $`\exp(r/L)`$ with $`L=2H/b`$. Continuing to infinity gives an exactly locally AdS end with flat toroidal spatial boundary. Keep the inside and put the dynamical brane at $`R`$. With outward normal $`\partial_r`$ it has $`K_{ij}=g_{ij}/L`$, so $`K_{ij}=(K-T)g_{ij}`$ as in [Shahbazi-Moghaddam, Eq. (9)](https://arxiv.org/pdf/2212.03881). The proper periods at the brane in units of $`L`$ grow as $`\sqrt R`$ at fixed $`P`$, since $`b,H`$ stay bounded above and below. The brane and the entangling circles are intrinsically flat.

## Null energy

Define the smooth conserved bulk source by $`8\pi G T_{\mu\nu}=G_{\mu\nu}-3g_{\mu\nu}/L^2`$. It vanishes in the outer collar. No restriction on matter beyond the geometric NEC is used. Write primes here for radial proper derivatives, $`a_1=A'/A`$, $`b_1=B'/B`$, $`d=y'/y=a_1+b_1`$. Then $`b_1=pd`$. In an orthonormal frame the Ricci tensor is diagonal, with boost symmetry in $`t,z`$. It suffices to check two null contractions. Direct warped-product curvature gives

```math
\begin{aligned}
R_{00}+R_{rr}
&=-A''/A-B''/B+a_1 b_1+b_1^2\\
&=d^2\left(2p(1-p)+y h_y/h\right),\\
R_{00}+R_{\theta\theta}
&=-\frac{[(a_1-b_1)AB^2]'}{AB^2},\qquad
(a_1-b_1)AB^2=(1-2p)B^2/h .
\end{aligned}
```

For example $`R_{00}=B''/B+a_1 b_1+b_1^2`$ and $`d'=d^2(p-1-y h_y/h)`$. Up to 1, $`h`$ is increasing. Beyond 1, $`y h_y\ge-h/2`$ by the same inequality for each profile away from its join, and $`p=1/2`$. This proves the radial inequality. For the angular one the flux vanishes beyond 1. Below 1 its logarithmic derivative with respect to $`\log y`$ equals $`-y s_y+2p-y h_y/h`$ with $`s=y^2/(1-y^2)`$. It is negative since $`y s_y\ge 2s\ge1-e^{-s}`$. Thus the angular null contraction is strictly positive in the inner region. The $`z`$ null contraction vanishes. This proves NEC everywhere by continuity.

## The global minimum

Use as brane region the half torus $`0\le\theta\le\pi`$ at $`t=0`$. Take $`X`$ to be the diameter between its two boundary circles times the $`z`$ circle, also at $`t=0`$. It is totally geodesic by the time and angular reflections. Any smooth compact spacelike extremal competitor lies in the static slice. Indeed the Killing equation for its time embedding is $`\operatorname{div}_X(B^2\nabla_X t)=0`$, and integration against $`t`$ with zero boundary data forces $`t=0`$ on the anchored components. Extra closed components only add area.

For any surface on that slice, coarea in $`z`$ with $`|\nabla_X z|\le1/B`$ bounds its area below by the integral over $`z`$ of the lengths of its intersection curves in the two-dimensional metric

```math
d\hat s^2=B^2(dr^2+A^2d\theta^2)=h(y)^2dy^2+y^2d\theta^2 .
```

For almost every $`z`$ the two boundary points must be joined by a curve since they are the only boundary points of the regular section. The proposed product saturates the bound if the diameter minimizes in this disk.

A shortest disk curve exists by compactness. Except at its endpoints it is an interior geodesic since the outer circle is strictly convex (outward geodesic curvature $`1/(Rh(R))`$). A geodesic missing the center has conserved positive angular momentum $`J`$ after choice of orientation, and a single radial minimum $`y=J`$. Its half angle is

```math
I(J)=\int_J^R\frac{J h(y)}{y\sqrt{y^2-J^2}}\,dy .
```

We show $`I(J)<\pi/2`$ for $`0<J<R`$. This excludes even winding competitors for antipodal endpoints. The integral is linear in $`h`$, so use $`h_a`$ and set $`j=J/a`$.

For $`j\ge1`$ the angle is bounded above by

```math
\frac{1+C}{\sqrt j}\int_0^{\pi/2}\sqrt{\cos x}\,dx
\le \frac{\pi}{2}\frac54\sqrt{2/\pi}<\frac{\pi}{2}.
```

For $`0<j<1`$ it is exactly

```math
I_a=\arccos j+Cj\sqrt{1-j^2}
 +(1+C)j\int_1^Y\frac{v^{-5/2}}{\sqrt{1-j^2/v^2}}\,dv .
```

In $`\pi/2-I_a`$ the linear coefficient is $`1-C-(1+C)D=0`$. For $`n\ge1`$ the coefficient of $`j^{2n+1}`$ is bounded below by

```math
\frac{\binom{2n}{n}}{4^n}
\left[\frac1{2n+1}+\frac{C}{2n-1}-\frac{1+C}{2n+3/2}\right]>0 .
```

This follows by expanding the three terms and extending the positive tail integral to infinity for the bound. This proves the strict angle inequality. The diameter is consequently the minimizing geodesic, and $`X`$ is homologous and globally minimal.

## A positive Dirichlet zero mode

The tuning of the linear coefficient has a second consequence:

```math
\int_0^R\frac{h(y)-1}{y^2}\,dy=\frac1R .
```

For each profile the left side minus $`1/R`$ is $`(C+(1+C)D-1)/a`$. Average to conclude.

On the radius of the disk let $`ds=h\,dy`$. The rotational Jacobi field has scalar amplitude $`y(s)`$ in a parallel unit normal. A second solution by reduction of order is

```math
w(y)=y\int_y^R\frac{h(v)}{v^2}\,dv .
```

It is positive inside, vanishes simply at $`R`$, and near zero equals $`1-c y^2`$ exactly by the tuning identity. Thus it extends smoothly and evenly across the center with zeros at both endpoints. It solves the geodesic Jacobi equation on the full diameter. The physical normal displacement on the product is $`\psi=w/B`$. This is a spatial Jacobi field of $`X`$ because the area functional on $`z`$-invariant variations is $`P`$ times the disk length. Its Jacobi output is itself $`z`$-invariant by the isometry, so testing against invariant variations suffices to prove the equation pointwise.

For clarity about null conventions, let $`e_0`$ be the static unit future normal and $`e_s`$ the spatial unit normal. With future null normals $`(e_0\pm e_s)/\sqrt2`$ the normal connection vanishes along $`X`$ and the two null contractions coincide. The cooperative variables use the sign of the second displacement giving a spatial sum, equivalently one reverses the second null normal if both displacement coefficients are positive. The cooperative matrix has the form

```math
\begin{pmatrix}
D_0&-q\\ -q&D_0
\end{pmatrix},\qquad
q=\tfrac12(R_{00}+R_{ss})\ge0,\qquad
D_0-q=-\Delta_X-\mathrm{Ric}_{t=0}(e_s,e_s) .
```

The last identity is the spatial area second variation for a totally geodesic surface. It can also be read off with future-normal curvature contraction $`G_{k\ell}`$ in the diagonal $`-\Delta_X-G_{k\ell}+R_X/2`$, since $`G_{k\ell}+q=G_{00}=R_{t=0}/2`$ and the Gauss equation gives $`R_X=R_{t=0}-2\mathrm{Ric}_{t=0}(e_s,e_s)`$. Here $`s`$ is the angular normal off the axis, so $`q`$ is strictly positive on an open subset. There is genuine coupling.

Thus $`(\psi,\psi)`$ is a positive Dirichlet zero eigenpair. There is no negative eigenvalue, by spatial minimality for the symmetric channel and the added $`2q`$ for the antisymmetric channel. More directly, a supersolution would have a nonnegative component sum $`u`$ with $`(D_0-q)u\ge0`$. Green's identity gives

```math
0\le\int_X\psi(D_0-q)u
=\int_{\partial X}u\,\partial_{\rm out}\psi\le0 .
```

The normal derivative is strictly negative on both circles. Neither positive boundary values nor strict interior inequality anywhere are possible. This excludes the requested strict supersolution.

The example pinpoints the extra issue with strict stability. At a marginal minimum a regular differentiable extremal-surface response to arbitrary directional boundary data need not exist. We make no assertion of a violation of the restricted QFC itself, or about a setting with a separate nondegeneracy hypothesis.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
