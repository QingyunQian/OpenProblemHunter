# Convergent radial germs for accelerated Born–Infeld point sources

Prescribed analytic acceleration and a family of singular initial data satisfying all orders of compatibility at the charge. I prove local existence and integrability for that family. Openness is relative to the analytic compatibility conditions below, with independent smooth exterior perturbations.

A change of tangential variables reduces the full nonlinear equations to a regular singular radial system with shifts 0 and 2. A convergent majorant gives solutions with energy density $`O(r^{-2})`$ in a tube about the charge. The data include time-dependent and angularly nonconstant free traces.

## Statement and coordinates

Set the Born–Infeld scale to one, absorbing it into charge and field units. Take $`Q>0`$ by sign symmetry. In a Fermi–Walker tube with proper time $`t`$, position $`x=r\omega`$ in the moving triad and analytic proper acceleration components $`a(t)`$, the metric is $`-N^2dt^2+dx^2`$, $`N=1+rA`$, $`A=a(t)\cdot\omega`$. Work with positive lapse. These coordinates follow by differentiating the worldline plus the Fermi–Walker spatial frame times $`x`$. In orthonormal components the evolution off the line is

```math
D_t=\mathrm{curl}(NH),\qquad B_t=-\mathrm{curl}(NE),
```

where a subscript $`t`$ indicates a time derivative, and both divergences vanish. These are the spatial and temporal components of the Maxwell exterior equations in this zero-shift metric. The constitutive fields are the $`D,B`$ gradients respectively of $`W=\sqrt{1+|D|^2+|B|^2+|D\times B|^2}`$.

Choose analytic $`a`$, an arbitrary analytic sphere tangent field $`h_0(t,\omega)`$, and an analytic strictly positive $`f_*(\omega)`$ of integral $`4\pi Q`$. No smallness is needed for the local germ. The following construction gives a unique analytic germ in the indicated weighted variables with those traces.

## Algebra that removes the angular singularity

Write

```math
D=r^{-2}f\omega+r^{-1}d,\quad B=g\omega+r q,\quad
u=(NE)_{\rm tan}/r,\quad h=r(NH)_{\rm tan}.
```

Here $`d,q`$ are tangent, $`Jv=\omega\times v`$ and all angular operators below are on the unit sphere. Put $`p=fq-gd`$. Then

```math
P^2=(r^2 W)^2=f^2+r^2(|d|^2+|p|^2)+r^4(1+g^2+|d\times q|^2)+r^6|q|^2 .
```

Use the analytic square root near positive $`f`$. Direct substitution gives

```math
u=N[(1+g^2+r^2|q|^2)d-(fg+r^2d\cdot q)q]/P ,
```


```math
h=N[(f^2+r^2|d|^2+r^4)q-(fg+r^2d\cdot q)d]/P .
```

At zero these reduce to $`h=p`$, $`u=(d-gh)/f`$. Thus $`d=fu+gh`$, $`q=(h+gd)/f`$ there and analytic inversion works near each trace value. Also

```math
U=NE_r=N[f+r^2(f|q|^2-gd\cdot q)]/P=1+rA+r^2 U_2,\quad
V=NH_r=N[r^2g+g|d|^2-fd\cdot q]/P .
```

Crucially the first two terms of $`U`$ are independent of the unknown variables even **before** imposing any trace equations.

## Radial evolution and convergence

The two divergences and two tangential curls give

```math
\partial_r f=-\mathrm{div}_S d,\quad
(r\partial_r+2)g=-r\,\mathrm{div}_S q,
```


```math
\partial_r h=\nabla_S V-J\partial_t d,\qquad
(r\partial_r+2)u=\nabla_S A+r\nabla_S U_2+r^2 J\partial_t q .
```

For example the tangential curl of $`X`$ is $`J[\partial_r(rX_{\rm tan})-\nabla_S X_r]/r`$. The traces must be

```math
g_0=0,\quad u_0=\nabla_S A/2,\quad
f_0=f_*+\int_0^t\mathrm{curl}_S h_0(s)\,ds .
```

Here $`\mathrm{curl}_S`$ is radial curl of a radially constant tangential extension at radius one. Shrink time so $`f_0>0`$.

Subtract these traces, multiply the two ordinary radial equations by $`r`$, and use local analytic sphere coordinates. The deviations satisfy

```math
(r\partial_r+\Lambda)Z=rF(r,y,Z,\partial_y Z),\quad Z(0,y)=0,
```

where $`y`$ comprises time and two angular coordinates, $`\Lambda`$ is diagonal with entries zero or two, and $`F`$ is analytic and affine in first derivatives. In particular it contains no radial derivatives. At each positive degree $`n`$ the coefficient is determined by dividing the previous right-side coefficient by $`n+\Lambda_{ii}`$.

For convergence at a chart center take a scalar series $`M`$ dominating all components of $`F`$ by replacing coefficients by absolute values, summing the finitely many components and substituting a common scalar variable for all unknowns and common derivative variables for their respective derivatives. This series converges in a smaller polydisk. The ordinary Cauchy–Kowalevski equation $`\partial_r z=M(r,y,z,\partial_y z)`$ with zero trace has a convergent expansion with nonnegative coefficients. Coefficient induction in $`r`$, retaining power series in $`y`$, gives domination by $`z`$ since $`1/(n+\Lambda_{ii})\le1/n`$. This proves convergence. Uniqueness by recurrence patches the sphere charts, with a common radius on a compact shorter time interval.

The unused radial curls follow exactly. The two evolution residuals are radial and divergence-free on the punctured tube, hence their radial components times $`r^2`$ are independent of $`r`$. At zero these constants are $`\partial_t f_0-\mathrm{curl}_S h_0=0`$ and zero respectively (the magnetic radial residual times $`r^2`$ vanishes). Fluxes tend to $`4\pi Q`$ and zero. No curl produces a line distribution since $`NH=O(1/r)`$ and $`NE=O(1)`$ have vanishing surface terms. This proves the distributional equations, with the static delta in comoving coordinates transforming to the prescribed charge current.

## Initial data and openness

Here is one precise restricted Cauchy class. Use the initial instantaneous rest plane. Require the weighted variables analytic in $`r,\omega`$ near zero and $`f>0`$ there, with the given flux. Compute formal time derivatives recursively at positive radius from the original two evolution equations and constitutive relations. Require all weighted time jets to extend analytically to $`r=0`$ and the trace series of $`h`$ in time to converge analytically jointly with the angles. These are initial-jet conditions. They do not assume convergence of the full spacetime series. Indeed the radial equations force the traces of all other jets as above. At each successive radial degree they determine the entire formal time series by the same recurrence. Thus the prescribed initial analytic collar equals the time-zero slice of the constructed germ by equality of its radial Taylor coefficients. Conversely the free traces constructed above supply such data.

One may use fixed smaller complex collars with uniform norms for the analytic initial data, acceleration and convergent trace of $`h`$, and high Sobolev norms outside a smaller ball, relative to these conditions and the divergence constraints. Around the rest solution $`a=h_0=0,\ f_*=Q`$ the majorant can be chosen uniformly on smaller domains by Cauchy estimates and uniform analytic inversion. Choose a sufficiently small neighborhood and restrict to $`|a(0)|>0`$, a nonempty relatively open choice (for example take small nonzero constant acceleration). Initial position and frame can be freely transformed.

To extend the example to space, splice the two initial fields to static Coulomb $`D`$ and zero $`B`$ on a fixed overlapping annulus inside the common radius. Correct the cutoff divergence by smooth compactly supported vector fields there, possible since each error has zero integral by the fluxes. Explicitly for an error $`b(r,\omega)`$ subtract its spherical mean, solve the spherical Laplace equation for the remainder and use $`r`$ times the tangential gradient of the solution. The mean is handled by the radial field $`r^{-2}\int_{r_1}^r s^2\bar b(s)ds`$. Use the opposite sign to cancel the errors. This is a small perturbation of static data on the fixed annulus. Arbitrary small smooth divergence-free exterior perturbations with finite Sobolev norms are also allowed.

Away from the inner collar use ordinary symmetric hyperbolic local existence. In fact the Hessian of $`W`$ is positive definite at every $`(D,0)`$ (the two diagonal blocks are the Hessian of $`\sqrt{1+|D|^2}`$ and $`[(1+|D|^2)I-DD^T]/\sqrt{1+|D|^2}`$). This holds uniformly near the bounded exterior background. The constant curl block matrices for the paired equations are symmetric, hence this Hessian symmetrizes the principal part. One can extend across a smaller ball by smooth cutoff for this auxiliary evolution without imposing interior constraints. Divergences propagate where imposed. Finite speed and local uniqueness on the overlap glue it to the germ for short positive time. The comoving and inertial evolutions agree there by covariance.

Finally $`W=O(r^{-2})`$, $`D\times B=O(r^{-1})`$ in the comoving frame. The spatial stresses too are $`O(r^{-2})`$, by the constitutive products $`D_i E_j,B_i H_j`$ and the energy. Bounded changes of frame and comparable spatial distances to the worldline on local spacelike slices give integrability of every requested component, including on inertial time slices.

## Context and sources

Chruściński, hep-th/9712161, Sections 2–3, supplies the comoving equations and formal asymptotics. I use a prescribed trajectory without imposing a self-force law. The new step is an analytic convergence argument, including the constraints, rather than assuming an expansion exists. See also the force discussion in arXiv:1907.11239 and the recent perturbative context in arXiv:2611.15993. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8109) · [arXiv hep-th/9712161](https://arxiv.org/abs/hep-th/9712161) · [arXiv 1907.11239](https://arxiv.org/abs/1907.11239) · [arXiv 2611.15993](https://arxiv.org/abs/2611.15993)
