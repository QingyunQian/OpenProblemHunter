# Accelerated Born–Infeld germs with openness only within the analytic compatibility class

Prescribed analytic acceleration and a family of singular initial data satisfying all orders of compatibility at the charge. I prove local existence and integrability for that family. Openness is relative to the analytic compatibility conditions below, with independent smooth exterior perturbations.

A change of tangential variables reduces the full nonlinear equations to a regular singular radial system with shifts 0 and 2. A convergent majorant gives solutions with energy density $`O(r^{-2})`$ in a tube about the charge. The data include time-dependent and angularly nonconstant free traces.

## Restricted Cauchy theorem

Fix a rectilinear or curved future-directed timelike worldline with a Fermi–Walker frame, proper-time parametrization and real analytic acceleration components extending holomorphically to a disk about zero. Fix the charge, its initial point, rest plane and initial frame. Use units and weighted unknowns as below. For the local statement the data on the initial punctured ball must satisfy the following conditions.

1. Both ordinary divergences vanish there, the fluxes are $4\pi Q,0$, and $(f,d,g,q)$ extend analytically across the radial endpoint with their indicated angular types and $f(0,\omega)>0$. All conditions at zero concern the resolved sphere, not an analytic extension in Cartesian coordinates. The constitutive fields and the jets below use the positive square-root branch.
2. Starting with these Cauchy data, compute successive proper-time derivatives at positive radius by the two evolution equations, differentiating the prescribed lapse as well. For **every** order the jets of $f,d,g,q,u,h$ so obtained must be analytic through the radial endpoint. Their endpoint series must satisfy the three trace equations displayed below as formal series, including $\int f_*=4\pi Q$. The definitions of $d,q$ through the constitutive inverse hold also at zero. Here $f_*$ is the initial radial trace. This is an infinite family of equality conditions on the initial germ, including cancellation of all negative radial powers.
3. The time Taylor series of the endpoint jets of $h$ must converge to a jointly analytic tangent field in time and angle. No convergence in time of the other initial jets is assumed.

These conditions are necessary and sufficient for the initial germ to be the slice of a unique solution analytic in the weighted variables near the resolved charge. In a neighborhood of rest they admit a common smaller collar and time. To state the exterior conclusion fix analytic chart extensions on a finite sphere atlas with compact smaller charts, a time disk for the acceleration and trace in item 3, and a radial disk for the initial weighted data. Use the relative topology of the sup norms on these fixed complex domains together with the exterior $H^m$ norm of the difference from the static Coulomb fields outside a fixed smaller ball, for integer $m\ge4$. Require divergence-free matching on the overlapping collar. The charge, analytic compatibility equalities and trace convergence are part of the data space. In a sufficiently small relative neighborhood of rest, each such datum has a short-time solution off the prescribed line satisfying the sourced equations distributionally, with locally integrable field energy and momentum. Nonzero initial acceleration selects a nonempty relatively open subset when worldlines also vary. This gives no open ball of unrestricted finite-energy data.

## Details of convergence, compatibility and the exterior extension

**Correct curl.** Since $B_{\rm tan}=rq$ and $(NE)_{\rm tan}=ru$, multiplying the tangential Faraday equation by $rJ$ gives $r^2 J q_t=\partial_r(r^2u)-\nabla_SU$. Division by $r$ produces $rJq_t$ in the displayed radial system. Thus time is a tangential analytic variable with one power of $r$ on the right after the trace is removed.

**Majorization.** Use the ordinary [Cauchy–Kowalevski theorem](https://www.math.mcgill.ca/gantumur/math580f11/downloads/notes2.pdf) for a first-order system in normal form. For background on the singular method see [Rendall, Fuchsian analysis](https://doi.org/10.1088/0264-9381/17/16/313). No existence theorem for an unspecified singular system is needed. On a centered chart let $y=(t,\theta_1,\theta_2)$ in translated coordinates. After subtracting the zero-radius traces, expand $F_i$ in $r,y,Z,\partial_y Z$ at the origin. Invertibility at the trace follows from the explicit inverse in the text, with uniform distance from the zero of the radicand on a small complex neighborhood of rest. Shrinking the charts once, the acceleration, traces and their first tangential derivatives are uniformly bounded by Cauchy estimates. The analytic implicit function theorem on a finite cover then bounds all the coefficient functions on common smaller polydisks. In particular there are fixed $C,R>0$ bounding each Taylor coefficient of total degree $j$ by $CR^{-j}$.

For $m_0$ unknown components a scalar majorant is
$$M=\frac{C}{1-(r+\sum y_i+m_0 z+m_0\sum p_i)/R} .$$
Multinomial coefficients dominate each monomial after identifying components. The regular equation $z_r=M(r,y,z,\partial_yz)$, $z(0,y)=0$, has a convergent solution near zero by the ordinary theorem. Its formal coefficients are nonnegative by recursion. If coefficients through radial order $n-1$ of every component are bounded coefficientwise in the tangential variables by those of $z$, the same holds after tangential differentiation. Products and sums preserve domination. The right side at order $n-1$ is therefore dominated by the scalar one. Division by $n+\Lambda_{ii}\ge n$ closes induction, starting from zero initial coefficient. This proves absolute convergence on smaller polydisks, with a common radius and time from the same scalar equation. Overlapping charts agree by formal uniqueness. Positivity and the Fermi coordinate condition persist on a smaller real collar by the same uniform bounds.

**Exact trace characterization.** Formal differentiation of the algebraic definitions and PDE at positive radius gives a formal time series whose coefficients are analytic radial germs by condition 2. The divergence jets follow by taking divergences of the curls. Thus the multiplied radial equations hold as double formal series, coefficient by coefficient. Their order-zero series are fixed by items 2 and 3. At positive radial order the diagonal recurrence uniquely determines the entire formal series in time from lower radial orders, with tangential derivatives taken formally. It must equal the double expansion of the convergent solution just constructed. At time zero equality of radial series gives equality on a real collar by analyticity. Conversely a solution analytic in these variables satisfies all the stated jet conditions by differentiation, including convergence of the endpoint series. This proves both implications without an assumption on factorial bounds for the higher time jets of the full fields.

**Exterior construction and overlap.** For existence of matching data choose radii $0<R_1<R_2$ strictly inside the common collar. Cut off to Coulomb and zero across this annulus with a smooth radial cutoff flat at both ends. For the resulting error $b$ of either divergence, $\int r^2\bar b(r)dr=0$ by equality of fluxes. The tangential correction $-r\nabla_S\Delta_S^{-1}(b-\bar b)$ contributes $-(b-\bar b)$ to divergence, and the radial correction in the text with negative sign contributes $-\bar b$. Both vanish on end collars. Spherical elliptic estimates and the fixed radii give continuity into the exterior Sobolev norm. Analytic Cauchy estimates on the interior band make the corrected data small perturbations of the rest data there.

For any matching datum, cut off the auxiliary exterior Cauchy fields inside a still smaller ball where they are bounded, extending them smoothly to the full rest plane. The interior extension need not solve the constraints. The positive Hessian argument below gives a uniform symmetrizer on a compact neighborhood of the bounded static auxiliary profile. Apply the local energy theorem for [quasilinear symmetric hyperbolic systems](https://www.math.cmu.edu/~iantice/notes/quasilinear_hyperbolic_systems.pdf) in inertial coordinates. The $H^m$ bounds and uniform positive symmetrizer give a common short lifespan and speed bound $c$. The divergences remain zero wherever initially zero. Choose an intermediate sphere strictly within the initial overlap, at distance $\delta>0$ from both edges. On a smaller time interval its inertial backward cones of radius $c|t|<\delta/3$ and a small open band around them stay in the overlap of the two solutions, using continuity of the moving coordinates. The difference energy estimate in these cones is bounded by a constant times its integral in time, with nonpositive lateral flux. Initial difference zero implies equality by Gronwall. This provides an open matching band, hence no additional distributional surface source. The radial residual and energy checks below apply to the glued solution.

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
(r\partial_r+2)u=\nabla_S A+r\nabla_S U_2+r J\partial_t q .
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
