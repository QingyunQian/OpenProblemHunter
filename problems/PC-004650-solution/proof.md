# Rolling-resistance-dependent stability in a prepared periodic chain lattice

The rolling spring is part of the model. At zero rolling resistance a nonuniform bending mode can relax its material shear by spinning the disks. Precompression contributes negative transverse geometric stiffness in this same direction. Hence the stability threshold tends to zero as the rolling spring is removed.

I use the stiffness option and the operational definition in the question. This gives a solvable example with a nonzero **stress** interval at large stiffness. Its strain width vanishes if stresses must stay bounded. The distinction involves both time and size limits.

## Packing and protocol

Take $`n\times n`$ rough unit-diameter disks, $`n\ge8`$, in a periodic square of spacing $`d=1.05`$ along $`(1,-1)/\sqrt2`$ and $`(1,1)/\sqrt2`$. Thus $`\phi=\pi/(4d^2)=0.71238`$. In this preparation unsheared isotropic compression first develops contacts at $`\phi=\pi/4`$. Below that there are no forces. Just above it both sets of chains carry load. Stability of each chain modulo translation is shown below, and intersecting families remove relative translations.

Use area-preserving pure shear with stretches $`e^{-\gamma},e^\gamma`$ along those axes. The measured stress is the magnitude of the lab off-diagonal contact stress. Increase $`\gamma`$ from zero at speed $`g>0`$. Reverse at the selected state by decreasing $`\gamma`$ by $`h=.01`$ at the same speed. The test passes when a wrapping compressive force path carrying nonzero shear stress disappears completely by the end of reversal.

For clarity fix a rough contact law including rolling resistance. Use zero temperature, no inertia and equal drag $`\zeta`$ for rotation and translation in diameter units. Drag is relative to the affine velocity and its spin, here zero spin. Disks can move independently. On a closed contact of length $`r`$ use the sticking energy

```math
U=\tfrac k2(1-r)^2+\tfrac k4(\phi_{ij}-\bar\theta)^2
       +\tfrac{k}{16}(\theta_j-\theta_i)^2,
 \qquad \bar\theta=(\theta_i+\theta_j)/2 .
```

Angles are unwrapped changes of bond direction and disk rotations since contact birth. The normal force is $`F=k(1-r)`$. Limit the magnitude of tangential force to $`.6F`$ and the relative rolling couple to $`.1F`$ in diameter units, by truncating the corresponding elastic angular extension on yield. Erase memory at opening. This is an objective small-slip model. In all states on the path both angular springs are strictly unstressed. Their role is to stabilize perturbations under compression.

## Loading branch

The affine solution with zero spin is exact, since opposite forces cancel and all drag forces vanish. Put $`\gamma_c=\log d`$ and $`x=\gamma-\gamma_c`$. In the small positive $`x`$ range below, $`r=e^{-x}`$ along the first axis. The other spacing is $`d^2e^x>1`$ and no further neighbors touch. There are $`n`$ freely translating wrapping chains, each with $`n`$ equal normal forces. The virial with area $`n^2d^2`$ gives

```math
\tau(x)=\frac{k}{2d^2}e^{-x}(1-e^{-x}).
```

A reversal loses every force after strain $`x`$, hence exactly the states with $`0<x\le h`$ pass on this branch. Even the full reversal stops at positive $`\gamma`$, avoiding the other family. A test of full rigidity in all directions would classify the same state differently.

## When is this branch supported?

Infinitesimal displacements of a chain have longitudinal part $`a`$, transverse part $`b`$ and spin $`\theta`$. With $`D`$ the forward difference and $`W`$ the two-site mean, twice the quadratic energy divided by $`k`$ is

```math
\|Da\|^2+\tfrac12\|Db/r-W\theta\|^2+
 \tfrac18\|D\theta\|^2-\tfrac{1-r}{r}\|Db\|^2 .
```

The last term comes from compressive prestress. For a Fourier mode $`q=2\pi j/n`$, write $`u=\sin^2(q/2)`$. The rotational diagonal of the transverse block is $`1/2`$. Its Schur complement is

```math
4u\left(\frac{u}{2r^2}-\frac{1-r}{r}\right).
```

Thus the translations at $`q=0`$ cost nothing and all other motions cost positive energy exactly up to the first buckling point

```math
u_n=\sin^2(\pi/n),\qquad
 x_b=-\log\frac{1+\sqrt{1-2u_n}}2,\qquad
 \tau_b=\frac{k u_n}{4d^2}.
```

At any fixed interior point the force caps have positive slack, so this tangent calculation gives local stability. Relative chain translations preserve the load in a neighborhood. For $`x>x_b`$ just beyond the threshold, an exactly affine computation with no perturbations could misleadingly continue on the unstable branch. I exclude this continuation. Removing the rolling spring altogether would leave zero transverse material stiffness after spin relaxation for nonzero modes with $`q\ne\pi`$. Negative geometric prestress then destabilizes any x > 0. The example depends on the specified contact mechanics.

A hold inside the stable window lasts indefinitely in this athermal model. For a rate check take $`0<x\le X<x_b`$. On the complement of translations a lower bound on the dimensionless Hessian is

```math
m=\frac{u_n[u_n-2e^{-X}(1-e^{-X})]}{.5+2u_n}.
```

Indeed the determinant of the transverse block is $`u[u-2r(1-r)]/r^2`$ and its trace is at most $`.5+2u/r^2`$. Their ratio bounds the smallest eigenvalue from below and the resulting lower bound increases with $`u`$. Longitudinal and uniform spin modes also satisfy the bound. In physical coordinates the linearized drag dynamics adds an affine velocity gradient of norm $`g`$ to minus the Hessian divided by $`\zeta`$. Hence $`g<km/\zeta`$ suffices for contraction in the sticking subspace during either ramp. This is a local bound for perturbations remaining in contact, with the birth reference fixed. The exact affine protocol itself works at every rate of this overdamped law. No uniform finite perturbation tolerance at opening is implied.

## Windows and times

Let $`x_*=\min(h,x_b)`$, excluding $`x_b`$ itself. Without a stress cap the reversible branch has this fixed strain width for every $`k`$. Its loads grow proportionally to $`k`$. To test finite physical loads, resolve stresses in $`[A,B]`$ with $`0<A<B`$ independent of $`k`$. Intersect that interval with $`(0,\tau(x_*))`$ using the appropriate endpoint convention. Map any surviving endpoints back by

```math
x(s)=-\log\frac{1+\sqrt{1-8d^2s/k}}{2}.
```

No detectable interval remains if $`\tau(x_*)\le A`$. For sufficiently large $`k`$ the full prescribed stress interval passes. Its strain width is

```math
W=x(B)-x(A)=\frac{2d^2(B-A)}{k}+O(k^{-2}).
```

The network is present from first touch, remains stable under continued forward loading for $`x_b/g`$ up to marginality, and spends $`W/g`$ in the detectable passing window when the full band fits. When reversed at $`x`$, it persists for $`x/g`$ more, falling below detection after $`(x-x(A))/g`$ if it was initially detectable. In units of the imposed shear time $`1/g`$ these durations are precisely the corresponding strains. A vanishing passage time is compatible with indefinite survival on a hold.

For $`n=12`$, $`x_b=.03531`$ and $`\tau(h)/k=.004468`$. With $`[A,B]=[.1,1]`$ the numbers are

| $`k`$ | first detectable $`x`$ | upper passing $`x`$ in band | width | sufficient rate ceiling $`km/\zeta`$ at $`\zeta=1`$ |
|---:|---:|---:|---:|---:|
|100|.002212|.010000|.007788|.500|
|300|.000736|.007432|.006697|1.66|
|1,000|.000221|.002212|.001992|6.61|
|10,000|.00002205|.0002206|.0001985|70.3|
|1,000,000|.0000002205|.000002205|.000001985|7078|

The inverse image at fixed stress tends to the touching configuration with a finite unilateral reaction. A displacement-controlled perfectly rigid system cannot continue the compressed affine branch through a finite strain. It can support the limiting forces under applied load, and releases on separation. Size also matters. For fixed $`k`$, $`\tau_b`$ decays as $`k\pi^2/(4d^2 n^2)`$. Long unsupported chains lose even the fixed-stress window in that order of limits. At $`n=32`$ the buckling cutoff is already $`.004839<h`$.

[The check](check.py) assembles real-space Hessians, removes translations, checks both sides of the instability at six sizes and reproduces the load and reversal sweeps. This calculation covers a prepared ordered packing with rolling friction. It does not infer the statistics of randomly branched networks, survival after a new post-buckling arrangement, or a thermal activation time.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
