# Turbulent transport weakens flux-frozen amplification in a dynamo-free collapse

**Partial result.** In the planar collapse model, mixing increases the loss of the mean-zero axial fluctuation relative to direct diffusion of the initial mode. A uniform axial field undergoes exactly flux-frozen compression. The normal field is a passive scalar in the rescaled variables. The fixed-time deficit disappears in the ideal limit, so high magnetic Reynolds number amplification remains open.

## Existence result

Restrict the slowdown statement to the compensated fluctuation at positive diffusivity. I exhibit a self-gravitating planar contraction in which the compensated field cannot grow at all. Mixing by the nonlinear velocity field nevertheless produces an additional, strictly positive deficit in compressional amplification, beyond direct diffusion of the initial length scale. This separates transport from dynamo saturation.

The field is **normal to the collapsing plane**. Consequently its ideal compression exponent is one, since flux threads a contracting area and the uncontracted length stays fixed. The conclusion concerns rms field, not a change of the global signed flux. It does not require a resistivity-independent reconnection rate.

## Self-gravity and an invariant sector of MHD

Use a homogeneous cylindrical background, uniform along $z$, with no axial motion. Work in an interior comoving patch with periodic peculiar fields on $[0,2\pi]^2$. This is the homogeneous-collapse approximation, with the mean gravity kept explicitly and no transverse density contrast. The peculiar gas motion is solenoidal, as in the incompressible limit for subsonic fluctuations, and the pressure enforcing it is a constraint. The construction does not impose a barotropic pressure law. It describes the interior, without modeling a cloud's edge or an exterior return flux.

Let physical transverse position be $\mathbf x=a(t)\boldsymbol\xi$, $\rho=\rho_0/a^2$, $H=\dot a/a$, and
$$
 \mathbf v=H\mathbf x+a^{-1}\mathbf u(\boldsymbol\xi,\tau),\qquad
 \dot\tau=a^{-2},\qquad \nabla_\xi\cdot\mathbf u=0,\qquad
 \mathbf B=a^{-2} b(\boldsymbol\xi,\tau)\,\mathbf e_z .
$$
The interior solution of Poisson's equation is $\mathbf g=-2\pi G\rho\,\mathbf x$. Thus $\ddot a=-2\pi G\rho_0/a$ supplies the background acceleration. In units $4\pi G\rho_0=1$ the branch falling from rest at $a=1$ obeys $\dot a=-\sqrt{-\log a}$ and $\tau=\sqrt\pi\,\mathrm{erfi}(\sqrt{-\log a})$. This follows by multiplying the acceleration equation by $\dot a$ and integrating twice. In particular the rate of contraction is set by gravity.

With constant kinematic viscosity $\nu$ and magnetic diffusivity $\eta$, continuity and the magnetic divergence constraint hold identically. Magnetic tension vanishes because $\partial_z=0$. The remaining magnetic force is a pressure gradient. Set gas plus magnetic pressure to a spatial constant plus $\rho_0 a^{-4}\Pi$ and choose the constant large enough for positive gas pressure on the interval of interest. After cancellation of the mean acceleration the momentum and induction equations become
$$
 \partial_\tau\mathbf u+\mathbf u\cdot\nabla\mathbf u
 =-\nabla\Pi+\nu\Delta\mathbf u,\qquad
 \partial_\tau b+\mathbf u\cdot\nabla b=\eta\Delta b ,
$$
where all derivatives are comoving. In the first equation, differentiating $a^{-1}\mathbf u$ along a trajectory cancels its $H$ term against advection of the background, leaving $a^{-3}$ times the peculiar acceleration. In the second, the ideal compression term $-B_z\nabla\cdot\mathbf v=-2HB_z$ cancels the derivative of $a^{-2}$. There is no stretching source and no seed in any other field component. These reductions work at finite magnetic amplitude with the pressure constraint. They require neither a prescribed turbulent diffusivity nor an imposed dynamo law.

## Strict excess loss and where the flux goes

For nonzero net flux write $b=\bar b+b'$ with $\bar b$ the spatial mean. Incompressibility and periodic boundaries give $\partial_\tau\bar b=0$. The advection and diffusion operators annihilate constants, so the same scalar equation holds for $b'$. Consequently
$$
 \langle B_z^2\rangle=a^{-4}\left(\bar b^2+\langle (b')^2\rangle\right),
 \qquad \langle B_z\rangle=a^{-2}\bar b .
$$
The uniform term has no extra transport loss, for every velocity. If $b'$ is initially zero it remains zero. For initial data $b_0+\sin\xi_1$, the mean-square deficit relative to the corresponding unmixed solution comes entirely from the sine component. A deficit of rms amplification therefore cannot be interpreted as a loss of the global signed flux.

Start with $b(\xi,0)=\sqrt2\sin\xi_1$. Write $\langle\cdot\rangle$ for the comoving area average and $M=\langle b^2\rangle$. Its mean remains zero. Integration by parts gives
$$
 \frac12 M'=-\eta\langle|\nabla b|^2\rangle,\qquad
 K(\tau)=\frac{\langle|\nabla b|^2\rangle}{M}\ge1.
$$
The inequality is the first nonzero periodic Laplacian eigenvalue. Consequently the comoving magnetic norm is nonincreasing for **every** allowed turbulent velocity. It is conserved in ideal MHD. For $L=\log(\rho/\rho_0)>0$ the finite-interval amplification exponent is exactly
$$
 \alpha=\frac{\log(B_{\rm rms}/B_{{\rm rms},0})}{L}
 =1-\frac{\eta\tau}{L}
  -\frac{\eta}{L}\int_0^\tau (K(s)-1)\,ds .
$$
The first loss is present even at rest in the comoving frame. The second is entirely due to transfer out of the first shell. It is strictly positive if $\mathbf u(\xi,0)\cdot\nabla b(\xi,0)$ has any component outside that shell. Indeed the initial derivative has that component, so by continuity the energy outside the first shell is positive over a nonempty interval. This condition holds for an open set of smooth finite-band turbulent initial data. For fixed positive time and smooth velocity, the second term and excess both vanish as $\eta\to0$. For instance the gradient-energy estimate $\|\nabla b(\tau)\|_2\le\|\nabla b(0)\|_2\exp\int_0^\tau\|\nabla u\|_\infty ds$ bounds the total loss by a constant times $\eta$. Thus for sufficiently small **positive** $\eta$ one has $0<\alpha<1-\eta\tau/L<1$. This proves a slowdown while the physical field still grows.

The transport is visible independently of the energy identity. For a comoving material patch $D(\tau)$ transported by $\mathbf u$, the physical flux is $\int_D b\,d^2\xi$ and its derivative is $\eta\oint_{\partial D}\partial_n b\,ds$. Turbulent motions stretch and fragment the scalar pattern. In Fourier variables the excess loss weights each transferred component by $|\mathbf k|^2-1$. Advection alone conserves the total variance, but its redistribution raises the gradient available for flux exchange and cancellation across material boundaries. The signed flux of the whole periodic domain remains conserved. The example does not assert loss of net axial flux from a closed cloud.

## Nonlinear verification

The vorticity calculation uses an unforced decaying two-dimensional Navier–Stokes flow. Random-phase vorticity is initially supported on $3\le|\mathbf k|\le6$ with the positive second wavenumber and their conjugates. The code normalizes initial rms velocity to one and sets $\nu=0.005$. It advances that velocity and four induction equations in the **same flow**, with $\eta=0,0.020,0.010,0.005$. Initial magnetic Reynolds numbers based on inverse magnetic wavenumber one are infinite, 50, 100 and 200. These are finite-scale tests. The theorem above does not depend on the magnitude of these Reynolds numbers.

The periodic pseudospectral method drops modes at or above one third of the grid count per coordinate before returning nonlinear products to the state. Time integration is classical fourth-order Runge–Kutta. At $\tau=2$ the self-gravitating contraction gives $a=0.531369$ and $\rho/\rho_0=3.541667$. On the $144^2$ grid the results are

| $\eta$ | Physical rms gain | Fitted endpoint exponent | Unmixed exponent | Final $K$ |
|---:|---:|---:|---:|---:|
| 0 | 3.54167 | 1.000000 | 1.000000 | unresolved small scales |
| 0.020 | 2.82876 | 0.822269 | 0.968369 | 8.21 |
| 0.010 | 3.00347 | 0.869658 | 0.984185 | 13.84 |
| 0.005 | 3.15505 | 0.908593 | 0.992092 | 22.70 |

The maximum positive-diffusivity exponent change from $108^2$ to $144^2$ was $1.36\,10^{-5}$ or less. Independently accumulating $\eta K$ and comparing to the final log norm gave an error below $10^{-7}$ on the finest grid. At the smallest nonzero diffusivity the high-wavenumber tail above one quarter the grid count held about $1.2\,10^{-4}$ of the magnetic power. The ideal run is only a variance-conservation control. Its increasingly fine gradients do not converge at these resolutions.

This establishes the requested possibility and identifies a concrete mechanism in a self-gravitating, dynamo-free sector. It leaves open a different question, namely whether the deficit has a nonzero dissipative-anomaly limit in a rough three-dimensional cloud. In the smooth fixed-time limit here it vanishes.
