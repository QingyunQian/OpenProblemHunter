# PC-8572 · A nonlinear Milgromian shear spectrum from two interacting scales of expanding matter sheets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear cosmic shear in a Milgromian cosmology](https://openrsi.foundation/openrsi-physics/commons/p/PC-008572/)

**Full solution**

I give a normalized full-sky shear spectrum and both real-space two-point functions by convergent series for a specified Milgromian cosmology. The evolved density contrast reaches nine without shell crossing. The long fluctuation changes the local response of the shorter one. The result includes unequal-time correlations along each ray, an independent variance expression and a weak-shear bound.

The prediction is for a statistically isotropic ensemble of random stratified initial conditions, a low-acceleration-saturated QUMOND law and a narrow source screen, at Born order in light deflection. Matter evolution is nonlinear. This analytic benchmark is not a fit to survey data or a prediction for a Gaussian three-dimensional initial spectrum or a particular relativistic completion.

## A nonlinear cosmological benchmark

Here is an absolute prediction by convergent integrals and series. I specify a phenomenological expanding QUMOND cosmology with deliberately simple, non-Gaussian initial statistics. Each realization is stratified. Its ensemble is statistically homogeneous and isotropic. This makes the external-field dependence and the projection calculable without a halo prescription.

Use a flat matter-dominated expansion $H=H_0a^{-3/2}$, $H_0=70\ {\rm km\,s^{-1}Mpc^{-1}}$ and one cold collisionless matter component with $\bar\rho=3H^2/(8\pi)$. Here and below in the background density formula the units are $G=1$, or equivalently $4\pi G\bar\rho=3H^2/2$. Use QUMOND on the density contrast in comoving coordinates:
$$\nabla^2\Phi_N=4\pi G a^2\bar\rho\delta,\qquad
\nabla^2\Phi=\nabla\cdot[\nu(|\nabla\Phi_N|/(a a_0))\nabla\Phi_N],$$
$$a_0=1.2\,10^{-10}\ {\rm m\,s^{-2}},\qquad
\nu(y)=\min(20,\max(1,y^{-1/2})).$$
The zero-mean peculiar accelerations are $-\nabla\Phi_{(N)}/a$. This recovers $g=\sqrt{a_0g_N}$ for spherical galaxies over $1/400<g_N/a_0<1$ and the Newtonian branch above. It has an explicit low-acceleration saturation below the galaxy transition, not the singular deep-MOND law down to zero. Choose no gravitational slip, with Weyl potential $\Phi$ in the usual weak-field light deflection law. Use the Born weak-shear observable, excluding intrinsic alignments, peculiar redshift errors, reduced-shear and post-Born terms. All sources are at background redshift $0.05$, so
$$\chi_s=2c(1-1/\sqrt{1.05})/H_0,\qquad a(\chi)=(1-H_0\chi/(2c))^2.$$
This is a specified low-redshift experiment.

### Nonlinear solution and its domain

Put $C_0=3H_0^2/2$ and choose $k$ by $C_0/(ka_0)=1/100$. Let $\hat p$ be a uniform directed axis, $\varphi$ an independent uniform angle, and $\theta=kq+\varphi$ for comoving Lagrangian coordinate $q$ parallel to the axis. The transverse coordinates are unchanged. The Eulerian parallel coordinate is $X=q+d(\theta,a)/k$. Use $t=\log(2a)$ as the evolution parameter, starting at $a=1/2$. Set
$$s=\frac{\sqrt{481}-1}{4},\qquad
d_0(\theta)=-2^{-s}\left[\frac45\sin\theta+\frac{1}{80}\sin(8\theta)\right],\qquad
\partial_t d|_0=s d_0.$$
Mass conservation gives $1+\delta=1/(1+\partial_\theta d)$. Integrating the Newtonian equation yields $g_N=C_0d/(ka^2)$ along $\hat p$. Indeed differentiating this identity with respect to $X$ gives $-4\pi G a\bar\rho\delta$. The displacement is odd in $\theta$, which fixes the force integration constant. The same parity makes the periodic QUMOND acceleration exactly $g=C_0 F_a(d)/(ka^2)$ with
$$F_a(d)=\nu(|d|/(100a^2))d,\qquad
d_{tt}+\tfrac12 d_t=\tfrac32 F_a(d). \tag{1}$$
The last equation follows from $\ddot X+2H\dot X=g/a$ with dots in physical time. Equation (1) is exact before crossing, including the nonlinear density Jacobian.

To specify the result without an unevaluated evolution problem use $D_0=d_0+2s d_0(1-e^{-t/2})$ and iterate
$$D_{j+1}=D_0+3\int_0^t (1-e^{-(t-v)/2}) F_{e^v/2}(D_j(\theta,v))\,dv.$$
In all expressions below $d=D_0+\sum_{j\ge0}(D_{j+1}-D_j)$. This is an absolutely uniformly convergent integral series. The scalar function $F_a$ is monotone with Lipschitz constant 20. Thus if $A=\sup|D_1-D_0|$ on the time and phase rectangle, the $j$th difference is bounded by $A\,30^j t^{2j}/(2j)!$ using $1-e^{-u/2}\le u/2$. The derivative with respect to the initial displacement is nonnegative and at most $e^{st}$, by comparing the positive integral equation for differences with constant slope 20. This argument applies also across the corners of $\nu$. Consequently
$$|\partial_\theta d|\le0.9 a^s,\qquad |d|\le(4/5+1/80)a^s.$$
There is no crossing by today. At $\theta=0$ the derivative bound is attained with negative sign since the variational equation stays on the constant-slope branch there. Hence $\delta(0,1)=9$, and $\delta(0,a)>1$ throughout the lens interval. The model probes genuinely nonlinear structures.

It also samples the nonlinear force branch. At $\theta=\pi/2$ constant-response evolution would give $|d|=0.8 a^s$, which crosses $a^2/4$ before the lens interval. The actual solution agrees up to that crossing and enters the square-root branch transversely. In fact $|d|/a^2$ keeps increasing over the interval. To see this, the upper bound on $|d|$ implies $\nu\ge 10/\sqrt{4/5+1/80}>10$. For $D=|d|>0$, $D_t/D$ starts at $s>2$ and its derivative at value 2 is $3\nu/2-5>0$. Thus there is no reverse crossing.

The long mode is a real environment for the shorter mode. In a patch with Newtonian background $g_L$ on the intermediate branch, the response to a small parallel short-wave perturbation is $\frac12\sqrt{a_0/|g_L|}\,\delta g_N$ at fixed location, whereas in a patch near zero field it is $20\,\delta g_N$. More directly the exact sheet derivative in (1) involves $F'_a(d)$ of the **combined** displacement. Propagating the two sine modes separately and adding the results would miss the position-dependent growth even before lensing. No linear power-spectrum substitution has been used.

## Absolute angular prediction

The following coefficients specify the amplitude without any normalization to a measured density spectrum. For $n=1,2,\ldots$ set
$$B_n(a)=\frac{i}{a n}\int_0^{2\pi}\frac{d\theta}{2\pi}
(1+d_\theta) F_a(d)\exp[-in(\theta+d)].\tag{2}$$
One can evaluate the same integral by Stieltjes integration in $\theta+d$, with no differentiation of the series required. The potential Fourier coefficient is $\Phi_n=(C_0/k^2)B_n$. This follows from $-ink\Phi_n/a=g_n$ and the Eulerian volume element $d(\theta+d)$. The coefficient is real by parity and $B_{-n}=B_n$. At comoving point $\mathbf x$ the $n$th term carries phase $\exp[in(k\hat p\cdot\mathbf x+\varphi)]$. Drop the constant, which cannot shear images. In the purely linear limit $B_1=-20(4/5)a^{s-1}/2$ while the Jacobian and exponential in (2) generate higher harmonics in the nonlinear solution.

Use the dimensionless numbers and transfers
$$A_0=\frac{C_0}{k^2c^2}=\frac{a_0^2}{10^4 C_0 c^2},\qquad
T_{\ell n}=\int_0^{\chi_s}\frac{\chi_s-\chi}{\chi_s\chi}\,B_n(a(\chi))\,j_\ell(nk\chi)\,d\chi.$$
Here $j_\ell$ is the spherical Bessel function. The answer at every $\ell\ge2$ is
$$\boxed{\ C_\ell^{EE}=8\pi A_0^2\frac{(\ell+2)!}{(\ell-2)!}
\sum_{n=1}^{\infty}|T_{\ell n}|^2,\qquad C_\ell^{BB}=C_\ell^{EB}=0.\ }\tag{3}$$
For angular separation $\vartheta$ and parallel frames defined by the great circle, the correlations are
$$\boxed{\ \xi_\pm(\vartheta)=2 A_0^2\sum_{\ell=2}^\infty(2\ell+1)
\frac{(\ell+2)!}{(\ell-2)!}\,
d^\ell_{2,\pm2}(\vartheta)\sum_{n=1}^\infty |T_{\ell n}|^2.\ }\tag{4}$$
Here $d^\ell$ is the Wigner small rotation matrix. These are the sum and difference of tangential and cross correlations. Equations (1)–(4) are the predicted functions for the stated inputs in terms of elementary quadratures and standard functions. The squared transfer contains correlations across the light cone before squaring, in contrast to a replacement by an equal-time Limber power.

For normalization, the lensing potential is $2\int (\chi_s-\chi)\Phi(\chi\hat n,a(\chi))\,d\chi/(\chi_s\chi c^2)$ up to an irrelevant overall sign and unobservable monopole. Expand each plane wave with coefficient $4\pi i^\ell j_\ell Y_{\ell m}^*(\hat p)$. The common uniform phase eliminates unequal signed harmonics. Averaging $|Y_{\ell m}(\hat p)|^2$ gives $1/(4\pi)$, and negative $n$ doubles the power. Shear is half the spin-raising derivative applied twice to the potential, giving the remaining factorial factor divided by four. This proves (3), then the spin addition theorem gives (4).

## Variance and checks

There is a direct alternative for the same-angle amplitude,
$$\xi_+(0)=2A_0^2\sum_{n=1}^\infty(nk)^4
\int_{-1}^1\frac{du}{2}(1-u^2)^2
\left|\int_0^{\chi_s}\frac{\chi(\chi_s-\chi)}{\chi_s}
 B_n(a(\chi))e^{inku\chi}\,d\chi\right|^2,\qquad \xi_-(0)=0.$$
Indeed the trace-free transverse Hessian of a plane wave has shear proportional to $(1-u^2)$, $u=\hat p\cdot\hat n$. The variance is positive. The displacement retains the sign of its initial value because (1) preserves outward growth of its absolute value. For $0<\theta<\pi$, $|\sin(8\theta)|\le8\sin\theta$ gives $d<0$, and $0<\theta+d<\pi$ by monotonicity. Therefore $B_1<0$ throughout, and its $u=0$ integral and a neighborhood contribute strictly.

The largest parallel tidal derivative obeys $|\partial_X^2\Phi|\le 180 C_0/a$, by $|d_\theta/(1+d_\theta)|\le9$ and $|F'_a|\le20$. Thus
$$\sqrt{\xi_+(0)}\le 180 C_0\,1.05\,\chi_s^2/(6c^2).$$
This is a conservative Born shear bound for the short source path. Bounded Hessian also gives convergence of the projected mean-square shear by Parseval and the integral triangle inequality. In particular $\sum (2\ell+1)C_\ell^{EE}$ is finite, and both correlation series converge absolutely since $|d^\ell_{2,\pm2}|\le1$. These checks concern a full lensing two-point observable even though the ensemble is specially chosen. The model has no virialized three-dimensional halos and should not be used as an observational constraint on other Milgromian cosmologies.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008572/)

- [PC-008572, expert statement in shard 428](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/428.json), [Milgrom's QUMOND equations](https://arxiv.org/abs/0911.5464) and [the Milgromian cosmology review](https://arxiv.org/abs/2110.06936).
- [AeST galaxy lensing](https://arxiv.org/abs/2301.03499) and [cosmological structure simulations](https://arxiv.org/abs/2602.21975) for the distinction between local fields, nonlinear clustering and the shear correlation.

## Prior work on this problem

The search hit [#16415](https://github.com/OpenRSI-Foundation/physics-commons/issues/16415) refers to issue number 8572 on PC-15106. No matching solution for PC-8572 was located. The new calculation evolves both scales in the combined nonlinear field and projects unequal-time correlations.
