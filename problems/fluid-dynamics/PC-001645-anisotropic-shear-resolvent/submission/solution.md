# PC-1645 · Different nonzero quadrupole exponents in a single forced Navier–Stokes ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universality of higher anisotropic velocity scaling exponents](https://openrsi.foundation/openrsi-physics/commons/p/PC-001645/)

**Full solution**

In a homogeneous three-component shear solution, $\alpha_{2,20}=a$ and $\alpha_{2,2,\pm2}=b$ for arbitrary $0<a<b<2$. The forcing is smooth, confined to unit wavenumber and uniformly bounded in mean square. A temporal spectrum near the extremal shear speed gives the powers through the exact viscous resolvent. The limit holds jointly as $r\to0$ and $\nu^{1/4}/r\to0$. This refutes common component scaling in the class allowing shear transfer. A second normalization has unit mean power input at the cost of intermittent unbounded forcing variance.

This is an exact three-dimensional Navier–Stokes realization of the projection distinction in challenge #4550. The normalized forward flux tends to one in the band. The absolute flux is positive at each viscosity and decreases as $\nu^{(a+2)/4}$. The solution uses an invariant two-coordinate flow with all three velocity components allowed after rotation. Section 6 also gives a nonergodic normalization with unit mean dissipation. Neither version addresses universality restricted to fully three-dimensionally mixing states with a strong dissipation anomaly.

## 1. What is being tested

The angular example in challenge #4550 showed why an invariant norm and fixed projections are different tests. The missing step is to obtain distinct powers from a velocity field obeying the dynamics. Here is one such construction with $n=j=2$. Take arbitrary $0<a<b<2$. The powers in the same laboratory frame are

| $m$ | 0 | $\pm1$ | $\pm2$ |
|---|---:|---|---:|
| first exponent | $a$ | identically zero | $b$ |

The norm has exponent $a$. In particular keeping $a=1/2$ and changing $b$ from $1$ to $3/2$ changes the nonzero $m=2$ exponent between two stirrings without changing the norm exponent. The input is confined to spatial wavenumber one, with a fixed continuous temporal spectral shape. The result holds in a special invariant class with nonlocal forward transport. In §4 I give both absolute and relative fluxes, since an additional requirement of nonvanishing limiting energy injection would restrict the conclusion.

## 2. Random forcing and exact solution

Work on $\mathbb R^3$ with laboratory vertical $e_3$. Let $\theta$ be uniform on the circle. Use the orthonormal frame
$$
 e_y=(\cos\theta,\sin\theta,0),\qquad
 e_x=(\sin\theta,-\cos\theta,0),\qquad e_z=e_3
$$
and denote the first two coordinates by $x,y$, adding an independent uniform phase to $y$. Conditional on $\theta$ take a circular complex Gaussian spectral measure $Z$ with independent increments and control measure
$$
 \mathbb E|dZ(w)|^2=2M_\theta(w)\,dw,\quad
 M_\theta(w)=w^{a+2}+\tfrac12\cos(2\theta)w^{b+2},\qquad 0<w<1.
$$
It is positive and comparable to $w^{a+2}$. Write $\mathcal I(R)=\Re\int_0^1 e^{i(x-t\cosh w)}R(w,y)\,dZ(w)$. Prescribe the forcing and velocity in the random frame by
$$
 f=(\nu\cos y,0,\mathcal I(1)),\qquad
 u=(\cos y,0,\mathcal I(R_\nu)).
$$
The pressure is constant. The only nonzero advection is $\cos y\,\partial_x u_z$. Thus the incompressible Navier–Stokes equations reduce exactly to the periodic scalar resolvent
$$
 [\nu A-iq]R_\nu=1,\qquad
 A=1-\partial_y^2,\quad q=\cosh w-\cos y .                         \tag{1}
$$
The form has real part $\nu\|\cdot\|_{H^1}^2$, giving a unique periodic solution. Elliptic bootstrapping gives bounded derivatives of every order uniformly in $w$ for each fixed positive $\nu$. The integrals define smooth random fields, for example by local Sobolev embedding after bounding every mean-square derivative. No white-in-time convention is involved. Time and $x$ shifts multiply the increments by deterministic phases, preserving their conditional law. Uniform translation in $y$ completes stationarity and homogeneity. Both forcing and velocity have bounded variance uniformly as $\nu\downarrow0$ (velocity estimate below), and the shear gives a positive rms lower bound. Take $L=1$.

## 3. The resolvent and the joint limit

Use normalized circle measure and put $\delta=\nu^{1/4}$. The inviscid solution at $w>0$ is $R_0=i/q$ with Fourier coefficients $i e^{-|k|w}/\sinh w$, by the geometric series. Consequently
$$
 \|R_0\|_2^2\asymp w^{-3},\quad \|R_0\|_{H^1}^2\asymp w^{-5},
 \qquad \|A R_0\|_2\le C w^{-7/2}.
$$
Uniformly on $0<w<1$,
$$
 \|R_\nu\|_2^2\le C(w+\delta)^{-3},\qquad
 \|R_\nu\|_{H^1}^2\le C(w+\delta)^{-5}.                             \tag{2}
$$
For $w\ge\delta$, $\int q|R_\nu|^2\le|\int R_\nu|$ and $\int 1/q\le C/w$ give the first bound. Testing $\nu A R_\nu=iq(R_\nu-R_0)$ against $R_\nu-R_0$ gives $\|R_\nu\|_{H^1}\le\|R_0\|_{H^1}$. For $w\le\delta$ put $E=\nu\|R_\nu\|_{H^1}^2+\int q|R_\nu|^2$. The real and imaginary parts of (1) imply $E\le 2|\int R_\nu|$. On $[-\pi,\pi]$, $q\ge c y^2$. Also $\delta^2\|R_\nu\|_2^2\le CE$. Indeed outside $|y|\le\delta$ this follows from the weight, and inside compare each value with its translate by $2\delta$ using Cauchy–Schwarz and $\delta^4=\nu$. Thus $\int (y^2+\delta^2)|R_\nu|^2\le CE$, so $E\le C\delta^{-1/2}\sqrt E$. This proves (2).

For $D=R_\nu-R_0$, the right side of its resolvent equation is $-\nu A R_0$. The imaginary and real parts separately give
$$
 \|D\|_2\le C\nu w^{-11/2},\qquad
 \|D\|_{H^1}^2\le\|A R_0\|_2\|D\|_2\le C\nu w^{-9}.                \tag{3}
$$

For $c=a,b$ define
$$
 J_c(r,p,s)=\int_0^1 w^{c+2}
 \|e^{irp}R_\nu(w,\cdot+rs)-R_\nu(w,\cdot)\|_2^2\,dw .
$$
For $|p|,|s|\le1$, as $r\to0$ and $\delta/r\to0$,
$$
 r^{-c}J_c\longrightarrow K_c |s|^c,\qquad
 K_c=\pi 2^{-c}/\sin(\pi c/2).                                      \tag{4}
$$
To see this put $w=rz$. The scaled integrand is bounded by $C\min(z^{c-1},z^{c-3})$ by (2), using the translation estimate from $H^1$ and extending by zero beyond $1/r$. This also permits later integration over all directions. For fixed $z>0$, (3) permits replacement by $R_0$ since the relative $L^2$ error is $O((\delta/w)^4)$. The phase $e^{irp}$ tends to one in the rescaled norm. The exact squared translation norm of $R_0$ times $w^3$ is
$$
 \frac{4w^3}{\sinh^2 w}\sum_{k\ge1}e^{-2kw}(1-\cos(krs))
 \longrightarrow 4\int_0^\infty e^{-2t}(1-\cos(ts/z))dt
 =\frac{2s^2}{4z^2+s^2}.
$$
Integrating against $z^{c-1}$ proves (4), including zero at $s=0$.

## 4. The inertial interval and its qualification

The total mean input equals total dissipation by the stationary energy balance. From (2), integration of $\nu w^{a+2}(w+\delta)^{-5}$ is $O(\nu\delta^{a-2})$. The same order bounds dissipation below, by (3) and the $R_0$ estimate on $B\delta<w<2B\delta$ for fixed sufficiently large $B$. The base shear contributes $O(\nu)$. Thus
$$
 \varepsilon\asymp\nu\delta^{a-2}=\nu^{(a+2)/4}.
$$
Below wavenumber $K\ge2$ the transported component dissipates at most
$$
 C\nu\int_0^1 w^{a+2}\min(K^2w^{-3},w^{-5})\,dw
 \le C_a \nu K^{2-a}.
$$
This is negligible relative to the total when $K\delta\to0$. Dissipation is localized at a wavenumber of order $\delta^{-1}$ in the following sense. Removing $w<b_0\delta$ and $w>B_0\delta$ costs an arbitrarily small fraction by (2) for sufficiently small $b_0$ and large $B_0$. On the remaining window $\|A R_\nu\|_2\le C_{b_0,B_0}\delta^{-7/2}$. Indeed (1) gives $\nu^2\|AR_\nu\|_2^2$ bounded by a constant times
$$
 |\nu\langle A R_\nu,1\rangle|+
 \nu\left|\Im\langle A R_\nu,qR_\nu\rangle\right|
 \le C\nu\left(\delta^{-1}+\|R_\nu'\|_2\|\sqrt q R_\nu\|_2\right)=O(\delta).
$$
Here integrate by parts, use $|q'|\le C\sqrt q$, and the weighted estimate in §3. Thus wavenumbers greater than $B_1/\delta$ in this window cost $O_{b_0,B_0}(B_1^{-2})$ of total dissipation by Parseval.

The actual dissipative length is therefore of order $\delta$. The normalized outgoing kinetic energy flux for $1\ll K\ll\delta^{-1}$ tends to one, since input is entirely at wavenumber one. This is a weak-dissipation shear cascade. Its flux in absolute units tends to zero. The component question does not prescribe a fixed mean injection or a particular dissipation anomaly.

## 5. Projections in a fixed laboratory frame

Let $\mu=\hat r\cdot e_3$, and $\varphi$ be laboratory azimuth measured from $\theta=0$. Write $p=\hat r\cdot e_x$ and $s=\sqrt{1-\mu^2}\cos(\varphi-\theta)$. The shear contributes $O(r^2)$ to $S_2$ and its cross term vanishes by conditional centering. Gaussian isometry and uniform translation give the remaining contribution exactly as
$$
 \mu^2\,\mathbb E_\theta\left[J_a(r,p,s)+\tfrac12\cos(2\theta)J_b(r,p,s)\right].
$$
The first term is axisymmetric at **every** $r,\nu$. The second has only second azimuthal harmonics, by convolution in $\theta$. The shear is itself axisymmetric after averaging. Hence corrections of order $o(r^a)$ cannot leak from the first term into the second harmonic even on paths where they exceed $r^b$.

Use the standard complex orthonormal harmonics $Y_{20}=\sqrt{5/(16\pi)}(3\mu^2-1)$ and $Y_{2,\pm2}=\sqrt{15/(32\pi)}(1-\mu^2)e^{\pm2i\varphi}$. Both $m=\pm1$ projections vanish exactly. Put $F_c=\mathbb E_\theta|\cos\theta|^c$. Equation (4) gives the leading axisymmetric profile
$$
 r^a K_a F_a \mu^2(1-\mu^2)^{a/2}.
$$
Its $Y_{20}$ coefficient is positive since the ratio of its integrals against $3\mu^2-1$ and one equals $(4-a)/(5+a)$ by a beta integral. At the second harmonic the leading profile is
$$
 \tfrac12 r^b K_b F_b\frac b{b+2}
 \mu^2(1-\mu^2)^{b/2}\cos(2\varphi).
$$
Here $\mathbb E_\theta|\cos\theta|^b\cos(2\theta)=F_b b/(b+2)$. Both complex projections are positive to leading order because $\int_0^{2\pi}\cos(2\varphi)e^{\mp2i\varphi}d\varphi=\pi$. This proves the table simultaneously for every joint inertial limit specified above.

The forcing anisotropy enters through the continuous frequency spectrum at the **same** spatial scale in both harmonics. These examples do not dispute observed agreement in the particular randomized Kolmogorov flows studied by Iyer et al. They show why the full component assertion requires more than spatial scale separation and statistical homogeneity.

## 6. Variant with unit mean power input

There is a separate normalization that keeps the mean flux nonvanishing if one allows increasingly intermittent forcing amplitudes. For each member of §2 with mean dissipation $\varepsilon_\nu$, put $\lambda=1/\varepsilon_\nu$. It exceeds one eventually. At viscosity $\widehat\nu=\lambda\nu$, choose the following mixture once for the entire sample path. With probability $\lambda^{-2}$ take
$$
 \widehat u(t,x)=\lambda u(\lambda t,x),\quad
 \widehat f(t,x)=\lambda^2 f(\lambda t,x),
$$
and with the remaining probability take the rest solution with zero forcing. The two laws have the same viscosity $\widehat\nu$ and each solves the equation by direct substitution. Stationarity, homogeneity, the forcing wavenumber and every equal-time second moment are preserved. In particular the exponents, coefficients and the rms velocity stay the same. The dissipation spectrum is multiplied by $\lambda$ after ensemble averaging, so its characteristic length remains $\delta$. Total mean dissipation becomes one, and the mean forward flux tends to one in absolute units across the same band. Moreover $\widehat\nu\asymp\nu^{(2-a)/4}\to0$. This variant is nonergodic and sacrifices the uniform force-variance bound. The construction in §§2–5 has bounded force variance and vanishing mean dissipation. No simultaneous claim about both extra requirements is made.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001645/)

[Physics Commons challenge #4550](https://github.com/OpenRSI-Foundation/physics-commons/issues/4550) distinguishes component and norm exponents with an angular example. It does not provide a dynamical realization.

K. P. Iyer, F. Bonaccorso, L. Biferale and F. Toschi, [Multiscale anisotropic fluctuations in sheared turbulence with multiple states](https://arxiv.org/abs/1707.00778). Numerical comparisons in specific turbulent states.

A. Alexakis and L. Biferale, [Cascades and transitions in turbulent flows](https://arxiv.org/abs/1808.06186). SO(3) convention and the two-dimensional three-component velocity reduction.
