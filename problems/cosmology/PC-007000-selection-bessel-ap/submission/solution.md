# PC-7000 · Void orientation reversal and growth bias with a fixed observed window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Orientation selection in redshift-space void–galaxy cross-correlations](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

**Full solution**

Gaussian conditioning gives the selection quadrupole at every radius. It changes sign within one strictly rising underdense wall. With the finder fixed in observed coordinates, radial ratios determine the true line-of-sight distance ratio even in the fitting band. A subsequent one-factor angular fit gives a growth bias of β + 5β²/7 at β = 9/16, with zero geometric bias for this estimator and a nonzero angular residual. Including selection recovers both parameters.

The sign, amplitude and shifts refer to the stated analytic sample and estimator. The earlier perfect-fit and AP degeneracy claims are withdrawn. A simultaneous least-squares fit need not share the two-stage biases.

## Finder, sample and conventions

Here is a sample for which both the sign and the effect on an actual two-parameter fit can be computed in closed form. I take a dense tracer limit, a plane-parallel line of sight $\hat z$, linear deterministic bias $b=1$, and a growing mode with $\beta=f/b=9/16$. The true geometry in the fiducial coordinates is undistorted. Let the real-space galaxy contrast at the epoch be a homogeneous isotropic Gaussian linear field $\delta$ with power $P(k)$. The redshift-space contrast is
$$\delta_s(\mathbf k)=(1+\beta\mu^2)\delta(\mathbf k),\qquad \mu=\hat k\cdot\hat z,$$
by the continuity equation and displacement $v_z/(aH)$. Use the linear experiment or, for positive tracer densities, use intensity proportional to $\exp(\delta-\langle\delta^2\rangle/2)$ and the corresponding first-order displacement, taking the rms to zero. The results are then leading coefficients in the amplitude expansion. Shot noise can be taken to zero first. Neither the finder nor the template uses random velocities.

Test spherical cells of fixed radius $R$ at points of an independent homogeneous sampling grid (a dilute random point process also works). Keep a centre exactly when the redshift-space top-hat average $Y$ is below $-\sigma_Y$, its negative rms. This is a counts-in-cells underdensity finder. Keep the original test centre and do not merge overlapping candidates. Centre positions have no separate peculiar-velocity mapping. This removes any prescription for assigning a velocity to a void. Replacing the selection by the same threshold in units of the real-space rms defines a control with isotropic real-space stacks.

Let $W(u)=3j_1(u)/u$ be the top-hat transform. Specify the isotropic spectrum by its radial measure
$$d\Pi(k)=\frac{k^2P(k)}{2\pi^2}\,dk,\quad
W(kR)d\Pi(k)=S\left[\delta_{k_*}(dk)+10^{-3}
\frac{7u^6 {\bf1}_{1/3<u<1}\,du}{1-3^{-7}}\right],\quad u=kR,\quad k_*R=5\pi/2.$$
Here $\delta_{k_*}$ is a unit point mass in radius with uniform angular power. $S>0$ is any sufficiently small specified amplitude, e.g. $10^{-10}$. The measure is positive since $W$ is positive on the indicated band and $W(5\pi/2)=3/(5\pi/2)^3>0$. A narrow continuous shell inside that positive lobe gives the same strict sign results. The localized feature is separated from the fitting band. A structured spectrum is used to test what the procedure implies without assuming a typical survey power law.

## Three measurements with the same centres

Let $\lambda=\exp(-1/2)/[\sqrt{2\pi}\Pr(Z<-1)]$ for a standard normal $Z$, and put $A=\lambda/\sigma_Y$ where
$$\sigma_Y^2=(1+2\beta/3+\beta^2/5)\int W^2\,d\Pi.$$
Gaussian regression on $Y$ gives the conditional mean of any linear quantity $D$ as $-A\langle DY\rangle$. This holds for the thresholded population, without a rare-peak approximation. For the small-amplitude positive tracer version it gives the same limiting cross-correlation after dividing by $\sqrt S$, by continuity of thresholding off a null set and uniform second moments.

With the selected centres fixed, first stack **real** galaxies. The selection cross-spectrum is $-A WP(1+\beta\mu^2)$. For the real-space control centres it would be an isotropic multiple of $WP$. Thus the quadrupole below is entirely due to selection. Write $\xi(r,\mu_r)=\sum_\ell \xi_\ell(r)P_\ell(\mu_r)$ with Legendre polynomials. The Fourier transform gives
$$\xi_0^{sr}=-A(1+\beta/3)\int Wj_0(kr)\,d\Pi,\qquad
\xi_2^{sr}=A(2\beta/3)\int Wj_2(kr)\,d\Pi.\tag{1}$$
The higher moments vanish. The sign in the second formula includes $i^2$. The line-of-sight minus transverse contrast is $3\xi_2/2$. On a rising wall a positive quadrupole means a locally shallower deficit along the line of sight (flattening in the small-distortion convention). A negative value reverses this comparison.

Next stack **redshift-space** galaxies. The spectrum becomes $-A WP(1+\beta\mu^2)^2$. Relative to (1) replace the monopole and quadrupole coefficients by $1+2\beta/3+\beta^2/5$ and $4\beta/3+4\beta^2/7$, and add $-A(8\beta^2/35)\int Wj_4\,d\Pi$. This second factor is the galaxy-velocity effect. The third operation, changing the scale ratio in the fit below, is geometric and no longer reselects the catalogue.

## Opposite signs in one rising interval

For $R\le r\le6R/5$ let $x=k_*r\in[5\pi/2,3\pi]$. On this whole interval the real-space monopole is negative and strictly increasing. Indeed $j_0(x)=\sin x/x\ge0$, $j_1(x)=\sin x/x^2-\cos x/x>0$, and both $j_0,j_1$ are strictly positive for the continuum arguments $0<kr\le6/5$. Since $j_0'=-j_1$ the claim follows. At the endpoints
$$\frac{\xi_2^{sr}(R)}{A S(2\beta/3)}=\frac{3}{(5\pi/2)^3}-\frac1{5\pi/2}+\delta_1,\qquad
\frac{\xi_2^{sr}(6R/5)}{A S(2\beta/3)}=\frac{3}{(3\pi)^2}+\delta_2,$$
where $|\delta_i|\le10^{-3}$ from the unit-normalized continuous weight and $|j_2|\le1$. These are strictly negative and positive respectively. Equation (1) specifies their absolute amplitudes and all intermediate scales. The sign switch survives small broadening of the shell by continuity. It is independent of the AP effect. In general $j_2(x)=3j_1(x)/x-j_0(x)$ tests a volume average against the local value, not just the derivative there. This example has multiple radial features and the rising interval is an outer wall. It makes no assertion of a negative sign on a profile rising monotonically all the way from the centre.

## The inferred geometry and growth

Use the observed cross-spectrum on $1/2\le kR\le7/10$ with all angles. Calibrate the transverse distance and write $q$ for the assumed line-of-sight distance per fiducial distance relative to transverse, $3/4\le q\le5/4$. Put $a=q^{-2}-1$, $u=\mu^2$, $s=\sqrt{1+au}$. The mapped wavenumber and angle are $k'=ks$, $\mu'^2=(1+a)u/(1+au)$. All mapped arguments stay inside the continuum. The volume Jacobian and the threshold normalization are scalars absorbed in an amplitude.

The observed window remains **$W(kR)$ for every trial geometry**. The underlying isotropic spectrum has $P(k')\propto k'^4/W(k'R)$ on the band. Divide the cross-spectrum by its transverse value at the same observed $k$. For one velocity factor ($m=1$, ignoring selection) or two ($m=2$, including selection), the resulting template is
$$
M_m(x,u)=\frac{W(x)}{W(sx)}(1+au)^2
\left(1+\beta'\frac{(1+a)u}{1+au}\right)^m,
\qquad x=kR,\quad \beta'\ge0 .
$$
The data are $D(u)=(1+\beta u)^2$. In particular, an isotropic feature in the spectrum *before* observed smoothing remains useful even where the observed transverse product $WP$ is a power law.

**Geometry from radial ratios.** First minimize the integral over $0<\mu<1$ of the squared difference between the predicted and observed log ratios at $x=7/10$ and $x=1/2$. Growth cancels. The measured log ratio is zero. To see uniqueness let $W(x)=\mathbb E\cos(xZ)$ where $Z$ is the axial coordinate in a uniformly filled unit ball. For $0<x<1$ we have $W>0$, $W'<0$, $W''<0$ by differentiating the expectation. Hence $g(x)=xW'(x)/W(x)$ is strictly decreasing. The log derivative in $x$ of the window ratio with respect to $\log x$ is $g(x)-g(sx)$, strictly of one sign whenever $s\ne1$. Thus both templates give $q=1$ exactly. This also proves that any simultaneous perfect fit to all radial and angular data must have $q=1$.

**Growth from angular shape.** At this inferred geometry minimize the squared residual of the transverse-normalized spectrum with uniform measure $d\mu$ on $[0,1]$ and uniform measure on the band. The complete template gives the unique solution $\beta'=\beta$. The incomplete one projects $2\beta\mu^2+\beta^2\mu^4$ onto $\mu^2$, so
$$
\widehat\beta_1=2\beta+\frac{5}{7}\beta^2,\qquad
\Delta f=\widehat\beta_1-\beta=\frac{1413}{1792},\qquad \Delta q=0
$$
for the specified $b=1$, $\beta=9/16$. The data minus fit are $\beta^2(\mu^4-5\mu^2/7)$. The mean squared residual is $\beta^4(1/9-5/49)>0$. These are the exact shifts for the two-stage estimator.

**What changes in a joint fit.** No misspecified fit on the whole band with strictly positive weights can be perfect, by the radial argument followed by the nonzero quartic term. In fact the two-stage answer is not stationary for simultaneous least squares with the same uniform measures. At $a=0$ and $b_*=\widehat\beta_1$,
$$
\partial_a M_1=(2+b_* -g(x)/2)u + b_*(1-g(x)/2)u^2.
$$
The first term is orthogonal to the residual and the second has positive inner product with it. The loss therefore decreases initially as $a$ increases, i.e. toward smaller $q$. A physical reason for this distinction is that joint fitting can trade radial consistency for a better angular fit. The earlier values $q=4/5$ and $\beta'=0$ omitted the window ratio and are withdrawn.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

- [PC-007000 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior submission #15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) and its [pinned analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007000/submission/SOLUTION.md).
- [Correa et al., redshift-space void–galaxy correlations](https://arxiv.org/abs/2107.01314), [simulation-based void inference](https://arxiv.org/abs/2407.03221) and [the precision cosmology review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the observational context.

## Prior work on this problem

The conditioned-field mechanism was developed in [#15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065). The additional results here are a reversal within a strictly rising underdense interval, fixed-window identifiability and an exact projection bias for a specified estimator.
