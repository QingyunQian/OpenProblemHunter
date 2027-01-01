# PC-7000 · A void-selection sign reversal inside a rising wall and an exact growth–geometry degeneracy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Orientation selection in redshift-space void–galaxy cross-correlations](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

**Full solution**

For a specified spherical redshift-space counts finder and galaxy sample I obtain the exact linear selection anisotropy in real coordinates. Its quadrupole reverses within one rising underdense radial interval, without random velocities, radius-bin selection or a change of slope sign. In a separately specified fitting band of the same sample, ignoring selection gives a perfect angular fit with growth zero instead of 9/16 and a line-of-sight distance ratio of 4/5 instead of one.

This is a controlled analytic sample with a structured spectrum and a stated estimator, not a survey calibration. The false shifts are for an uncorrected fit on the specified band. A feature outside the band removes the degeneracy in the correct model. Anisotropy is defined by the cross-correlation quadrupole. The result does not assign a global ellipsoid to a multiscale density profile.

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

Use the cross-spectrum on $1/2\le kR\le7/10$ with all angles. Fit the shape in fiducial coordinates by minimizing integrated squared residual with any strictly positive smooth weights and a free overall amplitude. Keep transverse distance calibrated. Write $q$ for the assumed line-of-sight distance per fiducial distance relative to transverse, $3/4\le q\le5/4$. Then $a=q^{-2}-1$, $u_\mu=\mu^2$,
$$k'=k\sqrt{1+a u_\mu},\qquad \mu'^2=(1+a)u_\mu/(1+a u_\mu).$$
The volume Jacobian is constant and absorbed in the amplitude. Every mapped wavenumber stays in the continuous band. Choose the usual misspecified model in which centres are treated as real-space selected with known isotropic scale dependence $F=WP$, and galaxies alone receive the velocity factor $1+\beta'\mu'^2$, $\beta'\ge0$. This is the explicit fit whose bias is being evaluated. The finder is held fixed in the observed coordinates and the assumed isotropic template is stretched together with the correlation.

By construction $F(k)\propto k^4$ on this band. After normalizing at $\mu=0$ the model angular factor is exactly
$$(1+a u_\mu)\,[1+(a+(1+a)\beta')u_\mu].$$
The actual factor is $(1+\beta u_\mu)^2$. The two polynomials coincide only if both linear slopes equal $\beta$, since the true polynomial has a double root. Therefore the unique zero-residual fit gives
$$q=(1+\beta)^{-1/2}=4/5,\qquad \beta'=0,\qquad
\Delta q=-1/5,\qquad \Delta f=-9/16.$$
The missed selection can be statistically invisible to a fit on this band even with arbitrarily accurate data. If the convention for AP is the reciprocal ratio the fitted value is $5/4$. For general $F\propto k^p$ the one-factor model is $(1+a u_\mu)^{p/2-1}[1+(a+(1+a)\beta')u_\mu]$. With $a\ne0$, $\beta>0$ and $\beta'\ge0$, equality on an open angular interval forces either the double-factor solution above or a vanishing second slope with exponent two on the first. The latter would require $a=\beta>0$ and $\beta'=-a/(1+a)<0$. This follows by comparing the poles and residues of the logarithmic derivatives. If $a=0$ a linear polynomial cannot equal the quadratic. The exact degeneracy of the misspecified model is consequently particular to the fourth-power shape.

Including selection correctly restores a second velocity factor. On this single featureless band with a free amplitude, the combination $a+(1+a)\beta'$ is then all that is measured. The same sample has a direct independent calibration outside that band. The narrow isotropic shell peaks at $k'=k_*$, which in the fiducial data has the same radial position at all angles. Its position forces $q=1$. The angular factor now recovers the true growth. This separates a selection-induced estimator shift from genuine geometry and explains why a fit range and template must be stated before assigning a bias.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

- [PC-007000 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior submission #15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) and its [pinned analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007000/submission/SOLUTION.md).
- [Correa et al., redshift-space void–galaxy correlations](https://arxiv.org/abs/2107.01314), [simulation-based void inference](https://arxiv.org/abs/2407.03221) and [the precision cosmology review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the observational context.

## Prior work on this problem

The earlier submission [#15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) develops a conditioned-field approach and discusses several sign changes. I use that linear selection mechanism. The additional results are a sign reversal within a strictly rising underdense interval and an exact perfect-fit false AP and growth inference, with a classification of the degeneracy for a family of band shapes.
