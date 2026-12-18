# A crossing pair with an exact tracer-dependent null experiment

The observable called "matter clustering" is decisive. Here is a crossing model with an exact nonlinear degeneracy for one prescription, and a sign-definite tomographic residual for another. Use GR on a finite interval before velocity shell crossing.

## Two dynamics

Use flat FLRW with separately conserved visible components. Choose conserved cold density $c=c_0 a^{-3}$ and
$$w_X(a)=-1+s(a-a_*),\qquad
x(a)=x_0\exp[-3s(a-1-a_*\log a)].$$
For example $s=.1,a_*=.7,c_0=.25,x_0=.70$ in present critical-density units, on $.4\le a\le1$, with the remainder baryons. This solves the continuity equation. Prescribe a common irrotational geodesic velocity $u_\mu=-\partial_\mu T$ with $T$ proper time. Set $p(T)$ equal to the background $w_X x$ evaluated on the background clock. Thus pressure perturbations vanish on comoving slices, including at crossing. This specifies a phenomenological clustering fluid, not a canonical scalar.

In A, $c u^\mu u^\nu$ and $(x+p)u^\mu u^\nu+p g^{\mu\nu}$ are separately conserved with local densities evolving by $\dot c=-\Theta c$, $\dot x=-\Theta(x+p)$, $\Theta=\nabla_\mu u^\mu$. The momentum equations hold since the pressure gradient is parallel to $u$ and the acceleration vanishes. The intrinsic component crosses on the background. The stress and equations are regular when $x+p=0$.

In B let the vacuum energy be $V=-p$, and cold density $b=c+x+p$. Then
$$T_D^{\mu\nu}=b u^\mu u^\nu-Vg^{\mu\nu},\qquad
\dot b+\Theta b=\dot p,\quad \dot V=-\dot p.$$
This is geodesic interacting dust plus true $w=-1$ vacuum, with an explicit energy-transfer prescription and no spatial momentum transfer in the dust frame. In the example $b,V>0$ on the interval and for small perturbations. The same background subtraction of $c_0a^{-3}$ yields $x$ and the same apparent crossing. Here $c_0$ is the reference subtraction, **not** the true present B cold density.

Match initial total stress and visible data. The two local constructions give the identical total dark stress tensor pointwise. Consequently distances, light deflection and any clustering likelihood for conserved number tracers transported with $u$ are identical, even beyond linear order. This includes baryon tracers given identical baryon dynamics. A known conserved number density can be assigned to B with varying rest mass $b/n$. Identical selection, projection and noise do not lift equality. A free redshift-dependent bias can also hide a scale-independent relative growth factor.

## A distinguishable experiment

Instead require an independently calibrated tracer of **cold mass contrast** on comoving slices, with velocity divergence inferred independently, for example from velocities with known bias. Denote linear contrasts by $\delta_c,\delta_b$. Since $\delta p=\delta\dot p=0$ on the proper-time slices, perturbing the two continuity equations gives
$$\dot\delta_c=-\delta\Theta,\qquad
\dot\delta_b=-\delta\Theta-\frac{\dot p}{\bar b}\delta_b.$$
The two-epoch residual
$$\mathcal R_{12}=\delta(T_2)-\delta(T_1)+\int_{T_1}^{T_2}\delta\Theta\,dT$$
vanishes for A and equals $-\int(\dot p/\bar b)\delta_b\,dT$ for B. A change of initial isocurvature can match the contrast at one epoch but cannot remove this identity over a finite interval with definite-sign source and growing overdensity. For modes with unknown phase one can cross-correlate with a fixed common tracer. At the crossing itself
$$\mathcal R'_{\ln a}/\delta_b=-s a_* x(a_*)/c(a_*),$$
nonzero even though the two background cold densities coincide at that moment. Use $dT=d\ln a/H$ from the distance model. For Gaussian residual covariance $C$ the squared separation of fixed mean predictions is $r^TC^{-1}r$ with $r$ the B residual vector, after projecting out any fitted linear calibration directions in the whitened space. Equal-prior optimal error is $\Phi(-\sqrt{r^TC^{-1}r}/2)$ for common covariance and fixed means. If calibration absorbs the signal, the residual is not observable.

The distinction is thus conditional on the actual tracer response and energy-transfer perturbation, not a statement about statistical significance in a particular DESI data release.

## Check

The regression evaluates the response at crossing and verifies the signed exchange identity by finite differentiation.
