# Two positive-pressure distance fits pass the SDSS growth test

## A positive example and its criterion

Yes, for a fluid with intrinsic entropy perturbations and **zero rest-frame sound speed**, and for the late-time growth observable supplied by the SDSS spectroscopic clustering anisotropy. Define a match by inclusion in the 95% four-dimensional Gaussian error ellipsoid of the published compressed RSD vector. Keep all parameters, including the primordial normalization, at the distance and CMB best fits. No amplitude adjustment or selection of favorable redshifts is needed. The test uses the complete LRG and QSO growth blocks indicated in the README.

The existence question allows a specified growth probe. This is a consistency check at the level of published linear-growth compression. A full survey likelihood, a nonlinear galaxy-bias recalibration or simultaneous fits of every shear survey would be different tests.

## Fit inputs

Use “Is Dark Matter Really Matter?”, arXiv:2608.04763v1 (joint fits, CMB-1000 block with DESI DR2 and DES Dovekie supernovae, Tables 3, 5, 7). Read the **parenthesized** values. Write $A=\ln(10^{10} A_s)$, $w=w_{\rm dm}$, $w_{\rm de}=w_0+w_a(1-a)$.

| model | $h$ | $\Omega_b$ | $\Omega_{\rm dm}$ | $A$ | $n_s$ | $w$ | $w_0$ | $w_a$ | published $\Delta\chi^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| baseline | .6827 | .04807 | .2515 | 3.032 | .9714 | 0 | −1 | 0 | 0 |
| two constant equations of state | .6773 | .04838 | .2524 | 3.035 | .9700 | .000913 | −.9481 | 0 | −5.69 |
| nonphantom CPL | .6734 | .04889 | .2559 | 3.023 | .9669 | .001054 | −.9109 | −.089 | −6.60 |

Both dark equations of state were varied in the last two rows. Even relative to floating constant dark energy alone ($-2.51$), the constant pair improves the best fit by 3.18. The CPL example stays above $-1$ back to $a=0$. These are reported minima, not a new distance fit or a detection significance. Unrestricted crossing CPL has a better minimum than the nonphantom row. The exercise does not require outperforming that model.

## Growth calculation

There is no adiabatic pressure-gradient cutoff for this specified response. In a synchronous gauge comoving with the dark matter, with no shear and conformal time denoted by a prime, the dark equations reduce to
\[
 \bar\rho_d=\rho_{d0} a^{-3(1+w)},\quad
 \theta_d'= -\mathcal H\theta_d,\quad
 \theta_d=0,\qquad
 \delta_d'=-(1+w)h_{\rm tr}'/2+3\mathcal H w\delta_d .
\]
Here $h_{\rm tr}$ is the scalar metric trace. Rest-frame pressure perturbation vanishes although $p_d'/\rho_d'=w$ in the background. These are equations (1–3) of the joint-fit source. At leading order in radiation domination the regular adiabatic metric solution has $\delta_\gamma\propto\tau^2$, $\delta_\gamma'=-2h_{\rm tr}'/3$, hence
\[
 \delta_d={3(1+w)\over4(1-3w/2)}\delta_\gamma
\]
when the independent entropy mode is absent. Initial subleading radiation-era corrections are treated at standard CLASS accuracy. The script changes the cold component in the pinned CLASS release, including its background pressure derivative and enthalpy. There is no synchronous perturbative pressure, momentum or shear source from this comoving component. The other species follow the ordinary Boltzmann calculation. Use flatness, one 0.06 eV massive neutrino, $N_{\rm ur}=2.0328$, unit DE rest-frame sound speed, standard primordial pivot $0.05\,{\rm Mpc}^{-1}$ and linear scalar transfer functions. Reionization optical depth does not set the structure amplitude once $A_s$ is supplied. No nonlinear fitting formula is invoked.

A detail matters in applying RSD. It measures a velocity amplitude. Naively differentiating the total matter density would include $3w\delta_d$ even in the absence of motion. For galaxies with no large-scale velocity bias use the pressureless baryon transfer derivative, which by continuity measures minus the velocity divergence in Hubble units on subhorizon scales. More explicitly, in Newtonian gauge $\partial_{\ln a}\delta_b=-\theta_b/\mathcal H+3\partial_{\ln a}\Phi$ after decoupling. The metric term and synchronous-to-Newtonian density correction are suppressed by $(\mathcal H/k)^2$ on the scales carrying the variance. This is the linear Kaiser approximation. Baryon pressure is negligible on these scales at these redshifts. For $k$ numerically in $h/{\rm Mpc}$ and transfer per unit curvature, the rms amplitude is
\[
 F(z)^2=\int d\ln k\,A_s(kh/0.05)^{n_s-1}
 \left[{3(\sin x-x\cos x)\over x^3}\right]^2
 \left[\partial_{\ln a}T_b(k,z)\right]^2,\qquad x=8k .
\]
This equals $f\sigma_8$ squared for scale-independent growth of the tracer's pressureless matter field. It generalizes that amplitude by smoothing the velocity divergence itself. The cold closure avoids a new scale-dependent Jeans turnover. As usual with the SDSS compression this assumes that residual changes of transfer shape, small neutrino scale dependence and fiducial-model corrections are small at the precision of the growth errors. No model-independent claim about the raw multipoles is implied.

## Data and test

Extract entries 3, 6 and 9 of the DR16 BAOplus LRG file, entry 3 of the QSO file, and the corresponding principal covariance blocks, ordered by redshift. This **marginalizes** the distance entries in the Gaussian compression. Conditioning on the BAO entries instead would use a different covariance. Treat the two published blocks as independent.
\[
 d=(.4974,.4590,.47300389,.4620),\qquad
 C=10^{-3}\begin{pmatrix}2.03355&.811829&0&0\\
 .811829&1.42289&0&0\\0&0&1.961624&0\\0&0&0&2.01957\end{pmatrix}.
\]
The result is

| model | .38 | .51 | .698 | 1.48 | $(F-d)^TC^{-1}(F-d)$ | largest absolute marginal pull |
|---|---:|---:|---:|---:|---:|---:|
| baseline | .46344 | .46327 | .45356 | .37321 | 4.953 | 1.976 |
| constant | .46195 | .46148 | .45204 | .37465 | 4.871 | 1.944 |
| nonphantom | .45908 | .45847 | .44919 | .37293 | 5.138 | 1.982 |

The 95% boundary for four coordinates is 9.488. Both witnesses lie inside, with the highest-redshift quasar amplitude on the low side for all three predictions. A perturbation of the entire prediction vector with Mahalanobis norm below $\sqrt{9.488}-\sqrt{5.139}>0.81$ preserves inclusion for both, by the triangle inequality. The largest coordinate change in the step doubling ($\Delta\ln a=0.004$ to 0.008), integration-range restriction and grid-thinning checks is about $3\times10^{-5}$. These checks address differencing and quadrature, not observational modeling systematics.

Since no parameter was adjusted to this vector, the ellipsoid tests the predictions directly. Survey volume overlap with DESI and possible miscalibration of a compressed likelihood preclude reading the tabulated reference tail areas as a joint model-selection significance. In particular one should not just add this quadratic form to the published fit and claim independent evidence. The point is that positive $w$ near $10^{-3}$ improving distances with floating DE can retain ordinary observed growth amplitudes. Setting $c_{s,d}^2=w$ would restore a pressure gradient and invalidate this inference.
