# Why two variance laws give similar near-wall fits

## What determines the profile

The shear percentage in the question describes the **mean momentum** equation. The streamwise variance has its own equation. At a fixed station write $z=y^+$, $F=\langle u'^2\rangle/u_\tau^2$. Denote by $P,T,H,D,E$ the streamwise-component production, turbulent transport, pressure strain, pressure transport and positive viscous loss, normalized by $u_\tau^4/\nu$. In Cartesian coordinates their dimensional expressions are
$$
 -2\langle u'u'_j\rangle\partial_j U,\quad
 -\partial_j\langle u'^2u'_j\rangle,\quad
 2\langle p'\partial_xu'\rangle/\rho,\quad
 -2\partial_x\langle p'u'\rangle/\rho,\quad
 2\nu\langle|\nabla u'|^2\rangle .
$$
Multiplication of the fluctuating streamwise equation by $2u'$ and averaging gives, for a fully developed channel,
$$
 V=F''(z)=E-P-T-H-D,\qquad D=0. \tag{1}
$$
Here $P=-2\langle u'v'\rangle^+\,dU^+/dz$. Thus even if the molecular share of total shear is modest, the gradient producing variance and the gradients destroying it matter. Pressure redistributes energy among components. Transport can either supply or remove variance at a given height. The small difference on the right of (1) governs the bending of the profile.

For the pipe's axial component, using inward distance from the wall, the left side becomes $F''-F'/(Re_\tau-z)$ and the flux divergence in $T$ is cylindrical. For a statistically steady developing flat-plate layer, retain $D$, add mean advection of $\langle u'^2\rangle$ to the right and subtract streamwise molecular diffusion there, differentiating dimensional quantities before local normalization. These follow from the same scalar-component equation. Consequently the physical split can differ by geometry. At the level of length scales the measured variance integrates all motions, including local small scales, wall-attached motions and larger footprints, as illustrated by the linked pipe spectral analysis. A small stress share does not isolate an eddy population.

## Quantitative budget test

Use the Lee–Moser $Re_\tau=5185.897$ channel. Take all nodes with $20\le z\le140$, inside the region in question. These sample both the approximately 20% and 5% shear landmarks. The share here is $(dU^+/dz)/(1-Y)$. Selected values from the linked profiles are

| $z$ | shear share | $F$ | $P$ | $T$ | $H$ | $E$ | $V$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20.70 | 19.95% | 8.797 | .31687 | −.07198 | −.08362 | .15389 | −.00740 |
| 29.70 | 10.77% | 7.782 | .19006 | −.01034 | −.07886 | .10458 | .00370 |
| 50.10 | 4.88% | 6.403 | .09102 | .01422 | −.05771 | .04955 | .00202 |
| 80.64 | 2.92% | 5.808 | .05493 | .00548 | −.03593 | .02486 | .00038 |

Close to the peak, production exceeds the losses and outward redistribution in this budget, so the profile initially bends downward. By $z\simeq30$ the curvature has reversed. By $z\simeq50$ turbulent transport supplies energy locally and pressure strain removes more from this component than its direct viscous loss. The positive curvature flattens the post-peak decline. Neither fitting law with positive decay coefficient can reproduce the initial negative curvature.

To check that these contributions explain the **profile shape**, remove the chord $L$ through the two observed endpoints $a,b$. For
$$
 G(z,s)=\frac{(\min(z,s)-a)(b-\max(z,s))}{b-a}
$$
the exact channel reconstruction is
$$
 F(z)=L(z)+\int_a^b G(z,s)(P+T+H+D-E)(s)\,ds. \tag{2}
$$
This follows by applying the inverse of $-d^2/dz^2$ with zero endpoint data. Use linear interpolation of each budget term between nodes and integrate its product with the linear pieces of $G$ exactly. Near $z=50.10$ the chord gives 7.9987, with contributions of approximately $+100.8355,+9.0244,-60.1265,-51.3342$ from $P,T,H+D,-E$. The tabulated finite-sample balance residual contributes another $+0.0055$ when subtracted under the integral. The sum gives 6.4035 against 6.4034 measured. The maximum error across the band is 0.00627 without this correction and 0.00104 when using tabulated $V$ directly. The large signed contributions are Green integrals in a fixed endpoint convention, not separate positive variance fractions. Their cancellation explains why small budget inaccuracies matter. The endpoint values are supplied, so this tests shape without claiming a closure for turbulence.

## Why the fitted curves are close

Let $t=\log Y$. The independently fitted regressors are $t$ and $e^{t/4}$. In any positive weighted least-squares norm with weights summing to one, center both and normalize them to unit length, obtaining $u,v$ with correlation $c$. After removing the common intercept the fits are orthogonal projections onto these two lines. Their difference as an operator is $uu^*-vv^*$, with two nonzero eigenvalues $\pm\sqrt{1-c^2}$ when the lines differ. This follows by writing $v=cu+\sqrt{1-c^2}w$ for a unit perpendicular $w$. Thus
$$
 |\mathrm{RMSE}_{\log}-\mathrm{RMSE}_{1/4}|
 \le \|\widehat F_{\log}-\widehat F_{1/4}\|
 \le \sqrt{1-c^2}\,\|F-\bar F\|. \tag{3}
$$
The first inequality is the reverse triangle inequality. This is a sharp, directly testable bound for the refitted laws. For decreasing data both unconstrained slopes have the required sign. Expanding $e^{t/4}$ around the middle of a short interval shows why the intercept and slope absorb almost all differences. Only the quadratic and higher variation in log distance distinguishes the regressors. The bound is independent of any interpretation of their asymptotic origins.

Here are equal-weight results on the native DNS nodes, with all coefficients refitted separately on each band.

| $z$ band | $c$ | log RMSE | quarter RMSE | RMS separation | bound |
|---|---:|---:|---:|---:|---:|
| 20–70 | .999189 | .11166 | .14547 | .03551 | .03553 |
| 20–100 | .998686 | .20981 | .25541 | .04755 | .04759 |
| 20–140 | .998066 | .29355 | .34644 | .05679 | .05684 |
| 30–100 | .999269 | .13986 | .16064 | .02160 | .02161 |
| 40–140 | .999165 | .11791 | .13141 | .01464 | .01468 |

In the 20–100 band, fitting the reconstructed profile gives .20976 and .25537. Thus a profile produced by the changing physical balance gives almost the same comparison. The log fit has a measurable advantage here, yet both fits have much larger residuals than their mutual separation. In particular the observation does not require two separate mechanisms each dominating the same interval. One mixed profile is being compared with two nearly coincident fitting spaces.

A discriminating measurement would track the log-coordinate curvature ratio $F_{tt}/F_t=1+zF''/F'$ where the slope is resolved. The two exact laws give 0 and $1/4$, respectively. Near zero slopes this statistic is ill-conditioned. Wide bands, fixed coefficients across stations or independent budget observations are preferable there. Equation (3) applies equally to pipes and boundary layers. The numerical budget split and error values above are for the channel only.
