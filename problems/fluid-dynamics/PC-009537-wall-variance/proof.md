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

For an algebraic consistency check only, remove the chord $L$ through the two observed endpoints $a,b$. For
$$
 G(z,s)=\frac{(\min(z,s)-a)(b-\max(z,s))}{b-a}
$$
the exact channel reconstruction is
$$
 F(z)=L(z)+\int_a^b G(z,s)(P+T+H+D-E)(s)\,ds. \tag{2}
$$
This follows by applying the inverse of $-d^2/dz^2$ with zero endpoint data. Use linear interpolation of each budget term between nodes and integrate its product with the linear pieces of $G$ exactly. Near $z=50.10$ the chord gives 7.9987, with contributions of approximately $+100.8355,+9.0244,-60.1265,-51.3342$ from $P,T,H+D,-E$. The tabulated finite-sample balance residual contributes another $+0.0055$ when subtracted under the integral. The sum gives 6.4035 against 6.4034 measured. The maximum error across the band is 0.00627 without this correction and 0.00104 when using tabulated $V$ directly. The large signed contributions are Green integrals in a fixed endpoint convention, not separate positive variance fractions. Their cancellation explains why small budget inaccuracies matter. With the endpoints supplied, the exact balance simply recovers the variance from its own second derivative. This checks interpolation and signs only.

### A separate slope test with inner anchors

Hold out **all** variance values at $z\ge20$ during the construction. Use six other measurements at $14\le z<20$ (14.815 through 19.669). From the budget at $12\le z\le65$ use only $-P,-T,-H,-D,+E$. For each term $g_i$ take the default not-a-knot cubic spline and its second antiderivative $G_i$. Write $L_a(y)$ for the line fitted by least squares to $y$ on the six anchor nodes. Predict
$$
 \widetilde F=L_a(F)+\sum_i[G_i-L_a(G_i)].
$$
This removes all arbitrary integration constants and uses neither $V$ nor the measured balance residual. The estimator can miss the slope through small systematic errors in the terms, through sparse sampling or through alternate assumptions about their variation. These are diagnostics on one DNS. They are not an independent turbulence closure.

On the 20–45 test nodes, the signed contributions to the slope against $\ln Y$ from the anchor line and the five pieces in the stated order are $-1.51365,-115.67437,+18.96272,+36.73326,0,+58.60305$. The net is $-2.88899$ compared with measured $-2.89623$, with RMS profile error .00250. Repeating with only every second or third budget node starting at the first gives slopes $-2.88871,-2.88762$ and RMS errors .00261 and .00305.

**Which variations matter?** Replace one budget term at a time above 20 by its first sampled value in the band and repeat the entire calculation with the same six anchors. The slopes for holding $P,T,H,E$ fixed separately are $-36.04,+13.00,-1.55,+10.05$. The decrease in production therefore prevents an excessively steep decline. Transport changing from a sink toward a source and the decay of dissipation oppose the resulting flattening. Pressure redistribution supplies a smaller but resolved shift. These are signed sensitivities of the budget integral. Freezing one field while retaining the others does not produce another Navier–Stokes solution.

## Why the fitted curves are close

Let $t=\log Y$. The independently fitted regressors are $t$ and $e^{t/4}$. In any positive weighted least-squares norm with weights summing to one, center both and normalize them to unit length, obtaining $u,v$ with correlation $c$. After removing the common intercept the fits are orthogonal projections onto these two lines. Their difference as an operator is $uu^*-vv^*$, with two nonzero eigenvalues $\pm\sqrt{1-c^2}$ when the lines differ. This follows by writing $v=cu+\sqrt{1-c^2}w$ for a unit perpendicular $w$. Thus
$$
 |\mathrm{RMSE}_{\log}-\mathrm{RMSE}_{1/4}|
 \le \|\widehat F_{\log}-\widehat F_{1/4}\|
 \le \sqrt{1-c^2}\,\|F-\bar F\|. \tag{3}
$$
The first inequality is the reverse triangle inequality. This is a sharp, directly testable bound for the refitted laws. For decreasing data both unconstrained slopes have the required sign. Expanding $e^{t/4}$ around the middle of a short interval shows why the intercept and slope absorb almost all differences. Only the quadratic and higher variation in log distance distinguishes the regressors. The bound is independent of any interpretation of their asymptotic origins.

Use native nodes with equal weights. Start at 20 wall units, the near-20% shear landmark, and test upper endpoints 35, 40, 45, 50, 55 and 60. As an explicit descriptive criterion, require both refits to have RMS error below .03 in variance units. Choose the longest consecutive passing band starting at 20. This selects 20–45 (20 nodes). A .02 tolerance would end at 40 and .05 at 50. This choice is made on these data. The longer bands in the verifier are diagnostics of deterioration only.

|upper endpoint|log slope|correlation|log RMS|power RMS|fit distance|bound|
|---:|---:|---:|---:|---:|---:|---:|
|35|−2.930|.999841|.01654|.00990|.00841|.00841|
|40|−2.939|.999772|.01520|.01223|.01200|.01200|
|45|−2.896|.999670|.01864|.02815|.01705|.01705|
|50|−2.836|.999588|.02966|.04600|.02084|.02085|
|55|−2.732|.999471|.05136|.07425|.02573|.02575|
|60|−2.644|.999379|.07044|.09740|.02920|.02922|

On the selected band the fitted profiles are $-7.16903-2.89623\ln Y$ and $19.28908-41.75830 Y^{1/4}$. Their closeness follows from the correlation after refitting. The narrow band does not select an asymptotic theory.

A discriminating measurement would track the log-coordinate curvature ratio $F_{tt}/F_t=1+zF''/F'$ where the slope is resolved. The two exact laws give 0 and $1/4$, respectively. Near zero slopes this statistic is ill-conditioned. Wide bands, fixed coefficients across stations or independent budget observations are preferable there. Equation (3) applies equally to pipes and boundary layers. The numerical budget split and error values above are for the channel only.
