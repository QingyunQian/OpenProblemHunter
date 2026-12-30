# PC-9537 · Scale-resolved near-wall variance across four channel Reynolds numbers

**Partial result.** Partial explanation for channel spectra and the geometry of the two regressions. Neither a dynamical closure nor a universal pipe and boundary-layer law is established.

Lee and Moser supply the DNS. Following review, I withdraw the circular slope reconstruction and all frozen-term directional inferences. The new comparison fits both laws to independent wavelength sums, changes cutoffs and repeats the same split at three additional Reynolds numbers.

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


### Why the earlier slope check is withdrawn

Writing the tabulated residual as $r=P+T+V+H+D-E$ makes the proposed source $-P-T-H-D+E=V-r$. Even a held-out variance band is reconstructed from its own curvature up to residuals. This cannot establish the physical origin of its slope. I also withdraw the single-term direction claims. Changing a constant replacement at $z=20.7$ to one near 30 or the band mean reverses signs, as the reviewer observed.

### Which wavelengths carry the variation?

A different test uses the archived one-dimensional energy spectra of Lee and Moser. Select the same $20\le z\le45$ by wall units for all four simulations. This band was chosen descriptively on the 5200 variance profile as explained below. Write $Y=y/\delta$ with channel half-height $\delta$. Use the archive wavenumbers and modal arrays, including mode zero, without doubling. For a split at wavelength $L^+$, compute
$$
 F_{\rm short}(Y)=\frac{\Delta k}{u_\tau^2}
 \sum_{k>2\pi Re_\tau/L^+} E_{uu}(k,Y),\qquad
 F_{\rm long}=F_{\rm spectrum}-F_{\rm short}.
$$
Use an inclusive long bin. Streamwise and spanwise splits are different marginal decompositions and must not be added. No profile value or budget term enters the spectral sums. Fit each part to $a+b\ln Y$ and separately to $c+dY^{1/4}$, giving both regressions the same free intercept convention. At 5200 the largest discrepancy of total spectra between directions is below $7\,10^{-14}$. The maximum absolute mismatch with the separately archived profile is 0.010351 or less. I keep the profile residual rather than imposing agreement.

|5200 component|$b$|$d$|log RMS|power RMS|
|---|---:|---:|---:|---:|
|spectrum total|−2.89752|−41.7771|.01864|.02811|
|streamwise short, 1000|−1.59000|−22.9402|.01092|.00871|
|streamwise long, 1000|−1.30752|−18.8369|.01502|.02147|
|spanwise short, 200|−2.76455|−39.8329|.02321|.03853|
|spanwise long, 200|−.13297|−1.9442|.01835|.01765|
|profile minus spectrum|+.00130|+.0188|.000065|.000057|

For this streamwise split the two classes contribute comparable slopes but prefer different fits by RMS. For the spanwise split most of the slope sits in the short modes. The latter have *larger* power-law RMS than the total, so their remaining curvature is partially cancelled in the sum. Additivity of fitted slopes follows from linear regression. Neither constancy of a component across Reynolds numbers nor its preferred fit follows from that identity.

|nominal $Re_\tau$|nodes|spectral $b$|streamwise short $b$|streamwise long $b$|short RMS log / power|long RMS log / power|
|---|---:|---:|---:|---:|---:|---:|
|550|17|−3.43824|−1.60051|−1.83772|.01445 / .01025|.01874 / .02943|
|1000|16|−3.25433|−1.58502|−1.66931|.01123 / .00857|.01680 / .02563|
|2000|17|−3.07357|−1.58086|−1.49271|.01139 / .00851|.01528 / .02292|
|5200|20|−2.89752|−1.59000|−1.30752|.01092 / .00871|.01502 / .02147|

Thus for the fixed streamwise split at 1000 wall units the short-mode log slope varies by less than .020 across the four runs, while the long-mode slope changes by .530. A quarter power fits the short contribution more closely and a log fits the long contribution more closely in each run. This empirical statement could have failed in any of the other runs. It is conditional on the split. At 5200 moving it to 500 or 2000 changes the short slope to −.917 or −2.166, and the preference for the power fit reverses at 2000. Moving the spanwise cut from 100 to 400 changes the long slope from −1.486 to +.374. The verifier includes both fits for these controls. The shorter and longer wavelengths need not correspond to distinct eddy species. These are descriptive comparisons in a channel, with neither a universal threshold nor a claim of statistically significant RMS ordering.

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

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009537/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13473#issuecomment-8212792509) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fbcc06ff3d2d70b624ff4d0cd4d41612776d6921/problems/fluid-dynamics/PC-009537-wall-variance) · [Sources and checks](README.md)
