# A PA5 differential rotation survives covariance bounds but the cut shift is small

**Partial result.** The PA5 data quantify a differential band angle and constrain its response to changing the multipole range. They do not distinguish a particular hardware cause. Identifying that cause remains open.

## Separate the two null tests

Use the four-angle statistical fits in [ACT DR6, Sec. 4.4, Eq. (9), Fig. 9](https://arxiv.org/pdf/2503.14452). Table 1 changes the polarization minima of PA5 f090 and f150 from 1000 and 800 to 500. Let \(D=\psi_{150}-\psi_{090}\). Test separately \(D=0\) and stability of \(D\) across cuts. The latter is not a comparison of two independent sky realizations.

Here are the figure readings, in degrees. In the vector PDF (page 18), export the page with pdftocairo -svg, use the vertical paths of the first two groups of the lower left panel, and read midpoint and half-extension before the shared transformation. The 0 and .5 ticks are at 159.813901 and 841.682387 in that coordinate system. The verifier contains the endpoint pairs for audit. Extra digits in its output describe the conversion, not the precision of the experiment.

| Weight | Cut | f090 | f150 | Difference | Minimum absolute statistical z |
|---|---|---:|---:|---:|---:|
| Uniform | Baseline | .114 ± .065 | .320 ± .058 | .206 | 1.67 |
| Uniform | Extended | .094 ± .043 | .333 ± .047 | .239 | 2.65 |
| Optimal | Baseline | .150 ± .062 | .330 ± .056 | .180 | 1.53 |
| Optimal | Extended | .111 ± .041 | .316 ± .046 | .205 | 2.34 |

The bound uses \({\rm sd}(D)\le s_{090}+s_{150}\), sharp over positive-semidefinite completions of the two angle marginals. Thus **even perfect anticorrelation** cannot make the uniform extended contrast ordinary noise at 5% under the Gaussian statistical model. The two-sided tail bound is .0081, or .033 with Bonferroni over the four PA5 analyses. This is a specified PA5 family, not a correction over all instrument checks. The collaboration itself reports more than three statistical standard deviations with extended cuts and 2.4 with baseline. The PA5 difference in [the follow-up analysis](https://arxiv.org/pdf/2509.13654) is .21 ± .09. These are correlated measurements, not independent detections.

## Covariance of the cut difference

For fixed weights, use the local Gaussian linearization of the four-angle EB fit. At these angles the sine and cosine corrections to linear response are of relative order \(10^{-4}\). Denote the extended data, covariance and design by \(y,C,X\). The baseline is a selection of the same data with the corresponding covariance submatrix. For a common estimable contrast \(d^t\psi\), any unbiased baseline linear estimate can be written \(b^ty\) with deleted rows assigned weight zero, \(b^tX=d^t\). Extended generalized least squares has weight
\(e=C^{-1}X(X^tC^{-1}X)^{-1}d\).
Consequently

\[
 b^tCe=d^t(X^tC^{-1}X)^{-1}d=e^tCe .
\]

No independence of multipoles or frequency bands is needed. Under a constant response the pair
\((D_E,D_B-D_E)\) is therefore Gaussian with mean \((D,0)\) and diagonal covariance \((s_E^2,s_B^2-s_E^2)\). The likelihood-ratio test for a constant additional angle uses the extended fit alone. The second coordinate tests the cut dependence.

The observed second coordinates are −.0324 and −.0248 degrees. If the quoted 2.4 (rounded) and \(>3\) significances apply to the same weighting and are for the contrast, the maximum possible absolute shift statistic is

\[
 \frac{|D_B-D_E|}{\sqrt{(D_B/2.45)^2-(D_E/3)^2}},
\]
equal to 1.18 or .92 using the respective figure readings. ACT's sentence does not specify a separate significance for each weighting. We therefore also test this without assigning its numbers. By the vector version of the same identity, the individual cut increments have standard deviations \(\sqrt{s_{iB}^2-s_{iE}^2}\). These are (.0484,.0350) and (.0456,.0323). To exceed 1.96 standard deviations the correlations **between increments** would have to exceed .972 and 1.006 respectively at the plotted central values. With zero correlation the statistics are .54 and .44. Thus there is no robust evidence for an additional cut-specific response. A near-unit increment correlation in the uniform case is a sensitivity limit. These tests require a nested fixed-covariance fit, not separately re-estimated noise models or a change of sky weights between cuts.

## Direct spectral check

For PA5 f090 crossed with PA5 f150, subtract BE from EB in ACT Eq. (9). The exact common-angle cancellation gives

\[
 y_\ell=D_\ell^{EB}-D_\ell^{BE}
  =(D_\ell^{EE}+D_\ell^{BB})\sin(2D).
\]

This provides a direct way to measure the equivalent band response without fitting the common rotation. Read the cross spectra and two bin covariance matrices \(C_1,C_2\) from the [NASA release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_spectra_cov_info.html), using the CMB templates from best fit minus foreground in EE and BB. Let \(t\) be their sum. Normalize \(v=(C_1+C_2)^{-1}t\) to \(v^tt=1\). The fixed linear estimate \(v^ty\) is unbiased for the sine even with unknown EB–BE cross covariance. This released cross-pair file starts at 1000.5. It tests the baseline independently of the figure extraction but uses the same sky.

All 39 bins give **.223°**. The separate projected errors are .0907° and .0874° in the small-angle conversion, giving .126° if the cross block vanishes and at most .178° for any cross block. At zero cross block the residual statistic is 45.28 on 38 degrees of freedom (\(p=.194\)). Excluding bins within 75 of 1850, to test the localized feature in the figure caption, gives .227°. The direct pair check has lower precision than the full 16-spectrum fit. Do not assign its zero-cross-block goodness of fit to that full likelihood.

## Interpretation and limits

Under the quoted statistical covariance, a common tube angle plus an achromatic sky rotation misses an effective differential term. A constant extra f150 rotation relative to f090 of about **+.20 to +.24°** fits the scale of the measured effect, or equivalently an antisymmetric EB–BE coefficient of .0071–.0083 times EE+BB. If treated instead as additional independent zero-mean differential scatter, the standard deviation needed to reduce a \(>3\sigma\) discrepancy to 1.96 exceeds \(D_E\sqrt{1/1.96^2-1/3^2}\), about .079–.092°. The data do not require that it vary with multipole.

These are statistical inferences conditional on the DR6 error model and its negligible foreground approximation. No particular hardware element is identified. A differential calibration, a band-dependent sky rotation, or an unmodelled leakage component with the identical projected template changes the same contrast. Transferring an arbitrary constant from one such term to another leaves the fitted spectra in this direction unchanged. Discriminating those causes requires additional calibration or spectral information.
