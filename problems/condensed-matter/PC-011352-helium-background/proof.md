# How the helium amplitude estimate depends on the normal-side background

## Result

On a common regular background, a refit of the **orbital bins** gives \(P=4.188\) with a residual-based uncertainty scale of 0.067. The same bins with an independent effective normal-side constant give \(6.29\) with uncertainty scale **3.76**. That second central value is unstable. The more useful result is the calibration curve

\[
 P(\delta B)=4.1884+0.21657\,\delta B ,
 \qquad \delta B=B_+-B_-\quad [\mathrm{J\,mol^{-1}K^{-1}}],
\]

conditional on the first cold-side parameter set in Table II of [Lipa et al.](https://arxiv.org/pdf/cond-mat/0310163) and the explicit bin weights below. This line is exact for the truncated model at fixed cold parameters. It quantifies how accurate the relative background calibration must be, independently of a choice of prior on that calibration.

In particular a \(0.10\) offset moves \(P\) by \(0.0217\), already comparable to the original conditional statistical error. Effective offsets of magnitude below 1 allow values throughout 4.01–4.40 with very similar residual cost. The orbital bins do not discriminate the competing estimates at the accuracy suggested by a single constrained fit.

## Recovering the measurements

I used the 20 open symbols in Fig. 15, for \(1.216\times10^{-9}\le t\le1.890\times10^{-6}\) above the transition, and 66 binned fractional residuals in Fig. 18a below it. Here \(t=|1-T/T_\lambda|\). The [digitizer](digitize.py) reads vector graphics and recovers each point only once even when plotted more than once. At both temperatures the five equally spaced logarithmic ticks run from \(-10\) to \(-2\). The normal-side vertical ticks are 40 through 120 in steps of 20, and the cold residual ticks run from \(-10\) to \(10\) percent. Linear calibrations are fit to all five labeled ticks per axis.

To recover cold heat capacities, multiply the first-row reference curve of Table II by \(1+r/100\) at the abscissa of each plotted percentage residual \(r\). This retains the small deviations much better than reading a long, steep heat-capacity trace. It introduces dependence on the rounded reference parameters and assumes a bin is represented by its plotted temperature. We therefore check a second inference using only the normal points and each of the eight cold-parameter sets in turn. The original authors fitted individual measurements. These are two analyses of the published summaries and are statistically dependent. Neither is a reproduction of the unbinned likelihood.

## Joint profile and precision diagnostic

Use the amplitudes in Lipa's convention, where \(A_\pm\) are divided by \(\alpha\). Their ratio is unchanged. The six common-background parameters are \((\alpha,A_-,B_-,a_-,b_-,P)\). For the free fit add \(\delta B\). Our base models are

\[
 \begin{aligned}
 C_-(t)&= B_-+\frac{A_-}{\alpha}t^{-\alpha}
 (1+a_-t^\Delta+b_-t^{2\Delta}),\\
 C_+(t)&=B_-+\delta B+A_-\left(\alpha^{-1}-P\right)t^{-\alpha}.
 \end{aligned}
\]

Use \(\Delta=0.529\). Relative cold errors are the plotted residual half bars with a 0.02% minimum, also used as a sensitivity test by Lipa et al. Twelve hot-side points have explicit bars. For the rest we have no individual errors. Use the larger of each drawn half bar and a common floor 0.6 in molar heat-capacity units. The floor is a **weighting choice**, of the order of the scatter in the high-precision tail. The sensitivity table varies it and also tests equal hot-side weights.

Minimize the sum of squared weighted residuals. The HC3 scale printed by the verifier is
\(\| (D^+)_{P,:}\odot e/(1-h)\|_2\), where \(D\) is the whitened fit Jacobian, \(e\) the whitened residuals and \(h=\mathrm{diag}(DD^+)\). It allows unequal scatter but treats bins as independent, and is linearized for the nonlinear fit. It cannot account for shared thermometer, calibration and binning errors. The weighted sum of squares is a diagnostic, without a calibrated chi-squared interpretation.

| Fit to both sides | \(\alpha\) | \(P\) | HC3 scale | \(\delta B\) | Weighted sum of squares |
|---|---:|---:|---:|---:|---:|
| Common constant | −0.012638 | 4.188 | 0.067 | 0 | 151.55 |
| Independent constants | −0.012632 | 6.291 | 3.763 | 9.72 | 150.35 |
| Analytic cold linear term, common | −0.012915 | 4.189 | 0.067 | 0 | 153.08 |
| Analytic cold linear term, free | −0.012908 | 6.198 | 3.683 | 9.27 | 151.94 |

The last two rows replace \((A_-/\alpha)b_-t^{2\Delta-\alpha}\) by \(b_{\rm reg}t\), as in Eq. (10). The data provide very little leverage for the extra constant. Its large unconstrained point estimate is not evidence for a thermodynamic discontinuity.

### Why the loss of precision is so severe

With cold parameters fixed, define \(F_i=A_-t_i^{-\alpha}\), \(r_i=C_i-B_--F_i/\alpha\) and weights \(W_i\) equal to inverse squared assigned errors. The normal data regress as \(r_i=\delta B-PF_i+\epsilon_i\). The minimizer for specified offset is

\[
 P(\delta B)=\frac{\sum W_iF_i(\delta B-r_i)}{\sum W_iF_i^2}.
\]

If the intercept is free, the fitted negative slope instead uses centered \(F_i\). The design information for \(P\) drops by the factor

\[
 \frac{\sum W_i(F_i-\bar F_W)^2}{\sum W_iF_i^2}
 =0.00046194.
\]

Thus under the working variance model the standard error inflates by a factor 46.53, **even with the cold branch known exactly**. This is a design calculation. HC3 gives a different ratio because it uses observed residuals and leverage. The near collinearity follows also from \(t^{-\alpha}\simeq1-\alpha\log t\) as \(\alpha\to0\). The verifier independently compares a centered regression to the two-column pseudoinverse, and checks that adding a constant to every bin leaves the free slope unchanged.

For the first Table II anchor the resulting profile gives

| Desired \(P\) | Required \(\delta B\) | Increase in weighted cost from free minimum at this point |
|---|---:|---:|
| 4.010 | −0.8235 | 1.44 |
| 4.154 | −0.1586 | 1.27 |
| 4.200 | +0.0538 | 1.21 |
| 4.400 | +0.9772 | 0.99 |

These offsets are obtained by solving for the specified **fitted slope** in the displayed calibration equation. Reoptimizing the intercept with slope held fixed can only reduce the costs in the last column.

## Error budget and interpretation

Here are separate systematic tests. The first three concern the simultaneous fit, the remainder the conditional hot-side regression. Ranges are scenario envelopes, not probability intervals.

| Change from base | Common \(B\), resulting \(P\) | Free \(B\), resulting \(P\) |
|---|---:|---:|
| Cold weight floor 0.01–0.04% | 4.184–4.190 | 6.26–6.42 |
| \(\Delta=0.520,0.538\) | 4.188 to displayed precision | 6.26–6.32 |
| Cold cutoff \(t<0.003\) | 4.182 | 6.66 |
| Eight Table II parameter anchors | 4.163–4.196 | 6.16–6.35 |
| Normal floors 0.4, 0.6, 0.8, 1 or equal weights | 4.175–4.200 | 5.76–7.34 |
| Hot multiplicative \(1+a_+t^\Delta\), \(a_+=\pm0.1\) | 4.185–4.191 | 6.18–6.45 |
| Hot analytic slope \(\pm200\) per reduced temperature | 4.188 | 6.310–6.312 |
| Hot temperatures shifted relative to transition by \(\pm1\) nK | 4.174–4.204 | 5.24–7.21 |
| Delete one normal bin | 4.155–4.220 | 3.54–7.79 |
| Delete both highest-temperature bins | 4.156 | 2.71 |
| Per-bin response perturbation bounded by 0.03 | ±0.0065 | ±0.226 |

The last row uses the absolute row sum of the linear estimator and tests readout errors of the stated size. The chosen hot correction scales bracket the scale of the cold coefficients in Table II. They are examples, not hard physical bounds. Allowing a completely free hot linear or Wegner term on top of the free constant gives \(2.11\pm5.67\) and \(1.05\pm7.42\), respectively, with the same conditional HC3 convention.

If one postulates a single analytic regular background and a continuous heat capacity at the transition, \(\alpha<0\) makes the singular term vanish there and forces a common limiting constant. Under that assumption the binned value **4.19 with statistical scale 0.07** is consistent with the original constrained result 4.154(22). The actual question raised by a split fit is how well the two finite-range effective backgrounds extrapolate to that same limit. The parameters in the split regression can absorb relative calibration shifts or inadequately modeled transients. For an external bound \(|\delta B|\le b\), the first-anchor conditional systematic is \(0.21657b\) in addition to the other uncertainties. Without such a bound, the data give the broad free profile above. They cannot establish a conflict with [the improved XY estimate](https://arxiv.org/pdf/cond-mat/0607189) on the strength of the constrained statistical error alone. The treatment here quantifies this limitation using actual orbital observations. It does not recover the omitted pulse-level covariance or supply a more precise unconditional helium constant.
