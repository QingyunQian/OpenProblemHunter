# PC-4132 · Pressure-work bounds conditional on a common boson-peak length

**Partial result.** The pressure derivatives and the common conversion factor are uncalibrated. The total activation volume is not predicted.

Hong already proposes the fast-length correspondence. I derive saddle-ratio bounds and quantify when omitted pressure terms would defeat the comparison.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Mechanism

A physical explanation is available if the regions exchanging configurations at arrest also set the frozen elastic heterogeneity scale. Pressure then couples to the **number of units at the rearrangement saddle**. Their number scales with the volume of a relaxed region even when the *height* of the barrier scales quite differently. The acoustic speed alone is insufficient. Below we derive a coefficient test, including a limit on how much changing the mismatch law can explain.

This builds on a specific precedent. [Hong's thesis](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=akron1272292766&disposition=inline), Chapter IV, Eqs. (4.11)–(4.22), already gives the square-root droplet argument with a factor \(1/4\), including a discussion of total versus excess expansion. We extend it to variable mismatch elasticity and multiple activation channels, separate the pressure corrections and test the resulting restrictions against Table 4.1.

**Fast length.** Hong, §§4.3.1 and 4.3.4, already proposes the connection. A common conversion factor $b$ is an additional hypothesis here. Let \(L^3=n_0 v\) be the volume sampling new amorphous arrangements at arrest, with \(v\) volume per unit. Imagine that the high-frequency elastic tensor of the arrested arrangement has the form \(\rho c_T^2\,C_{ijkl}(x/L)\), where the dimensionless field has broadly similar statistics among the systems in the comparison. In the linear elastic eigenproblem rescale \(x=L y\). The frequency variable in the resulting reduced density of states is \(\nu L/c_T\). Thus a resolved heterogeneity-induced maximum has \(\nu_{\rm BP}=b c_T/L\) and \(L^3=b^3\xi_{\rm BP}^3\), with ordinary frequency throughout. The hypothesis concerns a common dimensionless spectral shape, including a maximum at nonzero \(b\). It is motivated by freezing of local stiffness differences when cooperative exchanges stop. The small set of independent heterogeneity lengths in Hong's Table 4.2 provides a check on order of magnitude. Systems with a peak dominated by an independent intramolecular resonance need not satisfy this hypothesis.

**Slow pressure response.** Write the reversible activation profile at fixed \(T,P\) in terms of rearranging unit count \(n\) as
\[
 H(n)=W(n)-T s n,\qquad H(n_0)=0,\quad H'(n_s)=0,
\]
where \(s>0\) is the available configurational entropy per unit and \(W\) is positive mismatch work. Assume a positive interior maximum at \(n_s<n_0\) and a smooth dominant branch. For \(\tau=\tau_0\exp[H(n_s)/(k_BT)]\) the envelope derivative gives
\[
 \Delta v^\ddagger =
  k_BT\partial_P\ln\tau_0+
  (\partial_P W)_{n_s}+
  T\alpha_c\,b^3\,r\,\xi_{\rm BP}^3,\qquad
 \alpha_c=-\partial_P s/v,\quad r=n_s/n_0 .
 \tag{1}
\]
There is no derivative of the optimizing size. Volume changes in the mismatch term belong in the derivative at **fixed count**. For example, \(W=\sigma(vn)^{2/3}\) gives \(W_P=W[\partial_P\ln\sigma-2\kappa_T/3]\) with \(\kappa_T=-\partial_P\ln v\). A pressure-dependent prefactor enters separately. Maxwell's relation for liquid entropy minus a vibrational reference gives \(v\alpha_c=v_l\alpha_l-v_{\rm ref}\alpha_{\rm ref}\) if the reference has thermodynamic entropy. We use the usual proxy \(v_l\simeq v_{\rm ref}\simeq v,\ \alpha_{\rm ref}\simeq\alpha_g\). The subtraction matters.

**A constraint independent of the power chosen.** With \(W=Y n^p,\ 0<p<1\),
\(r=p^{1/(1-p)}\). It is \(1/4\) for square-root mismatch and \(8/27\) for an ordinary compact three-dimensional interface. In all cases \(r<1/e\) by \(\log p<p-1\). More generally let \(p(n)=d\log W/d\log n\) and let \(\bar p\) denote the average over \(\log n\) from saddle to zero crossing. Dividing \(W(n_s)=Tsn_s/p(n_s)\) by \(W(n_0)=Tsn_0\) yields
\[
 r=p(n_s)^{1/(1-\bar p)}.
\]
For a crossover with \(1/2\le p(n)\le2/3\) the interval is \(1/8\le r\le4/9\). If several parallel pathways give rates \(k_i\), differentiating \(\ln\tau=-\ln\sum k_i\) weights their activation volumes by \(k_i/\sum k_j\). Thus the bounds survive arbitrary mixing of such pathways with the same \(\alpha_c\), \(b\) and \(n_0\), after subtracting the corresponding rate-weighted pressure corrections. Variation in saddle ratios alone cannot generate arbitrarily large coefficients.

## Numerical consequences at arrest

Use all 24 ambient numbered entries of Table 4.1. Volumes are per event in nm³. Several activation volumes are inferred from the isochrone identity \(\Delta v^\ddagger=k_B\ln(10)\,m\,dT_g/dP\), so comparisons with those same factors would be circular. We compare with the independent vibrational and expansion columns. With natural-log least squares the free exponent of \(\Delta v^\ddagger\) on \(\xi_{\rm BP}\) is 3.05 and the geometric mean of \(\Delta v^\ddagger/\xi_{\rm BP}^3\) is 0.0327.

For the 16 entries reporting both expansion coefficients the geometric mean of \(T_g(\alpha_l-\alpha_g)\) is 0.0951. Its log standard deviation is 0.233 compared with 0.678 for the volume. Thus the expansion factor varies relatively weakly where the volume changes substantially. At $b=1$ the expansion term alone has a typical coefficient **0.0282** for a compact interface. **0.0317** refers to the observed total. The former is not a prediction of the latter. The log RMS error is 0.307, compared with 0.403 for square-root mismatch using the same excess expansion. The older estimate with *total* liquid expansion and \(1/4\) gives 0.303. Hence this agreement cannot select a microscopic mismatch exponent.

A stronger test uses individual materials. The inferred \(r_{\rm app}=\Delta v^\ddagger/[\xi^3 T_g(\alpha_l-\alpha_g)]\) exceeds \(1/e\) for six central values and \(4/9\) for two, entries 5 and 13. Selenium gives 0.599. Even varying a pure-power exponent freely would require \(b\ge1.176\) there if both pressure corrections vanished. Alternatively at \(b=1\) the missing pressure contribution is at least 0.103 nm³. These are diagnostics conditional on the length and expansion proxies, not statistical exclusions given experimental uncertainties.

For a check across families calibrate only the log intercept on ambient entries 1–14 and predict ambient entries 15–28, then reverse. The respective log RMS errors are

| Predictor | First group to second | Reverse |
|---|---:|---:|
| \(\xi^2\) | 0.500 | 0.554 |
| \(\xi^3\) | 0.240 | 0.276 |
| \(\xi^4\) | 0.451 | 0.450 |
| molecular or repeat-unit volume | 1.414 | 1.609 |
| \(T_g\alpha_l\xi^3\) | 0.372 | 0.388 |

The expansion variation does not improve this regression. The four pressure repeats give measured high/low activation-volume ratios 0.911, 0.570, 0.538, 0.629 against cubic predictions 0.859, 0.638, 0.730, 0.770 (glycerol, PIP, short PS and PMPS). The RMS log discrepancy is 0.194. The evidence supports an approximate common volume factor, with substantial room for corrections.

Equation (1) explains why a comparison at each material's arrest can work without predicting the same law on warming. The thermally activated region in the liquid can change while a high-frequency spectral feature continues to reflect a different elastic structure. Indeed the temperature breakdown was reported by [Hong, Novikov and Sokolov](https://pubmed.ncbi.nlm.nih.gov/21797373/). Identifying a unique microscopic route or an exact universal constant from these measurements would exceed their information.

## Uncontrolled terms at the saddle

In row 11 at 246 K, $k_BT$ times a logarithmic derivative of one inverse GPa gives .0033964 nm³. With illustrative saddle mismatch $W=110 k_BT$, the same log derivative of the tension contributes .3736 nm³ before the compressibility correction, about 56% of the reported .669 nm³. This uses the review's illustrative magnitude, not a measured interface parameter. Holding the other terms fixed, keeping this one term below 10% of the total requires a log derivative below .179 inverse GPa in magnitude. There are no independent bounds here on this derivative or the attempt-time derivative, which could reinforce or cancel it. The coefficient tests apply to the residual after subtraction.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004132/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14154#issuecomment-8209998543) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/884e4072dae8df6d21728d86bb3e35c85154dd89/problems/condensed-matter/PC-004132-activation-saddle) · [Sources and checks](README.md)
