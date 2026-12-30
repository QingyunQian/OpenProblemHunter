# PC-5753 · The width tension is concentrated in the heavy component, with a lifetime-anchored acceptance test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Multi-sigma experimental tension among ATLAS, CMS, and LHCb determinations of Gamma_s and Delta Gamma_s in B_s^0 -> J/psi K^+ K^-](https://openrsi.foundation/openrsi-physics/commons/p/PC-005753/)

**Partial result**

For the stated ATLAS combination and LHCb Run 2 inputs, the ΓH contrast exceeds 3.36 standard errors for any within-experiment width correlation, assuming independent experiments. A lifetime-only fit gives ΓH=0.61254 ± 0.00421 ps⁻¹. The ATLAS and CMS shifts required in a heavy-component efficiency-slope model correspond to approximately 9.8% and 4.7% relative efficiency deficits at 4 ps.

An inverse nuisance test with published summaries. It identifies a specific component and required bias scale without establishing that the experiments actually have this efficiency error.

## Rotate the data before combining them

Use $(G,D)=(\Gamma_s,\Delta\Gamma_s)$ and widths $(L,H)=(G+D/2,G-D/2)$, all in inverse ps. Use the following representative published samples without the combination scale factors, which already encode tension.

* ATLAS combination, solution (a), Tables 9–10: $(.6703,.0657)$ with errors $(.0014,.0043)$ statistical and $(.0018,.0037)$ systematic, correlation $-.259$.
* CMS 8+13 TeV, Tables C.3–4: $(.6639,.0778)$ with errors $(.0032,.0046)$ and correlation $-.20$.
* LHCb Run 2 only, $G-\Gamma_d=-.0056$, $D=.0845$. Symmetrize the first statistical error at .0014. Use statistical errors $(.0014,.0044)$, systematic $(.0014,.0024)$ and add the independent error from $1/(1.5113\pm.0027)$ for $\Gamma_d$. Vary the total correlation as a sensitivity parameter.

Add independent errors in quadrature. Transform each covariance with the same two-row map as its central value. The three $(L,H)$ are $(.70315,.63745),(.70280,.62500),(.69833,.61383)$. The ATLAS–LHCb difference of .02362 in $H$ alone cannot be removed by altering either internal correlation. An upper bound on its standard deviation is
$$
 \sqrt{\sum_{i=A,LHCb}(\sigma_{G,i}+\tfrac12\sigma_{D,i})^2}.
$$
The resulting conservative standardized difference is 3.3625. This assumes experiment independence, the stated symmetrization and no hidden variance inflation.

## Independent modes and the implied distortion

Treat the PDG 2026 HFLAV effective lifetimes in CP-even, CP-odd and flavor-specific channels, respectively $(1.437\pm.014,1.641\pm.013,1.527\pm.011)$ ps, as independent inputs. Use the negligible-CP-violation limit and predict
$$
 (1/L,\ 1/H,\ (1/L^2+1/H^2)/(1/L+1/H)).
$$
Fitting just these three gives $(.69955,.61254)$ with linearized errors $(.00623,.00421)$ and $\chi^2=1.67$ for one degree of freedom. Their decay modes are distinct from the angular measurements, though residual shared detector systematics are possible. Independent comparison gives ATLAS marginal pulls $(.52,4.25)$, CMS $(.45,2.07)$ and LHCb $(-.18,.22)$ at assumed correlation $-.3$.

Parametrize the ratio of true to modeled efficiency for a separated exponential by $\exp(-\delta t)$. The apparent width then shifts by $+\delta$. Add one free slope per experiment in a **specified direction** of $(L,H)$ space, keeping the three lifetime constraints unchanged. Fit the nine observables by generalized least squares using the full rotated covariances. At LHCb correlation $-.3$ the results are

| direction | χ² | residual degrees of freedom |
|---|---:|---:|
|no shift|30.36|7|
|both equally|9.22|4|
|light only|25.85|4|
|heavy only|3.32|4|

For the heavy-only fit $L=.70098$, $H=.61229$ and the required ATLAS, CMS and LHCb slopes are .02578, .01199 and .00123 per ps. The first two imply efficiency ratios .902 and .953 after four ps. Over the tested correlations from −.8 to .8 the heavy-only fit has $\chi^2$ between 2.63 and 4.43, versus at least 24 for the light-only direction. A common efficiency distortion is less well selected but not decisively excluded. This comparison of equal-dimensional alternatives is descriptive, not a calibrated search significance.

A targeted validation is to inject an angular-dependent efficiency perturbation in pseudoexperiments and extract its projections onto the CP-odd and CP-even time components. The simple separated-exponential slopes above are the target projections. Actual interference, resolution, tagging and angular nuisance response require the joint likelihood. The calculation does not reproduce the complete HFLAV multidimensional combination.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005753/)

[ATLAS](https://arxiv.org/pdf/2001.07115), [CMS](https://arxiv.org/pdf/2412.19952), [LHCb](https://arxiv.org/pdf/2308.01468), [HFLAV PDG 2026 lifetime tables](https://hflav-eos.web.cern.ch/hflav-eos/osc/PDG_2026/).
