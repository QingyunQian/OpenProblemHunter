# PC-15639 · Finite-volume sensitivity of the weak-transition U(1) Higgs comparison

**Partial result.** A finite-volume audit of the supplied 3D U(1) Higgs data. No converged infinite-volume or continuum accuracy, isolated magnetic contribution, or ordering of weak-transition perturbative errors is inferred.

The full historical calculation is retained at the previous link. This replacement includes the omitted βG=3 datum, quantifies extrapolation sensitivity and removes conclusions that used the two weak-transition percentages.

## Which limit is missing?

In the three-dimensional Abelian Higgs benchmark let $x=\lambda_3/e_3^2$, $y=m_3^2/e_3^4$, $\beta_G=1/(a e_3^2)$, and $J$ denote the reported jump of the quadratic scalar condensate in $e_3^2$ units. The dimensionless side of a cube of $L$ sites is $\ell=L/\beta_G$. Refining the spacing at fixed $L$ shrinks the physical volume. The desired limits are large $\ell$ at fixed spacing, then vanishing spacing. Only cubic rows of U1_LATTICE_DATASET are used below. The program reads those rows as literals, independently of the extrapolation code.

At $x=0.140$, the omitted $24^3,\beta_G=3$ row has $J=0.252737\pm0.006070$, $y_c=0.035130\pm0.000824$. Relative to the old 0.1623 jump the discrepancy is +55.7%, and the mass parameter differs from 0.03998 by −0.00485. The quoted fit uncertainty 0.0118 on the jump cannot describe the size of this discrepancy. The point has $\ell=8$ versus $\ell=10,12,14$ for the three $\beta_G=2$ cubes. It is not an independent infinite-volume check. One point at this spacing leaves the intercept unrestricted if the finite-size slope is free. No statistical increase of the weight of this point removes that degeneracy.

## Pairwise stress test

For a diagnostic $J(L)=J_\infty+c L^{-p}$ the two-point intercept is
$$
 \widehat J_\infty=(L_2^p J_2-L_1^p J_1)/(L_2^p-L_1^p).
$$
For independent printed uncertainties replace the numerator by the quadrature sum of the weighted uncertainties to get its propagated standard error. This omits model, autocorrelation and scale-setting uncertainty. Fits sharing a point are correlated. No particular correction exponent is established by two volumes.

|x|βG|L pair|observed J pair|intercept p=3 ± propagated SE|intercept p=2|
|---:|---:|---:|---:|---:|---:|
|.14|1|16,20|.13060,.10693|.08211 ± .00594|.06487|
|.14|1.5|20,24|.16025,.14803|.13125 ± .00907|.12027|
|.14|2|20,24|.20000,.18264|.15880 ± .01684|.14319|
|.14|2|24,28|.18264,.15905|.11893 ± .01457|.09372|
|.18|1|16,20|.08067,.07219|.06329 ± .00577|.05711|
|.18|1|20,24|.07219,.06849|.06342 ± .00620|.06010|
|.18|1.5|20,24|.11515,.09775|.07385 ± .00611|.05820|
|.18|2|20,24|.15574,.13031|.09537 ± .00839|.07250|

The .18, βG=2 jump falls by .02544 from physical size 10 to 12. At .14, βG=2 switching fit pairs shifts the intercept by .03987, far exceeding the old comparison scale $|0.1623-0.1603|=0.0020$. Agreement of a pair of intercepts at .18, βG=1 cannot validate the other spacings. Even an exact fit through all available sizes does not identify the limit absent a tail constraint. For a fixed spacing one can add $c\prod_i(1-(L_i/L)^3)$ to any interpolation. It vanishes at every sampled $L_i$, shifts the limit by $c$, and preserves an expansion in inverse volume. This observation is about extrapolation freedom, not a physical prediction of arbitrary corrections.

The old −1.2% and −12.3% conclusions, the proposed weak-transition error hierarchy and any extraction of an isolated magnetic term from these subtractions are withdrawn. The historical higher-order derivations and simulation claims are not new evidence of volume convergence. Testing it requires larger physical sizes at the finer spacings and a stability analysis that removes the smallest volumes before comparing continuum limits.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015639/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13543#issuecomment-8231300325) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fd37f524df522115d209e234282dce77ec093e3d/problems/high-energy/PC-015639-u1-higgs-ir-benchmark) · [Sources and checks](README.md)
