# Partial-sky dipoles: when to fit the octupole

**Decision for the specified mocks.** Use a penalty matched to the injected higher-mode variances when these are available. This minimizes vector mean squared error among *all* linear estimators reproducing the monopole and dipole design without leakage between them. With only independent upper limits on each multipole variance, the corresponding upper-limit penalty is minimax for a rectangular variance set. If limited to hard truncations, there is a crossover. At nominal density on the paired CatWISE-based mask the pure octupole needs full-sky fractional rms above **0.003626** to justify adding it to a monopole–dipole fit. With broader clustering the best hard truncation in these tests is often just the dipole plus monopole. Including all harmonics through five can be very costly.

I compare to the mask and multipole leakage setting in [the posing study](https://arxiv.org/abs/2511.00822). This is a controlled catalogue experiment, with an externally specified mean count scale and a fitted intercept. It does not estimate actual quasar clustering from the dipole to be measured.

**Choosing a fit before the power is known.** [Unknown spectra and fixed skies](unknown.md) adds a minimax comparison with the best fit at each spectrum, an anisotropic penalty for worst alignment and finite-count confidence regions. It includes 83,988 further Poisson maps and reuses the original ones. In particular the power that should be used for regularization can understate the uncertainty of the recovered dipole.

## Masks, injections and target

* Use an equal-area grid uniform in Galactic longitude and sine latitude ($`3N`$ by $`N`$, $`N=128`$). Discard $`|b|\le30^\circ`$. The remaining holes come from the actual [Secrest et al. mask list](https://doi.org/10.5281/zenodo.8303800) accompanying [their quasar analysis](https://arxiv.org/abs/2009.14826). Drop the GC row since the Galactic cut has already been applied. Apply all 291 other exclusions in equatorial coordinates, including the three noncircular objects. For a centre $`t`$ and direction $`n`$ in the cap of radius $`r`$, project onto major and minor tangent axes $`e_1,e_2`$ at the tabulated position angle east of north and remove $`(n\cdot e_1)^2+(n\cdot e_2)^2/(b/a)^2\le\sin^2r`$. The **paired** version also removes the antipodal holes. The **single** version does not. These are explicit realistic variants. Pixelization and the ellipse and antipode conventions are not claimed to reproduce the paper's particular raster bit for bit.
* The paired mask keeps 23,400 of 49,152 centres ($`0.47607`$, versus the reference $`0.474`$). The single mask keeps 23,986 ($`0.48800`$). At $`N=256`$ those fractions become $`0.47581,0.48787`$. The nominal count per full-area pixel is $`\mu=1355352/(0.474\,3N^2)`$ based on the reference sample size. Take density factors $`h=1/4,1,4`$, writing $`m=h\mu`$.
* At retained pixel $`i`$ draw an independent Poisson count conditional on the sky, with mean $`m[1+n_i^T D+(Zc)_i]`$. The input vector is $`D=\pm(0.006,-0.009,0.004)`$ in Galactic Cartesian coordinates with equiprobable sign for each realization. Its sign and the higher modes are independent. This controls for a preferred sign in shot noise. The observed data are $`y_i=N_i/m-1`$. Assume a uniform calibrated selection within the mask. The loss is the squared Euclidean error of the three components in these fractional units.
* Columns of $`Z`$ are real harmonics of degrees 2 through 7 normalized to mean square one on the sphere. Independently at each degree choose the coefficients uniformly on the sphere of radius $`s_\ell`$ in $`2\ell+1`$ dimensions. This gives **fixed** full-sky rms $`s_\ell`$, with isotropic orientation. Cases are `none`, `weak` ($`s_3=0.0015`$ only), `oct` ($`s_3=0.006`$ only) and `mix` ($`s_\ell=0.003\sqrt{3/\ell}`$ for $`\ell=2,\ldots,7`$). These are test levels, not inferred sky powers. By the addition theorem the maximum variation from the dipole and all these modes is bounded by $`\|D\|+\sum s_\ell\sqrt{2\ell+1}<0.25`$, so no clipping is applied.

## Risk and optimality

Let $`X`$ have rows $`(1,n_i^T)`$, let $`J=[0\ I_3]`$ and require $`BX=J`$ for $`\hat D=By`$. This preserves every dipole and allows an arbitrary additive monopole in the fit. At fixed $`c,D`$, bias is $`BZc`$ and the covariance is


```math
B\,\mathrm{diag}(1+n_i^TD+(Zc)_i)\,B^T/m.
```


There is no ensemble bias. Averaging the conditional noise and the leakage over signs and sky orientations gives exactly


```math
C_B= BVB^T,\quad
V=I/m+Z\Lambda Z^T,\quad
\Lambda_{\ell}=\frac{s_\ell^2}{2\ell+1}I_{2\ell+1},\qquad
R_B=\mathrm{tr}(C_B).
```


This uses Poisson second moments, without a Gaussian assumption. With a *fixed* input sign replace $`I/m`$ by the diagonal $`(1+n_i^TD)/m`$ for the exact ensemble covariance. The odd part cancels for odd weights on the paired mask.

The minimum is attained at


```math
B_*=J(X^TV^{-1}X)^{-1}X^TV^{-1}.
```


For $`B=B_*+U`$, $`UX=0`$ implies $`B_*VU^T=0`$, hence $`C_B-C_{B_*}=UVU^T\succeq0`$. Since $`V`$ is positive definite, this also gives uniqueness. For any one fixed $`B`$, risk is nondecreasing in each independent $`s_\ell^2`$. Thus fitting with the componentwise upper endpoints minimizes worst-case risk over all powers in the stated box, provided the box corresponds to admissible intensities. This is a result for isotropic random directions, not adversarially aligned harmonics.

Eliminating nuisance coefficients in least squares gives the same optimum by minimizing


```math
\|y-Xb-Zc\|^2+
\sum_{\ell:s_\ell>0}\frac{2\ell+1}{m s_\ell^2}\|c_\ell\|^2
```


with zero-power modes removed. This is `match`. `fid` uses the `mix` spectrum in all scenarios (a practical check against incorrect prior power). Hard fits are unpenalized with multipole sets `1`, `13`, `123` and `15`, meaning degrees 1, 1 and 3, 1 through 3, and 1 through 5 respectively, all with an intercept. Inversion symmetry decouples even degrees from odd ones on the paired mask.

For a pure octupole let $`B_1,B_{13}`$ be the two hard fits. Since $`B_{13} Z_3=0`$, fitting the octupole helps precisely when


```math
s_3^2>
\frac{\big(\|B_{13}\|_F^2-\|B_1\|_F^2\big)/m}
{\|B_1 Z_3\|_F^2/7}.
```


On the paired grid the denominator is 1.47863, and shot-noise risks at $`h=1`$ are $`8.459`$ and $`27.902`$ in units of $`10^{-6}`$. The resulting threshold is $`0.00362617/\sqrt h`$ ($`0.00362791/\sqrt h`$ on doubling resolution). On the single mask it is $`0.00355250/\sqrt h`$. For multiple powers the same comparison uses the sum of each power times the **difference** of the two corresponding leakage factors. Direct octupole removal alone can increase leakage from higher odd degrees.

## Population comparison

Here are exact model risks evaluated numerically, in units of $`10^{-6}`$. In this table `123` equals `13`. The full paired and unpaired results, with empirical risks and sampling errors, are in [results.csv](results.csv).

| Density | Sky | 1 | 13 | 1 through 5 | fid | match |
|---:|---|---:|---:|---:|---:|---:|
| .25 | none | 33.84 | 111.61 | 600.84 | 34.87 | 33.84 |
| .25 | weak | 37.16 | 111.61 | 600.84 | 37.49 | 37.02 |
| .25 | oct | 87.07 | 111.61 | 600.84 | 76.83 | 65.23 |
| .25 | mix | 47.65 | 130.53 | 639.15 | 46.31 | 46.31 |
| 1 | none | 8.46 | 27.90 | 150.21 | 10.09 | 8.46 |
| 1 | weak | 11.79 | 27.90 | 150.21 | 11.90 | 11.29 |
| 1 | oct | 61.69 | 27.90 | 150.21 | 39.07 | 22.63 |
| 1 | mix | 22.27 | 46.83 | 188.52 | 19.01 | 19.01 |
| 4 | none | 2.11 | 6.98 | 37.55 | 3.57 | 2.11 |
| 4 | weak | 5.44 | 6.98 | 37.55 | 4.68 | 4.08 |
| 4 | oct | 55.34 | 6.98 | 37.55 | 21.37 | 6.56 |
| 4 | mix | 15.93 | 25.90 | 75.86 | 10.44 | 10.44 |

The single mask leads to the same ranking of `1` versus `13` throughout these tests. At nominal density and strong octupole its risks are 59.65 and 26.22, with matched 21.50. A fixed broad prior can lose to the hard octupole fit when the signal is almost purely octupolar. Matched performance assumes knowledge of the ensemble, so using an external power calibration or independently justified bounds matters.

## Bias, covariance and coverage

Use 999 calibration and 4,000 independent test catalogues per mask, density and sky condition. All six fits use the same catalogues within a condition. The complete set is 119,976 count maps. Each map is sampled directly in pixels with no continuum Gaussian noise substitution. In `results.csv`, `cx,cxy,cxz,cy,cyz,cz` give the upper triangle of $`C_B`$ in that order. Prefix `mc_` gives the test estimate, `mc_bx,mc_by,mc_bz` the mean errors, and `se_risk` the test standard error on mean squared loss. All are in original fractional units or their squares. For instance at $`h=1`$ on the paired `oct` sky the matched vector bias estimate in units of $`10^{-6}`$ is $`(45.6,74.7,49.9)`$ and the predicted covariance in units of $`10^{-6}`$ is


```math
\begin{pmatrix}
9.933 & -.351 & -.061\\
-.351 & 11.305 & .302\\
-.061 & .302 & 1.390
\end{pmatrix}.
```


Across all 144 rows the largest absolute bias component in its own standard-error units is 3.161. The largest empirical risk discrepancy is 2.572 estimated standard errors. For a fixed octupole the maximum conditional vector bias over orientations is $`s_3\|BZ_3\|_{\rm op}`$, given by `max_fixed_bias` (octupole contribution only). In the same `oct` case it is 0.01384 for `1`, zero to roundoff for `13`, and 0.00387 for `match`. The average over random skies can conceal a large error on a particular one.

For 95% ellipsoids, test $`e^T C^{-1}e`$ against the 95% chi-square quantile with three degrees of freedom, first using shot-noise covariance alone (`coverage_noise`), then the actual ensemble covariance (`coverage_true`). This tests the Gaussian cutoff. A third test (`coverage_cal`) uses the actual covariance with the 950th smallest calibration statistic as cutoff (`cut_cal`). Exchangeability gives at least 95% marginal coverage over independent calibration and test sets, including ties. This statement is conditional on the specified sampling law and a fixed estimator, and averages over calibration randomness. No transfer of calibration to an unknown true sky is assumed.

| Paired, nominal density | noise only | actual covariance | calibrated |
|---|---:|---:|---:|
| oct, 1 | .2450 | .9723 | .9563 |
| oct, 13 | .9523 | .9523 | .9598 |
| oct, match | .9215 | .9480 | .9513 |
| mix, 1 | .6543 | .9593 | .9590 |
| mix, 13 | .8413 | .9533 | .9438 |
| mix, match | .7933 | .9510 | .9480 |

For `match` over both masks and all powers and densities, actual-covariance Gaussian coverage ranges from 0.943 to 0.95775. Calibrated test coverage varies from 0.93225 to 0.9595, with calibration sample noise as well as test noise (the latter about 0.00345 at 95%). The incorrectly noise-only construction falls as low as 0.60775 for `match`. Fixed-power realizations are non-Gaussian even with many sources, so incorporating leakage into the covariance is necessary but a Gaussian cutoff can still be imperfect.

## Reproduction and limits

Run `python3 -IB check.py` in this directory. It rebuilds the masks, evaluates all analytic risks, compares the matched estimator with an independent Woodbury calculation and audits the stored simulations. To regenerate the full results in a copy, set BLAS to one thread, run `python3 -IB counts.py`, then repeat the audit. Seeds and all injection laws are in `counts.py`. NumPy 2.2.6 and SciPy 1.15.3 were used. The count scale is externally calibrated, the higher powers are specified and exposure is uniform in the retained region. Estimating normalization from the same sources, allowing correlated contaminants, or using an empirical power fit requires its own recalibration.

`holes.txt` contains an extracted numerical subset of [Secrest et al., A Test of the Cosmological Principle with Quasars, Zenodo record 8303800](https://zenodo.org/records/8303800), CC BY 4.0. The original FITS mask has been converted to text with the GC row and names removed. The symmetric and one-sided choices are motivated by [the public analysis code](https://github.com/rameez3333/CatWISEdipole/blob/444a2ba6844a28a699e43510b4470362c5f39640/dipolefunctions_CatWISE.py).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
