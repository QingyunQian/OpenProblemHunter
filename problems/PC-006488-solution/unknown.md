# A fit chosen before seeing the sky

[The main analysis](proof.md) gives the optimum for a known ensemble. Here I give two decisions one can make **without** knowing the true sky. Throughout, the density, mask and calibrated count scale are fixed, and $`BX=J`$. Retain the same shot noise, sign convention and normalizations.

* If the multipoles have random directions and only upper limits on their powers are available, one can minimize the **worst absolute risk** by plugging those limits into the penalty. This can leave a large avoidable error on quieter skies. For the best **worst ratio to the spectrum-specific optimum**, use the single effective spectrum calculated below.
* If the concern is one fixed octupole with arbitrary orientation, on the paired mask there is another, anisotropic penalty that minimizes the worst **conditional** mean squared vector error. At nominal density and rms limit 0.006 its worst risk is $`25.93\times10^{-6}`$, compared to $`33.74\times10^{-6}`$ for the isotropic penalty matched to that power.

## Unknown isotropic powers

Let $`0\le s_\ell^2\le u_\ell^2`$ independently, $`\ell=2,\ldots,7`$, with $`u_3=.006`$ and $`u_\ell=.003\sqrt{3/\ell}`$ otherwise. This box is the smallest coordinate box containing all four injections from the main study. It is a stress test. Every point satisfies the positivity condition in that study. Consider the ratio criterion of [Eldar and Merhav (2005)](https://doi.org/10.1109/TSP.2005.843701), here applied to an exactly dipole-preserving estimator with **nuisance** covariance uncertainty.

Write $`R(B,V)=\mathrm{tr}(BVB^T)`$ and $`r(V)=\min_{BX=J} R(B,V)`$ as in the main study. Denote the 64 corner covariances by $`V_i`$, and set $`r_i=r(V_i)>0`$. The following reduction is exact.


```math
\min_B\sup_V \frac{R(B,V)}{r(V)}
  =\max_{p\in\Delta_{64}} r\left(\sum_i\frac{p_i}{r_i}V_i\right).
```


Here $`\Delta_{64}`$ is the probability simplex and all $`B`$ obey the design constraints. To prove this, $`r`$ is a concave function of $`V`$ since it is an infimum of linear functions. Therefore any fixed $`B`$ achieving $`R(B,V_i)\le t r_i`$ at all vertices achieves the same ratio bound everywhere by convex combination. Any mixture $`p`$ on the right gives a lower bound by averaging these ratios before minimizing. Choose $`p`$ that maximizes the right-hand side, which exists by compactness and continuity. The minimizing map $`B_p`$ is the unique generalized least-squares map for the mixture, smooth as a function of the positive definite matrix. Differentiating the minimum gives gradient components $`R(B_p,V_i)/r_i`$ by stationarity in feasible $`B`$ directions. The directional derivative towards each unit vector is nonpositive. Thus each component is at most the $`p`$-average, giving the matching upper bound.

This is constructive. With $`w_i=p_i/r_i`$ and $`s_{i,\ell}`$ denoting the corner amplitudes, the fitted amplitudes satisfy

```math
(s_\ell^{\rm eff})^2=\frac{\sum_i w_i s_{i,\ell}^2}{\sum_i w_i}.
```

Use the main study's ridge penalty for this spectrum. The common scale of the covariance cancels. Crucially, **any** feasible candidate for $`p`$ gives a lower bound and an upper bound, so success does not depend on trusting a numerical optimizer.

| Mask | Density | 1 | 13 | 123 | 1 through 5 | fid | upper | ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| paired | .25 | 1.335 | 3.811 | 3.811 | 18.798 | 1.178 | 1.375 | 1.105 |
| paired | 1 | 2.726 | 5.358 | 5.358 | 21.953 | 1.726 | 2.573 | 1.529 |
| paired | 4 | 8.437 | 11.558 | 11.558 | 34.730 | 3.257 | 5.742 | 2.937 |
| single | .25 | 1.344 | 3.732 | 3.744 | 18.395 | 1.185 | 1.381 | 1.109 |
| single | 1 | 2.774 | 5.324 | 5.314 | 21.621 | 1.753 | 2.586 | 1.545 |
| single | 4 | 8.649 | 11.720 | 11.619 | 34.676 | 3.340 | 5.832 | 2.997 |

Each entry is the maximum ratio for that rule over the entire box. For example the paired, nominal `ratio` fit uses rms $`(0,.00325659,0,.00195172,0,0)`$ ordered by degree. The supporting spectra are pure octupole and pure degree five. The optimal absolute-risk fit `upper` uses $`(u_2,\ldots,u_7)`$. Neither of these needs the injected spectrum. The worsening relative guarantee with increasing density quantifies the value of learning which multipoles are present as shot noise decreases.

## A fixed octupole of unknown direction

On the paired mask, take the supremum over both dipole signs and every $`\|c_3\|\le s`$, all other nuisance coefficients zero. For the antipodal permutation $`P`$, replacing $`B`$ by $`-BP`$ preserves the constraints and the worst risk, since sign reversal of the dipole and the octupole just permutes the pixels. Convexity permits the odd map $`(B-BP)/2`$. For odd maps the shot-noise contribution from the direction-dependent part cancels exactly, even for a specified octupole and dipole. With $`E=Z_3`$, the optimization becomes

```math
\min_B\left\{\|B\|_F^2/m + s^2\|BE\|_{\rm op}^2\right\}.
```

The squared operator norm equals $`\max_{S\succeq0,\ \mathrm{tr}S=1}\mathrm{tr}(B E S E^T B^T)`$. Each choice of $`S`$ therefore gives a lower bound by applying generalized least squares with $`V=I/m+s^2 E S E^T`$. Its optimizer is odd by uniqueness and symmetry. The same directional derivative proof as before shows tightness at a maximizing $`S`$, now using directions toward the rank-one projectors. This also shows that the range of an optimal $`S`$ lies in the top right singular space of $`BE`$. At finite $`s`$ the top singular value is positive here, so rank at most three suffices.

For a direct implementation, let $`A`$ be the dipole-only fit, $`F=(I-P_X)E`$ with $`P_X`$ the orthogonal projection on $`X`$, $`H=F^TF`$ and $`T=AE`$. Then

```math
K=T(I+m s^2 S H)^{-1},\qquad B=A-ms^2 K S F^T.
```

Indeed $`BX=J`$, $`BE=K`$, and $`BV(I-P_X)=0`$ by substitution, proving optimality for this $`S`$. The leakage matrix $`T`$ is nonzero and $`I+ms^2 SH`$ is invertible since $`H`$ is positive definite on the grid. One can thus factor $`S=Y^T Y`$, $`Y`$ of size $`3\times7`$ with unit Frobenius norm. The lower bound uses $`S`$, the upper bound uses the operator norm. With $`S=I/7`$ we recover the isotropic penalty.

Worst risks over the ball, in units of $`10^{-6}`$, are as follows. `aligned` is the minimax fit. The comparisons reuse the same bound $`s`$.

| Density | rms bound | 1 | 13 | isotropic match | aligned |
|---:|---:|---:|---:|---:|---:|
| .25 | .0015 | 45.812 | 111.608 | 45.019 | 43.810 |
| .25 | .006 | 225.432 | 111.608 | 116.836 | 87.945 |
| 1 | .0015 | 20.434 | 27.902 | 17.717 | 15.618 |
| 1 | .006 | 200.054 | 27.902 | 33.744 | 25.928 |
| 4 | .0015 | 14.090 | 6.975 | 7.302 | 5.497 |
| 4 | .006 | 193.710 | 6.975 | 7.695 | 6.840 |

Here the hard-fit crossover replaces the Frobenius leakage divided by seven in the main analysis by squared operator-norm leakage. The critical rms falls to about $`0.00191/\sqrt h`$. Allowing one unfavorable orientation can change which hard fit to use.

## A conservative 95% region that needs only the stated bounds

This gives a finite-count alternative to the Gaussian cutoff. Write $`e=\hat D-D`$, $`C_0=BB^T/m`$, $`C_1=BZ\Lambda(u)Z^T B^T`$. For random independent multipole directions use

```math
\rho=\|D\|+\sum_\ell u_\ell\sqrt{2\ell+1},\quad
 b=\max_i\|(C_0+C_1)^{-1/2}B_{:i}\|/m,\quad
 Q=\frac{1+\rho}{1-tb/3}C_0+C_1,
```

where $`t=3.3`$ and $`tb<3`$. A known upper limit for $`\|D\|`$ suffices. The reported examples take the specified input amplitude as the upper limit. Then $`\|Q^{-1/2}e\|\le3.57`$ has coverage at least 95% for every power vector in the box and either dipole sign, over random orientations and counts.

Indeed for a unit vector $`v`$, the conditional log moment generating function of the whitened shot noise in direction $`tv`$ is
$`\sum_i\lambda_i(\exp z_i-1-z_i)`$, with $`\lambda_i\le m(1+\rho)`$ and $`z_i=tv^T Q^{-1/2}B_{:i}/m`$. Since $`Q\succeq C_0+C_1`$, $`|z_i|\le tb`$. Bounding the exponential remainder by $`z_i^2/[2(1-tb/3)]`$ follows termwise from $`j!\ge2\cdot3^{j-2}`$ for $`j\ge2`$. Thus the log bound has quadratic proxy given by the first term in $`Q`$. For a uniform direction on a sphere of dimension $`d`$ in the ambient-space convention, the even moments of one coordinate are $`(2j-1)!!/[d(d+2)\cdots(d+2j-2)]`$ by the sphere integral. Odd moments vanish. The moment generating function is consequently bounded by the Gaussian one of variance $`1/d`$. Applying this to the independent degrees bounds the remaining mean-shift factor by the proxy $`C_1`$. This argument uses the **conditional** noise bound first, so it does not assume the Poisson noise is independent of the sky.

The resulting moment generating function is at most $`\exp(t^2/2)`$ in every direction. Averaging over the unit two-sphere gives the expectation of $`\sinh(t R)/(t R)`$ for $`R=\|Q^{-1/2}e\|`$. This function increases, so

```math
\Pr(R\ge r)\le \exp(t^2/2)\frac{tr}{\sinh(tr)}<.05\quad(r=3.57).
```


For an arbitrary fixed octupole, instead put $`C_1=0`$ in $`b,Q`$ and $`\rho=\|D\|+\sqrt7\,s`$. Apply the same tail bound to shot noise alone. Add $`s\|Q^{-1/2}BE\|_{\rm op}`$ to the radius 3.57 by the triangle inequality. Now coverage is conditional on every admissible orientation. Both constructions pay for robustness by increasing the region.

## Tests, bias and coverage

[robust.csv](robust.csv) tests `ratio` and `upper` on both masks at all three densities. It reuses all 119,976 count maps of the main experiment and adds the same 999 plus 4,000 scheme for each of two further injections, `top` at the rms limits and `high` with rms multipliers $`(.4,.1,.9,1,.5,.9)`$ relative to the limits in degree order. Only the 4,000 test maps per condition enter these comparisons. At nominal density on the paired mask the `ratio` results are as follows. Risks, paired differences in mean squared error from the optimum, and Monte Carlo standard errors are in units of $`10^{-6}`$.

| Sky | Optimal risk | Predicted risk | Measured risk | Measured excess | Penalty-based coverage | Bound-based coverage |
|---|---:|---:|---:|---:|---:|---:|
| none | 8.46 | 10.75 | 10.56 ± .15 | 2.09 ± .09 | .9905 | 1 |
| weak | 11.29 | 12.24 | 11.99 ± .17 | .96 ± .07 | .9858 | .9998 |
| oct | 22.63 | 34.59 | 34.36 ± .45 | 11.43 ± .34 | .8298 | .9993 |
| mix | 19.01 | 19.30 | 19.48 ± .28 | .28 ± .05 | .9508 | .9993 |
| top | 30.62 | 37.18 | 37.21 ± .51 | 6.59 ± .28 | .8005 | .9985 |
| high | 9.30 | 13.55 | 13.37 ± .19 | 4.27 ± .14 | .9795 | 1 |

In these random-sky tests ensemble bias is zero. Across all 36 conditions for `ratio`, Gaussian 95% ellipsoids using the penalty amplitudes as if true cover between .72575 and .99675. Using the actual power gives .943 to .969 and using the upper limits gives .953 to .9995. The finite-count bound gives .99675 to 1. The selected regularization is a decision rule, and its amplitudes can be poor estimates of actual power.

[aligned.csv](aligned.csv) adds 24,000 fresh tests, 4,000 per density and rms, at fixed positive input dipole sign. Each sky uses the principal right singular vector of $`B_1E`$ scaled by $`s`$, with its largest-magnitude component positive. All four fits see **the same orientation**. Bias is $`BEc_3`$ and conditional covariance is $`C_0`$. At nominal density for $`s=.006`$ the observed squared errors for `1`, `13`, isotropic match, and `aligned` average respectively 199.82, 27.85, 33.36 and 25.78 in the same units. The noise-only 95% ellipsoids cover 0, .9545, .8390 and .9490. The isotropic Gaussian ones cover .71175, .9545, .89775 and .95725. The bound-based regions cover .99925, .99725, .9995 and .99975. This last construction is deliberately conservative. No real-sky detection significance follows from these artificial aligned injections.

Both tables report analytic and empirical covariance upper triangles and sample biases as in [results.csv](results.csv). `mc_excess` and `se_excess` use the within-map difference from the spectrum-specific minimum-risk linear fit. `cover_penalty` and `cover_top` use Gaussian cutoffs with the penalty spectrum and the limit spectrum, respectively. `cover_bound` uses the corresponding inequality above. In the fixed-sky table `worst` optimizes direction separately per estimator and `risk` uses the shared direction. `bx`, `by` and `bz` are the predicted conditional components. The combined experiment comprises **203,964 distinct count maps** including the original calibration draws. Reuse across estimators and inclusion in multiple files do not increase that total.

## Reproducing the calculation

Run `python3 -IB check.py` as in the main analysis. The additional check in `validate.py` uses a thin QR decomposition of the masked 64-column design and solves the GLS problem in its orthonormal coordinates. Components orthogonal to the design have only noise in the averaged risk and cannot improve the fit. The calculation reconstructs both bounds from [weights.csv](weights.csv) and [orientation.txt](orientation.txt), without running an optimizer. Vertices are numbered from zero by reading the six upper-limit flags from left to right in degree order as a binary number. Each row of `orientation.txt` contains the density, the amplitude and the entries of $`Y`$ by rows. The relative gaps are below $`2\times10^{-7}`$ for all twelve optimizations in floating point. Those checks quantify optimization error. The grid and the assumed sky class remain modeling choices.

To regenerate, in a copy with one BLAS thread, run `python3 -IB robust.py`, `python3 -IB octupole.py` and `python3 -IB witness.py` before checking. Near zero amplitude the optimization uses rescaled design columns to avoid very large penalty entries. The code prints the effective spectrum and the worst ratios, and checks the agreement of predicted means and Monte Carlo estimates. Different numerical libraries may yield slightly different dual witnesses.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
