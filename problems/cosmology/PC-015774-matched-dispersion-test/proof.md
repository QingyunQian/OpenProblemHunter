# Testing the FRB excess with a shared distance law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Answer

**Neither a detection nor an exclusion of the proposed few-percent electron-column effect** follows in this matched-redshift analysis. At $z=0.3$ a triangular electron deficit of central depth 20% gives a 3.29% offset for a homogeneous background. Imposing that very profile on the actual redshift design and fitting unknown mean hosts gives only a **0.90%** displacement of the inferred homogeneous Hubble scale. The attainable precision here is much worse. There is an exact foreground degeneracy beyond the edge. In contrast, a sufficiently large *expansion* perturbation extending to the same edge can be strongly disfavored by the candles even though the electron deficit is allowed.

I use the 120 published FRBs in [Table 4 of the joint FRB–DESI analysis](https://arxiv.org/pdf/2610.15536), the [Pantheon+SH0ES release](https://github.com/PantheonPlusSH0ES/DataRelease), [DESI DR2](https://arxiv.org/abs/2503.14738) and the [cosmic chronometer compilation](https://github.com/brinckmann/montepython_public/blob/3.6/data/cosmic_clocks/Hz_2016.dat). The comparison is a conditional mean experiment and a shape test with nuisance parameters. It is **not** a precision reanalysis of the full non-Gaussian FRB likelihood. In particular I do not infer an absolute baryon inventory from these data.

## Match the redshift response before comparing Hubble scales

Use $0.023\le z\le0.71$ for every cosmological sample. Include all Cepheid calibrators in the magnitude calibration. The matched data comprise 111 FRBs (21 below 0.1), 1373 SN light-curve rows including 77 calibration rows, five BAO numbers and 19 cosmic clocks. Overlap in this interval does not imply identical weights. I forward model **each measurement at its own redshift** with the same expansion law. In particular the effective Hubble scale of a candle integrated out to $z$ is allowed to differ from that of a clock at $z$. I give the single-redshift FRB comparison below, as well as the different response of the fitted survey statistic.

Set
$$
 v(z)=(1-z/0.1)_+,\quad E(z)=\sqrt{0.3(1+z)^3+0.7},\quad
 \frac{c}{H(z)}=\frac{c}{H_\infty E(z)}[1-qv(z)].
$$
$H_\infty$ denotes the extrapolated background normalization. The present central excess of the expansion rate is $H_\infty q/(1-q)$. Treat the fractional electron deficit $\delta v(z)$ independently. This is a radial kinematic test of the illustrative profile in [Banik et al., Sec. 5.3](https://arxiv.org/pdf/2602.03928). It avoids hardwiring a continuity relation between diffuse electrons, total gravitating matter and velocities. It does not provide a nonlinear metric of a compensated void.

Fix $\Omega_b h^2=0.02218$, the central BBN calibration used in the joint FRB paper. Take fully ionized mass fractions 0.75 and 0.25, constant diffuse fraction $f=0.90$ and vary $f$ over 0.84–0.96 as there. Define $X_j(z)$, in pc cm$^{-3}$, by
$$
 n_e=\frac{3H_{100}^2\Omega_bh^2}{8\pi Gm_p}\frac78,\qquad
 X_j=\frac{n_e c f}{70}\,10^6\int_0^z\frac{(1+x)v(x)^j}{E(x)}\,dx ,
$$
with $n_e$ converted to cm$^{-3}$, $c$ in km/s and 70 in km/s/Mpc. The prefactor is 840.06. The predicted mean cosmic contribution is
$$
 D=\alpha\{X_0-(q+\delta)X_1+q\delta X_2\},\qquad\alpha=70/H_\infty .
$$
Thus on the identical path, with conventional distances providing the expansion and with the foregrounds and $f$ known, a homogeneous-electron inversion overestimates the reference normalization by the fraction
$$
 \frac{\epsilon}{1-\epsilon},\qquad
 \epsilon=\delta\,\frac{X_1-qX_2}{X_0-qX_1}.
$$
This follows by equating the two columns and solving for the inverse Hubble scale. Holding $\Omega_b$ instead of $\Omega_b h^2$ would reverse the sign for fixed shape. A comparison with one local 73.5 benchmark at every source redshift would miss the path dependence.

| $z$ | 20% depth, $q=0$ | 20% depth, $q=.08$ |
|---:|---:|---:|
| 0.05 | 17.62% | 17.57% |
| 0.10 | 11.01% | 10.84% |
| 0.20 | 5.11% | 4.92% |
| 0.30 | 3.29% | 3.15% |
| 0.51 | 1.86% | 1.77% |

## What survives after fitting foregrounds?

For each FRB subtract its tabulated NE2001 interstellar contribution and a halo column 65. Model the remaining mean by $D$ plus $B_t/(1+z)$ for type $t$ (dwarf repeater, spiral repeater or one-off). Estimate all three rest-frame means. Allow a common halo shift with a 15 pc cm$^{-3}$ Gaussian penalty in the joint fit. The matched joint values at $\delta=.2$ are approximately 152, 88 and 165 for the host means and a halo shift close to zero. Repeat with both other Galactic ISM reductions and both tabulated sky-dependent halo maps. Use the same published selected rows each time to isolate sensitivity of the subtraction.

I use working independent variances
$$
 s_i^2=[100/(1+z_i)]^2+200^2 z_i+25^2 .
$$
These are declared weights in squared column units, representing host scatter, a path-length variance and a floor. I report empirical heteroskedasticity-robust errors as well as testing different weights. I do not require an individual electron column along a sightline to have Gaussian tails. The uncertainty estimates assume independent residuals and no unmodeled redshift dependence of the conditional mean. Selection and host evolution could violate that assumption.

Let $\Pi=W-WB(B^\top WB+P)^{-1}B^\top W$, with $W=\mathrm{diag}(1/s_i^2)$, $B$ containing the nuisance columns, $P$ their prior precision (zero on hosts). Use a pseudoinverse in case of redundant columns. For $q=0$ the homogeneous fit to electron-deficient data has
$$
 E\hat\alpha=\alpha\left[1-\delta\frac{X_0^\top\Pi X_1}{X_0^\top\Pi X_0}\right]
$$
at the assumed halo mean. This is projection of the normal equations. The Hubble displacements quoted here invert the noiseless mean fit, with no extra Jensen bias from inverting a random variable. With a fixed 65 halo the resulting offset is 0.900%, with 15 uncertainty 0.899%, with an unconstrained monopole **−2.49%**. Fitting a slope after removing low-redshift nuisance structure can even reverse its apparent sign.

For all $z\ge0.1$, $X_1$ and $X_2$ are constants. The void term on that subset is exactly interchangeable with a halo monopole for arbitrary fixed $q$. For the matched 111-source design the 20% loss at $q=0,H_\infty=70$ is only 3.53–8.55 pc cm$^{-3}$. Even with every nuisance known its norm in the working noise metric is 0.679. Removing just the saturated constant leaves norm 0.092, an upper bound on the residual norm after best free-monopole projection. For all 120 rows the corresponding norms are 0.686 and 0.146. These are design diagnostics. The sample actually contains little information about the small curvature of the deficit inside the edge.

## Independent fits in the same redshift interval

Keep $q=0$ initially. In the FRB-only fit use the fixed halo and estimate $\alpha$ and the hosts jointly. For the HC3 slope error, apply the linear gain to the residuals divided by one minus leverage and sum their squared contributions. A singleton host class has zero gain on the cosmological slope and drops out of this calculation. Transform errors by the derivative of $70/\alpha$.

| Fit | Homogeneous scale (km/s/Mpc) | Conditional uncertainty |
|---|---:|---:|
| FRB | 69.99 | 6.07 HC3, 5.58 working |
| Cepheid-calibrated SN | 73.65 | 1.02 |
| BAO with $r_d=147.09$ Mpc | 69.08 | 0.32 |
| clocks | 68.14 | 1.87 |

The latter errors condition on the shape and calibrations, so they are smaller than general cosmological parameter errors. For fits with the same shape the estimated FRB scale is lower than the SN value and slightly higher than the ruler and clock values. None of those differences reaches one combined standard error. Nor would adding a 3.3% FRB excess to any one reference imply a significant discrepancy with the data. In the forward fit even the assumed survey excess is smaller.

Deleting one FRB at a time gives 68.88–72.52. With YMW16 and NE2025 the point estimates are respectively 70.14 and 68.66, with YT2020 and Huang25 halo maps 69.01 and 69.78, with constant halos 50 and 80 they are 69.26 and 70.73. Restricting to 97 one-offs gives 69.97. Equal weights give 68.80, a host scatter scale of 160 gives 69.56. Matter fractions .27 and .33 give 70.81 and 69.20 with other FRB choices unchanged. Fitting a common extra term proportional to $z/(1+z)$ in host DM gives 58.49 with HC3 error 30.74, showing substantial redshift degeneracy. The homogeneous FRB scale is exactly proportional to $f$ for fixed other inputs. Going beyond the matched interval to all 120 gives 64.23, a warning against treating differences between unmatched fits as a detection. These figures are for the conditional-mean estimator and should not be substituted for the likelihood estimates in the published FRB paper.

## Joint distance and DM test

Use the following distance predictions, with $D_H=c/H(z)$, $D_M=\int_0^z D_H(x)\,dx$ and $D_V=(zD_HD_M^2)^{1/3}$.

* For Pantheon+SH0ES use $m_b^{\rm corr}$ and the full statistical plus systematic covariance restricted to selected rows. Subtract the Cepheid modulus for calibrators and $25+5\log_{10}[(1+z_{\rm hel})D_M(z_{\rm CMB})]$ otherwise. Profile the single common absolute magnitude. Using the flow-corrected $z_{\rm HD}$ instead gives a sensitivity test since a fitted flow correction could subtract some of the signal.
* Use the released BAO distance ratios and corresponding covariance submatrix. Include the BGS volume distance and the two transverse/radial pairs through $z=0.706$. For cosmic chronometers use $H(z)$ with the tabulated diagonal errors. Clock errors may share stellar-population systematics. Use independent probe blocks.
* At each $q$ minimize the FRB weighted residual sum with the stated halo penalty and free hosts. Sum the four quadratic losses and profile $H_\infty$ on 57–87 in steps of .05. Scan $q$ from −.20 to .24 in steps of .002. The reported nominal one-parameter sets use a 3.8415 loss increment as a reference scale, not a coverage theorem for these working weights.

At $\delta=0$ and .20 the optimum is at $H_\infty=69.60$, $q=-.014$ with the same grid endpoints $[-.030,0]$ for $q$. The 20% deficit increases the optimized loss by **0.225**. Across depths −.8 through 1 in steps of .02 the entire profile spans only 2.03, with its minimum at the negative-depth boundary. There is no useful two-sided measurement of electron depth in this test. For $\delta=.20$ the preferred central expansion excess is about **−0.96 km/s/Mpc**. The corresponding small-radius peculiar velocity is approximately $-0.96\,r$ km/s for $r$ in Mpc, a central gradient, not the flow at the void edge. The no-outflow fit costs 3.08 more than the best, while the particular $q=.08$ expansion profile costs about 142 more. Using $z_{\rm HD}$ moves the optimum to $q=-.002$ with endpoints $[-.018,.012]$. Removing the BAO term gives $H_\infty=72.95$, $q=-.020$ and a depth penalty of 0.337. Varying the diffuse fraction from .84 to .96 changes the 20% penalty from .38 to .04.

The joint fit carries tension. At 20% depth its SN and BAO losses exceed the separate minima by about 23 and 6, respectively. The expansion constraint depends on the adopted profile, velocity corrections and calibration. It should not be read as a universal exclusion of outflows. In particular this fit constrains an **electron** deficit, not a total matter contrast without a bias and ionization model. Imposing a theory that forces a large correlated expansion perturbation would test that extra theory. The present calculation distinguishes such a rejection from one based on missing electrons. A decisive dispersion test would need accurate absolute foreground and host columns or much more leverage across the inner profile.
