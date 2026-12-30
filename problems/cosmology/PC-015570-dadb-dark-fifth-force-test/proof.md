# PC-15570 · A joint-cut dark-sector witness with DES-Dovekie data and a matched null-model audit

**Partial result.** This is a feasible-point comparison for a compressed likelihood and two proxy cuts. I withdraw all posterior percentages, intervals, exclusion and global-optimality claims. No converged sampler result is used.

The previous supernova likelihood used synthetic central values. The new programs read the collaboration files, perform multistart constrained optimization and check a matched LCDM limit with the same background integrator.

## Likelihood actually evaluated

Use the [DES-SN5YR data and inverse covariance](https://github.com/des-science/DES-SN5YR/tree/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT) in original order. The scripts check both SHA-256 values. Fill the upper triangle of W from the cov array and reflect without doubling the diagonal. For each of 1820 rows evaluate
\(r_i=5\log_{10}[(1+z_{{\rm HEL},i})D_M(z_{{\rm HD},i})/{\rm Mpc}]+25-\mu_i\).
Minimizing \((r-b{\bf1})^TW(r-b{\bf1})\) over b gives
\(r^TWr-({\bf1}^TWr)^2/({\bf1}^TW{\bf1})\).
The normalization from marginalizing a constant offset is common. The twelve simulated moduli in the old verify_all.py are **not used**. Its posterior and old output are superseded.

Add the archived three-coordinate Gaussian CMB distance prior on R, acoustic scale and physical baryon density, plus one isotropic BAO datum and six correlated transverse/radial pairs treated as independent between bins. The exact entries and redshifts are in [profile.py](profile.py). This is a compressed background comparison without a perturbation likelihood.

## Constrained search

Use the previous six coordinates \(c,\log_{10}(f/M_{\rm Pl}),\theta_i,H_0,\omega_N,\omega_b\) and bounds printed in the program as BOUNDS_LO and BOUNDS_HI. Keep the model's expansion and shooting validity tests. Require \(dG_0\le0.0017,\ |dG_0+\alpha_v|\le0.0017\). Search from six log-f strata of a seeded 4096-point scan. Within each stratum select on chi-square plus a violation penalty. Optimize with SLSQP, finite differences and a 0.5% margin on the two cuts. The output triples give the difference from the **historical** baseline and the two signed diagnostics divided by .0017. Discard the unsuccessful first run, which also violates a refined constraint. The best two starts approach the same lower c boundary.

A reproducible witness is (0.002, −0.2477626121, 3.0276999970, 67.52277064, .1181733508, .0225424502). At 1600 early and 320 late steps [witness.py](witness.py) gives CMB 3.67355, BAO 10.76180 and SN 1630.08157, total 1644.51692. The preceding doubling gave 1644.51681. The two cut quantities are 0.00001768 and 0.00169151. This is a point near a cut, not an estimate of surviving volume. The signed range diagnostic is negative (negative effective mass squared), so these cuts should not be identified with a validated positive-mass Yukawa exclusion. The background computation also retains the original split shooting approximation, including the preliminary early evolution. Mesh agreement is not a bound on model error.

## Why the comparison changes

In the old LCDM distance code the matter fraction in the dust term excludes the separately evolved massive neutrino. The early acoustic and shift fits used only that dust density, whereas the interacting code includes the nonrelativistic neutrino density in its early matter argument. Keeping the old LCDM prescription with the new data gives 1652.65261. Thus the best witness difference is −8.13569, and a separate interior candidate in the output gives about −6.56. Neither supports the old positive AIC contrast using that prescription.

For the matched comparison change the early matter argument to \(\Omega_{\rm dust}h^2+\omega_{\nu,\rm NR}\) without adding any dust to the expansion. Refit the three LCDM parameters. This gives 1649.37509. As an independent consistency check put the coupling to zero and the field at pi with zero velocity. It is stationary since the derivative vanishes there. Use \(\omega_N=\Omega_{\rm dust}h^2-\omega_b\) and run the interacting solver on these inputs. The [output](witness.txt) gives 1649.37520. Relative to this matched fit the witness difference is −4.85817. Adding the nominal AIC penalty of six changes −2.136 to +1.142. This arithmetic is diagnostic only. A boundary optimum, multiple local solutions and approximate likelihoods preclude a robust model-selection or posterior statement.

No short sampler has been reinterpreted as evidence. Posterior fractions would require independently initialized and mixing chains, with effective sample and autocorrelation diagnostics.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015570/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14383#issuecomment-8212799837) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/11be4a60b19d4213c6a6ce482298d007782af604/problems/cosmology/PC-015570-dadb-dark-fifth-force-test) · [Sources and checks](README.md)
