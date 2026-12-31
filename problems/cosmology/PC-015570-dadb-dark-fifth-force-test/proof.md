# PC-15570 · Matched uncoupled and weakly coupled witnesses under two proxy cuts

**Partial result.** The nonzero witness beats the specified uncoupled point by a small amount. No global optimum, preference for a coupling, posterior constraint or validated fifth-force exclusion is inferred.

I include the reviewer’s zero-coupling control, remove the artificial 0.002 search floor, and refine nuisance coordinates on both sides of the comparison.

## Likelihood actually evaluated

Use the [DES-SN5YR data and inverse covariance](https://github.com/des-science/DES-SN5YR/tree/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT) in original order. The scripts check both SHA-256 values. Fill the upper triangle of W from the cov array and reflect without doubling the diagonal. For each of 1820 rows evaluate
\(r_i=5\log_{10}[(1+z_{{\rm HEL},i})D_M(z_{{\rm HD},i})/{\rm Mpc}]+25-\mu_i\).
Minimizing \((r-b{\bf1})^TW(r-b{\bf1})\) over b gives
\(r^TWr-({\bf1}^TWr)^2/({\bf1}^TW{\bf1})\).
The normalization from marginalizing a constant offset is common. The twelve simulated moduli in the old verify_all.py are **not used**. Its posterior and old output are superseded.

Add the archived three-coordinate Gaussian CMB distance prior on R, acoustic scale and physical baryon density, plus one isotropic BAO datum and six correlated transverse/radial pairs treated as independent between bins. The exact entries and redshifts are in [profile.py](profile.py). This is a compressed background comparison without a perturbation likelihood.

## Fixed coupling controls

The previous BOUNDS_LO was a search restriction. The stated coupling prior in [the study](https://arxiv.org/abs/2607.16191) extends to zero. The previous 0.002 witness at 1644.51692 was worse than uncoupled quintessence. Retain the same background shooting and the conditions $dG_0\le0.0017$ and $|dG_0+\alpha_v|\le0.0017$. Use coordinates $(c,\log_{10}(f/M_{\rm Pl}),\theta_i,H_0,\omega_N,\omega_b)$.

The reviewer supplied (0, −0.35308, 3.10, 67.2873, 0.118167, 0.022548). Both diagnostics vanish. In zero.py vary only c. In refine.py fix θ at 3.10, update the remaining four nuisance coordinates by local quadratic fits using both axial differences and mixed forward differences, then re-evaluate all candidates at 3200 early and 640 late steps. Read the columns as refinement factor, point, χ², shooting flag, $dG_0$, $\alpha_v$, and squared-expansion normalization error. Apply both cuts separately from the shooting flag. In particular the c=.001 row of the refinement fails the velocity cut.

|c|log f|H₀|ωN|ωb|χ²|
|---:|---:|---:|---:|---:|---:|
|0|−.352181384|67.297955|.118176383|.022547427|1643.90895|
|.0005|−.367597603|67.284793|.118170428|.022546892|1643.82302|

For the second row $dG_0=2.001\,10^{-6}$ and $\alpha_v=-0.00070130$. The change in χ² from the locally refined zero control is −0.08593. The printed coordinates in refine.txt carry more precision than the table. The cut tests concern proxies only. They do not verify the physical range of a Yukawa interaction.

## Penalty and null comparison

Use the refit in witness.txt with nonrelativistic neutrino density added to the early matter argument, without double counting it in the expansion. This gives χ²=1649.37509, also checked to 0.00012 with the stationary field at π and zero coupling. The historical unmatched value 1652.65261 is excluded. Count three, five and six nominal parameters in ΛCDM, uncoupled quintessence and coupled models, respectively. Relative to the matched reference add four and six to the two χ² differences. The pointwise coupled-minus-uncoupled contrast after the penalty is +1.91407. This is illustrative AIC arithmetic at candidate points, since the global likelihood maxima are unknown. The θ search endpoint and background approximation also limit inference.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015570/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14383#issuecomment-8232841663) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/cosmology/PC-015570-dadb-dark-fifth-force-test) · [Sources and checks](README.md)
