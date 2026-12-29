# Stellar clock tests of the high-Hubble tail of axion early dark energy

## What is being tested

Use Table 1 of [Boylan-Kolchin & Weisz](https://arxiv.org/pdf/2103.15825). The axion \(n=3\) cosmology has \((H_0,\Omega_m)=(71.01\pm1.05,.3022\pm.0052)\), fitted cosmic age \(13.246\pm.170\) Gyr and mean \((f_c,\theta_i,\log_{10}z_c)=(.097,2.553,3.61)\). Compare the full fit with its high-\(H_0\) portion at 72–74 and 72.5–73.5 km/s/Mpc, around the ladder estimate 73.04 in [the EDE review](https://arxiv.org/pdf/2302.09032). These are restrictions of a published fit reconstructed from reported moments. No ladder likelihood is multiplied in a second time. I also evaluate the Planck reference age \(13.797\pm.023\) Gyr. All times below are in Gyr.

## Expansion integral and its uncertainty

Let \(x=\ln a,\ h=H_0/100,\ U=(1-\cos\theta)^3,\ q=\dot\theta/m,\ \mu=m/H_0\) and \(B=\Omega_m e^{-3x}+4.18\,10^{-5}h^{-2}e^{-4x}+\Omega_\Lambda\). Solve

\[
 {\cal H}^2=(H/H_0)^2=B+b(q^2/2+U),\quad
 \theta'=\mu q/{\cal H},\quad q'=-3q-\mu U'(\theta)/{\cal H},
 \quad t'=977.79222/(H_0{\cal H}).
\]

The initial conditions are \((\theta_i,0,0)\) at \(x=-26\) (omitted radiation-era age below \(10^{-18}\) Gyr). Shoot for \(\mu,b>0\) by imposing \(b(q^2/2+U)/B=f_c/(1-f_c)\) and \(3q^2/(q^2/2+U)=-B'/B\) at the peak. The second equation follows by differentiating the density ratio. Check that this is the global peak on a dense grid, and close the present budget including the residual scalar energy.

The numerical ages are 13.2433 at the mean parameters and 13.2087 at the best fit, against the published 13.246 and 13.210. Treating neutrinos through an effective radiation density plus fixed matter is an approximation. At fixed late-time parameters the two checks with \((f_c,\theta_i,\log z_c)=(.065,1.993,3.49),(.129,3.113,3.73)\) shift the mean-parameter age by less than .00004. The large change from the Planck age comes from the late-time parameters.

For uncertainty propagation use a bivariate normal reconstruction in \(H_0,\Omega_m\), anchoring the age to the published central value and using differences of the late-time integral
\[
 L(H,M)=\frac{977.79222}{H}\frac{2\,{\rm asinh}\sqrt{(1-M)/M}}{3\sqrt{1-M}}.
\]
This is the exact matter-plus-constant integral. Let \(a,b'\) be its changes for one standard deviation of each parameter. Solving
\(\sigma_t^2=a^2+b'^2+2ab'\rho\) gives \(\rho=-.542\), with \(a=-.196,\ b'=-.064\). It accounts for the fit covariance instead of drawing the matter fraction independently. Using \(13.246+L-L_{\rm central}\) gives a full-sample standard deviation .1702. This approximation cannot recover non-Gaussian tail structure or fit-to-fit variation from summary statistics.

## The other two clocks

* Use [Valcin et al.](https://arxiv.org/pdf/2603.04872), their old metal-poor component at \(13.61\pm.25\) with an additional .23 systematic. Follow their abstract's statistical scale conservatively, as Sec. 3 also describes .25 as intrinsic dispersion. Do not divide it by a square root of the number of clusters. The colour–magnitude modelling includes distances, extinction, metallicities, helium and multiple populations.
* Use the **revised** [Banik et al. v2 abstract](https://arxiv.org/abs/2607.00764) estimate \(13.80^{+.20}_{-.16}\), from spectroscopic ages with Gaia parallaxes and abundance cuts. Represent the statistical distribution by a standard normal draw multiplied by .16 below zero or .20 above. Add .40 for systematic uncertainty in cuts, isochrones and helium. The revision supersedes the smaller age in the original PDF.

These are compressed stellar likelihoods. Distance and composition uncertainties already present in the source results are inherited. Adding independent copies of parallax or abundance errors would count them twice. Use normal offsets for the model systematics, comparing independent offsets with offsets driven by the same standard normal. Keep the two statistical draws independent. Draw each formation redshift uniformly in \(\ln(1+z)\) from 10 to 30, a sensitivity prior around the .2 delay used in the studies. Evaluate \(t(z)\) using the integrated background, rescaling the early matter era by \(1/(H_0\sqrt{\Omega_m})\) relative to the fiducial case. The 16th, median and 84th percentiles are .123, .209 and .355. I also test a shared birth epoch and fixed .10 or .35 delays. These are assumptions about early formation. They are not measured dates for the individual stars.

## Results

For clock \(i\), let \(R_i=A_i+t_{\rm form,i}-t_0\). Report \(Z=-\Phi^{-1}[\Pr(R_i<0)]\). This is a signed posterior difference diagnostic under the specified error models, not a model probability. For one joint diagnostic use \(R=.62R_{\rm GC}+.38R_\star\), fixed approximate inverse-variance weights from the quoted clock errors. All combinations share the same cosmic-time draw. The columns on the right use independent and fully shared stellar model offsets, respectively.

| Fit or slice | Cosmic age | GC \(Z\) | Stars \(Z\) | Joint independent | Joint shared |
|---|---:|---:|---:|---:|---:|
| Planck reference | 13.797 ± .023 | .14 | .57 | .46 | .37 |
| EDE, complete | 13.249 ± .170 | 1.51 | 1.66 | 2.06 | 1.73 |
| EDE, 72–74 | 13.017 ± .083 | 2.27 | 2.27 | 3.10 | 2.52 |
| EDE, 72.5–73.5 | 12.970 ± .066 | 2.42 | 2.39 | 3.36 | 2.66 |

For 72–74 the fraction of draws giving enough time is about .012 for each clock. A common formation time with shared model errors gives joint \(Z=2.49\). Fixing formation to .10 or .35 with shared offsets gives 2.20 or 2.94. Doubling both systematic scales and correlating them fully reduces this to 1.45 with the ordinary formation prior. The verifier gives two Sobol sample sizes so the last decimals in the rare tails can be assessed.

**Conclusion.** The fit as a whole is reconcilable within roughly two standard deviations. Its near-ladder portion is young enough for moderate tension with each clock even allowing the quoted stellar systematics. A claim of robust three-sigma exclusion would depend on how shared stellar model errors and the high-\(H_0\) tail are treated. No general exclusion of all early-dark-energy parameterizations follows.
