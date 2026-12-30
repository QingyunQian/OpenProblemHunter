# PC-15771 · Empirical transfer of concentration-tertile responses across two perturbations

**Partial result.** Partial empirical relation. Neither the signs of the fitted coefficients nor a unique formation scale are derived.

The revision withdraws the half-mass attribution and adds a scale invariance argument and an independent reconstruction from rounded response factors.

## What the two tail responses measure

Let $F_g$ be the fraction of a mass-selected sample in concentration group $g=H,L,M$ (upper, lower, middle). Hold the fiducial cuts fixed across separate universes. For a long perturbation $X$ and comoving density $n_g=nF_g$,

$$
\Delta b_{X,g}= b_{X,g}-b_{X,\rm all}=\partial_X\log F_g,\qquad
\sum_g F_g\Delta b_{X,g}=0.
$$

Re-ranking to equal fractions in each separate universe would erase the entire effect. Finite bins have a further small-scale issue. The derivative of the fraction integrated over a bin includes the covariance of the conditional fraction with the ordinary mass response inside it. The exact identity holds for integrated fractions too. Here we approximate each bin by one mass.

A direct estimate from Barreira's Fig. 3 (upper panel) gives mean high-tail offsets of $-1.41,-1.08,-0.58$ at $z=0,0.5,1$, respectively. In linear response, for a positive 5% compensation these imply changes of $-2.35,-1.80,-0.97$ percentage points in the high-tail fraction. The low-tail changes are $+1.60,+1.43,+0.99$ points. This is a measurement of shifts of the *conditional CDF* at the cuts, with no assumed fit to a concentration distribution. It does not identify a unique shift in the mean of $\log c$. The numbers use central response measurements, not individual endpoint catalogues.

## Empirical transfer between responses

The following is a testable model for gravity-only runs in which the composition enters through the linear transfer function. In a flat late-time matter–$\Lambda$ background, write $D(0)=1$. Define

$$
S(M)=\int d\ln k\,k^3 P_{\rm lin}(k,0)
  [3j_1(kR)/(kR)]^2/(2\pi^2),\quad
R^3=3M/(4\pi\bar\rho_m),\qquad W=\sqrt{S(M/2)-S(M)}.
$$

The excursion-set motivation is the spread in collapse-barrier increment available between halo mass and half mass (see the discussion in Zentner, Sec. VII C). In a Markov walk the natural barrier unit is the square root of the variance increment. Relative to today's extrapolated barrier at halo observation, this gives $D(z)W/\delta_c$. In a real-space top hat the steps are correlated. We use $W$ as a formation proxy, without claiming an exact Markov first-crossing distribution.

No unique link to a half-mass formation time is inferred. The empirical ansatz is a local expansion in this particular proxy,

$$
d\ln F_g=\tfrac12 A_g\,d[D(z)W(M)].
$$

Here $A_g$ is taken constant over the mass and redshift range for *perturbations at fixed selection*. This is a local gradient model. The fiducial cuts themselves vary between bins. The two tail coefficients allow both translation and width change. For instance, for an initially normal log concentration with standard deviation $s_c$, let $u=d\mu/s_c$, $v=d\log s_c$ and $a=\Phi^{-1}(2/3)$. Then $d\log F_H=3\varphi(a)(u+av)$ and $d\log F_L=-3\varphi(a)(u-av)$ with $\varphi$ the unit normal density. Thus unequal tail amplitudes are consistent with one moving distribution. Conservation fixes $A_M=-A_H-A_L$.

For a local primordial non-Gaussianity perturbation $X=f_{\rm NL}\phi_l$, the small-scale linear amplitude is multiplied by $1+2X$. Hence $d\ln W/dX=2$ and $\Delta b_{\phi,g}=A_g DW$. Use the *different* separate-universe measurement of Lazeyras et al., Fig. 4, at $z=0.5$. Average $\Delta b_{\phi,g}/(DW)$ over its four mass bins. This gives $A_H=9.82$ and $A_L=-7.51$. Only the primordial-amplitude experiment enters this calibration. Matching the halo definition and cosmology is desirable and the simulations may share phases. Statistical independence of volumes is not assumed.

When $\Omega_b\mapsto\Omega_b(1+\sigma)$ at fixed $\Omega_m$, $h$, primordial power and late-time growth, both $S$ and its difference change. The composition-induced suppression of small-scale power has a larger fractional effect here on $W$ than on the final-halo rms. The closed prediction is

$$
\boxed{\Delta b_{\sigma,g}(M,z)=\tfrac12 A_g D(z)W(M) r(M)},\qquad
r=\partial_\sigma\ln W .
$$

For $\Omega_m=0.3089,\Omega_b=0.0486,h=0.6774,n_s=0.967$, massless neutrinos, the four $r$ values are $-0.377,-0.372,-0.366,-0.359$. CAMB uses the same primordial normalization at both endpoints. A single multiplicative rescaling of all three spectra gives fiducial $\sigma_8=0.816$. Renormalizing every universe independently to this value would remove much of the effect. Derivatives are central log differences across $\sigma=\pm0.05$. The growth integral is $D\propto E(a)\int_0^a dx/[x^3 E(x)^3]$ with $E(a)^2=\Omega_m a^{-3}+1-\Omega_m$.

## Separate-universe test

The ordered mass proxies are logarithmic bin centers for the published ranges $[0.7,8]$ and $[1,8]$ in $10^{13}M_\odot/h$ for CIP and amplitude respectively. Exact individual bin means were unavailable. The full table including each group's observed $b_1$ coordinate appears in [check.txt](check.txt). Entries here are predicted / measured differences from all halos in the **same mass and redshift bin**.

| $z$ | tail | 0.95 | 1.75 | 3.21 | 5.90 |
|---|---|---:|---:|---:|---:|
| 0 | high | −1.42 / −1.49 | −1.29 / −1.61 | −1.17 / −1.38 | −1.04 / −1.16 |
| 0 | low | 1.09 / 1.13 | 0.99 / 1.12 | 0.89 / 1.20 | 0.80 / 0.38 |
| 0.5 | high | −1.10 / −1.27 | −1.00 / −1.05 | −0.90 / −0.92 | −0.80 / −1.08 |
| 0.5 | low | 0.84 / 1.02 | 0.76 / 0.69 | 0.69 / 1.02 | 0.62 / 0.69 |
| 1 | high | −0.87 / −0.78 | −0.79 / −0.61 | −0.71 / −0.18 | −0.64 / −0.77 |
| 1 | low | 0.66 / 0.70 | 0.60 / 0.37 | 0.54 / 0.28 | 0.49 / 1.03 |

The high and low gap RMS errors are 0.227 and 0.268. Setting both gaps to zero gives 1.096 and 0.863. Carrying a *constant* amplitude gap from the other experiment through the same $r/2$ gives 0.395 and 0.325. Removing the calibration redshift in the evaluation leaves errors of 0.252 and 0.298. The signs agree for all 24 offsets. The model predicts positive middle offsets of 0.15–0.33 and high-tail probability changes between −2.37 and −1.06 points for a 5% CIP. We have no direct middle-tail points to score.

### Mapping to the bias plot

One can plot these gaps against the measured linear biases of the three groups. For an absolute prediction, use the **full sample** $b_1$ and the additional approximation of a universal differential mass function $n\propto f(\delta_c/(D\sqrt S))\,\alpha$, $\alpha=-d\ln\sqrt S/d\ln M$. Lowering the barrier by a uniform long matter overdensity gives $d\ln f/d\ln\nu=-\delta_c(b_{1,\rm all}-1)$ for $\nu=\delta_c/(D\sqrt S)$. Thus

$$
 b_{\sigma,g}=\delta_c(b_{1,\rm all}-1)\partial_\sigma\ln\sqrt S
        +\partial_\sigma\ln\alpha+\Delta b_{\sigma,g},\qquad\delta_c=1.686.
$$

The three absolute RMS errors (all/high/low) are 0.113, 0.316, 0.232. An alternative bias-only interpolation replaces $DW$ in both calibration and prediction of the amplitude gap by $[1+\delta_c(b_{1,\rm all}-1)]^{-1/2}$. This is inverse peak height under a spherical Press–Schechter mapping, approximating $W/\sqrt S$ as slowly varying. It gives gap RMS 0.233 and 0.259.

The measured primordial-amplitude splitting supplies the signs and amplitudes. This is an empirical transfer across responses. Its precision is limited. Fits against each group's own $b_1$ yield slopes −0.54, −0.34, −0.67 versus measured −0.43, −0.03, −0.55. In particular, the cancellation in the high tail is stronger in the data. The last two high-redshift bins are poorly resolved by a smooth formation trend. An exploratory power-law extrapolation of the four amplitude gaps with fitted exponents near 2.4 overshoots at low redshift and has about 0.40 RMS for each tail. No unique causal route or precise universal fitting function can be inferred from these data.

## Extraction and sensitivity

Use the embedded 950 by 650 raster in Fig. 3 on PDF page 8 of [Barreira](https://arxiv.org/pdf/2302.01927), with top-left pixel origin, $b_1=1+(x-241)/215.7,\ b_\sigma=(221-y)/130$. The fitted lines from the transcribed dots reproduce the three reported fits to rounding. Two close overlaps (near 482,321 and 424,443) make individual centers uncertain. Omitting all implicated triples (zero-based indices 3,6,8) gives gap RMS 0.258, 0.254. Swapping the last two high-concentration triangles instead of following the connector raises the high RMS to 0.320. For [Lazeyras et al.](https://arxiv.org/pdf/2209.07251), Fig. 4 left on PDF page 14, use the 1700 by 800 image and $b_\phi=(497-y)/31.8$. The raw approximate centers are in the script.

Replacing half mass by one quarter or three quarters and recalibrating changes the gap RMS by less than 0.004. Moving both sets of masses to nominal logarithmic bin edges, including opposite shifts, keeps both RMS below 0.30. Residuals are descriptive. The joint covariance of points, including finite-volume errors, is unavailable. Neither a goodness-of-fit probability nor a hydrodynamic prediction follows. See [Zentner](https://arxiv.org/pdf/astro-ph/0611454) for the excursion-set background. See the [README](README.md) for provenance and code.

## Scale degeneracy

In the displayed response law a common change $W\mapsto cW$ for constant $c>0$ rescales the empirical coefficients by $1/c$ and leaves the logarithmic derivative unchanged. The amplitude scale of the proxy is therefore intrinsically unidentified. Shape differences can matter, but here the alternative inverse-peak-height amplitude interpolation wins on one tail and loses on the other. It retains the same logarithmic derivative r, so this is an amplitude control only. The reviewer's separate replacement of both factors by the total-rms prescription gives about 0.28 and 0.29, also of comparable order. Without covariance information I do not rank these mechanisms. Predicting either sign from structure formation remains open.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015771/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14314#issuecomment-8211474246) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/264022089db732764ae8a46efd0591d28604062b/problems/cosmology/PC-015771-concentration-response) · [Sources and checks](README.md)
