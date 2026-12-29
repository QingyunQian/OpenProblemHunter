# PC-8153 · A conditional fixed-density pressure correction and resolved Vicsek strip profiles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8153) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12100#issuecomment-8175910003) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4cd676ceb38b5c84573e345e8e9c9d96805db466/problems/statistical/PC-008153-vicsek-fixed-density)

The bulk density in a strip of fixed particle count is itself a function of wall separation. This gives a test of the proposed exponential interpretation. Write $r$ for core density and $\rho$ for $N/(WL)$, where $W$ is the periodic length. Define the one-wall excess
$$
 \Gamma(r)=\int_0^\infty(\rho_{\rm wall}(y;r)-r)\,dy .
$$
Assume integrable one-wall profiles with smooth $r$ dependence, integrated two-wall remainder $o(1)$ and a contact pressure $p(r)$ whose fixed-core-density finite-width error is $o(1/L)$. Assume these errors uniform near $\rho$. Particle accounting and expansion give
$$
 \rho L=rL+2\Gamma(r)+o(1),\qquad
 P(L)-P(\infty)=-2p'(\rho)\Gamma(\rho)/L+o(1/L).
$$
Indeed $r\to\rho$ on the bulk branch and the first identity supplies the first-order shift. If the remainder is exponentially small, the displayed term still dominates unless its coefficient vanishes. **Integrated** depletion is needed. A dip in the first histogram bin does not suffice. Under positive compressibility of the collision pressure and negative excess the force is repulsive. A fixed-core-density simulation can test the direct residual separately.

One local closure giving the sign uses a coarse normal polarization $m$, with $\partial_t\rho=-v\partial_y m$ and $\partial_t m=-\lambda m-v\partial_y(\rho C)$, where $C$ is the local normal second moment of headings. This moment equation assumes relaxation toward zero polarization and drops higher alignment terms. Zero flux gives $\rho C=\text{constant}$. For $C=C_b(1+a e^{-y/\xi})$, $a>0$, the predicted excess is $-r\xi\log(1+a)$. This is a mechanism conditional on enhanced normal fluctuations, not a derivation of that enhancement from the nonlinear update.

## Full-noise control and strip calculation

At noise amplitude one, adding a fresh uniform angle on a complete circle gives independent uniform headings regardless of neighbors. Specular transport preserves the uniform phase measure. Thus $P=\rho v/\pi$ at every width (count every crossing), with no depletion. This rules out a strictly positive effect throughout the gas including this endpoint.


## Direct profile measurement

The update includes the tagged particle, uniform angular noise in $[-\pi\eta,\pi\eta]$, unit interaction radius, speed .5 and immediate specular reversal preserved into the next update. Use wall length 96, mean density 2 and $\eta=.6$, with 10 independent initializations per cell, discarding 1800 steps and measuring 7000 per initialization. At $L=24$ the pressure is .32360 ± .00062. The independent full-noise control at $L=8$ gives .31878 ± .00042 against $1/\pi$. Uncertainties below are one delete-one-replica jackknife standard error, recomputing derivatives and references within each deletion. All 0.25-wide folded density bins and replica standard errors are supplied in the output.

Use the mean density $r_L$ at nearest-wall distances $L/4$ to $L/2$ as the core and integrate the profile minus $r_L$ from the wall to $\min(3,L/4)$ to estimate $\Gamma_L$. The full integral to $L/4$ equals $(2-r_L)L/2$ by particle conservation, so agreement with the core shift using that version would be automatic. For $L\ge16$ also test the shoulder from 3 to $L/4$ against the core. Its differences at widths 16, 24, 32 and 48 are .00112 ± .00184, −.00183 ± .00211, .00313 ± .00262 and .00335 ± .00336. The two halves of the core show no contrast over two standard errors at these widths. In narrower strips the core can still slope, especially at width 4, so the integral there is an accounting diagnostic only.

Use a secant of pressure against measured core density at width 24, with nominal global densities 1.8 and 2.2 (nearest integer particle counts). This gives $p'=.16427\pm.00117$. The infinite-width pressure is unknown. Use the finite reference $P_0=P_{48}-p'(r_{48}-2)=.32350\pm.00104$. This removes the estimated density shift at the reference, leaving any direct interaction there in the baseline. As a sensitivity check the intercept fitted against $1/L$ at widths 24, 32 and 48 is .32394 ± .00154. Both estimates involve systematic errors beyond sampling.

The last three columns are in units of $10^{-3}$ pressure. The prediction is $-2p'\Gamma_L/L$. The residual is $P_L-P_0-p'(r_L-2)$, so its zero at 48 is imposed. Errors are correlated across widths through the common reference.

|width|$\Gamma_L$|$P_L-P_0$|prediction|core-corrected residual|
|---:|---:|---:|---:|---:|
|4|−.0350 ± .0011|4.21 ± 1.04|2.87 ± .09|1.33 ± 1.01|
|6|−.0521 ± .0023|2.54 ± 1.10|2.85 ± .12|−.31 ± 1.13|
|8|−.0557 ± .0017|1.56 ± 1.16|2.29 ± .07|−.72 ± 1.18|
|12|−.0681 ± .0058|.66 ± 1.09|1.86 ± .16|−1.21 ± 1.14|
|16|−.0545 ± .0065|.79 ± 1.13|1.12 ± .13|−.31 ± 1.19|
|24|−.0649 ± .0119|.09 ± 1.18|.89 ± .16|−.87 ± 1.26|
|32|−.0432 ± .0078|.93 ± 1.02|.44 ± .08|.64 ± 1.09|
|48|−.0488 ± .0171|.13 ± .32|.33 ± .12|reference|

The integrated deficit supports the proposed sign of a surface correction. The wide-strip residual errors are as large as, or larger than, the predicted term. Subtracting a finite-width slope is only a first-order proxy for varying the particle count to hold core density fixed. We have not established $o(1/L)$ for the direct interaction, resolved the wide-strip pressure difference, or explained the published repulsion quantitatively. Wall-length, equilibration and slope systematics remain. The asymptotic identity is conditional and gives no decay length when its hypotheses fail.

Each profiles.dat line contains replica, noise, width, realized mean density, pressure, middle-half density, first half-unit density, then the folded histogram from wall to midplane. The run covers 10 replicas of eight widths plus the two slope controls and one full-noise control. Run the simulator again with python3 -B verify.py --simulate to generate a separate profiles_replay.dat.


## Scope of the conclusion

Conditional identity and finite-width measurement only. The width-by-width comparison uses a finite reference with sensitivity to extrapolation. Neither the origin nor the asymptotic range of the reported force has been established.

[Sources and reproduction](README.md)
