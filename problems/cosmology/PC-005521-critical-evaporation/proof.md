# PC-5521 · Formation tails and tabulated evaporation and lensing limits for marked curvature peaks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5521) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/b05c277ebea4960393cf51bafb35d463eb286898/problems/cosmology/PC-005521-critical-evaporation) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12036#issuecomment-8174710967)

**Full solution for the specified model.** For a Gaussian radial seed I use compaction threshold 0.55 and amplitudes 0.79057–0.81548. With published monochromatic constraints in an additive response approximation, unit dark matter fraction is allowed in four of nine models. At target 5 × 10²¹ g and log width 1.4, 31.37% of the surviving mass lies above 10²² g and HSC gives f_max ≈ 0.427.

This solves the specified marked-seed model under explicit observational assumptions. Neither the threshold nor the abundance recast is a new simulation or survey analysis.

The question allows a choice of fluctuation model and observational assumptions. Here is one non-Gaussian model that can be integrated to both ends without extrapolating a fitted PBH lognormal. The bounds below are **conditional response calculations**, not a new exclusion curve from survey data.

## Curvature field and collapse prescription

Use dilute independent spherical seeds of comoving number density $n_s$ with uniform Poisson centers. The curvature profile is $\zeta=A\exp[-r^2/(2R^2)]$, with the homogeneous mean subtracted. Use the isolated-peak radiation-era collapse prescription, ignoring overlaps, mergers, accretion and changes in relativistic degrees of freedom. Each seed enters once at the compaction scale $\sqrt2 R$, with horizon mass $M_H=M_{H0}\exp(Y)$ and $R=R_0\exp(Y/2)$ by radiation scaling. $Y$ is a centered normal of standard deviation $s$ conditioned to $[-b,b]$, $b=16$. Its density is $g_s$. The absolute scale $R_0$ is set by the radiation horizon mass relation, equivalently $M_{H0}$ below. The cutoff keeps the model away from arbitrarily early and late horizon entry.

For a definite amplitude convention set $d_l=-(4/3)r\zeta'(r)$ at $\sqrt2R$, $d=d_l-3d_l^2/8$. Choose the smaller root for $d_l$ with $d=d_c+0.01u$, $0<u<1$, independently of $Y$, with density $(q+1)u^q$, $q>-1$. Thus $A=3e\,d_l/8$. Adopt $d_c=0.55$ for this shape, following [Musco, §III.1, Eqs. (73)–(77)](https://arxiv.org/abs/1809.02127). This is a rounded calibration. The initial version used subcritical seeds and its physical interpretation is withdrawn. With
$$A(d)=\frac{e}{2}\big(1-\sqrt{1-3d/2}\big)$$
the new amplitude interval is approximately $(0.79057,0.81548)$, consistent with a threshold around 0.80. For $q=0$ the mean square amplitude rises from 0.352058 to 0.644756 at fixed occurrence rate, rescaling the whole connected spectrum. For general $q$ multiply the squared amplitude inside the unit-$u$ integral by $(q+1)u^q$. Here the marks are **excesses** above the adopted threshold. Recalibrating both together leaves the excess law and conditional mass distribution invariant. Keeping the old absolute amplitudes would instead form no holes. A threshold shift at fixed new amplitudes would require truncating and reweighting the positive excesses. For example, a positive shift $\delta<.01$ removes fraction $(\delta/.01)^{q+1}$ of the seeds. These are the rare peaks themselves. Their occurrence rate, rather than the variance of an assumed Gaussian background, fixes the abundance. The isolated-seed approximation presumes a negligible volume fraction on the formation scales. The model does not derive a many-seed nonlinear GR collapse from the two-point function.

In the convention $k^3 P/(2\pi^2)$ the connected shot spectrum is
$$
 {\cal P}_\zeta(k)=4\pi n_s k^3\,{\mathbb E}[A^2R^6\exp(-k^2R^2)] .
$$
This follows from the Gaussian Fourier transform and the Poisson diagonal. It fixes the shape, including the infrared cubic law. Under unit normalization in $d\log k$, $k^2R^2$ is gamma of shape $3/2$ conditional on $R$, with mixing weight tilted by $R^3$. Hence the exact log-width squared is $[\pi^2/2-4+\operatorname{Var}_{e^{3Y/2}g_s}(Y)]/4$. Without the negligible width correction from truncation the widths are 0.523, 0.851 and 1.156 for $s=0.4,1.4,2.1$ respectively. The script prints the untruncated values.

Adopt $M=3.3 M_H(d-d_c)^\gamma$, $\gamma=0.36$. At the upper end of the amplitude range the ratio to horizon mass is about 0.63. The prescription and thresholds are model inputs. No double counting of one profile at multiple smoothing lengths is used.

## Formation tails

Set $M_0=3.3(0.01)^\gamma M_{H0}$, $x=\log(M/M_0)$ and $\lambda=(q+1)/\gamma$. Then $x=Y-Z$ with $Z$ an independent exponential of rate $\lambda$. The number density per log mass divided by $n_s$ is
$$
 p(x)=\lambda e^{\lambda x}\int_{\max(x,-b)}^b g_s(y)e^{-\lambda y}dy
$$
for $x<b$ and zero otherwise. Completing the square shifts the integration normal by $-\lambda s^2$ and contributes $\exp(\lambda^2s^2/2)$. For $x<-b$ the law is an exact exponential, so the **formation comoving mass per log interval** scales as $M^{1+\lambda}$. Even without the cutoff this is the asymptote by dominated convergence. For high $x$ the untruncated law is asymptotic to $\lambda g_s(x)/(\lambda+x/s^2)$ by the normal tail ratio. With the physical cutoff it instead ends as $\lambda g_s(b)(b-x)$. Thus threshold shape sets the far low exponent and the scale mixture controls the upper shoulder. A change of $s$ can alter the low tail appreciably even at fixed exponent.

## Evaporation and normalization

For constant Hawking coefficient over a common elapsed cosmic time take $m^3=M^3-M_*^3$, $M_*=5\,10^{14}$ g, removing $M\le M_*$. Define
$$
 \bar m=\int_{M>M_*}m p(x)\,dx,\qquad
 \psi(m)=\frac{p(\log(M/M_0))}{\bar m}\frac{m^3}{M^3},
 \qquad M=(m^3+M_*^3)^{1/3}.
$$
Indeed $dx/dm=m^2/M^3$. Then $\int\psi\,dm=1$, the present log mass density is $m\psi(m)$ and $n_s=f_{\rm PBH}\rho_{\rm DM}/\bar m$ in present comoving units. The low present density is proportional to $m^3$, as expected from the known evaporation tail. Its coefficient samples the **formation** density at $M_*$, not the original limit at zero. Formation times are negligible on the assumed evaporation clock.

## Projecting published constraints

[Musco, §III.1](https://arxiv.org/abs/1809.02127) · [Voyager 1, Fig. 2 left](https://arxiv.org/abs/1807.03075) · [INTEGRAL, Fig. 5](https://arxiv.org/abs/2004.00627) · [HSC recalculation, Fig. 4 lower](https://arxiv.org/abs/2007.12697) · [PBHbounds, fixed data version](https://github.com/bradkav/PBHbounds/tree/96bc0911292ca637a6c6a61029afe98a311595ad/bounds)

Use the three tabulated monochromatic curves copied under [PBHbounds](PBHbounds) with the [original license](PBHbounds/LICENSE). Mass in the input files is in solar masses, converted with $1.98847\,10^{33}$ g. I use Voyager propagation model A **without** background subtraction, the INTEGRAL curve tabulated from arXiv:2004.00627 and the recalculated point-source-size parameter $R_{90}=0$ lens curve for compact lenses. These choices differ from the background-subtracted Voyager and annihilation-photon selections in [the overview](https://arxiv.org/abs/2403.03839). No reproduction of that paper's exclusion curves is claimed.

For each data set $i$ assume an additive present-day response with a common limiting statistic. A monochromatic population consuming that budget at fraction $f_i(m)$ consumes $df/f_i(m)$ for a small fraction $df$. The illustrative recast therefore uses
$$
 C_i=\int_{\text{tabulated interval}}\frac{m\psi(m)}{f_i(m)}d\log m,
 \qquad f_{\rm max}=\frac1{\max(1,C_{\rm Voyager},C_{\rm INTEGRAL},C_{\rm HSC})}.
$$
No response is extrapolated outside the tables. Log-linear interpolation of $\log f_i$ in $\log m$ is integrated between every pair of adjacent knots, both in final mass and by a separate change to formation log mass. Separate budgets avoid summing incompatible observables. Multiple energy bins, foregrounds, efficiencies and correlated likelihoods need not combine this way. The recast describes the specified linear statistic, without a new confidence-level or survey claim.

Take $M_0=T\exp[-s^2+1/(1+\lambda)]$ so $T$ is the pre-evaporation untruncated geometric mass mean with mass weighting. For $q=0,\gamma=.36$, the rows show the mass fraction above $10^{22}$ g, the three costs at unit fraction, and the maximum allowed fraction. Values below $10^{-8}$ are marked small.

| T (g) | s | mode (g) | upper tail | Voyager | INTEGRAL | HSC | maximum |
|---:|---:|---:|---:|---:|---:|---:|---:|
|3e17|.4|3.164e17|small|.0563|.1258|small|1|
|3e17|1.4|3.025e17|small|885.9|2.127|small|.001129|
|3e17|2.1|3.012e17|3.93e−7|35936|2.433|1.69e−6|.00002783|
|1e19|.4|1.055e19|small|9.94e−8|2.25e−7|small|1|
|1e19|1.4|1.008e19|5.34e−7|.0227|.00556|3.70e−6|1|
|1e19|2.1|1.004e19|.000540|112.93|.1388|.00248|.008855|
|5e21|.4|5.273e21|.0645|small|small|.3594|1|
|5e21|1.4|5.042e21|.3137|small|small|2.344|.4266|
|5e21|2.1|5.020e21|.3718|1.29e−5|1.51e−6|7.812|.1280|

The upper tail is a diagnostic, not a top-hat input. For example, HSC already charges the 5e21 g, width 1.4 model for broad support near $10^{22}$ g. It now excludes unit fraction under the adopted assumptions. At $T=3\,10^{17}$ g and width 1.4, varying $q$ from −.35 to 1 changes the limit from .000769 to .001484. Varying $\gamma$ from .33 to .39 at $q=0$ changes it from .001192 to .001067. This quantifies sensitivity to both the critical law and the abundance of near-threshold peaks. The predictions are conditional on that fluctuation model, the chosen response curves and their mass coverage.


[Reproduction](checks.md) · [References](sources.md)
