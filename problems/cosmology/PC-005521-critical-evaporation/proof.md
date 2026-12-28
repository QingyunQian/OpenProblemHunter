# An analytic two-tail example from marked curvature peaks to present-day asteroid masses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The question allows a choice of fluctuation model and observational assumptions. Here is one non-Gaussian model that can be integrated to both ends without extrapolating a fitted PBH lognormal. The bounds below are **conditional response calculations**, not a new exclusion curve from survey data.

## Curvature field and collapse prescription

Use dilute independent spherical seeds of comoving number density $n_s$ with uniform Poisson centers. The curvature profile is $\zeta=A\exp[-r^2/(2R^2)]$, with the homogeneous mean subtracted. Use the isolated-peak radiation-era collapse prescription, ignoring overlaps, mergers, accretion and changes in relativistic degrees of freedom. Each seed enters once at the compaction scale $\sqrt2 R$, with horizon mass $M_H=M_{H0}\exp(Y)$ and $R=R_0\exp(Y/2)$ by radiation scaling. $Y$ is a centered normal of standard deviation $s$ conditioned to $[-b,b]$, $b=16$. Its density is $g_s$. The absolute scale $R_0$ is set by the radiation horizon mass relation, equivalently $M_{H0}$ below. The cutoff keeps the model away from arbitrarily early and late horizon entry.

For a definite amplitude convention set $d_l=-(4/3)r\zeta'(r)$ at $\sqrt2R$, $d=d_l-3d_l^2/8$. Choose the smaller root for $d_l$ with $d=0.45+0.01u$, $0<u<1$, independently of $Y$, with density $(q+1)u^q$, $q>-1$. Thus $A=3e\,d_l/8$. These are the rare peaks themselves. Their occurrence rate, rather than the variance of an assumed Gaussian background, fixes the abundance. The isolated-seed approximation presumes a negligible volume fraction on the formation scales. The model does not derive a many-seed nonlinear GR collapse from the two-point function.

In the convention $k^3 P/(2\pi^2)$ the connected shot spectrum is
$$
 {\cal P}_\zeta(k)=4\pi n_s k^3\,{\mathbb E}[A^2R^6\exp(-k^2R^2)] .
$$
This follows from the Gaussian Fourier transform and the Poisson diagonal. It fixes the shape, including the infrared cubic law. Under unit normalization in $d\log k$, $k^2R^2$ is gamma of shape $3/2$ conditional on $R$, with mixing weight tilted by $R^3$. Hence the exact log-width squared is $[\pi^2/2-4+\operatorname{Var}_{e^{3Y/2}g_s}(Y)]/4$. Without the negligible width correction from truncation the widths are 0.523, 0.851 and 1.156 for $s=0.4,1.4,2.1$ respectively. The script prints the untruncated values.

Adopt $M=3.3 M_H(d-0.45)^\gamma$, $\gamma=0.36$. At the upper end of the amplitude range the ratio to horizon mass is about 0.63. The prescription and thresholds are model inputs. No double counting of one profile at multiple smoothing lengths is used.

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

## Two explicit response assumptions

1. Use a single additive photon budget calibrated on a would-be unevaporated fraction limit $2\,10^{-8}(M/M_*)^{3+\epsilon}$, $\epsilon=0.2$. Apply only to survivors and neglect earlier bursts. This extrapolated response is illustrative near the endpoint. Its cost for $f=1$ is $E=\int_{M>M_*}(M/\bar m)p(x)[2\,10^{-8}(M/M_*)^{3+\epsilon}]^{-1} dx$. The initial $M$ here is intentional.
2. Use a background-free null lens survey with expected count $(-\log 0.05)/0.05$ if the whole halo is in $10^{23}$–$10^{26}$ g and zero sensitivity elsewhere. At 95% its cost is $L=\int_{\rm band}\psi(m)dm/0.05$. This is a specified top-hat efficiency surrogate, not Subaru/HSC data. Shift the lower edge to $10^{24}$ g as a finite-source sensitivity test.

Impose the two budgets separately, $f\le\min(1,1/E,1/L)$. This gives a parameter criterion including cases between the examples. To hold the bulk roughly fixed as the width changes use $M_0=T\exp[-s^2+1/(1+\lambda)]$, making $T$ the geometric mean under untruncated mass weighting before evaporation. Use $q=0$ except where varied. All present log-mass modes are within the requested window.

| $T$ (g) | $s$ | mode (g) | fraction below $10^{17}$ g | lens-band fraction | $E$ | maximum $f$ |
|--:|--:|--:|--:|--:|--:|--:|
| $3\,10^{17}$ | .4 | $3.16\,10^{17}$ | .0180 | <1e-10 | .397 | 1 |
| same | 1.4 | $3.03\,10^{17}$ | .220 | <1e-10 | 1152 | .000868 |
| same | 2.1 | $3.01\,10^{17}$ | .300 | 0 | 52563 | .0000190 |
| $10^{19}$ | .4 | $1.05\,10^{19}$ | 3.21e-8 | <1e-10 | 5.46e-6 | 1 |
| same | 1.4 | $1.01\,10^{19}$ | .000678 | 3.69e-11 | .0471 | 1 |
| same | 2.1 | $1.00\,10^{19}$ | .0149 | 6.48e-6 | 152.8 | .00654 |
| $5\,10^{21}$ | .4 | $5.27\,10^{21}$ | <1e-10 | <1e-10 | <1e-10 | 1 |
| same | 1.4 | $5.04\,10^{21}$ | <1e-10 | .0175 | <1e-8 | 1 |
| same | 2.1 | $5.02\,10^{21}$ | 1.85e-7 | .0784 | .0000217 | .638 |

At $T=3\,10^{17}$ g and $s=1.4$, changing $q$ to $-0.35$ or $1$ moves $E$ to 1714 or 873. Changing only $\gamma$ to .33 or .39 gives 1090 or 1221. Varying $\epsilon$ from .1 to .4 gives 1283 to 948. In the last table row moving the lens edge raises the allowed fraction to one ($L=0.122$). Thus near-equal modes need not have comparable observational consequences. Other gamma-ray channels, realistic mass-dependent Hawking coefficients, finite-source and wave-optics efficiencies or independent limits can materially change the quoted allowed set.
