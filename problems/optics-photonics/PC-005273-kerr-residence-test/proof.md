# PC-5273 · An inverse residence-weight constraint for the Cu2O comparison

**Partial result.** Conditional inverse problem. Independent yields, lifetimes and carrier bleaching strengths are unavailable here.

I distinguish the fitted weight from a prediction and exhibit the exact cancellation and a five-scale rescaling test requested in review.

**Inverse constraint.** The comparison constrains a *weighted residence time*. At $n=7$ solving the observed contrast for the weight gives about **2.65 microseconds** in units of the measured polariton blockade per particle, for generation via the resonant line. Prompt blockade alone misses by more than three decades even given 2 ns. A long-lived population can give the observed low-intensity slope, but matching the *saturation* is a much stricter test. For example, using a published paraexciton two-body loss scale, a 13 μs population with the prompt optical leverage per particle can be tuned to the slope yet misses the saturation intensity by about two decades. Below I give alternative fits and bounds. The observables in the question cannot identify separate paraexciton, carrier and trapped fractions.

## 1. Put the two measurements on their actual axes

Use SI, photon energy $E\simeq2.169$ eV, $k=E/(\hbar c)$, background index $n_b=2.7386$. Consider magnitudes on a dispersion wing. The effect considered is a change in oscillator strength. A full line shift, broadening or change in the continuum can have a different phase spectrum.

**Cavity.** Use [Makhonin et al.](https://arxiv.org/pdf/2401.02868), Eq. (2), Figs. 3–4, S11 and Eqs. (S12)–(S28). Denote by $B$ the fractional oscillator-strength decrease per unit *volume density*. In their strong-coupling conversion $B\simeq\beta/G$, since the squared coupling loses a fraction $B\rho$ and the splitting is approximately $2G$. The fit $G=2290\sqrt{(n^2-1)/n^5}$ in μeV and $\beta_7\simeq0.4$ μeV μm³ give $B_7=0.00327$ μm³. This is an effective conversion. Equation (S14) gives a correction when splitting and linewidth are comparable.

The measured density divided by nominal effective incident pulse intensity $I_{\rm pk}=P_{\rm av}/(f A\tau_p)$ is
$$
 D_{\rm inc}={T\tau'\over L_c E}{|X|^2\over |C|^2}=8.61\,10^9\ {\rm (m^{-3})/(W\,m^{-2})}.
$$
Here $T=1/180,\tau'=14$ ps, $L_c=26$ μm, $|X|^2=|C|^2=1/2$, $A\simeq20$ μm², $f=1$ kHz, $\tau_p=1.57$ ps. Here $\tau_p$ is the paper's effective width estimate from a transform-limited Gaussian, not a measured FWHM. It makes the density estimate an upper scale. The division by $L_c$ converts the areal number in (S4) to volume density as in main Eq. (2). In contrast the conversion from susceptibility to the **reported** Kerr coefficient in (S24)–(S26) uses $E\rho=\epsilon_0{\cal E}^2/2$, $I=n_b c\epsilon_0{\cal E}^2/2$. Thus $D_{\rm ref}=1/(n_b c E)=3.50\,10^9$ and $D_{\rm inc}/D_{\rm ref}=2.46$. Writing $d_p$ for the underlying dispersive index per unit fractional bleaching, the equivalent parameter is
$$
 K_p=|n_{2,p}|=d_p B D_{\rm ref}.
$$
Using the reported $4\,10^{-15}$ m²/W yields $d_p=0.000349$. A coefficient against this effective incident pulse intensity would be $9.82\,10^{-15}$, against incident **time average** $6.26\,10^{-6}$ m²/W. Multiplying the published number by the pulse duty correction to explain the reported comparison would be changing the observable.

One cross-check on scale uses the peak of (S26) with (S28):
$$
 K_p\simeq{\beta\over c E}{\Omega^2+\gamma^2\over4 E G\gamma},
$$
using simultaneous energy units in the last factor and SI in the first. The Fig. 4 caption uses a model $\beta=1.41\,10^{-5}n^{5.5}$ μeV μm³. With approximate Fig. S11 splittings 0.59, 0.41, 0.25 meV and illustrative linewidths 0.30, 0.24, 0.20 meV for 5–7 this gives $(0.79,1.82,2.90)\,10^{-15}$ versus labeled $(0.89,2.14,3.40)\,10^{-15}$. This checks scale only. We use the text's experimental estimate and slope for the main calculation.

For a conversion sensitivity check use (S10) and (S14) to write $\Lambda=(\Omega^2+\gamma^2)/(4G)$ and $\beta/(GB)=(\Lambda^2+G^2)/(\Omega\Lambda)$. With these illustrative inputs the latter factors are 1.050, 1.053 and 1.124. Applying just this conversion to the experimental 7P slope gives $B=0.00291$ μm³. At fixed reported Kerr coefficients this changes the residence estimate below to 2.98 μs. The product $Bt_B$ and the phase calculation at given $q$ remain fixed. The relative leverage bound of 147 becomes 166. This is a one-factor sensitivity test, not a new joint spectral fit.

**Slab.** The [bulk experiment](https://arxiv.org/pdf/2202.09239), Figs. 2–3 and Supplement, used a 50 μm crystal, a transversely resolved beam of Gaussian $\sigma=200$ μm and 10 ms illumination with duty 10%. The incident intensity used for on-state response is local to a pixel. With $a$ the resonant absorption at the detuning of interest, $b$ the remaining attenuation, the paper divides the small-signal phase slope by $k z_0$ with $z_0=1/(a+b)$. The exact linear propagation integral is $F z_0$, $F=1-\exp[-(a+b)L]$. Use this convention throughout, with an optional entry intensity factor $s$. Do not identify this measured phase slope with a change of cavity splitting.

## 2. A common population and bleaching model

For each channel $j$ use a linear feeding yield $f_j$, residence $\tau_j$ including escape, and signed fractional bleaching per density $B_j$. At low intensity the local equations are
$$
 \dot N_j=f_j a I/E-N_j/\tau_j,\qquad
 u=\sum_j B_jN_j,\quad \delta n=d\,u .
$$
A downstream branch of a prompt cascade may also count the initial residence of every absorbed photon. Here $f_j$ is then the eventual yield of that branch. For cascades the DC response is unchanged and the finite-pulse correction should use the whole kernel. The following expression is exact for parallel exponential responses. An initially periodic square drive with on/off intervals $U,V$ has average on-state density per on-state generation rate
$$
 T(\tau)=\tau\left[1-{\tau\over U}{(1-e^{-U/\tau})(1-e^{-V/\tau})\over 1-e^{-(U+V)/\tau}}\right].
$$
This follows by matching the exponential rise at $U$ to its decayed value one cycle later, then integrating during illumination. At zero intensity the phase of the time-integrated fringe is the intensity-weighted phase to first order. For the flat top it is this average. A fast pulse train behaves quite differently. The pre-pulse residue per delta pulse added is $1/(e^{1/(f\tau)}-1)$, only $3.9\,10^{-34}$ for 13 μs, 0.037 for 300 μs. Delayed formation after a picosecond pulse largely misses the same-pulse probe. Prompt generation of reservoir particles within the pulse would instead be folded into the measured effective $\beta$. The [bulk transient study](https://arxiv.org/pdf/2508.05806) and cavity pump–probe data make a density-independent universal prompt lifetime inappropriate.

Let $t_B=\sum_j f_j (B_j/B) T(\tau_j)$. Integrating the weak-field response along the beam gives
$$
 K_{\rm CW}=s F d B\,a t_B/E,\qquad
 {K_{\rm CW}\over K_p}=s F {d\over d_p}\,a n_b c\,t_B.                 \tag{1}
$$
For continuum feeding replace $f_j$ by $f_j a_{\rm feed}/a$. Additional spatial diffusion changes the applied optical overlap. For instance, for a freely diffusing Gaussian in two transverse dimensions the central contribution at age $t$ is further weighted by $\sigma^2/(\sigma^2+2D_{\rm diff} t)$, from convolution of Gaussians. Any unmeasured such loss is part of the effective weight. A term generated **only** by Auger conversion proportional to $N^2$ with ordinary linear removal and no background has zero derivative at zero. It can affect a finite-range fit. Linear carrier generation, a nonzero background or nonlinear carrier removal changes that conclusion.

## 3. Fitted magnitude, neighbors and saturation

At the 7P anchor and unit entry transmission, $K_{\rm CW}=F d B a t_B/E$ defines the unknown weight. The value 2.65 μs is obtained from the CW index, never an independent prediction of it. Scaling $B$ by $c$ and $t_B$ by $1/c$ preserves that datum.


Approximate the isolated resonant contribution by one Lorentz oscillator on the flank at one half-width. The real index contribution there has magnitude equal to the resonant imaginary part, so $d=a/(2k)$ and $a$ is half the peak resonant absorption. Use the measured optical density $-\log_{10} T$ in [bulk Fig. 2a](https://arxiv.org/pdf/2202.09239), separating the local floor from the rise. We treat fixed transmission losses as distributed in this baseline, set $s=1$ and explore entry loss below.

The following **rounded readings** are for scale, not reconstructed raw spectra. The most useful points are the 7 and 6 features in Fig. 3a. Its units are $10^{-3}$ mm²/mW per vertical division, i.e. $10^{-6}$ m²/W. At 7 the flanks have magnitudes roughly 0.4–0.55 divisions and the error on the positive side is large. At 6 the positive wing is about 0.2 division. At 5 the feature is comparable to the scatter. Use the reported $n^{4.4}$ dependence of $\beta$ through the experimental $n=7$ anchor. Transfer only the fitted $t_B$ of 7 to the other rows.

| $n$ | OD rise | floor | CW scale used ($10^{-7}$ m²/W) | predicted ($10^{-7}$ m²/W) |
|---:|---:|---:|---:|---:|
|7|0.83|1.06|4.0|4.0 (fit)|
|6|0.85|1.00|2.0|1.69|
|5|1.00|0.96|0.5 (rough)|0.80|

The comparison of eight decades is representative at 7, not a constant ratio of all series members. At 7, $a=19111$ m$^{-1}$, $F=0.9665$, $d=0.000869$ and the inferred $t_B=2.648$ μs. Equation (1) factors the ratio into **2.49** (dispersion), **0.9665** (propagation) and **$4.16\,10^7$** (accumulation in the reference density convention). This last factor is inferred, not independently measured. The corner sweep of CW index $(2,6)\,10^{-7}$, OD rise $(0.70,0.95)$, $\beta=(0.20,0.63)$ μeV μm³ and $s=(0.7,1)$ gives 0.64–16 μs. These are stress tests, not confidence limits. The large errors do not support fine distinctions between nearby lifetimes. In particular an assumed Lorentz flank may be changed by neighboring lines and asymmetry.

For unit yield and the calibrated prompt leverage, 1 ps, 40 ps and even 2 ns give gains of 38, 1510 and 75516 respectively in (1). The last is only 0.076% of the nominal required gain. The following are the **additional** weights $f_j B_j/B$ needed if the first 40 ps contribute at unit weight.

| time used | required weight |
|---|---:|
|100–300 ns|26.5 to 8.83|
|13 μs|0.204|
|100 μs|0.0268|
|300 μs|0.00910|

The [time-resolved work](https://arxiv.org/pdf/2409.14960) reports a 100–300 ns component and slower impurity dynamics. Its interpretation of the former is tentative. The 13 μs and long trap scales are discussed in [the cavity paper](https://arxiv.org/pdf/2401.02868). None of these assignments is a measurement on the interferometer sample. For example a linearly fed plasma at 200 ns, yield 0.1, would need about 132 times the bleaching per particle. A 100 μs trap with unit leverage needs only 2.68% yield at low power, but would need about 306 μm$^{-3}$ available sites to block completely at that leverage. Trap capacity can rule out a slope-only fit.

**Finite-intensity check.** For a single dominant slow reservoir take local fractional bleaching $u=B_s N_s$, generation $f_s a(1-u)I/E$, removal $N_s/\tau_s+A_2 N_s^2$. Ignoring the order $\tau_s/U$ turn-on correction for a reservoir with a lifetime much shorter than 10 ms, solve
$$
 u(1+q u)=x(1-u),\quad q=A_2\tau_s/B_s,\quad
 x=I/I_*,\qquad I_*={E\over a B t_B}.
$$
Use $0\le u<1$, $I'=-(b+a(1-u)) I$, $\phi'=kd u$, primes denoting depth derivatives. For this check the dominant steady product $f_s B_s\tau_s$ is set equal to $B t_B$. Thus no new amplitude fit is used. At $q=0$ this gives ordinary local saturation. Numerically $I_*=2101$ W/m², $|\phi_\infty|=kdL=0.478$ rad, initial slope $6.47\,10^{-5}$ rad per W/m². The ratio of asymptote to slope is 7.38 mW/mm², and integration gives half phase at 8.55 mW/mm². This is close in scale to the 7P saturation intensity of about 10 mW/mm² in bulk Fig. 3b, with saturation phases of a few tenths of a radian in Fig. 2c. The published fit averages over detunings near each peak, so neither its exact half point nor either wing's asymmetry is being fitted here.

One analytic check is available at $q=0$. At half phase, integrating the logarithmic intensity derivative gives $x_{\rm out}/x_{\rm in}=\exp[-(b+a/2)L]$. Inserting this ratio into the separated depth equation gives
$
 {I_{1/2}\over I_*}={a+b\over b}
 {e^{bL/2}-1\over 1-e^{-(a+b)L/2}}=4.0681.
$
The script checks this against the numerical half point.

The [low-temperature paraexciton collision study](https://iopscience.iop.org/article/10.1088/1367-2630/14/5/055024) gives an order $10^{-16}$ cm³/ns two-body loss scale, with substantial uncertainty. Use this as a test, not a rate measured in this sample. At 13 μs and $B_s=B$, $q\simeq398$. **At fixed initial slope** the half phase moves to 1677 mW/mm², and the phase at 10 mW/mm² collapses from 0.257 to 0.024 rad. To keep half phase below even 20 mW/mm² requires $q\le2.70$, hence $B_s/B\gtrsim147$ for this rate and lifetime. The bound follows because increasing $q$ at fixed $x$ reduces $u$, increasing attenuation at every intensity. The comparison principle for the depth equation then reduces the integrated phase. At $B_s/B=500$, yield 0.000407 and 13 μs one gets about 12 mW/mm². This is an illustration of the required leverage, not evidence for such a large paraexciton cross section. It disfavors a simple equal-leverage, freely colliding 1s-only explanation if the indicated two-body loss applies. Mobility, localization and sample-dependent loss matter strongly.

## 4. What the above-gap experiment can and cannot fix

The nonresonant CW measurement in cavity Figs. S12–S13 uses a separate mirror stack, transmission about 0.02, area 95 μm², depth about 10 μm in 30 μm. Equation (S29) uses an averaged photon density $T I_{\rm inc}/[3 E_{\rm pump}(c/n_b)]$. For an absorbed stream with local depth $\ell$, $N_s/n_{\rm ph}\sim f_s(c/n_b)\tau_s/\ell$ if both are averaged over the same active fraction. At unit yield and leverage and equal pulsed excitation/photon density, the order $10^6$ quench ratio corresponds to an effective time of **91 ns** at 10 μm. This rough estimate changes with mode overlap, yield and threshold definition. It is quite compatible with delayed channels, but is a nonlinear quench criterion for other states and carrier generation. It cannot supply an extra factor to multiply into (1).

At $q=0$ substituting the fitted product gives $I_*=F d/K_{\rm CW}$, hence $I_{1/2}\simeq4.068 F d/K_{\rm CW}$ at the nominal optical depths. All cavity data, $B$ and $t_B$ cancel. This checks the slab inputs and line model only. Finite two-body loss can still disfavor particular kinetic fits, without independently confirming the residence time. Even the full steady curve in this model depends only on $f_s B_s\tau_s$ and $A_2\tau_s/B_s$. Replacing $(B_s,\tau_s,f_s,A_2)$ by $(r B_s,h\tau_s,f_s/(rh),r A_2/h)$ leaves both unchanged for positive $r,h$ with admissible yields. This proves the non-identifiability. At low power a modulated pump instead probes $\sum_j f_j(B_j/B)\tau_j/(1+i\omega\tau_j)$ for parallel channels. On the same slab measure this complex response and the absolute 1s, ionized and trapped populations, then vary duty cycle, spot size and preillumination. Such data would distinguish a large optical leverage from a large stored population and test a particular sample's decomposition. The published comparison alone cannot do so.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005273/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14175#issuecomment-8210007698) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/65d9dfbca62b392cc150742add6ae92f3f639fc3/problems/optics-photonics/PC-005273-kerr-residence-test) · [Sources and checks](README.md)
