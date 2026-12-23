# A parcel-to-scene cooling window

Here is a conditional quantitative criterion. It takes atmospheric and scene data as inputs. There is no concentration optimum independent of updraft, available ice water, background aerosols, cloud cover and illumination. The example is a sensitivity calculation, not a prediction of global forcing.

## Competition during activation

Let $s$ be ice supersaturation above saturation as a fraction. In a cold parcel capable of homogeneous freezing let $s_i<s_h$ be heterogeneous activation and homogeneous burst thresholds. Start a pulse at $s_i$ with cooling source $a>0$ of duration $T$. Let $N=N_b+fN_{\rm added}$ be activated number per volume including background, with independently measured active fraction $f$. Approximate the early deposition sink by $kNs$, with $k=4\pi D_{\rm eff}r_i$ for diffusion-limited spherical uptake, effective diffusivity including thermal resistance and effective early radius $r_i$. These are early activation coefficients. Then

$$
s_T=s_i e^{-kNT}+{a\over kN}(1-e^{-kNT}).
$$

At zero number use $s_i+aT$. Since the solution is monotone in time and decreases with $N$ at positive time by comparison, the homogeneous burst occurs iff $s_T\ge s_h$. A unique suppression threshold $N_*$ solves equality whenever $s_i+aT>s_h$. In the long-pulse limit it approaches $a/(ks_h)$. With time-dependent radii replace $kNt$ by integrated uptake in the integrating factor and test the maximum over time. Bounds on uptake bracket the threshold. Parcels never reaching $s_i$ have $f=0$.

In a burst closure add $N_H$ homogeneous crystals if the threshold is reached. Let $n_0=N_b+N_H$ for a formerly homogeneous parcel. Fewer crystals require

$$
(N_*-N_b)/f<N_{\rm added}<N_H/f
$$

when $f>0$. Below this window added crystals can coexist with a burst. Above it the suppression benefit in number is lost. An initially clear supersaturated parcel with no background ice, $s_i+aT<s_h$ and active nuclei can acquire cloud for **any** positive activated number. These tests apply to the nucleation stage. Moisture depletion, mixing and sedimentation during this stage would require recalculating both thresholds and yield.

## Radiation and lifetime

For a layer of thickness $H$ with available condensed ice mass per volume $I$ after growth and surviving number $n$, use

$$
r=(3I/(4\pi\rho_i n))^{1/3},\quad \tau=Q_{\rm ext}\pi r^2 nH,\quad
d=\min(1,H/(v(r)T_{\rm obs})).
$$

Here $d$ approximates residence fraction with no replenishment. Take zero effect for $n=0$. Use actual predicted $I$ in each branch, bounded by available moisture. For fixed $I$, $\tau\propto n^{1/3}$ and $d$ increases with $n$ for increasing fall speed. Use a grey two-band top-of-atmosphere anomaly positive downward

$$
W(n)=d\{L[1-\exp(-b\tau)]-S\tau/(\tau+c)\}.
$$

$L$ is effective upwelling minus cold-cloud emission, $S$ incident solar flux adjusted for background reflection and atmospheric transmission. $b,c>0$ encode ice optics. In this closure warming requires $L(1-e^{-b\tau})(\tau+c)>S\tau$. Thinning a warming cloud is beneficial when $W$ decreases. This follows for smaller $n$ at fixed mass if the braces are positive and $Lb e^{-b\tau}>Sc/(\tau+c)^2$ throughout the interval. In bright daytime scenes shortwave loss can reverse the effect.

For area-time fractions $p$ of eligible existing cloud and $q$ of eligible clear air, define $B=W(n_0)-W(n)$ and $J=W_{\rm clear}(n_{\rm new})$ relative to zero ice. Holding other columns unchanged, net cooling is **equivalent** to $pB>qJ$. When $J>0$ the tolerated clear fraction relative to eligible cloud is $B/J$, requiring $B>0$. With heterogeneous parcels integrate these signed differences over the joint meteorological distribution, accounting for overlap by using each column's actual background. The concentration window is the intersection with this radiative inequality, which may be empty. The signed test also covers cases with $J<0$.

## Example

Use $s_i=.10,s_h=.40,aT=.50$, $N_b=0$, $f=1$, $kT=0.01$ litre, $N_H=1000$ per litre. For clear parcels take $aT=.15$. Use fixed mass in each type, optical depth one at 1000 per litre in the cloudy type and 0.4 in the formerly clear type. For illustration use $d=\min(1,(n/1000)^{2/3})$ in the former and unity in the latter, $L=80,S=40$ in watts per square metre, $b=1,c=2$. The check brackets the threshold and computes the scene change. It also tests excess nuclei and a mostly clear scene. Independent calibration of activation, fall speeds, mass and radiation is necessary before using any dimensional example for a particular location. Long-term dynamical feedbacks are outside this instantaneous and residence-weighted test.

## Attribution and an uncertainty test

[Gierens (2003)](https://acp.copernicus.org/articles/3/437/2003/) derives a critical concentration for suppression of homogeneous freezing in terms of atmospheric and activation conditions. The existence of that threshold is prior work. The inequality $pB>qJ$ is simply sign accounting of the mean scene change. At the illustrative 200 per litre the scene sign comparison is determined by the chosen fractions, not an atmospheric inference. The finite-duration solution, simultaneous upper number constraint and sensitivity to newly cloudy parcels are conditional tests.

For example, suppose calibration only bounds $N_*\in[l,u]$, $f\in[f_-,f_+]$ with $0<f_-\le f_+$, and $N_H\in[H_-,H_+]$ at fixed $N_b<l$. To guarantee both suppression and fewer crystals for every independent combination in the box, the exact robust open interval for added concentration is

$$
 (u-N_b)/f_- < N_{\rm added}< H_-/f_+.
$$

The two extreme choices are necessary by the strict inequalities and sufficient by monotonicity. Even when each parameter choice allows an interval, their common intersection may be empty. If benefits and costs are nonnegative and only bounds $B\ge B_-,J\le J_+$ are available at that dose, the additional test $p B_->q J_+$ suffices. None of these bounds supplies the missing atmospheric data. The real scene conditions and concentrations giving net top-of-atmosphere cooling remain unknown here.
