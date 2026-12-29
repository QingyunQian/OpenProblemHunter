# PC-12810 · Conditional broad-line response of a beamed jet with finite cloud capacity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12810) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/27b586ab08f1e00a8c7939781ebc4e1abaf34ea7/problems/astrophysics/PC-012810-jet-illumination) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11988#issuecomment-8174147090)

**Partial result.** At Z/R=.8 with 5% polar weight and Q=100 the model fraction falls from 29.60% to 7.76% to 2.73% as the cap width changes from .02 to .10 to .30. At width .02 it is 4.04% with Q=10 or, with Q=100, 0.44% to 2.16% for capacities 1 to 10.

The geometry, spectral ratio and capacities are assumptions. This is a conditional hydrogen-line model without a fit to a particular outburst.

I use photon counting for an ionization-bounded hydrogen recombination line such as Hβ. The answer depends on covering **as seen from the dissipation site**, beaming above the ionization threshold and cloud capacity. An on-axis continuum enhancement alone cannot specify the line fraction. I give an illumination and delay kernel, a covering criterion and a numerical example. No continuum deconvolution of an individual source is assumed.

## Response kernel

Let $D$ be the steady isotropic disk production rate of ionizing photons. Put a compact stationary dissipation region fed by relativistic plasma at axial coordinate $Z$. Let its axial isotropic-equivalent production be $Q D$. Adopt the angular pattern
$$
 b(w)=\left(\frac{1-\beta}{1-\beta w}\right)^p,\qquad w=\cos\theta_{\rm jet}.
$$
For example a comoving power law of energy spectral slope $a$ transforms as $\delta_D^{3+a}$ for specific intensity along rays, by invariance of $I_\nu/\nu^3$. For a common projected emitting area this gives $p=3+a$ also for photon counts integrated above a fixed edge. Here the pattern is prescribed. Use the actual angular photon integral if there is a synchrotron cutoff, absorption, or an extended emitting flow. Optical brightness is not a proxy for $Q$ without that extrapolation.

Let a cloud be at radius $R$, polar cosine $u$ about the disk. Put $z=Z/R,\ s=\sqrt{1+z^2-2zu},\ w=(u-z)/s$. For spherical clouds presenting the same geometric cross section toward both sources, the ratio of incident ionizing fluxes is exactly
$$
 j=\frac{Q b(w)}{s^2}.
$$
Let $dC=dA/(4\pi R^2)$ count the projected absorbing area, assuming negligible shadowing, no clouds coincident with the emitter and no ionizing scattering. If a hydrogen column can process $(1+h)$ times the local disk flux before exhausting its recombination capacity, take the variable excess in disk units to be $x=\min(j,h)$, $h\ge0$. This follows by capping total absorptions at the recombination rate per area, approximately $\alpha_B n_e N_{\rm H}$ for uniform fully ionized gas. Take positive weights $dW$ proportional to $dC$ times escape probability and line yield, normalized to unit mass. For a sustained outburst the **increment attributed to the jet relative to disk-only emission**, as a fraction of total line luminosity, is
$$
 F=\frac{J}{1+J},\qquad J=\int x\,dW .
$$
In the linear case this is the fraction of absorbed photons due to the jet. Under saturation it is a causal increment. If instead photons are tagged by origin and the two spectra have equal absorption probabilities, the tagged fraction is $\int(1+x)j/(1+j)\,dW/(1+J)$. A separate disk variation adding line excess $d$ in disk units makes the jet share of the variable signal $J/(J+d)$ in the linear case.

For a distant observer in direction $\hat n$, the delay from the observed jet flare is $\tau=[Rs-\hat n\cdot(\mathbf r-Z\hat z)]/c$. Replace $x$ in the integral by its delayed value convolved with the normalized response $e^{-t/t_r}/t_r$ on $t\ge0$. This gives the full light curve under first-order local relaxation. It also gives the integrated excess of a finite pulse on integrating over all delays. For axial viewing $c\tau/R=s+z-u$. Time-dependent emission locations may be integrated pulse by pulse in the linear regime with the corresponding retarded positions.

## When does it matter?

If weight $f$ is in a polar component of average excess $J_p$ and the rest in an equatorial component $J_e<J_p$, reaching fraction $F_*$ requires and suffices that
$$
 f\ge [F_* /(1-F_*)-J_e]/(J_p-J_e)
$$
with impossibility above one. For $z\ge1+\epsilon$, all clouds are behind the beam, so $J\le Q(1-\beta)^p/\epsilon^2$ regardless of angular coverage. A shell on a jet's near side behaves differently. At small polar angle $\theta$, $0\le z<1$, $\theta\ll1-z$, and large Lorentz factor $\Gamma$, one has
$$
 j\simeq \frac{Q}{(1-z)^2}
 \left(1+\frac{\Gamma^2\theta^2}{(1-z)^2}\right)^{-p}.
$$
For a uniformly covered polar cap wider than the beam the leading area integral is $Q/[2\Gamma^2(p-1)]$ in $du$, **independent of the distance to the cap**. The brighter beam illuminates fewer clouds. At finite capacity $h$ and peak $J_0=Q/(1-z)^2>h$, substitute $y=\Gamma^2\theta^2/(1-z)^2$. The integral becomes approximately
$$
 \frac{(1-z)^2}{2\Gamma^2} h
 \left[\frac p{p-1}(J_0/h)^{1/p}-1\right].
$$
Here the cap must also contain the saturation boundary. Thus the apparent distance cancellation breaks down as $(1-z)^{2-2/p}$ in this regime. If a cap has an empty axial cone the enhancement can be smaller still.

## Numbers

Choose $R=30$ light days, $t_r=0.01R/c$, $\Gamma=10$, $Q=100$, $p=4$, axial viewing, uniform weight in $u$ separately on $[-0.25,0.25]$ and $[0.98,1]$, and $f=0.05$. The overall covering can be taken arbitrarily small. Use the exact kernel for a sustained flare. The last two columns are the minimum polar fractions needed for a 10% contribution.

| $Z/R$ | $F$ linear | $F$ with $h=3$ | Required linear | Required with cap |
|---:|---:|---:|---:|---:|
|0|0.2940|0.07394|0.01334|0.06958|
|0.5|0.2958|0.03239|0.01323|0.16596|
|0.8|0.2960|0.00945|0.01321|0.58223|
|1.2|$7.08\,10^{-9}$|$7.08\,10^{-9}$|impossible|impossible|
|2|$1.15\,10^{-9}$|$1.15\,10^{-9}$|impossible|impossible|

At $z=0.5$ the equatorial-only linear ratio is $1.30\,10^{-8}$, the polar ratio 8.40. The polar, response-weighted mean lag is 0.338 days, including recombination. Over 99.9% of the polar linear impulse response arrives within three days. A top-hat flare of that duration nearly attains the polar steady excess. At $z\ge1.2$, even unrestricted angular coverage of this shell gives $J<1.58\,10^{-6}$. Gas beyond the nominal shell invalidates that last application if it lies in front of the jet.

These predictions are conditional on cloud distribution and ionizing spectrum. Short lags are consistent with the polar component but do not measure its covering factor. The Hβ count model should not be used as an Mg II or Fe II emissivity law.


## Thin-shell comparison and sensitivity

[Ghisellini and Madau (1996), Eq. 26](https://doi.org/10.1093/mnras/280.1.67) · [Isler et al., §V.3](https://arxiv.org/abs/1502.01018)

The mirror-model estimate $L_{\rm BLR}\sim L_{\rm disk}+L_{\rm jet}/\Gamma^2$ combines enhanced illumination and small angular coverage. The leading uncapped integral above has the same beaming suppression. Its normalization here uses ionizing photon ratios, a specified angular pattern and an explicit cap measure. The additions are the radial delay distribution, the breaking of the distance cancellation at finite capacity, and the angle-independent bound outside the shell under the assumed illumination.

At $z=.8$ and 5% polar weight, varying one input at a time gives

| Q | cap width in u | h | fraction |
|---:|---:|---:|---:|
|100|.02|unlimited|.29602|
|100|.10|unlimited|.07758|
|100|.30|unlimited|.02727|
|10|.02|unlimited|.04035|
|100|.02|1|.00437|
|100|.02|3|.00945|
|100|.02|10|.02156|

These are conditional examples using 320000 midpoints per region, with a half-grid comparison. For a further degeneracy, at a known linear steady fraction $F$ the data constrain only $Q[(1-f)E_1+fP_1]=F/(1-F)$ with the two unit-input kernels. Any $f$ with a positive bracket gives a matching $Q$. Neither the covering geometry nor a capacity law is fixed here by photoionization or outburst data.


[Reproduction](checks.md) · [References](sources.md)
