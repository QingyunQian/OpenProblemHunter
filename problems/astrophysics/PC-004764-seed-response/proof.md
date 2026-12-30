# PC-4764 · Conditional timing tests and positive-source ambiguity for 3C 279

**Partial result.** The common-response diagnostic does not model the joint measurement likelihood, cooling cascades or a resolved multizone source.

The observational ambiguity is established in the literature. I retain the positive injection construction and give a dispersion sensitivity check, withdrawing the event-level exclusion and the minimum feeding claim.

## Verdict and hypotheses

The summary fit does not resolve an energy dependence. I withdraw the timing exclusion and minimum feeding conclusions.

The conditional hypotheses are IC-dominated leptonic cooling on external photons, fixed Doppler factor, fixed field and spectral shape within each resolved component. In Thomson scattering at fixed seed energy, the observed energy grows as electron Lorentz factor squared and the cooling time goes as its inverse first power. This gives $t_c\propto E^{-1/2}$. Recoil reduces the growth of the loss rate in the Klein–Nishina transition, making an approximately flat clock possible for UV targets. Flatness is a benchmark, not a universal UV prediction. Broad bands require folding the spectral and detector responses. I use a limiting band ratio valid for positive mixtures of Thomson decay rates with the stated energy supports and energy-independent time conversion.

## What profiles could decide

Take a local linear loss model with exponential response $e_\tau(t)=1_{t\ge0}e^{-t/\tau}/\tau$. The baseline-subtracted flux is

$$
F_i=A_i G_i*Q_i*e_{\tau_i},\qquad
\tau_i^{-1}=s_i^{-1}+o_i^{-1},\qquad
s_i=\kappa_i t_{\rm IC}(E_i),\qquad f_i=\tau_i/s_i .
$$

Here $G$ is a normalized distribution of light-travel delays, $Q$ the nonnegative effective feeding of that band, $A_i>0$ a normalization, $o_i$ the other-loss time, $\kappa_i>0$ the particle-to-band response conversion and $f_i$ the fraction of the loss rate due to the nominated seed. Call it dominant if $f_i>1/2$. This is a residence-time approximation, for example a narrow logarithmic electron bin losing particles across its lower boundary. Cooling feed from higher bins enters $Q_i$. Full transport with evolving spectral slopes need not have this kernel. In particular identifying fitted flux and electron times requires calibration.

* For a single zone with common $G,Q$ (up to amplitude), normalize each full pulse by its fluence and form the ratio of its Laplace transforms, low over high. This must be $(1+p\tau_h)/(1+p\tau_l)$ at every real $p>0$. If both pulses have finite variance, subtract their centroids and variances to get $d=\tau_l-\tau_h$, $v=\tau_l^2-\tau_h^2$. For $d\ne0$ the unique pair is $(v/d+d,v/d-d)/2$ in low, high order. This follows by adding the means and variances of convolution factors. Require positive times, the whole transform identity and a nonnegative common deconvolution compatible with the geometry. For $d=0$ identical pulse shapes merely give equal clocks, with their common value mixed with the unknown driving history. Small $d$ makes inversion ill-conditioned. With independently bounded differences in driving and geometry centroids of total magnitude $b$, the allowed $d$ widens by $[-b,b]$. For example a centroid measurement with error radius $a$ distinguishes two fixed predicted differences separated by more than $2(a+b)$ if consistent with one. A correlation peak is not this centroid difference.
* Once finite injection and geometric delays have ended, the exponential tail gives $\tau_i$ directly. Earlier, write $q_i=G_i*Q_i$ and $F_i+\tau_i\dot F_i=A_iq_i$. On a declining segment set $T_i=-F_i/\dot F_i$ and $u_i=A_iq_i/F_i$. Positivity forces $0\le u_i<1$ and
$$
\tau_i=T_i(1-u_i)\le T_i,\qquad
R=\frac{T_h}{T_l}=\frac{s_h}{s_l}\frac{f_h}{f_l}\frac{1-u_l}{1-u_h}.
$$
For positive independent intervals on the nuisance terms this gives sharp instantaneous limits by multiplication of the appropriate endpoints. Intersect with both individual clock equations and the full profiles. A seed is distinguished when only its admissible set survives the measured uncertainty and the independent location test. For example if $u_i\le u_*$ and $f_i\in[f_*,1]$, a ratio $r=s_h/s_l$ gives $R\in[r f_*(1-u_*),r/(f_*(1-u_*))]$. For $r=1$ versus $r\le\sqrt{0.3}$ these guaranteed ranges separate if $f_*(1-u_*)>0.3^{1/4}$. Mere majority cooling does not guarantee separation.
* For multiple positive zones the inverse instantaneous time is the flux-weighted mean of the signed inverse times in that band. Pulse centroids are fluence-weighted, potentially with different weights and start times in each band. Independent constraints on those weights or a resolved common component become necessary. Even in one zone, for $F_i=1_{t\ge d_i}\exp[-(t-d_i)/T_i]$, every $0<\tau_i\le T_i$ works with the positive source $\tau_i\delta_{d_i}+(1-\tau_i/T_i)F_i$ before geometric smoothing. Convolving both sides with the same geometry preserves equality. Thus even perfect timing, including every lag estimator, can be identical for two seed ratios with different positive injection histories. Such histories can represent energy-selective feeding in separate populations. They are not claimed for a fixed single-power-law injector.

## Event test

Meyer, Scargle and Blandford (p. 23, Figs. 14–15) report $T_l=0.22\pm0.03$ d at 0.1–0.3 GeV and $T_h=0.45\pm0.16$ d above 1 GeV, and suggest a high-energy lead near 0.1 d. Paliya's comparison using a wider low band did not establish a lag. The former result is a correlation peak. It cannot be inserted for $d$. Interpreting the central decay scales as impulse clocks would give $d=-5.52$ h, with sign opposite to the suggested high-energy lead. Differing injection or overlapping components are live possibilities. The single-group energy-resolved fits and the shortest broad-band subcomponent of Table 5 are different observables.

**Fit quality.** Meyer et al., discussing Figs. 14–15, report $\chi^2/{\rm dof}=1.67$–$2.26$ for one profile per group. They link the rather small error bars to this poor description and draw no conclusion about energy dependence. There is no joint likelihood in these summaries. For a sensitivity test only, inflate both quoted errors by $c=\sqrt{\chi^2/{\rm dof}}$. The corner $(T_h-c\sigma_h)/(T_l+c\sigma_l)$ moves from .940 at the smaller inflation to .790 at the larger. The range admits equal clocks. For $r=\sqrt{0.3}$ the independent-error contrast $(T_h-rT_l)/(c\sqrt{\sigma_h^2+r^2\sigma_l^2})$ decreases from 1.59 to 1.36. These numbers are neither fit significances nor calibrated confidence limits. Model error can also shift the central values. I infer no required replenishment fraction. Under the additional 19 h reference cooling time of Table 5 at 316 MeV and unit conversion, the illustrative low-band ceiling $(T_l+c\sigma_l)/19$ changes from .327 to .335. This is conditional on treating an unresolved decay fit as a local clock bound, which is not independently justified here.

**Independent location check.** For the June 2015 flare, the H.E.S.S. Collaboration used absorption and several intrinsic spectra with two BLR geometries to infer $r_{\rm em}\gtrsim1.7\times10^{17}$ cm, beyond the adopted BLR. Conditional on a common site and those models, the otherwise attractive deep-BLR interpretation fails. This does not directly measure the ratio of residual UV to dust energy densities in the jet frame. A separate VHE site removes that veto for the GeV component.

The numerical examples also preserve a centroid difference under smooth common driving plus a finite light-crossing window. A second check reproduces the same two declining curves with a 2.4 h onset offset under either clock ratio, using a free 3 h low-band clock. The offset illustrates source freedom, without fitting a correlation peak. The 3 h example is independent of the 19 h normalization test. The analysis uses published summary measurements and makes no event-level likelihood or unique location claim.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004764/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13451#issuecomment-8203705868) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c7f0351e9fb7f12ced7d46345c0372492a72389f/problems/astrophysics/PC-004764-seed-response) · [Sources and checks](README.md)
