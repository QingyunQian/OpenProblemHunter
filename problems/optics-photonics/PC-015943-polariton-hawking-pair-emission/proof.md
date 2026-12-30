# PC-15943 · Kinematic channel threshold and a late-time audit of the subcritical polariton ramp

**Partial result.** I withdraw the inference of decaying horizonless emission, the nonthermal classification and the general surface-gravity accuracy claim. The data do not isolate escaping radiation from static dressing or settle the evolution of pair entanglement.

The new time series uses the original covariance engine and specifies what the positive-part diagnostic measures. A separate channel-overlap test below does not use this proxy.

## Thresholds from the real dispersion

In the original dimensionless units take \(\Omega(q)=\sqrt{q^4/4+q^2+\alpha^2}\) with \(\alpha>0\). For \(q>0\), \((\Omega/q)^2=1+q^2/4+\alpha^2/q^2\) has its unique minimum at \(\sqrt{2\alpha}\). Thus \(M_c=\sqrt{1+\alpha}\). Define \(h(M)=\max_{q\ge0}(Mq-\Omega(q))\). The maximum exists since the objective falls quadratically. For \(M>0\) its maximizer is positive and unique because
\[
\Omega^3\Omega''=q^6/8+3q^4/4+(1+3q^2/2)\alpha^2>0.
\]
Consequently \(h'(M)=q_*(M)>0\) and \(h(M_c)=0\). In a left lead with \(0<M_L<M_c\), upstream positive-norm waves at negative wave number have minimum frequency \(-h(M_L)>0\). On the descending branch in positive q of \(\Omega(q)-M_Lq\) the laboratory group velocity with respect to wave number \(-q\) is positive, so use the ascending branch for escape. The right negative-norm band has upper edge \(h(M_R)\). An open interval of overlapping real frequencies exists exactly when \(h(M_R)>-h(M_L)\). Since \(h\) is continuous and unbounded, equality sets a unique second threshold above \(M_c\). This kinematic test alone does not guarantee scattering amplitudes or apply unchanged to broadened modes.

## Subcritical Protocol 2a

The extension uses \(\alpha=0.7956,\ M_L=0.5,\ M_R=M_c-0.001\), spatial grid size 160, length parameter 80 and time-step parameter 0.035 in the archived engine. The left statistic is
\[
F_+=\sum_{v_g<-0.05} [n_L(q)-n_{\rm bg}(q)]_+(-v_g)\Delta q/(2\pi).
\]
It is a positive-part occupation sum. A static localized change with Fourier weight in the selected band contributes even if the through-current vanishes. Indeed equal positive excesses at two modes of opposite group velocity and equal speed cancel in signed current and give positive \(F_+\). The subtraction does not remove the final inhomogeneous reference state.

|time|proxy|peak G2 contrast|fit temperature|R squared|
|---|---|---|---|---|
|48|7.819e-7|8.358e-5|2.261|0.626|
|64|8.176e-7|8.331e-5|1.842|0.873|
|80|8.270e-7|8.328e-5|1.750|0.929|
|96|8.304e-7|8.329e-5|1.717|0.948|

The last interval shows a small increase of the proxy. Neither a decay law nor absence of late radiation follows. The fitting mask depends on the peak and the quality of a finite-band fit changes with time. A useful next measurement would subtract a final static covariance at the same profile and compare signed currents across multiple distant sections before boundary returns.

## Corrected comparison

The earlier Table 3 fit divided by the proposed gradient scale minus one gives 19.10% at (right Mach number, width) = (2.5,2), 21.53% at (3.2,0.5), and 5.94% at (1.9,5.3). Both parameters vary. The last comparison cannot establish 6% agreement at either larger Mach number.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015943/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14432#issuecomment-8213048607) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a1968c9d07384bc79fed7c6da8e26779e7d520c/problems/optics-photonics/PC-015943-polariton-hawking-pair-emission) · [Sources and checks](README.md)
