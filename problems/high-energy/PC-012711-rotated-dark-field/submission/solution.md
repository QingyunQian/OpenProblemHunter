# PC-12711 · A leakage-independent coefficient ratio and an absolute-scale test for dark-field polarimetry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separate laboratory measurements of the two Heisenberg–Euler coefficients](https://openrsi.foundation/openrsi-physics/commons/p/PC-012711/)

**Partial result**

Three calibrated analyzer angles recover the coefficient ratio despite an unknown fixed linear readout, provided the scattered field is a coherent common spatial mode with known relative phase. A fourth angle checks closure. A flux reference and an independent overlap calibration recover the absolute scale. I give count-level precision criteria and a bound when coherence is uncertain.

This proposal does not constitute a detection. It requires polarization rotation before the unknown analyzer response, adequate dynamic range and control of pump-correlated backgrounds. The reported XFEL null result cannot supply the two measured yields.

## What must be added to a yield experiment

Absorb known geometrical factors into a per-exposure $K$. Write $s=c_1+c_2$, $d=c_2-c_1$, both positive with $s>d$. At fixed 45 degree incidence the ideal yields are $Ks^2,Kd^2$. Alone they give the square-root inversion if $K$ is known. No amount of angular data breaks the invariance $(c_1,c_2,K)\mapsto(\lambda c_1,\lambda c_2,K/\lambda^2)$. Moreover an unknown mixing matrix at just one setting can mimic a flip signal.

Consider the stronger common-mode hypothesis, amplitudes $\sqrt K(s,d)$ with axes and phase chosen accordingly. This is an extra condition to check by polarimetry or wave propagation. The two yields alone do not imply it. Rotate the analysis axes through $\theta$ *before* a fixed readout. For one channel let $a,b$ be its responses to the two resolved intensities, including loss and cross-talk. A relative exposure monitor and matched background subtraction are assumed. The mean is
$$
y_\theta=\tfrac K2[(a+b)(s^2+d^2)+(a-b)((s^2-d^2)\cos2\theta+2sd\sin2\theta)] .
$$
This model excludes coherent mixing inside the analyzer unless calibrated out. In degrees let $X=y_0-y_{90}$, $Y=y_{45}-y_{135}$, $J=y_0+y_{90}$. Then
$$
R=Y/X=(r-r^{-1})/2,\qquad r=c_2/c_1=R+\sqrt{1+R^2}.
$$
Only $a\ne b$ is needed. The three-setting version uses $Y=2y_{45}-J$. The fourth setting tests $y_{45}+y_{135}=J$. More strongly, two readouts must have parallel vectors $(X,Y)$, and an independent analyzer-angle scan must fit a second harmonic. Calibrate the angular zero with a known polarized beam since an offset is indistinguishable from signal rotation. Randomize settings within short time blocks.

A known unpolarized reference of total yield $F$ through the same aperture gives $y_*=(a+b)F/2$. Thus
$$
c_1=\sqrt{\frac{JF}{4K y_*(1+r^2)}},\qquad c_2=r c_1.
$$
The reference calibrates collection, not collision luminosity. For shot weights $K_j$ use the sum over the **actual** overlaps, including missed collisions. In the Gaussian example around Eq. (8) of the proposal the offset multiplier is approximately $\exp[-2.3(b_j/w_0)^2]$. Substituting only the mean pointing offset loses even a centered jitter bias.

## Precision and a failure test

For positive $X,Y$ (reverse the contrast signs together if needed), simultaneous intervals with endpoints $X_\pm,Y_\pm$ imply $R\in[Y_-/X_+,Y_+/X_-]$ if the lower endpoints are positive. Insert endpoints into the monotone inversion and propagate the independent scale intervals by extrema. If $X$ is consistent with zero there need be no finite upper ratio. With real coherence factor $\gamma\in[\gamma_0,1]$ multiplying the cross term, replace the upper endpoint by $Y_+/(\gamma_0 X_-)$. Unknown coherence down to zero destroys this guarantee.

For $n$ independent on shots per angle, $mn$ off shots, mean signal $y_i$ and background $B_i$ per shot, Poisson subtraction gives $v_i=[y_i+(1+1/m)B_i]/n$. With distinct off blocks the linearized error is
$$
\operatorname{var}\log r\simeq
\frac{v_{45}+v_{135}+R^2(v_0+v_{90})}{X^2(1+R^2)}.
$$
This gives an exposure requirement by setting the right side below the squared target fractional error. Common references require covariance terms. With jitter use the covariance of whole shot blocks, including overlap normalization. Pump-only, delay sidebands and a probe intensity scan test for residual backgrounds. A polarized pump-correlated contaminant with the same harmonic can pass closure and requires an independent bound.

For the proposal's 12.914 keV, 10 J, f-number one forecast of about 107 and 8 photons in the shadow, ideal unit response $(a,b)=(1,0)$ gives $X=99$ and $Y=2\sqrt{856}$ per shot in this model. In the zero-background counting limit the variance reduces to $115/(99^2 n)$, before any normalization systematics. This is a benchmark for an optical design. The later [experimental report, Fig. 11](https://arxiv.org/abs/2610.39867) compares 2751 pump-on and 5244 pump-off shots and reports no significant excess. Its actual optics and background must be characterized separately. An absolute coefficient claim needs significance in the contrasts and a positive, calibrated $J$ as well.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012711/)

- [Dark-field proposal and estimates](https://arxiv.org/abs/2207.09866)
- [Experimental dark-field search](https://arxiv.org/abs/2610.39867)
