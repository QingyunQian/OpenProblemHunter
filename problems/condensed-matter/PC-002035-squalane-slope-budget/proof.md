# Finite-frequency shear slope budget for squalane

## Answer for a piezoceramic shear data set

In the supercooled squalane data of Hecksher, Olsen and Dyre, the signed log-slope discrepancy of the uppermost plotted storage measurements is **+3.560**, resolved as **+3.712** relative to the independently fitted upper plateau and a plateau-minus-barrier residual of **−0.151** (rounded separately). The measured slope is too steep. Correcting the finite-frequency effect more than removes the excess, leaving a small discrepancy of opposite sign. This is a same-liquid, same-temperature result conditional on the broadband spectral identification described below. The highest common plotted frequency in this comparison is about 25.5 kHz. I also calculate the value at 100 kHz by extrapolation, explicitly separated from the measured case.

## Slope convention and exact identity

Use $S[X]=-d\log X/d\log T$, or the negative equal-weight OLS slope on a common grid in $\log T$. Both are linear in the log. Since $E=k_BT\ln(\tau/\tau_0)$, the local barrier slope is
\[
 S[E]=-1+S[\tau]/\ln(\tau/\tau_0).
\]
For the actual grid I regress $\ln[T\ln(\tau/\tau_0)]$ directly. At fixed measuring frequency let $H_f=G'(2\pi f,T)/G_p(T)$. Then
\[
 S[G'_f]-S[E]= S[H_f]+(S[G_p]-S[E]).
\]
This decomposition does not require a temperature-independent activation volume. The second term is the negative of $S[E/G_p]$ and should vanish for exact shoving. Since the two terms can oppose one another, percentages of the signed discrepancy need not lie between zero and 100.

## Measurements and independent plateau identification

I used the eight common temperatures $168,170,\ldots,182$ K in the published comparison. The source measured complex shear spectra over about 10 mHz to 30 kHz. I digitized the measured black crosses in Fig. 5a and separately recovered the fitted parameters from Fig. 7. The [measured subset](direct.csv) contains 15 high-frequency columns of that plot, here stored as rows, with eight temperatures each. At a given frequency the highest curve is 168 K. The abscissa is logarithmic and the ordinate linear. The x ticks 628 and 2288.6 in native plot units correspond to 0.01 and 10000 Hz, the y endpoints 3622.5 and 4950 to 0 and 1 GPa. The [second table](fit.csv) uses polyline vertices in the time and compliance panels. The axis calibrations are recorded in the extractor.

With $z=i2\pi f$ the published broadband fit is
\[
 J(z)=J_\alpha+V(z)+W(z),\quad
 V=J_\alpha\left[\frac1{z\tau_\alpha}
     +\frac{7.9}{1+4.8(z\tau_\alpha)^{1/2}}\right],
 \quad W=\frac{J_\beta}{1+(z\tau_\beta)^{0.36}},\quad G=1/J .
\]
Use the principal branch, the structural time $\tau_\alpha$, the **ordinary** $\tau_\beta$ for the second denominator, and fixed $\tau_0=10^{-14}$ s as in their Fig. 12. The compliance strengths and times were fitted to the mechanical spectra without imposing shoving. Thus $G_p=1/J_\alpha$ is identified independently of any proportionality to $E$. It is the unrelaxed modulus above both molecular relaxations within this model. No formal vibrational infinite-frequency limit is needed. The plateau below the secondary process, $1/(J_\alpha+J_\beta)$ when resolvable, gives a different slope, 8.133. Taking it for the requested plateau would leave a discrepancy of +4.317.

Independence here means independence from fitting the barrier law. Spectral parameter errors can be correlated, and an actual plateau extending to a vibrational cutoff has not been measured directly. The source's Fig. 12 already gives a qualitative comparison for both plateau choices. The new calculation uses finite-frequency data to account quantitatively for the slope discrepancy.

## The numerical decomposition

| input | $S[G']$ | $S[G']-S[E]$ | $S[G']-S[G_p]$ |
|---|---:|---:|---:|
| plotted 0.995 kHz | 12.185 | +8.370 | +8.521 |
| plotted 10.01 kHz | 8.325 | +4.509 | +4.661 |
| plotted 19.90 kHz | 7.542 | +3.726 | +3.877 |
| plotted 25.53 kHz | 7.376 | +3.560 | +3.712 |
| fit at 25.53 kHz | 7.352 | +3.537 | +3.688 |
| fit at 30 kHz | 7.204 | +3.389 | +3.540 |
| extrapolation at 100 kHz | 6.237 | +2.421 | +2.573 |

The last column is the correction to subtract. The common values are $S[E]=3.8155$ and $S[G_p]=3.6642$. At the highest plotted frequency the finite-frequency correction is about 104% of the signed mismatch. At 100 kHz the prediction is about 106%. An apparent near-match of slopes at a much higher frequency would not by itself establish a flat plateau. No GHz experimental claim follows from this data set.

In absolute terms the top storage measurements fall from 0.816 to 0.449 GPa while the fitted upper plateau falls from 1.073 to 0.793 GPa. The corresponding $E/k_B$ falls from 6067 to 4474 K. The large changing fraction of the plateau seen at fixed frequency is the source of the large apparent activation-volume drift. With the upper plateau, $E/G_p$ stays within about 1.1% of its geometric mean.

**What is dispersing?** Since inversion of compliance is nonlinear, use an order-symmetric allocation. Define $s_{ij}=S[\Re(1/(J_\alpha+iV+jW))]$, with $i,j\in\{0,1\}$ real switches. The primary contribution is
\[
 \tfrac12[(s_{10}-s_{00})+(s_{11}-s_{01})],
\]
and the secondary contribution is obtained by interchanging the switches. They add identically to $s_{11}-s_{00}$. At 25.53 kHz the model attributes 1.393 to the structural tail and 2.295 to the secondary relaxation. At 100 kHz these contributions are 0.726 and 1.847. Both the time shift and the change of strength are included. In particular $J_\beta$ increases from 0.620 to 1.685 GPa$^{-1}$ on heating, even though $\tau_\beta$ varies much less than $\tau_\alpha$. A correction based only on motion of the structural peak would miss much of the effect.

## Checks and scope

* The modeled storage modulus agrees with the plotted highest-frequency points to within 0.0049 GPa. In a second reduction hold both times, the shape and $J_\beta$ fixed, but infer $J_\alpha$ from the measured top point alone. For $J=J_\alpha h+W$ and measured storage $g$ solve $g|J_\alpha h+W|^2=\Re(J_\alpha h+W)$ for the positive root. This gives $S[G_p]=3.715$, residual −0.101. This check shares the spectral shape inputs.
* A ±0.003 GPa displacement of each top point, chosen adversarially for the slope, gives 7.209–7.543. Uniform independent ±0.25 PDF-point perturbations of the Fig. 7 ordinates give a 5th–95th percentile residual range −0.185 to −0.118. These are sensitivities to digitization, not experimental confidence intervals.
* The residual is +0.128 on 168–176 K and −0.368 on 172–182 K. The two-point 168–170 K residual is +1.216. Thus close proportionality over a full temperature interval does not establish derivative equality pointwise. Leaving out one temperature gives residuals −0.309 to −0.121 on the remaining grid. Varying $\tau_0$ from $10^{-15}$ to $10^{-13}$ s changes the full-interval residual from +0.198 to −0.560. At fixed fit parameters, varying the secondary exponent from 0.32 to 0.40 gives a 100 kHz correction of 2.67 to 2.47.
* There is no model-independent recovery of the upper plateau from a finite frequency band. For example a positive Maxwell element $\Delta G zt/(1+zt)$ with $t$ sufficiently short has magnitude at most $\Delta G\,2\pi f_{\max}t$ across the band, yet adds $\Delta G$ to the unrelaxed modulus. Excluding unresolved faster molecular processes or measuring the plateau separately matters. The reported numerical residual applies to the measured liquid with the cited two-process description. The decomposition, unlike its numerical value, transfers to other liquids.
