# PC-15054 · Drive-resolved test and radius mismatch of a one-branch nanowire drag model

**Partial result.** The harmonic geometry is conditional. The radius is not reproduced, the drive of Fig. 4 is unresolved and no single calibrated drag law is validated.

The reviewer suggested the drive bracket and independent sweep comparison. I drop the apex-selected calibration and add Fig. 3, with a relative voltage test that does not require a velocity gain and an explicit peak versus rms sensitivity.

## Geometry and inverse problem

Use a single mechanical mode in first-harmonic balance. Treat \(D\) as the amplitude of the force component dissipating power, using consistent peak or RMS units. It need not be the instantaneous drag evaluated at the peak speed. For velocity \(X+iY\), amplitude \(v>0\) and a positive real drive \(F\), write

\[
 F=[D(v)/v+iZ](X+iY),\quad v^2=X^2+Y^2,\qquad
 FX=vD(v).
\]

Here \(Z\) is real, for example \(m\omega-k/\omega\). It can even depend on amplitude. Given the drag curve, the locus is specified without fitting frequency parameters,

\[
 X=vD(v)/F,\qquad Y=\pm v\sqrt{1-D(v)^2/F^2}.
\]

Include only accessible stable parts of a branch. A reflected pair with nonzero quadrature in a common circle forces its centre onto the real axis. For a varying amplitude on such a circle, completing the square gives the following equivalence on that interval, for \(A>0\),

\[
 (X-A)^2+Y^2=R^2
 \quad\Longleftrightarrow\quad
 D(v)=\alpha v-\beta/v,\qquad
 \alpha=\frac{F}{2A},\quad \beta=\alpha(R^2-A^2).
\]

A centred circle would instead require constant amplitude. Overlapping amplitude intervals at several drives uniquely fix the same \(\alpha,\beta\), since \(vD(v)\) is affine in \(v^2\). Hence

\[
 A(F)=F/(2\alpha),\qquad R(F)=\sqrt{A(F)^2+\beta/\alpha}.
\]

For linear tails \(D=D_0 v\) the red centre and radius are \(R_0=F/(2D_0)\). For \(\alpha>D_0,\ \beta>0\) the branches meet at \(v_c^2=\beta/(\alpha-D_0)\) if joined continuously. The nonlinear formula is applied only on its positive-drag interval. It increases there, so the resonant apex is \(A+R\). The absolute radius grows, while \(A/R_0=D_0/\alpha\) stays fixed and \(R/R_0\) falls. A smaller circle than the linear one requires \(F^2>4\alpha\beta D_0^2/(\alpha^2-D_0^2)\). This gives a mechanism for the apparent arcs. More generally a smooth drag over a short interval gives an approximately affine \(vD\) against \(v^2\), with curvature in that plot predicting the failures of circularity. For a fitted \(D_*(v)=\alpha v-\beta/v\) the signed squared-radius residual is exactly \(-v(D-D_*)/\alpha\).

## Quantitative test

The [experiment](https://link.springer.com/content/pdf/10.1007/s10909-026-03414-7.pdf) gives circle fits in Fig. 4 and the amplitude sweeps in Figs. 5 and 6. Use zero-origin pixels of the publisher's embedded images. The script extracts red and green curves by colour contrast. In the equal-scale right-hand panel of Fig. 4, algebraic circle fits to the **drawn fits** give red centre \((1155.2,217.7)\), radius 193.8 and green centre \((1058.7,228.3)\), radius 172.0 in pixels. No use is made of the dashed circle. Use the inward displacement, allowing a common rigid rotation, translation and gain. Under the model

\[
 d= A/R_0=1-\|\mathbf c_{\rm red}-\mathbf c_{\rm green}\|/R_0
 \simeq0.499,\qquad r=R/R_0\simeq0.888.
\]

The model therefore requires \(\alpha/D_0\simeq2.00\), with resonant speed fraction \((d+r)/2\simeq0.693\) of the linear prediction. Changing the contrast threshold from 20 to 90 on the 8-bit channels changes both ratios by less than 0.001. This measures image extraction stability, and omits uncertainty of the underlying experimental circle fits.

Independently use the green 1.50 K curve for the 560 nm device in Fig. 5 left. Interpret the measured force in the amplitude sweep as dissipative drag, i.e. neglect residual detuning there. The labelled tick positions give \(F/{\rm nN}=10^{(x-420.5)/235}\), \(v/({\rm m\,s^{-1}})=0.1\,10^{(108-y)/171}\). Average green rows in each available column. Fit \(F=D_0v\) through the origin in columns 220–389 and regress \(vF\) on \(v^2\) in 435–489 above the visibly split onset. The latter interval is approximately 1.15–1.96 nN and 0.147–0.187 m/s. In these units the coefficients are \(D_0=6.175,\alpha=14.216,\beta=0.1360\). The turbulent force RMS residual is 0.014 nN.


## Independent sweep check

Use the [publisher graphic for Fig. 3](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs10909-026-03414-7/MediaObjects/10909_2026_3414_Fig3_HTML.png), 1179 by 660 pixels. The ordinate decades run about 225 pixels apart. For the 560 nm sweep at 1.50 K use the maxima of the visible amplitude traces, with rows measured down from zero. The .10 Vrms brown reference peaks at row 159. Under constant velocity transduction and linear low-drive response the ratio of apex speed to its linear extrapolation is $(.10/V)10^{(159-y)/225}$. Thus a common instrument gain drops out. The high-drive values below were read independently of the drag fit. The last two columns are $(A+R)D_0/F$ with $F=3.35 V$ in nN following the review's approximate Eq. (4) conversion, and with that input multiplied by $\sqrt{2}$ while keeping the Fig. 5 parameters fixed.

| V rms | row | observed ratio | rms comparison | alternate input |
|---:|---:|---:|---:|---:|
|.27|74|.884|.919|.737|
|.35|69|.718|.776|.641|
|.40|63|.668|.718|.603|
|.50|48|.623|.638|.552|

The .27 row is near overlapping traces and is an extrapolation in the first convention. A two-pixel allowance on both readings changes the ratio by factors $10^{\pm4/225}$, about four percent. This describes reading sensitivity only. Even the .35 and .40 rms predictions are outside those bands. Maxima of a switched sweep need not be the zero-reactance apex. Neither input convention provides a measurement of Fig. 4's drive. A consistent conversion of *all* force and speed units would leave dimensionless predictions unchanged. Here the second column of predictions tests a possible relative calibration mismatch alone.

The centre prediction .434 is drive independent. In the reviewer-suggested interval the rms input spans .9045 to 1.34 nN. The predicted radius ratio decreases from 1.404 to 1.001, missing .888. The alternate input spans ratios 1.039 to .771 and permits a crossing but leaves the centre mismatch. This does not demonstrate joint agreement.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015054/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14134#issuecomment-8209736089) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f4ec35cd81c02099045145e47a2a06137e1d880a/problems/fluid-dynamics/PC-015054-wire-arcs) · [Sources and checks](README.md)
