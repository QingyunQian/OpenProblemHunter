# A force–velocity test for displaced nanowire resonance circles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope of the test

We ask whether one real drag amplitude \(D(v)\) for a given wire and temperature can account for the effect, taking the measured force–velocity relation as its constraint. The answer is **yes for circular geometry on a branch, no for a single law covering the reported data**. A conditional quantitative prediction is possible on the resolved turbulent branch. The paper does not supply enough labelled complex sweeps for a separate measured drive series of circle parameters for each wire.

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

Independently use the green 1.50 K curve for the 560 nm device in Fig. 5 left. Interpret the measured force in the amplitude sweep as dissipative drag, i.e. neglect residual detuning there. The labelled tick positions give \(F/{\rm nN}=10^{(x-420.5)/235}\), \(v/({\rm m\,s^{-1}})=0.1\,10^{(108-y)/171}\). Average green rows in each available column. Fit \(F=D_0v\) through the origin in columns 220–389 and regress \(vF\) on \(v^2\) in 435–489 above the visibly split onset. The latter interval is approximately 1.15–1.96 nN and 0.147–0.187 m/s. In these units the coefficients are \(D_0=6.175,\alpha=14.216,\beta=0.1360\). The turbulent force RMS residual is 0.014 nN. The fit predicts the following branch geometry.

| Drive (nN) | Centre (m/s) | Radius (m/s) | Radius / linear radius | Apex / linear apex |
|---:|---:|---:|---:|---:|
| 1.30 | 0.0457 | 0.1080 | 1.026 | 0.730 |
| 1.50 | 0.0528 | 0.1111 | 0.915 | 0.675 |
| 1.70 | 0.0598 | 0.1146 | 0.833 | 0.634 |
| 1.90 | 0.0668 | 0.1185 | 0.770 | 0.602 |

The predicted relative centre is 0.434. The window and contrast variations in [the run](check.txt) give 0.405–0.450. Even letting the drive float to match the example's normalized apex, one needs 1.425 nN and gets \((d,r)=(0.434,0.952)\) versus \((0.499,0.888)\). The magnitude is plausible, with an offset of about 0.065 linear radii in each component. Changing the drive alone cannot fix the centre. These are conditional comparisons. Fig. 4 does not label the exact drive and temperature. Fig. 3 gives amplitudes at multiple drives and lacks the two quadratures required to measure both circle parameters directly. The article reports the effect on the 530 nm wire but supplies no comparable set of its nonlinear sweeps. Assigning Fig. 4 an inferred drive as though it were a measured setting would be unjustified.

## A drive-independent obstruction

A nonmonotone drag might yield several velocities at one force. The converse test is stronger. Fig. 6 at 1.43 K has **different forces at the same velocity**. The authors identify two turbulent branches as well as a metastable laminar one. Reading the logarithmic axes with \(F/{\rm nN}=\exp[(x-1016.5)/1502]\), \(v/({\rm m\,s^{-1}})=0.15\exp[(177-y)/1160]\), a horizontal slice at row 216 (about 0.145 m/s) meets the three bands around 0.80–0.83, 0.94–0.97 and 1.01–1.02 nN. The verifier checks colour occupancy in separated windows at this row and two rows to either side. The bands are visible over a range of speeds, distinct from the steep switching traces. The stated intervals are image readouts within the windows. Even the two turbulent branches alone violate single-valuedness. At fixed sweep frequency the relation \(F^2=D(v)^2+Z(\omega,v)^2v^2\) also makes \(F\) unique for given \(v\) if both impedances are single valued. If reactive shifts are history dependent, independent phase or impedance data are needed to infer dissipation.

Thus an amplitude-only model can generate displaced arcs and predicts their drive dependence with no circle parameters fitted to the complex data. A quantitative description of *all* the reported behaviour needs branch information or further dynamics. The conditional fit is neither a branch-selection model nor a calibrated two-wire validation.
