# Amplitude-sensitive flux and rotor braking in a rotating resonator

## A sufficient mechanism and its identifiability

The effect can be produced by a **few-percent increase of the effective flux linkage with current**. It both increases the induced gain and lowers the mode frequency. While the rotor is nearly at constant speed the downshift increases the magnitude of the negative slip frequency, on the rising side of the eddy-current gain curve. Later the electromagnetic torque grows approximately as current squared and overwhelms that feedback. Net gain disappears while \(2F>f\) still holds. A fit below and a separate time-domain integration give a quantitative realization of this explanation. The transient alone does not identify which magnetic element supplies the nonlinear response.

### What is measured

The inputs are plotted vertices of Figs. 4a, 4c and 13 of Cromb et al. for the 643 Hz run. They supply peak voltage over 5 ohms, motor speed and mode frequency. Fig. 4d is a *derived* quantity. I compare to it only after solving, via
\[
 R_{\rm app}=-2[(2\pi f)^2 C]^{-1}\,d\ln V/dt .
\]
In a dispersive system this need not equal the real part of the series impedance. Feeding it back as the circuit loss would reproduce the envelope by construction.

Take a balanced positive rotating mode, \(V=5|I|\) with complex peak phase current, \(C=149.7\) nF (P2). Use the positive slip magnitude \(d=2F-f\). The reflected inductance in the \(e^{i\omega t}\) convention is \(a(d)+i b(d)\) where
\[
 a+i b=K\,\frac{(\mu_r+1)J_2(z)-zJ_1(z)/2}
 {(\mu_r-1)J_2(z)+zJ_1(z)/2},\qquad
 z^2=i\,2\pi d\,\tau,\qquad
 \tau=(0.020)^2\sigma\mu_0\mu_r.
\]
Here \(\sigma=3.77\,10^7\) S/m, \(\mu_r=1.000022\), \(K=0.397(0.131)(20/21)^4\) H, from their Eqs. 10–19 and Figs. 3 and 12. The sign gives resistance \(-2\pi f b\) for positive \(d\).

### The additional response

I allow a common magnetic amplitude factor
\[
 M(V)=1+\epsilon\frac{V}{V+V_s},\qquad
 L=M(L_b+a),\qquad R=R_b-2\pi f M b .
\]
This is a bounded first-harmonic constitutive law. It is motivated by the initial increase of amplitude permeability possible in magnetic cores. No such curve for this assembled stator was measured here. No negative-loss term is added independently. The same factor multiplies bare and reflected flux, so the model is constrained by both the chirp and the gain. Long-term heating and high-field saturation are outside this short-transient law.

At the local reactive root \(4\pi^2 C f^2 L=1\), differentiation at fixed \(F\) gives
\[
 {df\over d\ln M}=-{f L\over 2L-f M a'},\qquad
 {d\ln(f M b)\over d\ln M}=1+
 \left(\frac1f-\frac{b'}b\right){df\over d\ln M}.
\]
The primes differentiate with respect to \(d\). Here \(a'<0,\ b'>0,\ b'/b>1/f\) on the early trajectory. Thus both direct linkage and detuning enhance gain. With \(M\) fixed, slowing the rotor instead gives \(dd/dF=4L/(2L-f M a')>0\). Around the measured operating point the resulting loss of induction dominates the frequency factor. Mere slowing gives the wrong early trend.

The envelope integration uses the first-order complex pole correction. With \(Z=R+i[2\pi f L-1/(2\pi f C)]\), the Laplace derivative at that root is
\[
 Z_s=B+iD,\quad B=2L-f M a',\quad D=M(b-f b').
\]
The perturbation \(-R/Z_s\) gives \(\dot{\ln V}=-RB/(B^2+D^2)\) and output frequency \(f+RD/[2\pi(B^2+D^2)]\). These expressions keep the large dispersion term even though the envelope varies slowly. The three-phase transfer power \(3(2\pi f)M b |I|^2/2\) divided by pattern angular speed \(2\pi f/2\) is the braking torque. For inertia \(J\) and a linearized drive torque,
\[
 \dot F=k(F_0-F)-\frac{6}{4\pi J}M b(V/5)^2.
\]
The response therefore predicts both speed and frequency. Neither measured curve is used as a time-dependent input.

### Numerical comparison

The fitted constants are \(F_0=642.76\) Hz, bare operating frequency including the cylinder at small signal \(f_0=1185.72\) Hz, \(L_b=0.13002\) H, \(R_b=100.52\) ohms, \(k=1.243\ {\rm s}^{-1}\), \(J=1.37\,10^{-5}\ {\rm kg\,m^2}\), \(\epsilon=0.05962,\ V_s=1.808\) V. \(F(2.80)=F_0,\ \ln[V(2.80)/{\rm V}]=-3.834\). The constants \(L_b,R_b\) are represented in the fit by \(f_0\) and the limiting growth rate 2.427/s. The fitted resistance differs by about 7.3 ohms from the P1 high-resistance fit offset to its low setting, \(129-21.2\) ohms. The phase combination, coil temperature and loss calibration are uncertain. Holding that offset literally at the initial state would even predict decay. The fitted baseline is an explicit additional calibration.

A midpoint step of 4 ms with Newton solution of the reactive root gives the parameter fit. The objective sums squared residuals on log voltage through 3.84 s, frequency through 3.936 s and motor speed through 4.31 s, with scales .07, 2.5 Hz and 4 Hz. These are weighting choices. A 0.135 s relative delay on the sparse motor trace models an apparent offset between the measured speed drop and the circuit transient. It is an estimated alignment, not an independently known acquisition delay. Both delayed and unshifted errors are reported. No resistance values entered the objective. The late voltage points were inspected during model development and omitted from this fit, so the comparison there is a sensitivity check.

| Quantity | Figure vertices | Envelope | Time-domain circuit |
|---|---:|---:|---:|
| Peak time, s | 3.776 | 3.776 | 3.776 |
| Peak voltage, V | 4.43 | 4.00 | 3.95 |
| Lowest recorded mode frequency, Hz | 1149.8 | 1152.5 | 1153.0 |
| Minimum speed, Hz | 617.3 | 615.1 | 615.5 |
| Minimum apparent resistance, ohms | −3.69 | −3.24 | −3.24 |
| RMS residual of log voltage through 3.84 s | — | .043 | .046 |
| RMS residual of frequency, Hz | — | 2.61 | 2.61 |

The time-domain logarithmic growth rate rises from 2.99/s at 3.00 s to 9.19/s at 3.60 s and 12.58/s at 3.72 s, then reaches −10.12/s at 3.80 s. At the peak the calculated speed is 625.6 Hz and the mode is near 1158 Hz. Thus \(2F-f\) is still about 93 Hz. The small difference of opposing impedances has changed sign. At the peak \(M-1\) is only about 0.041.

The speed RMS over the comparison through 4.11 s is 7.95 Hz with no shift and 5.17 Hz with the estimated delay. The time-domain log-voltage RMS after 3.84 through 3.97 s is .664. The model decays too slowly on this scale, giving 8.95 mV against about 3.0 mV at 4.00 s. This matters for predicting subsequent cycles. Including late voltage in the envelope fit changes the saturation parameters to about .067 and 2.22 V and keeps the same mechanism. The log-voltage RMS values then fall to .040 and .039 for the two intervals, at the cost of predicting a lower minimum speed of 613.4 Hz.

Removing the additional magnetic response with all else fixed limits the rate to 2.43/s and voltage to 0.54 V through 4.3 s. Even refitting the six remaining parameters in the stated bounds gives log-voltage RMS .382 and frequency RMS 10.6 Hz. Conversely removing the braking term leaves growth near 25/s at the measured peak. These are controls within the model family. The latter extrapolates beyond the tested voltage range.

### Independent integration with eddy-current memory

To check the pole approximation I used a complex rotating frame at \(\omega_0=2\pi f_0\). Dropping \(\mu_r-1\) in the boundary ratio only, the Bessel product for \(J_1\) gives
\[
 \frac{4J_2(z)}{zJ_1(z)}-1=\sum_{n\ge1}\frac{8}{j_{1n}^2-z^2}-1 .
\]
Indeed \(J_1'/J_1=1/z-J_2/J_1\) and logarithmic differentiation of the product yields the sum. Put \(w_n=8K/j_{1n}^2,\ \nu_n=j_{1n}^2/\tau\). Then for complex charge \(Q\) and current \(I\) in that frame,
\[
 \dot Q=I-i\omega_0Q,\quad
 \dot X_n=\nu_n(I-X_n)-i(\omega_0-4\pi F)X_n,
\]
\[
 \Phi=M\big[(L_b-\sum w_n)I+\sum w_n X_n\big],\quad
 \dot\Phi+i\omega_0\Phi=-R_b I-Q/C,\quad
 \dot F=k(F_0-F)-\frac{6}{4\pi J}\operatorname{Im}(\Phi I^*).
\]
For monochromatic current these filters give exactly the above reflected response at \(\mu_r=1\). Solving for \(\dot I\) includes \(\dot M\) by a real rank-one inversion. The output angular frequency and logarithmic growth rate are \(\omega_0+\operatorname{Im}(\dot I/I)\) and \(\operatorname{Re}(\dot I/I)\). The initialization uses the growing small-signal phasor for charge and the filters. The check uses a stiff multistep integrator with the same fitted parameters. After four or eight explicit poles a final pole matches the remaining two moments \(\sum w_n=K,\ \sum w_n/\nu_n=K\tau/24\), obtained from the expansion at zero. Both truncations give a peak of 3.95 V, with times differing by one output sample.

### Scope and discriminating test

Only total flux and total loss on one transient are constrained. For example, the same envelope can be represented by an extra reactive shift and an adjusted series resistance at each observed amplitude. It cannot establish unique microscopic changes in cylinder conductivity, stator permeability or other losses. A discriminating check is a stable driven impedance sweep versus amplitude at controlled speed and winding temperature. This common-factor model predicts the same fractional increase in the reflected susceptibility and bare magnetic linkage, about 3% at 1.8 V across the sensing resistor. Independent amplitude-dependent loss without such a reactive shift would fail that prediction.
