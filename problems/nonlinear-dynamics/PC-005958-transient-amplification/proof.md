# Amplitude-sensitive flux and rotor braking in a rotating resonator

## A sufficient mechanism and its identifiability

The rising rate can be produced if the mutual coupling grows more rapidly with amplitude than the bare inductance. The induced gain then rises through coupling and detuning even after allowing for a positive amplitude-dependent loss. The electromagnetic torque eventually slows the rotor enough to stop amplification. This explanation predicts a specific change of mutual coupling that requires a separate experimental test.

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

### The additional response and its cost

**Correction.** The common flux multiplier in the first version fails when charged the loss in the review. I retain it as a control and replace it by a reciprocal coupling model. Write
\[
 r=|I|,\quad V=5r,\quad h=H V/(V_s+V),\quad c=1+\eta h,\quad
 R_c=\kappa\omega L_b h,\quad \kappa=4/(3\pi).
\]
Here $h$ is the fractional increase in bare inductance and $c$ multiplies the mutual inductance to each rotor mode. The additional series resistance is charged on **all** the bare increase. For example a symmetric Rayleigh loop at drive amplitude $r$ with branch separation $\alpha(r^2-i^2)$ at instantaneous current $i$ has area $4\alpha r^3/3$. Equating that area to $\pi r^2R_c/\omega$ and using $\Delta L=\alpha r$ gives this coefficient. We apply that loss ratio even as the increment levels off. This is a first-harmonic loss model, without a measured hysteresis curve.

A change in where the field passes through the rotor can affect the mutual coupling more strongly than the total self-inductance, which includes leakage. The fitted ratio $\eta$ makes that hypothesis testable. To avoid assigning an independent negative resistance, construct a magnetic coenergy. Regard a rotating complex vector as two real components with dot product $\Re(A^*B)$. For secondary currents $J_n$, positive inductive weights $w_n$ and $S=\sum_n w_nJ_n$, take
\[
 {\cal C}=\int_0^r L_b[1+h(5s)]s\,ds+c\,I\cdot S+\tfrac12\sum_n w_n|J_n|^2 .
\]
With $c_1=dc/d\ln r$ the flux derivatives are
\[
 \Phi=L_b(1+h)I+cS+c_1 I\Re(S/I),\qquad
 w_n X_n=w_n(J_n+cI).
\]
The radial term $c_1$ is essential for reciprocity. At fixed sinusoidal amplitude $S/I=c(a+ib)$ for the filter response below. Hence for $d=2F-f$
\[
 L=L_b(1+h)+c(c+c_1)a,\quad G=c^2 b,\quad
 R=R_b+2\pi f(\kappa L_bh-G).
\]
Thus induction increases through **two** mutual factors and through slip, in competition with the new loss. The in-phase correction to flux does not contribute directly to torque.

### Fit and independent circuit test

For fitting only, freeze amplitude and speed in the complex pole approximation. Solve $4\pi^2 C f^2 L=1$ by Newton steps. For $Z=R+i(2\pi f L-1/(2\pi f C))$ the frozen-frequency derivative divided by $2\pi i$ at the reactive root is $B+iD$ with
\[
 B=2L-f c(c+c_1)a',\qquad D=G-fc^2b'-\kappa L_b h
\]
where primes refer to $d$. Use $g=\dot{\ln V}=-RB/(B^2+D^2)$ and frequency $f+RD/[2\pi(B^2+D^2)]$. The torque from three-phase rotating power divided by pattern angular speed is $3G r^2$. For inertia $\mathcal J$ use
\[
 \dot F=k(F_0-F)-3G r^2/(2\pi\mathcal J).
\]
No measured time series drives this autonomous model after initialization.

For the time-domain check, omit $\mu_r-1$ only in the cylinder boundary ratio. The logarithmic derivative of the product for $J_1$ gives $4J_2(z)/(zJ_1(z))-1=\sum_n8/(j_{1n}^2-z^2)-1$. Thus $w_n=8K/j_{1n}^2$ and $\nu_n=j_{1n}^2/\tau$. Replace the tail by one pole matching $\sum w_n=K$ and $\sum w_n/\nu_n=K\tau/24$. Work in the frame at $\omega_0=2\pi f_0$. The circuit equations are
\[
 \dot Q=I-i\omega_0Q,\quad
 \dot X_n=-\nu_n J_n-i(\omega_0-4\pi F)X_n,\quad
 \dot\Phi+i\omega_0\Phi=-(R_b+R_c)I-Q/C ,
\]
\[
 \omega=\omega_0+\Im(\dot I/I),\qquad
 \dot F=k(F_0-F)-3\Im(\Phi I^*)/(2\pi\mathcal J).
\]
These yield the stated sinusoidal response by substitution. At each step differentiate the flux and solve the two real linear equations for $\dot I/I$, including the frequency dependence of $R_c$. Start with the small-signal growing phasor for the charge and filters, including $c$ in the filter drive. Use stiff BDF integration. All evaluated output frequencies are positive.

There is an energy check independent of the fit. For the magnetic energy $I\cdot\Phi+\sum_n w_n J_n\cdot X_n-{\cal C}$ plus $|Q|^2/(2C)$ the derivative is
\[
 -(R_b+R_c)|I|^2-\sum_n w_n\nu_n|J_n|^2
 +4\pi F\Im(\Phi I^*).
\]
The frame terms cancel by rotational invariance. The last term, multiplied by $3/2$ for the three phases, cancels the electromagnetic term in the rotor kinetic energy derivative. Power is supplied by rotation. Also check local positivity of the coenergy Hessian. Its secondary block is positive. In radial and tangential coordinates the Schur complement, writing $p+iq=S/I$ and using subscripts for log-radius derivatives, is
\[
 L_b\operatorname{diag}(1+h+h_1,1+h)
 +\begin{pmatrix}(c_1+c_2)p&c_1 q\\c_1 q&c_1p\end{pmatrix}
 -K\operatorname{diag}((c+c_1)^2,c^2).
\]
The smaller eigenvalue exceeds 0.080 H at all sampled circuit states. The model is local to the measured amplitude range.

### Quantitative comparison

Starting at 2.80 s, the 4 ms midpoint envelope fit uses log voltage through 3.97 s, frequency through 3.936 s and speed through 4.31 s, scaled by 0.07, 2.5 Hz and 4 Hz. Both branches of the voltage transient enter this fit. As in the original analysis a 0.135 s motor alignment offset is estimated from the traces and held fixed. The code also reports unshifted errors. The apparent resistance never enters the objective. The fitted parameters are
\[
 \ln(V_{\rm init}/{\rm V})=-3.8502,\quad g_0=2.5945/{\rm s},\quad
 f_0=1185.60\ {\rm Hz},\quad F_0=641.47\ {\rm Hz},\quad
 k=0.9885/{\rm s},\quad \mathcal J=1.6463\,10^{-5}\ {\rm kg\,m^2},
\]
\[
 H=0.08387,\quad V_s=1.5656\ {\rm V},\qquad\eta=2.2910 .
\]
The small-signal reactive root and growth rate set $L_b=0.12975$ H and $R_b=99.60$ ohms. This is a fitted baseline, about 8.2 ohms below the P1 fit offset to its low setting ($129-21.2$ ohms). The calculation does not explain this calibration difference.

|Quantity|Figure vertices|Envelope|Eight poles plus tail|
|---|---:|---:|---:|
|Peak time, s|3.776|3.776|3.772|
|Peak voltage, V|4.43|4.11|4.06|
|Minimum frequency, Hz|1149.8|1150.7|1151.3|
|Minimum speed, Hz|617.3|613.3|613.6|
|Minimum apparent resistance, ohms|−3.69|−3.42|−3.42|
|RMS log voltage through 3.84 s|—|.040|.047|
|RMS log voltage 3.84 to 3.97 s|—|.025|.117|
|RMS frequency, Hz|—|2.74|2.71|

The circuit log rate is 3.14, 8.97, 13.58 and −12.90 per second at 3.00, 3.60, 3.72 and 3.80 s respectively. At the sampled peak the additional loss is **24.26 ohms**, against induced gain of 124.02 ohms and baseline loss of 99.60 ohms. Braking removes the small net gain even though the slip magnitude still exceeds 90 Hz. The speed RMS through 4.11 s is 8.80 Hz unshifted and 5.51 Hz shifted. Four poles plus tail give 4.061 V versus 4.059 V with eight. Tightening the eight-pole relative tolerance from $10^{-7}$ to $10^{-8}$ keeps the indicated peak to 0.001 V. The falling log-voltage error is more sensitive to pole truncation.

**Controls.** With $L=(1+h)(L_b+a)$ and $G=(1+h)b$ as originally proposed, adding $R_c$ gives a maximum of only 0.115 V through 4.30 s at the old parameters. A bounded local refit gives 0.818 V and a rising log-voltage RMS of 0.675. This is a failed control, without a global optimality claim. Keeping the new fit but removing mutual enhancement ($\eta=0$) gives 0.061 V. Suppressing braking instead leaves positive growth at 3.776 s, by then extrapolated beyond the fitted voltage range.

### Scope and discriminating test

This supplies a sufficient mechanism for the rising growth rate with explicit magnetic loss. It requires a sizeable mutual response. At the peak the bare increment is 6.05%, the mutual increment 13.87% and the rotor-induced imaginary response at fixed slip scales as $c^2$. A driven sweep at fixed frequency, speed and winding temperature, with and without the rotor contribution, can separately test the bare increase, extra series loss and coupling. A much smaller mutual increase would reject this explanation even if the bare inductance rose as predicted. The transient alone cannot determine the microscopic constitutive law.
