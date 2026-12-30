# PC-5958 · A positive magnetic increment and shared loss in a rotating-resonator envelope

**Partial result.** A conditional envelope model and a necessary matrix constraint. This does not establish microscopic permeability, verify an exact time-domain circuit or identify a unique source of the transient.

The review correctly excludes the earlier coenergy increment. I supply the minimal positive rotor correction, its common-field loss and a new autonomous fit including rotor feedback on that field. The old time-domain agreement is withdrawn.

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


## Completing the rotor matrix

Use real two-quadrature current coordinates in a common rotating representation. The baseline primary inductance is $L_b>0$. Write $S=\sum_n w_n J_n$ for the rotor current combination, and use baseline mutual vector $w$. The old proposed increment had primary block $h L_b$, mutual vector $h\eta w$ and zero rotor block. Completing the square proves that the *least* rotor increment in positive-semidefinite order for $h>0$ is $h\eta^2 ww^T/L_b$. Indeed with it the added quadratic form is $hL_b|U|^2$ with $U=I+\eta S/L_b$. Any reduction along a rotor direction is exposed by setting $U=0$. The matrix is rank one per quadrature. The same result holds at zero increment by continuity.

For the conservative part take the extra coenergy to be
$$
 L_b\int_0^{|U|} h(5s)s\,ds,\qquad h(v)=H v/(V_s+v).
$$
Its gradient gives the incremental fluxes $L_b h U$ and $\eta w_n h U$ and its radial curvature is nonnegative. Here $H$ is the fitted percentage divided by 100. At the fundamental only take $\delta=h(5|U|)(1-i\kappa)$ with $\kappa=4/(3\pi)$, a phenomenological loss tangent. The loss acts on the *same* field combination, hence dissipates nonnegative power at stator frequency. This is a frequency-domain assumption, not an instantaneous hysteresis law.

## Elimination and power check

Set $Y=a+ib$. A unit stator current now drives the rotor through $u=1+\eta\delta U$, so $S=Yu$. Solving the two scalar equations at fixed amplitude gives
$$
 u=\frac{1+\eta\delta}{1-\eta^2\delta Y/L_b},\qquad
 U=\frac{1+\eta Y/L_b}{1-\eta^2\delta Y/L_b},\qquad
 W=Y+\frac{L_b\delta(1+\eta Y/L_b)^2}{1-\eta^2\delta Y/L_b}.
$$
Here $W$ is the reflected plus extra primary term in addition to $L_b$, and the actual feedback voltage is $V|U|$ in this unit-current normalization. Substitution gives $\Im W=b|u|^2-\kappa hL_b|U|^2$. This identity, asserted in the code, charges the loss to both sides of the coupling. The braking term uses the rotor piece $b|u|^2$ alone. At frozen $h$, $dW/dY=u^2$.

Set $L=L_b+\Re W$, $R=R_b-2\pi f\Im W$. Solve $4\pi^2 C f^2 L=1$ simultaneously with the amplitude law. For the frozen pole set $B=2L-f\Re(u^2Y')$, $D=\Im W-f\Im(u^2Y')$ with slip derivatives. Linearizing the series impedance yields $g=-RB/(B^2+D^2)$ and shifted frequency $f+RD/[2\pi(B^2+D^2)]$. Propagate $\dot{\log V}=g$ and $\dot F=k(F_0-F)-t_b V^2 b|u|^2/b_0$ by midpoint steps of .004 s. The initial small-signal rate fixes $R_b$ and the resonance fixes $L_b$. No measured trace is supplied as a forcing function.

## Fit and limitations

[field.py](field.py) refits log voltage, speed and frequency with residual scales .07, 4 Hz and 2.5 Hz. The speed readout uses the historical .135 s delay. Apparent resistance is excluded from fitting. From two starts in $\eta$ the final gain coefficient is about 2.083 and $H$ about .0679. The peak is 4.1415–4.1418 V. The rms frequency residual is 2.67 Hz, speed 5.30 Hz with delay and 8.51 without. The fixed-point and resonance residuals at output parameters are below $10^{-12}$. Those residuals test the algebraic solve, not the pole approximation. As a control [audit.py](audit.py) uses the same block with $h$ prescribed by primary amplitude alone. Its refit gives 4.151 V but the old parameters without refitting give 7.40 V. Neither the observed maximum nor the entire waveform is reproduced exactly. The check establishes that the positivity constraint alone does not imply a peak ceiling of 3 V in this family. The new shared-field law, the delay and the fitted parameters need independent tests.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005958/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14074#issuecomment-8213727957) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9f510da02e022cfbaeac44e16213520eca090877/problems/nonlinear-dynamics/PC-005958-transient-amplification) · [Sources and checks](README.md)
