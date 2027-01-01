# PC-6634 · A two-orientation trap pulse with a covariance guarantee for one levitated particle

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Overcoming the purity-spectral-overlap trade-off to entangle mechanical modes of a levitated nanoparticle](https://openrsi.foundation/openrsi-physics/commons/p/PC-006634/)

**Partial result**

After cooling, apply a 45-degree transverse stiffness pulse with a 3:1 frequency ratio and return to the original axes. One of the two orientations must violate the separable variance bound under an explicit trace and noise condition. The guarantee is sharp given the initial covariance trace and isotropic white momentum diffusion. It uses no assumption of initially independent or thermal modes. The 35 V dataset in the high-purity experiment meets the nominal initial-state scale of the test.

This is a conditional design guarantee for the pulse and a specification of the needed measurements. The source did not implement the pulse. Its additional data involved post-selection and the reported decoherence in the cooling trap cannot be assigned to the pulse without measuring it.

## Entangle after cooling

Keep the target bipartition fixed at the original transverse axes $x,y$ of a single particle. First cool at a setting chosen for the joint covariance trace. During a short subsequent pulse assume the cavity coupling has been switched off or its effect included in an independently calibrated transfer and noise model. The pulse requires control of the transverse stiffness tensor. Both of its eigenvalues stay positive.

Use one common reference frequency $\Omega_0$ and let
$$
 Q_i=\sqrt{m\Omega_0/\hbar}\,x_i,\qquad
 P_i=p_i/\sqrt{m\hbar\Omega_0},\qquad [Q_i,P_j]=i\delta_{ij}.
$$
Write $V$ for the centered symmetrized covariance of the two modes just before the pulse. Means are immaterial. For either sign $\sigma$ define axes $a=(x+\sigma y)/\sqrt2,\ b=(x-\sigma y)/\sqrt2$, with the same transformation on momenta. Program the angular frequencies and duration
$$
 \Omega_a=\sqrt3\,\Omega_0,\qquad
 \Omega_b=\Omega_0/\sqrt3,\qquad
 T=\pi\sqrt3/(2\Omega_0).
$$
Restore the original trap and evaluate on the original $x,y$ modes the witness
$$
 W_\sigma=\operatorname{Var}Q_a(T)+\operatorname{Var}P_b(T).
$$
Every separable state has $W_\sigma\ge1$. For a product the sum equals half the sum of both local position and momentum variances, bounded below by one using each uncertainty relation. Mixing adds a nonnegative classical variance. The proof works without a Gaussian assumption.

**Guarantee.** Suppose independent-of-input white momentum kicks in the common coordinates have instantaneous covariance rate matrix no greater than $D I$ in the positive semidefinite order, for each orientation. Cross-axis noise is allowed. With ideal harmonic transfer,
$$
 \boxed{\qquad
 \min_{\sigma=\pm1} W_\sigma\le\frac{\operatorname{tr}V}{6}
                   +\frac{2DT}{3}.\qquad} \tag{1}
$$
For an isotropic covariance $V=vI$ with $v\ge1/2$ and isotropic diffusion $DI$ equality holds for both signs. Thus this guarantee for the proposed pulses is sharp from trace and diffusion alone. The two signs denote separate possible preparations. Their states should not be pooled.

## Calculation and tolerance to nonideal pulses

For a mode with frequency $r\Omega_0$, the position row of the transfer is $(\cos\phi,r^{-1}\sin\phi)$ and the momentum row is $(-r\sin\phi,\cos\phi)$ with $\phi=r\Omega_0 t$. At the end the two phases are $3\pi/2$ and $\pi/2$. Consequently the initial contributions to the measured variables are $-P_a(0)/\sqrt3$ and $-Q_b(0)/\sqrt3$. The two candidate input contributions sum to $\operatorname{tr}V/3$, since changing the sign exchanges $a,b$. This cancels every unknown input correlation in the comparison. The preferable orientation can be selected on independent calibration shots from the smaller $\operatorname{Var}P_a+\operatorname{Var}Q_b$.

A momentum kick a time $s$ before the end enters $Q_a$ with coefficient $\sin(\Omega_a s)/\sqrt3$ and $P_b$ with coefficient $\cos(\Omega_b s)$. Integrating the squares on $[0,T]$ gives $T/6$ and $T/2$. Thus each orientation adds at most $2DT/3$. No steady-state or rotating-wave approximation was needed in the pulse.

To allow measured switching errors let $M_\sigma$ be the actual two output rows from the initial four quadratures. Suppose the operator norm difference from the ideal two rows is at most $\eta$ for both signs. Let $N$ bound the **total** additive output variance in those rows, from noise uncorrelated with the input. Then
$$
 \min_\sigma W_\sigma\le
 \operatorname{tr}V\left(1/\sqrt6+\eta\right)^2+N. \tag{2}
$$
Indeed apply the triangle inequality to $\|M_\sigma V^{1/2}\|_F$ for the sign selected from the ideal input terms. For a time-dependent pulse with known propagator $S(T,t)$ and quadrature diffusion matrix $D_4(t)$, take $N$ from the trace of the two-row projection of
$\int_0^T S(T,t)D_4(t)S(T,t)^Tdt$ onto the measured outputs. This recalibration is needed if the kick response differs from the ideal one. Initial correlations with a residual optical field would require propagation of the enlarged covariance or an additional bound on the cross term.

## Scale and calibration

For a benchmark choose $\Omega_0/(2\pi)=114$ kHz. If $n_x+n_y\le1.10$ in the two native oscillators and all ratios $\Omega_i/\Omega_0,\Omega_0/\Omega_i$ are at most $1.08$, then
$$
 \operatorname{tr}V\le1.08[2(n_x+n_y)+2]\le 1.08(4.20).
$$
This follows by rescaling each native pair of variances reciprocally. The 35 V column in [1], supplementary Tables I–II, gives central values $n_x=0.407,\ n_y=0.626$ and frequencies $121610,\ 107640$ Hz. These satisfy the input thresholds. That additional dataset involved post-selection, so the thresholds must be verified for the actual prepared ensemble.

As a proposed pulse budget take $D\le2\pi(8000)\ {\rm s}^{-1}$ in the common coordinates. Since $T<4$ microseconds, (1) then gives $W_\sigma<0.90$ for at least one sign. Equivalently a direct bound $N\le0.135$ with $\eta\le0.02$ gives a strict violation by (2), using $1/\sqrt6<0.409$. To compare conventions, the noise $2\sqrt{\Gamma_i}\,\xi_i$ of [1] acts on momentum in units with vacuum variance one. In the common units its covariance rate is $2\Gamma_i\Omega_i/\Omega_0$. The fitted central rates $\Gamma_i/(2\pi)=3250,2520$ Hz at 35 V are below the proposed budget after conversion. These are cooling-trap values. In particular an optical stiffness change could increase recoil enough to invalidate the pulse budget. A short impulse calibration and a noise measurement under the actual waveform would test (2).

For certification use independent copies of the selected output. Read the sum coordinate immediately on one set. On another, a calibrated quarter-period evolution of both local modes at common frequency $\Omega_0$ maps $P_b$ into the difference position. Bound both variances in the stated units including gain uncertainty, cross-talk and readout backaction. Independent additive readout noise can conservatively be retained. The upper confidence limit on their sum must fall below one. This final test refers to the measured post-pulse state and requires no reconstruction of input purity. Neither the required switch nor the post-pulse variance measurement has been demonstrated here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006634/)

[1] [High purity two-dimensional levitated mechanical oscillator](https://arxiv.org/pdf/2409.04863), discussion after Fig. 3, supplementary Eqs. (1)–(6), section on the additional data set and Tables I–II.

[2] [Levitated optomechanics review](https://arxiv.org/pdf/2507.20905), for cooling and recoil context.

## Prior work on this problem

The high-purity two-mode experiment reported correlations short of entanglement. No earlier solution submission for this card was located.
