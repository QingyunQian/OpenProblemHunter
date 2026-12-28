# Conditional half-step compatibility with strong relative-mode softening

With equal stiffnesses and no locking the thin-cylinder form is already known. The extension treats unequal stiffness, a locking penalty and even-parity components. Field-induced bilinear mixing is set to zero in the example.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9988#issuecomment-8116334046) points to [Chung, Bluhm and Kim, Eq. (12)](https://arxiv.org/abs/0706.2660) for the q = 1/2 unlocked form, with the spin-to-charge ratio playing the role of r up to screening.

**Answer to the compatibility question.** Both proposed singlet pairs permit the effect in a narrow annulus with appreciable nondissipative intercomponent drag. Near degeneracy of the gaps alone is insufficient. I give necessary and sufficient conditions in an explicit London model, a positive-definite field-dependent example and an additional switching prediction. The material values of the drag and locking energy are unknown. This is an existence test, not an identification of the actual pairing.

## Independent windings and a no-go limit

Use fixed crystallographic axes, not a basis transported around the hole. The two nonzero scalar amplitudes multiply the $A_{1g},B_{2g}$ basis functions or the $B_{1g},A_{2g}$ functions, respectively. In both cases the bilinear mixing transforms as $B_{2g}$ and its square is invariant. Positive second-harmonic locking favors relative phase $\pm\pi/2$. Each component phase must wind by an integer multiple of $2\pi$. There is no identification by a free spin rotation. The [previous strain mechanism](https://arxiv.org/abs/2106.00935) uses spatial texture. Here there is no prescribed variation around the loop.

Let $s$ be arclength in units of circumference, $\delta=\phi_1-\phi_2$, $v_i=\phi_i'/2\pi-f$, $f=\Phi_{\rm ext}/\Phi_0$. Neglect screening initially. Divide by the charge winding energy $E_c$. Take
\[
 \int_0^1\Big[(qv_1+(1-q)v_2)^2+\frac r4(v_1-v_2)^2+u(1+\cos2\delta)\Big]ds .
\]
Here $0<q\le1/2$ by relabeling, $r>0$, $u>0$. This is positive definite in velocities. The mixed gradient is allowed because the product of the two gauge-invariant phase currents is a tetragonal scalar. It can come from a quartic gradient term. Take other anisotropic couplings zero, an allowed specialization. The example retains $H_x^2+H_y^2$ only. Symmetry also permits $H_xH_y\operatorname{Re}(\eta_1^*\eta_2)$ because both factors transform as $B_{2g}$. Its coefficient is independently set to zero. Self-inductance represented by adding $l(f_{\rm int}-f)^2$ and using $f_{\rm int}$ in the velocities just rescales the minimized charge coefficient by $l/(1+l)$, so $r,u$ below are relative to this screened scale.

With windings $(n+m,n)$ the exact minimum is
\[
 (n+qm-f)^2+d_m,\quad
 d_m=\inf_{\delta(1)-\delta(0)=2\pi m}\int_0^1[A\delta'^2+V(\delta)]ds,
\quad A=r/(16\pi^2),\quad V=u(1+\cos2\delta).
\]
The weighted common phase can always be chosen affine. The minima satisfy $d_0=0$, $d_{-m}=d_m$ and $rm^2/4\le d_m\le rm^2/4+u$ for $m\ne0$, by Cauchy–Schwarz and a uniform twist. For $r>1/4$ all $|m|\ge2$ lose to an integer parabola. The one-turn solution is global: choose $b>0$ so $\int_0^{2\pi}\sqrt{A/(b+V)}\,d\delta=1$. The left side decreases from infinity to zero. Complete a square to obtain
\[
 d_1=2\int_0^{2\pi}\sqrt{A(b+V)}\,d\delta-b ,
\]
attained for $\delta'=\sqrt{(b+V)/A}$. Thus nonuniform relaxation, including two domain walls in the strong-lock limit, is allowed.

For $0\le f\le1/2$ the only competitors have centers $0,q$. The fractional state wins iff $f>x=(q^2+d_1)/(2q)$. Reflection gives the other half of the period. Consequently a nonzero window requires and suffices that $d_1<q(1-q)$, and its fractional width is $w=1-q-d_1/q$ if positive. With independent gradients $r=4q(1-q)$ before screening, so no such interval occurs. More generally even without the $r>1/4$ restriction the independent-gradient minimizer winds both components to the closest integer and attains zero locking penalty. Reducing the lock alone cannot beat it. Screening makes this obstruction stronger.

## Comparison and a test of the field effect

The axial moment is proportional to the selected center minus $f$. At $q=1/2$ the two steps are exactly one half, independent of the wall energy. At $q<1/2$ the predicted steps are $q,1-2q,q$, the small middle one at $f=1/2$. A bound on an unresolved central jump is therefore a bound on stiffness imbalance. A generic accidental degeneracy does not enforce exact halves.

[Jang et al.](https://arxiv.org/abs/1101.3611), Table 1, report mean fractions $0.47\pm0.03$ and $0.48\pm0.03$. Figure 2 at 0.6 K shows widening with field magnitude and no analogous split at zero. The reported direction check and the in-plane vortex threshold around 250 Oe motivate testing an isotropic law below that scale. As a constructive interpolation use $q=1/2$, $u=0.0025$,
\[
 r(H)=1.045-0.0031(\sqrt{H^2+16}-4),\qquad 0\le H\le200
\]
where $H$ is the in-plane magnitude in Oe. The rounded absolute value is analytic in squared field at zero. It is a choice of susceptibility of the relative-current channel, allowed by symmetry. It was chosen to illustrate the scale in Fig. 2B, not inferred independently from the measurements.

| H in Oe | $d_1$ | $w$ | range guaranteed by the two simple energy bounds |
|---|---|---|---|
|0|0.26375|0|0|
|80|0.20477|0.09046|0.09045–0.09546|
|140|0.15830|0.18340|0.18338–0.18840|
|200|0.11181|0.27638|0.27636–0.28137|

[Quadrature and imbalance checks](trace/check.txt) include $q=0.47,0.49$. Since $r$ stays above 0.43, all higher windings were excluded. The fields giving finite widths have strict energy margins at half flux. At fixed $q=1/2$ a measured $w>0$ actually forces
$1-2w-4u\le r\le1-2w$. Thus a measured width near 0.28 requires an order-one change from the no-drag value. This is a direct way to reject the mechanism using independent stiffness data. Analytic scalar coefficients predict even field dependence and quadratic onset of the coefficient at zero, not a cusp there.

## Transport distinction

In a weak-probe activated crossing model let each crossing contribute a signal proportional to equilibrium occupancy variance of its two branches, with slowly varying kinetic prefactor. The variance is $1/[4\cosh^2(E_c\Delta/(2k_BT))]$, with $\Delta$ the signed dimensionless branch-energy difference. It follows by normalizing the two Boltzmann weights. At equal stiffness, the low-temperature features split to $f=1/2\pm w/2$ up to thermal shifts of order $k_BT/E_c$ (there are two opposite relative twists). This can generate the split features studied in [ring transport](https://arxiv.org/abs/1710.11348). The fundamental equilibrium period remains one because $d_1>0$. Equal peak spacings require $w=1/2$ in this idealized crossing model, attainable only as the relative cost vanishes. An exact robust half-period of the entire free energy would therefore contradict this explanation. Neither absolute resistance nor current-polarity effects follow without specifying vortex kinetics. No claim is made that a uniform singlet has the spin-polarization mechanism of an equal-spin condensate.
