# PC-3209 · A beat-drift test and a sharp fastness bound on fallback braking in RCW 103

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spin and possible fallback braking of 1E 161348–5055 in RCW 103](https://openrsi.foundation/openrsi-physics/commons/p/PC-003209/)

**Partial result**

The proposed 1.01 s clock with constant fractional beat splitting predicts a 6.67 h period derivative of 2.61×10⁻⁸, exceeding the published Swift limit by a factor of 16. For the alternative slow spin, a pointwise torque bound over arbitrary mass-supply histories is saturated at fastness two, with a constructed finite-duration propeller reaching the measured period in 2000 years including the detached epoch.

Conditional tests of two timing interpretations. A varying beat splitting can evade the first test. The inverse disk history requires supply, coupling and shutoff assumptions and is not a self-consistent fallback formation calculation.

## A drift test independent of demodulation amplitude

Use $T=24030.42$ s and the Swift three-sigma limit $|\dot T|<1.6\,10^{-9}$ reported by Esposito et al. Take the alternative fast clock $S\simeq1.01$ s and the fitted secular slope $\dot S=1.097\,10^{-12}$ in arXiv:2601.11917. Write $q=S/T$, the magnitude of the fractional frequency splitting. This definition also covers a small-deformation free-precession interpretation where $q$ is approximately the magnitude of ellipticity times a wobble cosine.

Then $\dot T/T=\dot S/S-\dot q/q$. A rigid clock ratio predicts $\dot T=2.61\,10^{-8}$. For the two timings to coexist with smooth secular evolution through the Swift observations,
$$
 3.217\,10^{-5}<d\log q/d{\rm yr}<3.638\,10^{-5}
$$
at central fast-clock parameters (rounded outwards). This is a constraint on an evolving distortion or wobble, independent of the pulse lag amplitude. It assumes that the slow modulation actually tracks beat phase and that the long-baseline fast slope applies over the shorter monitoring window.

## A time-optimal propeller benchmark

Assume a Newtonian magnetosphere radius $r=\xi(\mu^4/(2GM\dot M^2))^{1/7}$ and torque $I\dot\Omega=-\dot M r^2(\Omega-\Omega_K)$, $\mu=B_p R^3/2$. Here the disk prescription is an assumption. For any time dependence of the supply with fastness $f=\Omega/\Omega_K>1$, substitution gives
$$
 \dot P_{\rm disk}=\frac{2\pi\mu^2\xi^{7/2}}{\sqrt2 I GM}\frac{f-1}{f^2}\le a=\frac{2\pi\mu^2\xi^{7/2}}{4\sqrt2 I GM}.
$$
Equality requires $f=2$ by $(f-2)^2\ge0$. This upper envelope persists under arbitrary switching off of the disk. It is compatible with unbinding initially Keplerian material since corotation at $f=2$ exceeds escape speed. A positive orthogonal vacuum dipole term $b/P$ with $b=8\pi^2\mu^2/(3Ic^3)$ leaves the maximizer unchanged. Hence the minimum possible elapsed time from $P_i$ to $P$ is at least
$$
 (P-P_i)/a-(b/a^2)\log[(aP+b)/(aP_i+b)] .
$$

Take $I=10^{45}$ cgs, $1.4$ solar masses, $R=10$ km, $B_p=10^{15}$ G, $\xi=.7$, $P_i=1$ s. Set $r=(GM P^2/\pi^2)^{1/3}$ and invert the magnetosphere law to prescribe $\dot M\propto P^{-7/3}$. This follows the envelope exactly, with $a=4.289\,10^{-7}$. At $P_*=24030.419928$ s disperse the disk completely, leaving $P^2=P_*^2+2b\Delta t$. The switch was solved for the target at age 2000 years, not independently predicted. The active time is 1775.43 years and integrated throughput is $1.066\,10^{-5}$ solar masses. The radius grows from $2.66\,10^8$ to $2.22\,10^{11}$ cm while the light-cylinder fraction decreases from .0558. The inflow falls from $1.21\,10^{22}$ to $7.27\,10^{11}$ g/s. The detached derivative is $1.02\,10^{-14}$. Continuing the same fastness-two torque to the present would fail the timing limit by over two orders of magnitude. A present disk still exerting that torque intermittently could occupy at most about .0037 of the timing baseline if there is no compensating torque.

The final state has no luminous disk by construction. The extreme early inflow, angular momentum needed to feed large radii, ability of a cold late disk to couple and timing of dispersal remain physical requirements. This is a best-case torque bound and its kinematic saturator.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003209/)

[Swift monitoring](https://academic.oup.com/mnras/article/418/1/170/957024), [fast-clock hypothesis](https://arxiv.org/pdf/2601.11917), [fallback context](https://arxiv.org/pdf/1906.07857).
