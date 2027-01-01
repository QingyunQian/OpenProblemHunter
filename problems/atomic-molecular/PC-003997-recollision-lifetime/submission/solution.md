# PC-3997 · Coherent return can exactly mimic a longer dark sticking time at every chopping frequency

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Inferring the dense-regime RbCs collision-complex lifetime from chopped-trap data](https://openrsi.foundation/openrsi-physics/commons/p/PC-003997/)

**Partial result**

With a prompt coherent return, the intrinsic width is multiplied by a Poisson kernel. In the random-capture-phase regime identical loaded widths give identical chopping curves even at finite optical loss. The nominal 0.253 ms and 0.53 ms scales can be reconciled by a return amplitude of at least 277/783 (about 0.354) in this model. I give a detuning test for the alternative to an increased state count.

This is a compatibility and identifiability result. I have not fitted a thermal multiresonance scattering model to the raw molecular counts. The inferred bound is conditional on the single-pole, negligible-delay model and on identifying the measured rate parameter with its loaded lifetime.

## A pole with an external reflector

Let a short-range complex amplitude have one bare open-channel rate $\gamma$ and irreversible optical removal rate $\ell(t)$. In a frame at the bare resonance use the flux-normalized equations
$$
\dot a=-(\gamma+\ell)a/2+\sqrt\gamma\,b_{\rm in},\qquad
b_{\rm out}=b_{\rm in}-\sqrt\gamma\,a .
$$
They obey $d|a|^2/dt=|b_{\rm in}|^2-|b_{\rm out}|^2-\ell|a|^2$. Place a passive prompt reflector with amplitude $z=r e^{i\phi}$, $r<1$. For decay after a capture, $b_{\rm in}=z b_{\rm out}$. The missing flux escapes. Substitution gives
$$
\dot a=-\tfrac12[\ell+\gamma(1+z)/(1-z)]a,\qquad
\Gamma=\gamma\frac{1-r^2}{1-2r\cos\phi+r^2},\quad
\delta\omega=\frac{\gamma r\sin\phi}{1-2r\cos\phi+r^2}.
$$
A single visit has population time $\tau_0=1/\gamma$. The observed dark pole has $\tau=1/\Gamma$, ranging from $\tau_0(1-r)/(1+r)$ to $\tau_0(1+r)/(1-r)$. A unit-modulus reflector is excluded. The return transit time and the variation of $z$ across the pole must be negligible. The formula adds amplitudes before squaring, not an incoherent geometric count of visits.

## From captures to a chopping curve

For independent captures, uniform in modulation phase, let $P(t)$ be the probability of eventual optical removal from a capture at phase $t$. For any interval of remaining duration $s$ at constant light rate $\ell_i$,
$$
P(t)=d_i(1-e^{-k_i s})+e^{-k_i s}P(t+s),
\quad k_i=\Gamma+\ell_i,\quad d_i=\ell_i/k_i .
$$
This is the branching integral of the decaying pole. For dark and bright times $D,B$, set $a_D=e^{-\Gamma D}$ and $a_B=e^{-(\Gamma+\ell)B}$. At the start of bright, $P_B=d_B(1-a_B)/(1-a_Ba_D)$, and at the start of dark $P_D=a_D P_B$. Thus
$$
\bar P=\frac{P_B(1-a_D)/\Gamma+d_B B+
(P_D-d_B)(1-a_B)/(\Gamma+\ell)}{D+B}.
$$
The continuous-light control gives $P_{\rm cw}=d_B$ for equal bright intensity. In the black-pulse limit $\bar P=[B+\tau(1-e^{-D/\tau})]/(B+D)$. For the 25 percent duty of [Gregory et al., Fig. 3](https://arxiv.org/abs/2002.04431), take $D=3/(4f)$ and $B=1/(4f)$. This approaches one at fast chopping and one quarter at slow chopping. At 1.5 kHz the two nominal times give respectively
$$
\tfrac14+\tfrac32(0.253)(1-e^{-0.5/0.253}),\quad
\tfrac14+\tfrac32(0.53)(1-e^{-0.5/0.53})
$$
with times in ms. These are loss probabilities per captured complex. With a constant effective volume and dilute two-body depletion $\dot N=-K\bar P N^2$ (capture and stoichiometric factors in $K$), the measured fractional excess after hold $t_h$ is
$$
\frac{1+KN_0t_hP_{\rm cw}}{1+KN_0t_h\bar P}-1 .
$$
This last step assumes slow depletion compared to chopping and complex turnover. Prompt reflection can also change the capture coefficient. It must be calibrated independently or profiled as a nuisance.

## What the published time tests

The original rate fit reports $0.53\pm0.06$ ms and a separate density systematic of $\pm0.11$ ms. The cited spin-free statistical estimate is 0.253 ms. With that bare time the central ratio requires
$$
r\ge\frac{0.53-0.253}{0.53+0.253}=\frac{277}{783},
$$
attained at $\phi=\pi$, corresponding to about 12.5 percent returned **power**. More generally any chosen ratio $R=\tau/\tau_0$ fixes $\cos\phi=[1+r^2-R(1-r^2)]/(2r)$ when $r>0$. For a conservative sensitivity exercise replacing 0.53 by 0.36 or 0.70 gives minimum amplitudes $107/613$ and $447/953$ respectively. This uses linear error endpoints, not a confidence interval.

A statistical state-density multiplier $s$ at fixed channel number multiplies the bare RRKM time by $s$. The entire curve then depends on $s,\phi,r$ through $s(1-2r\cos\phi+r^2)/(1-r^2)$ at fixed capture coefficient. Thus the unreflected density-only interpretation needs $s=530/253$, whereas the prompt-return interpretation allows $s=1$. This explicitly demonstrates the degeneracy, including the finite-light formula. Extra spin-dependent exit channels would change the bare rate as well.

A useful discriminant is to tune the return phase at fixed short-range spectrum and measure both linewidth and line shift. The complex number $(\Gamma+2i\delta\omega)/\gamma$ traces a circle of center $(1+r^2)/(1-r^2)$ and radius $2r/(1-r^2)$, so the extreme widths multiply to $\gamma^2$. Resolving this requires a controlled phase sweep rather than more chopping frequencies alone. Thermal averaging at 2.2 microkelvin, many overlapping poles and nonuniform formation phases can destroy this circle. Establishing the physical lifetime needs those inputs.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003997/)

- [Modulated RbCs data and systematics](https://arxiv.org/abs/2002.04431)
- [Statistical model limitations](https://arxiv.org/abs/2604.12063)
- [Coherent scattering and reflection](https://arxiv.org/abs/2610.41075)
