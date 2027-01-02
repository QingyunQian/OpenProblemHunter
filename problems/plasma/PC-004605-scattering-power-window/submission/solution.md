# A field-window obstruction for self-acceleration at gyro-rate scattering

PC-4605 · [Self-acceleration of the fluctuation dynamo in weakly collisional plasmas at asymptotic scale separation](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For a local Braginskii closure I bound rms-field growth by parallel heating and the fifth field moment, with no independence assumption. In the two-sided marginal ordering a fixed-flux viscous cutoff tracking the stretching rate can span at most (C/c)^(1/5) in field for explicit closure constants. Marginal stress at that cutoff also makes magnetic tension comparable to the supposed viscous stress.

Conditional obstruction to a specific acceleration mechanism. It leaves open rate selection when marginality is only one-sided, kinetic transport is nonlocal, or stretching is subdominant in the power budget.

Test the self-consistency of a faster viscous-eddy mechanism when both the marginality ordering and a gyrofrequency ceiling are imposed. Distinguish volume strain from the logarithmic rms-field growth observable.

## A bound that includes intermittency

Use incompressible constant-density units with $B$ in velocity units, $b=|B|$, $S=\hat B\hat B:\nabla u$, $\Omega_i=\omega b$, and fixed thermal velocity $v_i$. Denote space and realization average by brackets. Assume local parallel kinematic viscosity $\nu_\parallel=c_\nu v_i^2/\nu_{\rm sc}$ with $\nu_{\rm sc}\le c_\Omega\omega b$. Define the corresponding irreversible power per mass $P_\parallel=3\langle\nu_\parallel S^2\rangle$. The induction equation on a periodic domain gives
$$
 \frac{d\log B_{\rm rms}}{dt}
 =\frac{\langle b^2 S\rangle-\eta\langle|\nabla B|^2\rangle}{\langle b^2\rangle}
 \le \sqrt{\frac{c_\Omega\omega P_\parallel}{3c_\nu v_i^2}}\,
 \frac{\langle b^5\rangle^{1/2}}{\langle b^2\rangle}.
$$
This is weighted Cauchy–Schwarz with factors $\sqrt{\nu_\parallel}S$ and $b^2/\sqrt{\nu_\parallel}$. Nulls carry zero magnetic weight. With bounded normalized fifth moment and power the envelope grows only as $B_{\rm rms}^{1/2}$. In particular, if positive growth tracks a two-sided ordering $\gamma\asymp\Omega_{\rm rms}/\beta_{\rm rms}\asymp \omega B_{\rm rms}^3/v_i^2$, then
$$
 P_\parallel \frac{\langle b^5\rangle}{B_{\rm rms}^5}
 \ \gtrsim\ \frac{\omega B_{\rm rms}^5}{v_i^2}.
$$
A drop in alignment efficiency can invalidate the identification of $\gamma$ with a typical positive $S$. No derivative of an upper envelope bounds the derivative of the actual rate.

## Test of the proposed viscous-eddy feedback

At representative field $B>0$, put $\beta_i=c_\beta v_i^2/B^2$. Assume $a\le S\beta_i/(\omega B)\le A$ with fixed positive constants for the characteristic stretching rate. A scattering-only marginality closure requires $\nu_{\rm sc}\gtrsim S\beta_i$, so with the ceiling write $l\omega B\le\nu_{\rm sc}\le h\omega B$. Thus $\nu_\parallel\asymp B^{-1}$. Suppose in addition the cutoff controls stretching and carries a fixed-order share of injection $\epsilon$, quantified by $d\epsilon\le\nu_\parallel S^2\le D\epsilon$. Substitution yields
$$
 c=\frac{d l c_\beta^2}{c_\nu A^2}
 \ \le\ \frac{\omega B^5}{\epsilon v_i^2}\ \le\
 \frac{D h c_\beta^2}{c_\nu a^2}=C .
$$
Consequently $B_{\max}/B_{\min}\le(C/c)^{1/5}$, independently of the available gyro-to-outer scale separation. In terms of the equivalent strain bounds $c'=\sqrt c,C'=\sqrt C$ this is $(C'/c')^{2/5}$. Widening scale separation moves the window. It does not widen it for fixed comparison constants.

Inside a Kolmogorov cutoff model the transfer rate grows as $B^{1/2}$ and the cutoff scale decreases as $B^{-3/4}$, since $S_\nu=(\epsilon/\nu_\parallel)^{1/2}$ and $\ell_\nu=(\nu_\parallel^3/\epsilon)^{1/4}$. But $S_\nu\beta_i/\Omega_i$ then falls as $B^{-5/2}$. Above the window scattering at the ceiling overregulates anisotropy. If instead scattering tracks $S_\nu\beta_i$ exactly, substituting it back gives $S_\nu\asymp\epsilon/B^2$, $\nu_{\rm sc}\propto B^{-4}$ and $\nu_\parallel\propto B^4$. In that alternative the marginal stress per density is order $B^2$ and $u_{\ell_\nu}^2\asymp\epsilon/S_\nu\asymp B^2$. Outer weakness $M^2\beta_i\gg1$ does not justify neglecting local magnetic feedback there. These tests discriminate two closures that share marginality at a crossover but have opposite rate slopes.

## Verification

The same integration works instantaneously before ensemble averaging if the rms field is defined spatially. The window assumes a lower bound on parallel dissipation as well as an upper bound. The general fifth-moment inequality needs no cutoff assumption.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-4605](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/)

- [Rincon, Dynamo theories, weakly collisional regime](https://arxiv.org/pdf/1903.07829)
- [Earlier kinetic and explosive-growth closures](https://arxiv.org/abs/1912.11072)
