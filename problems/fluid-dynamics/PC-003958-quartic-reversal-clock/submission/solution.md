# Two quadratic transfers give a 9/4 residence density and a 3/4 spectrum

PC-3958 · [Origin of power-law residence times in a reversing quasi-two-dimensional circulation](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A two-step sideband coupling in damped two-dimensional flow produces random forcing of the circulation proportional to the square of a slow mode. Its diffusion clock is quartic. In a stationary reduction with slow refresh this gives a residence density of exponent 9/4 and a sign spectrum of exponent 3/4 in a controlled intermediate window, without postulating a renewal power law.

An explicit reduced mechanism for the reported powers. Dominance of this pathway over leakage through other modes has not been established in the apparatus, and requires conditional mode statistics.

A dynamical origin of the measured inter-reversal exponent, including the distinction between slow mode values at ordinary times and at sign changes, with damping and a finite observation band.

## A route from flow coupling to a clock

The liquid-metal sign record discussed around Fig. 5 of Hérault et al. has a roughly 2–20 s scaling range with density exponent about 2.25. Here is a pathway giving this exponent without choosing a distribution of waiting times.

For concreteness use streamfunction sine modes in a square with free-slip walls. Let $G$ be a signed, slowly varying $(1,2)$ mode. A fast fluctuation with index $(3,5)$ interacts with $G$ to feed $(2,3)$, which interacts with $G$ to feed the circulation $(1,1)$. These difference couplings are nonzero. In the symmetrized vorticity Jacobian each has a factor proportional to the planar cross product times the difference of squared wave numbers, both nonzero for both pairs. This example specifies a pathway in a broadband bath, not the assertion that the magnets directly force $(3,5)$.

Let $F$ be the centered fast fluctuation and damp the intermediate mode at rate $\mu>0$. At frozen $G$ its driven part is $cG\int_0^\infty e^{-\mu s}F(t-s)\,ds$. Hence its contribution to circulation acceleration is a centered fast process times $G^2$. The zero-frequency noise intensity is proportional to $G^4 S_F(0)/\mu^2$ by linear filtering. This requires no symmetry preference for either polarity. It requires dominance of this route in the slow switching channel, including suppression of more direct random torques.

Use diffusion across a fixed phase or amplitude interval as the switching clock. For example pure diffusion of diffusivity $D_0G^4$ on $[0,h]$ with reflecting zero and absorbing $h$, initialized with the normalized first eigenfunction $\cos(\pi x/(2h))$, has exponential survival with rate $aG^4$, $a=D_0\pi^2/(4h^2)$. Reinject that density on changing sign. Time-dependent $G$ simply time-changes this generator. Thus the conditional sign-flip intensity is $\lambda=aG^4$ irrespective of recent sign history. This is a closure for phase exploration, not activated escape across a fixed energetic barrier.

## No reset of the slow mode at a reversal

Let the slow coordinate have a bounded continuous density $g$ positive at zero and finite eighth moment. Redraw it independently at Poisson rate $r$, independently of the sign process. The stationary law at flips is $\lambda g/\bar\lambda$, $\bar\lambda=\mathbb E\lambda$, by counting flips per unit time. For any $j\ge0$ needed below,
$$
 L_j(t)=\mathbb E[\lambda^j e^{-t\lambda}]
 \sim \frac{g(0)\Gamma(j+1/4)}{2a^{1/4}} t^{-j-1/4}
$$
by rescaling $G$ and dominated convergence. With no refresh during a residence the contribution to its density is $e^{-rt}L_2(t)/\bar\lambda$, of exponent $9/4$. Drawing $G$ newly at every flip would incorrectly give $5/4$.

The approximation is controlled. With time nondimensionalized by a fixed typical switching time, the other contributions sum to
$$
 \frac{e^{-rt}}{\bar\lambda}
 \sum_{n\ge1}r^n (L_1*L_0^{*(n-1)}*L_1)(t).
$$
This follows by conditioning on the ordered refresh times. For $n=1$ splitting at the midpoint gives $O(r t^{-5/4})$ since $L_1$ is integrable. For $n\ge2$, $\int L_1=1$ and $L_0\le1$ give a sum bounded by $r^2 e^{rt}$. Thus $t\to\infty$, $r^2t^{9/4}\to0$ suffices. An independent background rate $\lambda_0$ in the frozen law replaces $L_2$ by $e^{-\lambda_0t}(L_2+2\lambda_0 L_1+\lambda_0^2L_0)$ and changes the normalization. This gives a second cutoff.

## Sign spectrum and experimental discriminator

For random time origin the sign autocorrelation is $\mathbb E\exp(-2\int_0^t\lambda(s)ds)$. Its Laplace transform at $z$ is $H/(1-rH)$ with $H=\mathbb E[(z+r+2\lambda)^{-1}]$ by the first refresh decomposition. At $z=i\omega$, $\omega\downarrow0$, $r/\omega\to0$, substitution $G=(\omega/(2a))^{1/4}y$ gives $H\sim g(0)(2a)^{-1/4}\omega^{-3/4}\int_{\mathbb R}(i+y^4)^{-1}dy$. The real part is positive and $rH=o(1)$. The spectrum therefore has exponent $3/4$ despite correlation between successive residence times.

Test for two successive nonzero couplings, conditional low-frequency torque power proportional to $G^4$, and suppression of the density at flips near zero by four powers compared with the ordinary-time histogram. A single coupling with quadratic intensity would give $5/2$, two independent slow coordinates in a radial quartic rate would also give $5/2$, and a dominant direct noise floor would truncate the range. These comparisons distinguish the mechanism from a fit to the sign spectrum alone.

## Verification

The field at a random time and at an event must be sampled differently. The no-refresh, one-refresh and multiple-refresh terms are bounded separately. The exponent sum is three without assuming independent residences.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-3958](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

- [Liquid-metal residence data, Section 3 and Fig. 5](https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf)
- [Review of large-scale reversals](https://arxiv.org/pdf/2609.28173)
