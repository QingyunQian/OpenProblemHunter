# PC-3958 · A quartic stochastic clock for a 9/4 residence density and the drift obstruction to deriving it

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of power-law residence times in a reversing quasi-two-dimensional circulation](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

**Partial result**

A two-stage triad produces quartic open-loop noise power and a destabilizing drift of order G². The reversal intensity λ=aG⁴ is a separate stochastic closure. Under that postulate, event weighting and a slowly refreshed environment give a 9/4 density exponent and a 3/4 sign-spectrum exponent in controlled joint limits.

Separate a candidate torque pathway from the additional assumptions needed to explain the residence-time and spectral powers.

No cancellation of drift in the actual circulation mode has been established. The mechanism generating a drift-free coordinate in the experiment remains open.

## A two-step noise pathway and its deterministic feedback

The liquid-metal sign record discussed around Fig. 5 of Hérault et al. has a roughly 2–20 s scaling range with density exponent about 2.25. The following calculation separates the power of a random torque from the additional stochastic hypothesis needed for residence statistics.

For concreteness use streamfunction sine modes in a square with free-slip walls. Let $G$ be a signed, slowly varying $(1,2)$ mode. A fast fluctuation with index $(3,5)$ interacts with $G$ to feed $(2,3)$, which interacts with $G$ to feed the circulation $(1,1)$. These difference couplings are nonzero. In the symmetrized vorticity Jacobian each has a factor proportional to the planar cross product times the difference of squared wave numbers, both nonzero for both pairs. This example specifies a pathway in a broadband bath, not the assertion that the magnets directly force $(3,5)$.

Write $X,Z,F$ for the $(1,1),(2,3),(3,5)$ streamfunction coefficients. Use unnormalized products of sines on $[0,\pi]^2$, velocity $(-\psi_y,\psi_x)$ and $J(f,g)=f_x g_y-f_y g_x$. In $\partial_t\Delta\psi+J(\psi,\Delta\psi)$ the contribution to $\dot\psi_c$ from the unordered pair $a,b$ after solving for the time derivative is
$$
\frac{|a|^2-|b|^2}{|c|^2}\,
 \frac{\langle \phi_c,J(\phi_a,\phi_b)\rangle}{\|\phi_c\|^2}\psi_a\psi_b .
$$
For $G,X\to Z$, $G,Z\to X$ and $G,F\to Z$ the three projections before the wavenumber factors are $-1/4,1/4,1/4$. Retaining these terms gives
$$
\dot Z=-\mu Z-3G X/52-29G F/52,\qquad
\dot X=-\gamma X-G Z+\cdots .
$$
The dots denote other torque or drift terms. At frozen $G$ the contribution from $Z$ to $\dot X$ after transients is
$$
\frac{G^2}{52}\int_0^\infty e^{-\mu u}
[3X(t-u)+29 F(t-u)]\,du .
$$
If $X$ varies slowly compared with $\mu^{-1}$ this adds positive drift $3G^2 X/(52\mu)$. Even without that approximation the coupled linear characteristic equation is $(s+\mu)(s+\gamma)=3G^2/52$. For a prescribed centered fast bath $F$ the additive torque from the second term has zero-frequency spectral power $(29/52)^2G^4 S_F(0)/\mu^2$. This is an open-loop torque calculation.

Across an interval of size $h$, an effective diffusivity $D_0G^4$ gives a drift-to-diffusion ratio of order $h^2|3G^2/(52\mu)-\gamma|/(D_0G^4)$. Even at zero drag this diverges like $G^{-2}$. Fixed positive drag gives $G^{-4}$ and an independent bistable drift is also consequential. Sign symmetry permits odd drift. It does not cancel it. Thus the slow-bath calculation alone cannot justify a quartic reversal intensity in the small-$G$ tail.

## Postulated stochastic clock

As a separate closure, assume an effective switching coordinate for which residual drift and other random channels are negligible in the explored range. This could be tested by requiring $h\sup|b_{\rm eff}|\ll D_0G^4$ for its conditional drift and negligible background diffusivity compared with $D_0G^4$. The displayed triad does not establish such a coordinate. Use diffusion across a fixed phase or amplitude interval as the switching clock. For example pure diffusion of diffusivity $D_0G^4$ on $[0,h]$ with reflecting zero and absorbing $h$, initialized with the normalized first eigenfunction $(\pi/(2h))\cos(\pi x/(2h))$, has exponential survival with rate $aG^4$, $a=D_0\pi^2/(4h^2)$. Reinject that density on changing sign. Time-dependent $G$ simply time-changes this generator. Thus the conditional sign-flip intensity is $\lambda=aG^4$ irrespective of recent sign history. This is a closure for phase exploration, not activated escape across a fixed energetic barrier.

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

Test separately for suppression of conditional drift, two successive nonzero couplings, conditional low-frequency torque power proportional to $G^4$, and suppression of the density at flips near zero by four powers compared with the ordinary-time histogram. A single coupling with quadratic intensity would give $5/2$, two independent slow coordinates in a radial quartic rate would also give $5/2$, and a dominant direct noise floor would truncate the range. These comparisons distinguish the mechanism from a fit to the sign spectrum alone.

## Verification

NumPy and SciPy. Direct trigonometric projection recovers all three signed coefficients. A separate Gaussian-environment quadrature checks the two different powers associated with ordinary-time and flip sampling.

Run from this directory.

```sh
python3 drift.py
```

## Sources

[Official statement for PC-3958](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

- [Liquid-metal residence data, Section 3 and Fig. 5](https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf)
- [Review of large-scale reversals](https://arxiv.org/pdf/2609.28173)
