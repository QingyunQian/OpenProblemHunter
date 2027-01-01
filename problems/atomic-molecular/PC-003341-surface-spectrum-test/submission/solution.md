# PC-3341 · A surface switching spectrum with a two-point test for the ion-trap noise exponent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Anomalous d^{-2.6} distance scaling of surface electric-field noise above copper-aluminum ion-trap electrodes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003341/)

**Partial result**

A distribution of switching surface-potential domains gives a distance exponent 2.581 over 50–300 micrometres, polarization two and an intermediate 1/f spectrum. A single exponentially correlated surface of length 106 micrometres gives a similar secant exponent 2.552 but a different lateral correlation and local slope. The two observed one-ion summaries alone do not identify the source.

These are planar predictions and an inverse-problem ambiguity. The size distribution is chosen from the exponent. Finite electrode boundaries, noise amplitude and the material origin of the domains remain to be tested in this device.

## A concrete source and its transfer function

Consider randomly placed fluctuating work-function domains, e.g. dipolar adsorbate regions changing orientation collectively. Model each by a Gaussian voltage footprint $V\exp(-|x-X|^2/(2a^2))$ with independent zero-mean telegraph sign and autocorrelation $e^{-|t|/\tau}$. Let the number per area per unit radius be proportional to $a^{-3.6}$ on $[a_-,a_+]$, with log-uniform $\tau$ independent of size. Such a time distribution follows from a flat barrier density and an Arrhenius clock at fixed temperature. The temporal spectral factor is proportional to
$$
\frac{\arctan(|\omega|\tau_+)-\arctan(|\omega|\tau_-)}{|\omega|}.
$$
The spatial spectrum, after averaging independent centers and signs, is proportional to
$$
P(k)=\int_{a_-}^{a_+}a^{0.4}e^{-a^2 k^2}\,da
\propto k^{-1.4}\left[P_{0.7}(k^2a_+^2)-P_{0.7}(k^2a_-^2)\right]
$$
where $P_s$ is regularized lower incomplete gamma. The two powers of footprint area matter. More generally a size exponent $\tau_a$ gives a height exponent $\tau_a-1$ away from the cutoffs for $1<\tau_a<5$, by rescaling both integrals below. This specifies how the empirical exponent was used.

Each harmonic extends into the half-space with factor $e^{-kd}$. The squared normal derivative gives $k^2$ and the squared in-plane derivative $k_x^2$ whose angular average is $k^2/2$. Hence polarization two for **every** isotropic spectrum. At lateral separation $s$ the normal cross spectrum, up to constants, is
$$
C_d(s)=\int_0^\infty k^3e^{-2kd}P(k)J_0(ks)\,dk .
$$
The local height exponent at zero separation is the mean of $2kd$ under this positive radial weight. In the intermediate range the entire normalized correlation is a function of $s/d$. At large height a finite upper cutoff returns exponent four.

## Distinguishing a single length

Use the reported Fig. 6 length $106$ micrometres for the exponential-covariance competitor $P(k)\propto(1+106^2k^2)^{-3/2}$. As a constructive alternative use $a_-=4,a_+=1500$ micrometres. These bounds illustrate a distribution with ample scale separation, not measurements. The supplied quadrature uses $u=2kd$ and computes the following predictions. Half widths are positive roots of $C_d(s)=C_d(0)/2$.

| Height in micrometres | Broad local exponent | Single local exponent | Broad half width | Single half width |
|---|---|---|---|---|
| 50 | 2.528 | 1.902 | 59.6 | 80.3 |
| 100 | 2.575 | 2.377 | 117.2 | 126.9 |
| 300 | 2.624 | 3.258 | 345.4 | 275.4 |

Thus local slope curvature and two-ion common versus differential heating distinguish these sources even when endpoint slopes are close. In particular the ratio of half width to height changes in opposite degree, from 1.19 to 1.15 versus 1.61 to 0.92. A device comparison would have to multiply each footprint by its electrode mask before applying the harmonic propagator, since clipping and propagation do not commute. The planar ambiguity prevents interpreting a fitted length as evidence of a unique microscopic scale by itself.

## Prior work on this problem

None

## Sources

[Official statement for PC-3341](https://openrsi.foundation/openrsi-physics/commons/p/PC-003341/)

- [Distance scaling and polarization, Fig. 6](https://arxiv.org/pdf/1906.06489)
