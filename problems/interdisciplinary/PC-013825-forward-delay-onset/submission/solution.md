# PC-13825 · A ten-sample forward-scattering prediction and exclusion test for P-onset slopes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the steep travel-time decay of P-wave acceleration onset](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

**Partial result**

With 3 km Gaussian correlation length, 6 km/s and effective f/Q of 0.01 per second, 2–3% rms heterogeneity gives 5–20 s log slopes of −2.36 to −3.84. The local slopes curve strongly. At f/Q of 0.05 per second and T of 20 s even zero forward scattering is too steep for a local slope of −4 in the model. I give path and window tests distinguishing these mechanisms.

Conditional predictions for a high-frequency forward-diffusion envelope with a step in source power and stable post-selection amplitude statistics. The rms values are model inputs or inversions. No reanalysis of Japanese records or inference of their actual heterogeneity is claimed.

## Mechanism and assumptions

A long path can lose much of its early amplitude without losing that energy to heat. A ray arriving after a forward deflection has a longer path. Its energy may miss the ten-sample window even if the ray reaches the station. I compute a quantitative version with the point-source geometry retained. This model can match the scale of the reported decline, but it also gives substantial curvature and excludes some plausible combinations of assumptions.

Let $v$ be the reference speed, $L=vT$ and $T$ the direct travel time after correcting common time shifts. Take a weak fractional slowness field with covariance $\epsilon^2 e^{-r^2/a^2}$. In the high-frequency, many-correlation-length, small-angle approximation replace each transverse ray gradient along the path by white noise of variance per length
$$q=\int_\mathbb R \frac{2\epsilon^2}{a^2}e^{-z^2/a^2}dz=2\sqrt\pi\,\epsilon^2/a.$$
The integrand is minus the second transverse derivative of the covariance on the axis. This is a smooth-spectrum model. A rough spectrum would require a scale cutoff or wave calculation before identifying $q$. Conditions include wavelength small compared with $a$, $a\ll L$, and $qL\ll 1$ in the sense of the angular expansion. Retain only the P component, ignore backscatter and polarization conversion, take intrinsic **amplitude** decay $e^{-\pi fT/Q}$ at an effective frequency and neglect attenuation differences across the small delays. Treat the slowly varying radiation and site factors separately.

## Point-receiver delay law

Launch with locally constant density in the two initial angles. For either transverse component the angle at distance $z$ is the launch angle plus $\sqrt q W(z)$ for Brownian motion $W$. Zero transverse displacement at the receiver fixes the launch angle to $-\sqrt q\,\bar W$, with $\bar W=L^{-1}\int_0^L W$. Integrating over launch angles costs $L^{-2}$ in intensity, independent of the Brownian paths. Thus the two Brownian motions remain independent. The excess delay is
$$D=\frac{q}{2v}\sum_{j=1}^2\int_0^L(W_j-\bar W_j)^2 dz.$$
This subtracts the mean angle, without imposing a final angle. Project on the normalized cosine modes $n\ge1$ on $[0,L]$. Integration by parts against Brownian motion gives independent Gaussian coefficients of variance $L^2/(\pi n)^2$ by sine orthogonality. Hence for $\beta=qL^2/v=qvT^2$,
$$\mathbb E e^{-sD}=\prod_{n=1}^{\infty}(1+s\beta/(\pi n)^2)^{-1}
=\frac{\sqrt{s\beta}}{\sinh\sqrt{s\beta}},\qquad \mathbb E D=\beta/6.$$
Write $\Pr(D\le u)=F(\beta/u)$ for $u>0$. Two convenient series are
$$F(x)=2\sqrt{x/\pi}\sum_{m\ge0}e^{-(2m+1)^2x/4}
=1+2\sum_{n\ge1}(-1)^n e^{-\pi^2n^2/x}.$$
The first follows by expanding the inverse hyperbolic sine as a geometric series in exponentials in the CDF transform $\mathbb E e^{-sD}/s$ and inverting $e^{-c\sqrt{s}}/\sqrt{s}$. The second is Poisson summation on the half-integer lattice. Take $F(0)=1$.

## From intensity to the measured quantity

For an initially constant source acceleration power switched on at zero, incoherent convolution with the delay law gives power proportional to $F$. I use a shape-preserving envelope model in which the absolute samples are proportional to its square root with a common positive random amplitude $A$ per record. This is a closure for the median calculation, stronger than specifying a mean-square envelope. Let the median of $\log A$ be independent of $T$ **among accepted paths in a given class**. With $t_i=i/100$ seconds for $0\le i<10$, as in Eq. (2), and a constant pick offset $\ell$ positive for late picks, the prediction is
$$
B=\frac{A e^{-\pi fT/Q}}{T}
\frac{\sum_{i:t_i+\ell>0}t_i\sqrt{F(x_i)}}{\sum_i t_i^2},
\qquad x_i=\beta/(t_i+\ell).
$$
Use $T$ as the reference abscissa. A shift in the pick also changes the reported travel time to $T+\ell$, giving a factor $(T+\ell)/T$ in a local log slope if plotted against that value. The slope magnitude of the conditional median of log $B$ versus log $T$, at fixed path parameters, is
$$
p=1+\pi fT/Q-
\frac{\sum_i t_i x_i F'(x_i)/\sqrt{F(x_i)}}{\sum_i t_i\sqrt{F(x_i)}}.
$$
Here the sums use the same active indices. Since $F$ decreases, $p\ge1+\pi fT/Q$. This exclusion is independent of the Gaussian strength within this family. The fixed-$q$ derivative uses $d\log\beta/d\log T=2$. If a family of paths instead has effective $\beta(T)$ in the same scaled shape, multiply the final fraction by $\frac12 d\log\beta/d\log T$. A depth-dependent diffusion profile need not have this same shape.

## Numerical implications and a way to reject the model

Use $a=3$ km, $v=6$ km/s, zero pick offset and $f/Q=0.01$ per second. The inputs illustrate weaker intrinsic attenuation than the paper's illustrative upper-envelope attenuation range. The following are local slope **magnitudes**.

| T in seconds | 1% rms | 2% rms | 3% rms |
|---:|---:|---:|---:|
|5|1.158|1.209|1.423|
|10|1.366|2.002|3.192|
|15|1.737|3.349|5.771|
|20|2.316|5.037|9.117|

At 10 seconds a local magnitude of three needs about 2.86% rms in this example. At 20 seconds it needs about 1.31%. These are inversions on different fixed-property paths. They should not be pasted together into one varying-strength path without the derivative correction. The secant magnitude from 5 to 20 seconds is 1.34 without scattering and 2.36 or 3.84 for 2% or 3%. Agreement of a secant alone is a weak test. The 3% case at 20 seconds has $qL$ about 0.13, so small-angle accuracy is already a concern, especially for large individual deflections.

At $f/Q=0.05$ per second the no-scattering secant is already 2.70. At 20 seconds the local lower bound exceeds four. In that case additional forward delay cannot explain a shallower local slope at fixed parameters. Independent attenuation constraints matter.

A second diagnostic uses the same stations and events. At 10 seconds, 3% and the lower attenuation, changing the integration window from ten to forty samples changes the predicted magnitude from 3.19 to 1.56. Delaying the ten-sample window by 20 ms gives 2.74 on the original abscissa. The window ratio cancels the common geometric and amplitude factors in this model. It should be checked on sources long enough to sustain the assumed onset power and with identical record selection. The [calculation](../onset.py) uses the large-$x$ series above 4 and the small-$x$ series otherwise. It checks derivatives against symmetric log differences and reports inverse examples. At the switch the first omitted exponents after twelve terms are at least 625 and $169\pi^2/4$ in magnitude, respectively.

The observation bins mix paths, sources and radiation patterns, and a signal cut can preferentially remove records with large delays. Rapid sample fluctuations need not be a common multiplier. Neither a changing path mixture nor that truncation is inferred here. The slope test quantifies a forward-scattering explanation and its failure conditions, leaving observational attribution open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

- [Hi-net analysis](https://link.springer.com/article/10.1186/s40623-025-02357-9), §§2.1–2.2, Eq. (2) and §3.1, Fig. 3.
- [Gaussian Markov envelope theory for plane P incidence](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2005JB004036), for physical context. The endpoint and regression calculation below is derived separately.

## Prior work on this problem

The Hi-net analysis gives the estimator and range of slopes. Markov calculations of pulse broadening are established. I condition rays on a point receiver and propagate the resulting distribution into the discrete absolute-acceleration slope and an inverse heterogeneity test. No previous Commons solution was found.
