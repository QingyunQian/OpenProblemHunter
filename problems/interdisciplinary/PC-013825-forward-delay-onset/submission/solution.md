# PC-13825 · A ten-sample forward-scattering prediction and exclusion test for P-onset slopes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the steep travel-time decay of P-wave acceleration onset](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

**Partial result**

Using a 1–10% envelope pick at 3% rms, correlation length 3 km, speed 6 km/s and f/Q = 0.01 per second, the 5–20 s slope magnitude is 2.17–2.61. A 3% pick gives 2.43. The local slope changes strongly with the window and intrinsic attenuation.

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

For an initially constant source acceleration power switched on at zero, incoherent convolution with the delay law gives power proportional to $F$. I use a shape-preserving envelope model in which the absolute samples are proportional to its square root with a common positive random amplitude $A$ per record. This is a closure for the median calculation, stronger than specifying a mean-square envelope. Let the median of $\log A$ be independent of $T$ **among accepted paths in a given class**. Take $t_i=i/100$ s as in Eq. (2).

Define the pick as the **first crossing of a fraction $r$ of the plateau envelope**, using the unwindowed model envelope. For $r=0.01,0.03,0.10$, solve $F(z_r)=r^2$ to get $z_r=44.93492,35.68506,25.37103$. Then $\ell=\beta/z_r$ and the measured abscissa is $T_p=T+\ell$. When there is no scattering take $\ell=0$. This idealized pick presumes sufficient signal and a source plateau long enough to define its reference level. It does not reproduce a noisy analyst pick. Add a fixed delay $b\ge0$ to the window only for the window test. Put $u_i=t_i+\ell+b$ and $x_i=\beta/u_i$ for $i=1,\dots,N-1$. The sample at zero has zero weight. Thus
$$
 B_N=\frac{A e^{-\pi fT/Q}}{T}
 \frac{\sum_i t_i\sqrt{F(x_i)}}{\sum_i t_i^2},\qquad
 p=-\frac{d\log B_N}{d\log T_p}
 =\frac{T+\ell}{T+2\ell}
 \left[1+\pi fT/Q-
 \frac{\sum_i t_i(1-\ell/u_i)x_i F'(x_i)/\sqrt{F(x_i)}}
 {\sum_i t_i\sqrt{F(x_i)}}\right].
$$
This uses $d\ell/d\log T=2\ell$. Both the change in the kernel argument and the change in abscissa matter. The old distance-independent pick predictions are withdrawn. With the stated conditional median assumption the same magnitude applies to the median of $\log B$.

## Numerical implications with a moving pick

Take $a=3$ km, $v=6$ km/s, $f/Q=0.01$ per second. Each secant uses the two **picked** times corresponding to direct $T=5,20$ s. The local columns use 3% rms and direct $T=10$ s. Window changes keep the original pick.

| Pick fraction | Late pick at 20 s, 3% rms (ms) | Secant, 2% rms | Secant, 3% rms | Local 10 samples | Local 10 delayed 20 ms | Local 40 |
|---|---:|---:|---:|---:|---:|---:|
| 1% | 56.80 | 2.005 | 2.607 | 2.534 | 2.284 | 1.503 |
| 3% | 71.52 | 1.938 | 2.431 | 2.410 | 2.197 | 1.491 |
| 10% | 100.60 | 1.830 | 2.173 | 2.206 | 2.052 | 1.468 |

For the 3% pick and 3% rms the local magnitudes at 5, 10, 15, 20 s are 1.349, 2.410, 3.187, 3.544. Inverting a **local** magnitude of three at 10, 15 and 20 s gives examples at 4.402%, 2.610% and 1.769% rms, respectively. These separate path fits are not one variable-strength path. At 10 s and $f/Q=0.05$ per second the corresponding inversion gives 1.923%. No sign-changing root was found for a 10% pick and $f/Q=0.01$ in the 0–5% scan at 10 s. A gridded failure to bracket is not a global exclusion. The revised lower bound is $(1+\pi fT/Q)(T+\ell)/(T+2\ell)$, since $F'\le0$. For example at 20 s, $f/Q=0.05$, up to 3% rms and picks up to 10%, this is still above four. The conditional model can reach the lower end of the observed secants but the earlier near-four secant at 3% rms does not survive these picks.

At 3% rms and 20 s, $qL\simeq0.13$, already a caution for the angular expansion. The [program](../onset.py) compares the two convergent CDF representations, tests analytic derivatives against log differences, reports both time axes and brackets inverse examples. It uses 12 terms, switching at $x=4$. At the switch the first omitted exponents have magnitudes at least 625 and $169\pi^2/4$, respectively.

## Relation to earlier envelope calculations

[Sato (1989)](https://doi.org/10.1029/JB094iB12p17735) developed the parabolic-approximation broadening interpretation. [Sato (2007), spherical waves](https://doi.org/10.1029/2006JB004437) treats vector envelopes in Gaussian random elastic media under the Markov approximation. The point geometry and broadening proportional to path length squared are established physics. Here the scalar small-angle treatment gives the impulse kernel by differentiating $F(\beta/u)$ with respect to $u$, then integrates it against a step in source power. It does not resolve the longitudinal and transverse vector envelopes or impose plane incidence. No novelty is claimed for the impulse broadening law. The additional calculation is its passage through a fractional-envelope pick, the discrete absolute-amplitude regression and the picked-time slope, inversion and changed-window diagnostics.

The observation bins mix paths, sources and radiation patterns, and a signal cut can preferentially remove records with large delays. Rapid sample fluctuations need not be a common multiplier. Neither a changing path mixture nor that truncation is inferred here. The slope test quantifies a forward-scattering explanation and its failure conditions, leaving observational attribution open.

## Sources

- [Sato 1989](https://doi.org/10.1029/JB094iB12p17735) and [Sato 2007, spherical wave case](https://doi.org/10.1029/2006JB004437).

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

- [Hi-net analysis](https://link.springer.com/article/10.1186/s40623-025-02357-9), §§2.1–2.2, Eq. (2) and §3.1, Fig. 3.
- [Gaussian Markov envelope theory for plane P incidence](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2005JB004036), for physical context. The endpoint and regression calculation below is derived separately.

## Prior work on this problem

Sato's Markov calculations establish the broadening mechanism. The added calculation propagates a moving pick into the Hi-net-style discrete regression, its inversions and matched window tests. No previous Commons solution was found.
