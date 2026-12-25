# A conditional exclusion disk for one loss event in vitrified water with secondary transport

An explicit single-scattering damage model for vitreous water, including probe and loss conditioning, prompt secondary and delayed pathways, and a quantile error certificate. Conditional parameters await specimen calibration.

In the specified benchmark, at 300 keV and 20 eV loss the disk enclosing 90 percent of the expected bond damage at 20 ps has radius 6.93 nm despite a 0.25 nm probe standard deviation. The 99 percent radius is 14.38 nm. About half the expected damage lies outside 2 nm. I give the finite-energy-response extension and a bound for omitted yield.

## Specify the conditioning

Take a laterally homogeneous 30 nm film of amorphous water ice at 90 K, normal incidence, and one energy-selected inelastic event with large angular acceptance, neglecting plural scattering. Measure the **projected cumulative number of distinct original O–H bonds first cleaved** by elapsed time $`t`$ after the prompt cascade. Subsequent repair does not remove a first-cleavage mark. Use the registered incident center as origin. All kernels below are two dimensional. Depth is marginalized, with yields understood to include escape. In a heterogeneous specimen the local cross section would reweight the incident distribution.

Let $`V`$ be kinetic energy in keV, $`E`$ loss in eV and

```math
b=197.32698\sqrt{1-(1+V/511)^{-2}}/E\ {\rm nm}.
```

This is the longitudinal formation-length scale $`\hbar v/E`$, used here as a soft cutoff. Model dipole-like primary delocalization by a mixture of circular Gaussians with per-axis width $`l`$ uniform in **log** between $`a=0.20`$ nm and $`b>a`$. It has density per area

```math
[e^{-r^2/(2b^2)}-e^{-r^2/(2a^2)}]/[2\pi r^2\log(b/a)]
```

by elementary integration. This gives an inverse-square intermediate region, a molecular cutoff and a soft tail. It is a model of the impact distribution, not an exact dielectric loss function. Convolve with the Gaussian probe of per-axis rms $`s`$.

## Branching and quantiles

For a worked benchmark over 20 to 40 eV take relative expected yields and additional per-axis displacement variances in square nm

| route | yield | variance |
|---|---|---|
| direct | 1 | 0 |
| secondary electron | $`0.45 E/20`$ | $`1.5^2`$ |
| radical or mobile excitation | $`0.6(1-e^{-t/10})`$ | $`0.8^2+0.04\min(t,20)`$ |

Time is in ps. The delayed variance is a moment-matched Gaussian closure at observation time, representing a finite migration period. A first-passage reaction kernel can replace that row. The three marks can be taken as distinct with the latter two Bernoulli conditional on the primary. The answer for the mean requires no independence of the branch counts.

Writing rows as $`(w_j,v_j)`$, the expected count density is the sum of $`w_j`$ times centered normals with variance $`s^2+l^2+v_j`$, averaged over $`l`$. Hence the expected fraction outside radius $`R`$ is

```math
Q(R)=\frac{\sum_j w_j\int_0^1\exp[-R^2/(2(s^2+a^2(b/a)^{2x}+v_j))]dx}{\sum_j w_j}.
```

It decreases strictly from one to zero. The minimal disk radius solves $`Q=1-f`$. Since the integrand increases in $`x`$, endpoint sums bracket the tail and their inverse quantiles bracket the radius. The code checks numerical integration independently this way. The disk also minimizes area among masks centered on an isotropic decreasing kernel by rearrangement.

At 20 ps and $`s=0.25`$ nm the 90 percent radii for $`(V,E)=(300,20),(80,20),(300,40)`$ are 6.93, 4.99, 4.34 nm. At 300 keV and 20 eV the prompt value is 6.89 nm, and increasing the probe width to 2 nm gives 7.83 nm at 20 ps. The 2 nm outside fraction changes from 0.472 to 0.498 during the first 20 ps for the narrow probe. A large loss need not localize all the damage because of the secondary-electron term.

## Detector response and robustness

For recorded loss $`y`$ replace numerator and denominator **separately** by integrals in $`E`$ against the product of the loss spectrum, collection efficiency and response density $`p(y|E)`$. Averaging already normalized radii would neither condition correctly nor preserve yield. If an unmodeled channel supplies at most fraction $`\epsilon`$ of total markers, even if arbitrarily distant, enforce $`Q\le(1-f-\epsilon)/(1-\epsilon)`$. For $`\epsilon>1-f`$ no finite radius can be guaranteed by this information alone. The expected fraction is also different from the probability that no individual cleavage occurred outside. This distinction matters for a stop decision.

## Context and sources

I take the event-localization question from arXiv:2201.09183. The spatial damage study arXiv:2404.18011 is context, not calibration for ice. My contribution is a conditional kernel with two distinct secondary contributions, a numerical bracket and a missed-channel budget. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6811) · [arXiv 2201.09183](https://arxiv.org/abs/2201.09183) · [arXiv 2404.18011](https://arxiv.org/abs/2404.18011)
