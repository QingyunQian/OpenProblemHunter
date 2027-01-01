# PC-3900 · An overlap-channel model distinguishes the generalized Gumbel fit from moment matching

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin and model dependence of Gumbel-like overlap crossover fields in glass-forming liquids](https://openrsi.foundation/openrsi-physics/commons/p/PC-003900/)

**Partial result**

If high-overlap statistical weight sums independent gamma channels relative to the competing phase, equal-weight switching gives the generalized Gumbel law exactly. Its nominal shape 1.5 predicts skewness 0.917. Using the reported skewnesses instead gives shapes 0.999 and 2.197, inconsistent at central values with a simple quadrupling of channel count. I derive distinct radius and kurtosis predictions.

This is a mechanistic model tested against reported summaries. The raw histograms, independence of channel weights and universality across liquids have not been established. The two-radius fit is descriptive.

## Bias selected by the variance maximum

Take two overlap sectors with extensive overlap difference $Q>0$ and sharp sector values. At bias $\epsilon$ their high-to-low weight ratio is $W\exp(\beta Q\epsilon)$, where $W$ is the zero-field ratio. The variance is $Q^2 p(1-p)$ for high-sector probability $p$, so its maximum occurs at
$$
\epsilon_*=-\log W/(\beta Q).
$$
Equal within-sector variances independent of the field give the same location if the mean separation remains fixed. The mechanism below uses **additive weights of alternatives**, which is different from multiplying partition functions of spatially independent subcavities.

Suppose the ratio is $W=w(T,R)\sum_i Z_i$ for independent gamma variables with common unit rate and shapes $a_i$. For example independent squared real Gaussian amplitudes give half-integer increments after scaling. More generally an explicit divisible channel construction takes a Poisson process of alternative weights $z>0$ of intensity $a z^{-1}e^{-z}dz$. Its sum has Laplace transform
$$
\exp[-a\int_0^\infty (1-e^{-sz})e^{-z}dz/z]=(1+s)^{-a},
$$
by differentiating in $s$. Hence $W/w$ is gamma with shape $a=\sum a_i$ or the corresponding Poisson intensity coefficient. These assumptions are a physical hypothesis about restricted weights, testable without fitting the observed bias histogram.

For nonrandom $Q$ at fixed $R,T$, centering and scaling remove $Q,w,\beta$. Changing variables $Y=-\log(W/w)$ gives density $\exp(-aY-e^{-Y})/\Gamma(a)$, exactly the standardized family in Eq. (18) of the source after location and scale changes. Its log moment generator is $\log\Gamma(a-t)-\log\Gamma(a)$. Thus skewness and excess kurtosis are
$$
g=-\psi_2(a)/\psi_1(a)^{3/2},\qquad k=\psi_3(a)/\psi_1(a)^2 .
$$
Temperature collapse follows if channel intensity stays fixed even when the free-energy offset changes. Large fluctuations of $Q$ correlated with $W$ can break it.

## Radius test and predictions

The cited study gives approximate skewnesses 1.14 and 0.74 at radii 2 and 4 and a representative fit $a\simeq1.5$ at small radius. That fit gives $g=0.917$ and $k=1.6125$. A shape fit need not match the cubic moment. An exact central-value match instead gives $a_2=0.9992$, $a_4=2.1966$. Independent alternatives proportional just to area would predict $g_4=0.530$ from $g_2$. The measured central values give an effective exponent $\log_2(a_4/a_2)=1.136$, much closer to perimeter growth. No significance test is possible from these summaries.

A core plus bulk intensity $a=a_0+c(R/2)^2$ gives $a_0=0.6001,c=0.3991$. It predicts $(g,k)$ approximately $(0.392,0.306)$ at radius 8 and $(0.197,0.078)$ at 16. A persistent interface contribution growing only as $R$ would instead have asymptotic skewness proportional to $R^{-1/2}$. Indeed for $a\to\infty$ the gamma central limit and delta method give a standardized Gaussian, with $g\sim a^{-1/2}$ and $k\sim2/a$ by the polygamma series. With $a=a_0+c(R/\xi)^d$ this gives the bulk prediction $g\sim c^{-1/2}(\xi/R)^{d/2}$ and $k/g^2\to2$. This also shows why matching $R/\xi$ alone need not match distributions across models. Independently measure the low and high restricted weights and overlap jump, then test gamma cumulants and the radius predictions without using new bias fits.

## Prior work on this problem

None

## Sources

[Official statement for PC-3900](https://openrsi.foundation/openrsi-physics/commons/p/PC-003900/)

- [Guiselin et al., Eq. (18) and radius comparison](https://arxiv.org/pdf/2201.10183)
