# A photon-mark test for barrier-controlled neutral trap renewal without intensity thresholds

[PC-12468 · Microscopic origin of power-law blinking dwell times in colloidal quantum dots](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12468) · Partial result

## Model and observable

Consider neutral surface configurations refreshed by thermally activated ligand rearrangement. At each renewal draw an energy barrier $E$ and an independent equiprobable sign. Hold for an exponential time of rate $\lambda=\lambda_0 e^{-E/k_BT}$. Let the two local geometries shift the excited-state lifetime to $\tau=\tau_0\pm d(\lambda)$, with $0<d<\tau_0$ and $\tau_0+d\le1/k_r$. The nonradiative rate is $1/\tau-k_r$. For isolated weak pulses take detection probability $c\tau$ and conditional delay $U$ exponential of mean $\tau$. This is the competing constant radiative and fluctuating nonradiative channel law, with collection and excitation absorbed into $c$. Assume optical relaxation is effectively instantaneous on the switching scale.

Let $Y$ indicate detection. Record $X=Y-c\tau_0$ and
$$Z=Y[1-3U/(2\tau_0)+U^2/(4\tau_0^2)],$$
setting the latter to zero on an empty pulse. Exponential delay moments give conditional means $\pm cd$ and $\mp cd(1-d^2/\tau_0^2)/2$. Both center at each barrier. Use distinct pulses at lag $t$ to avoid same-pulse counting noise.

If the renewal law of rates is $F$ and $\int dF/\lambda<\infty$, stationary sampling gives $dP\propto dF/\lambda$. The residual time conditional on rate is exponential. After any renewal the independent sign kills the product expectation. Hence
$$C_{XX}(t)=c^2\int e^{-\lambda t}d^2\,dP,\quad
C_{XZ}(t)=-\tfrac12c^2\int e^{-\lambda t}d^2(1-d^2/\tau_0^2)\,dP.$$
Their representing measures $M,N$ are unique even at all positive integer pulse lags. Under $x=e^{-\lambda\Delta}$ these are polynomial moments on a compact interval bounded away from zero. Divide continuous test functions by $x$ and approximate by polynomials. Thus $d^2=\tau_0^2(1+2\,dN/dM)$ and $dF\propto\lambda\,dM/d^2$. A ratio outside $(-1/2,0)$ falsifies this mechanism. Finite noisy Laplace inversion needs regularization. In particular invisible zero-contrast states would defeat the normalization.

## Tail prediction

If $E$ is exponential of mean $E_0$, $F$ has density proportional to $\lambda^{a-1}$ below $\lambda_0$ with $a=k_BT/E_0$. Renewal survival decays as $t^{-a}$ by substitution in its Laplace integral, and the duration density scales as $t^{-a-1}$. For $1<a<2$ and contrast tending to a nonzero constant at zero rate, the stationary covariance scales as $t^{1-a}$. Integrating the Lorentzian kernel $2\lambda/(\lambda^2+\omega^2)$ gives noise proportional to $|\omega|^{a-2}$. For $a\le1$ the untruncated model ages and the stationary formula cannot be used. These predictions concern microscopic residence times, which can include optically similar successive configurations.

## Contrast and prior work

The neutral trap covariance (Sollich, Eq. 13), Arrhenius barrier mechanism (Dutta et al.) and stationary duration–noise connection (Hsieh et al., Prop. 3.1) are established ingredients. Ishii and Tahara developed lifetime-weighted correlation analysis and Acharjee et al. applied lifetime correlations to quantum dots. The specific inference here uses an odd polynomial mark and a second mark to invert the ratio of two representing measures under the stated reset and optical laws. It does not establish the microscopic mechanism experimentally.

With $d^2\sim A\lambda^{2b}$, $b\ge0$, the small-rate spectral integral is proportional at leading order in the singular cases to
$$\int_0^\epsilon \frac{\lambda^{a-1+2b}}{\lambda^2+\omega^2}\,d\lambda.$$
Scaling by $|\omega|$ gives the exponent $a+2b-2$ below $a+2b=2$ and logarithmic divergence at equality. Above it the zero-frequency integrand is integrable by comparison with $\lambda^{a+2b-3}$. For example at unit rate cutoff with $d^2=A\lambda$, stationary density $(a-1)\lambda^{a-2}$ gives exactly $S_{XX}(0)=2c^2 A$ for the continuous latent covariance. Same-pulse shot noise is excluded. The observation result requires an infinite lag sequence and known midpoint. Only the stationary positive-contrast support is identified. The sign label remains interchangeable.

## Scope

This is a conditional mechanism and an identifiability theorem. It needs calibrated pulsed excitation, a common lifetime midpoint, uncorrelated resets and adequate time resolution. No specific dot chemistry or experimental fit is inferred.

## Sources

- [Podshivaylov and Frantsuzov, To Blink or not to Blink](https://arxiv.org/abs/2607.25478)
- [Lifetime blinking in nonblinking nanocrystal quantum dots](https://www.nature.com/articles/ncomms1916)

- [Sollich, Eq. (13), neutral observables in trap models](https://arxiv.org/abs/cond-mat/0303637)
- [Dutta et al., activated-barrier blinking](https://doi.org/10.1149/1.2731223)
- [Hsieh et al., Proposition 3.1, stationary duration-driven processes](https://arxiv.org/abs/0705.2701)
- [Ishii and Tahara, lifetime-weighted fluorescence correlations](https://doi.org/10.1021/jp104234c)
- [Acharjee et al., FLCS and single-dot photoluminescence](https://doi.org/10.1039/d4nr02221a)
