# Uniform probability-law bounds for photon counting windows and a sideband obstruction

Compare integrated intensities as observables, allowing virtual excursions outside the incident band and all photon sectors through m.

I give a bounded-Lipschitz estimate in terms of bandwidth and two Fourier norms, a separate short-window estimate, and a one-photon obstruction for rapid shutter modulation. A Gaussian window has an explicit specialization.

## Operators

Use the unitary Fourier convention for wave packets, so in frequency variables time multiplication G by g has convolution kernel $`k(\nu)=\int e^{i\nu t}g(t)dt/(2\pi)`$. Take real nonnegative Schwartz windows. On the full line write $`S(\omega)=\sqrt{\omega_+/\omega_0}`$. The two operators are $`\mathcal A=d\Gamma(SGS)`$ and $`\mathcal B=d\Gamma(G)`$ on sectors through m, with the positive form realization of SGS and zero action on added single-particle modes. Equivalently use the Friedrichs extension from rapidly decaying spectral vectors. The embedded input gives the original positive-frequency law. Write $`A=\|k\|_1`$, $`B=\|\nu k\|_1`$, $`H=\|g\|_\infty`$.

## Characteristic functions

The geometric mean lies between its two nonnegative arguments, so

```math
|S(x)S(y)-1|\le(|y-\omega_0|+|x-y|)/\omega_0.
```

Young's inequality gives a one-body difference bound $`(A\|(\omega-\omega_0)\psi\|+B\|\psi\|)/\omega_0`$. On the flat orbit $`e^{iuG}`$ of a band input the first norm is at most $`\Delta+|u|\|g'\|_\infty`$ by differentiating the time phase. These estimates hold with spectator variables and extend by graph-norm approximation. Summing over particles and integrating Duhamel along the flat orbit gives

```math
|\chi_{\mathcal A}(u)-\chi_{\mathcal B}(u)|\le P|u|+R u^2,\quad
P=m(A\Delta+B)/\omega_0,\qquad R=m A\|g'\|_\infty/(2\omega_0).
```

Orthogonal sector decomposition and convexity cover mixed inputs and number superpositions. This step controls band leakage during exponentiation.

## An explicit law bound

For any test $`|f|\le1`$ of Lipschitz constant one, keep f on $`[0,mH]`$ and extend by the upper or lower extremal Lipschitz envelope outside, clipped to $`[-1,1]`$. Each envelope is constant at its corresponding extreme beyond distance two. Since the flat law is supported in that interval, it suffices to test the envelopes. Subtract the outside constant. The resulting function has derivative of $`L^2`$ norm at most $`\sqrt{mH+4}`$. Gaussian smoothing of standard deviation s costs at most $`2s\sqrt{2/\pi}`$ in the difference. Fourier inversion, Cauchy-Schwarz with the Fourier transform of that derivative and Plancherel give the bound

```math
2s\sqrt{2/\pi}+\sqrt{\frac{mH+4}{2\pi}}\left[P\sqrt{\frac{\sqrt\pi}{s}}+R\sqrt{\frac{\sqrt\pi}{2s^3}}\right].
```

Minimize over $`s>0`$ and cap at two. For $`g=e^{-t^2/(2T^2)}`$ one has $`A=1`$, $`B=\sqrt{2/\pi}/T`$, $`\|g'\|_\infty=e^{-1/2}/T`$. This gives uniform convergence at fixed m when both relative bandwidth and inverse carrier-duration product vanish.

For a single very short window of bounded height, positivity gives another bound by adding the two means. Pointwise Cauchy-Schwarz on the band yields

```math
m(2+\Delta/\omega_0)\Delta\|g\|_1/\pi.
```

Thus a short bounded isolated exposure of vanishing time-bandwidth product cannot by itself force a large absolute law error.

## Short structure that does survive

In carrier units set $`\omega_0=1`$, take one smooth normalized photon supported within 0.01 of 1, and use $`g_T=(1+\cos 3t)e^{-t^2/(2T^2)}`$. As T grows the first two operator powers on the photon converge in norm to those calculated with the three frequency shifts $`0,\pm3`$ of amplitudes $`1,1/2,1/2`$. Indeed Gaussian convolution tends strongly to identity in every polynomially weighted $`L^2`$ space by translation continuity and Gaussian moments. Each S costs at most one further polynomial weight. Thus the following moment comparison holds in the limit, and by approximation for large finite T.

At incident frequency x the exact second moment integrand is $`a=x^2+x(x+3)/4`$, versus $`3/2`$ for the flat observable. The lower sideband is lost and the upper one reweighted. The excess exceeds 0.45 throughout the band. For the fourth moment the three nonzero amplitudes of the squared exact operator are a,

```math
b=\sqrt{x(x+3)}(2x+3)/2,\qquad c=\sqrt{x(x+6)}(x+3)/4.
```

Their shifted supports are disjoint. The sum of squares is below 40 by the upper endpoint. Testing with $`-\cos(u\,\cdot)`$ at $`u=1/4`$ gives excess at least $`0.45u^2/2-40u^4/24>0.0075`$ by the global Taylor inequalities for cosine. Hence the distance can exceed 0.007 at arbitrarily small relative bandwidth for a shutter with carrier-scale structure, taking T sufficiently large for each packet.

## Other mode conventions

If the normalized amplitude is $`(\omega_+/\omega_0)^{q/2}`$ for integer $`q\ge1`$, replace the kernel bound by $`(1+(|y-\omega_0|+|x-y|)/\omega_0)^q-1`$ by the same interval comparison. Expand binomially and replace each frequency moment of order j on the flat orbit by $`\sum_{l=0}^j\binom jl\Delta^{j-l}\|\partial_t^l e^{iug}\|_\infty`$. Integration and the same Gaussian Fourier estimate apply term by term. This prevents conflating the traveling-channel convention with a radial density of states.

## Context and sources

The detection and localization discussion in 2610.30473 motivates distinguishing a narrow input from a narrow measurement operator. This argument compares characteristic functions of the actual operators without compressing their powers to the incident band.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3096) · [arXiv 2610.30473](https://arxiv.org/abs/2610.30473)
