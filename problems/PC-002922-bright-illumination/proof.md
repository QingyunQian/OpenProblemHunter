# A finite brightness interval with a certified error advantage

Choose a known-phase thermal-loss return with power reflectivity $\kappa=1/200$ and background $B=100$ photons per received mode under either hypothesis for a vacuum signal. Equivalently under presence the environment occupancy is $B/(1-\kappa)$. Use $M=20000$ orthogonal temporal modes (e.g. one polarization, matched complex time-bandwidth product 20000), one pass, equal priors, no variable stopping. Store one idler per signal through pure loss $\eta=0.90$ including homodyne efficiency. Use ideal return heterodyne detection. The brightness $n$ ranges over $[1,6/5]$, with total incident mean $Mn$ in both strategies.

**Result.** Throughout this interval
$$
P^*_{\rm coh}-P^*_{\rm quant}>0.013 .
$$
This lower bound compares an attainable quantum receiver with a bound valid even for unrestricted coherent receivers. I also bracket the optimum difference above and give an integral for the attained error. The receiver is the established hetero-homodyne architecture. The calculation is for fixed resources and finite brightness.

## Coherent benchmark

Let $Q$ be the standard normal upper tail and $x=\sqrt{M\kappa n/(2B)}$. A displaced thermal return is a mixture of coherent states with independent circular complex Gaussian amplitudes of variance $B$ per complex coordinate. Giving these latent amplitudes to the receiver can only help. The two means differ by length $\sqrt{M\kappa n}$. The optimal classical test along the displacement has error $Q(x)$. A known coherent waveform concentrates into one mode by passive mixing, and homodyne gives error $Q(x\sqrt{B/(B+1/2)})$. Thus these lower and upper bounds apply to the best coherent error. Even classical randomized waveforms with an idler label obey the lower bound by convexity of $Q(\sqrt{cE})$ in energy $E$.

## Correlation receiver

Transmit independent two-mode squeezed vacuum signals and retain the partners. Under presence, the complex heterodyne vector $z$ has variance $V=B+1+\kappa n$ per coordinate. For each idler the conditional displacement is $c\,\overline z_j/V$ and conditional occupancy about that displacement is $b_1=b_0-c^2/V$, where $c^2=\eta\kappa n(n+1)$ and $b_0=\eta n$. These identities follow by conditioning the Gaussian quadratures, adding half a vacuum unit to the return quadrature variance for heterodyne. Under absence the idlers are independent of the record. Homodyne each idler in the phase of $\overline z_j$ and sum with weights $|z_j|/\|z\|$. Use vacuum quadrature variance $1/2$ and mean $\sqrt2$ times the in-phase amplitude. Divide the sum by $\sqrt{b_0+1/2}$.

This yields a standard normal under absence, and under presence a conditional normal with mean $2x R\sqrt{G/M}$ and variance $s^2=(b_1+1/2)/(b_0+1/2)\le1$, where
$$
G=\|z\|^2/V\sim\operatorname{Gamma}(M,1),\qquad
R^2=\frac{2\eta(n+1)B}{(2\eta n+1)V}.
$$
Thus at threshold $t=1.07x$ the exact attainable error is
$$
\frac12 Q(t)+\frac12\int_0^\infty
Q\left(\frac{2xR\sqrt{g/M}-t}{s}\right)
\frac{g^{M-1}e^{-g}}{\Gamma(M)}\,dg .
$$
On $G/M\ge0.97^2$ the mean is at least $2t$, since $R^2$ decreases over the interval and the endpoint suffices. The excluded probability is at most $\exp[-M(1-0.97^2)^2/2]<2^{-34}$ by the gamma Chernoff bound. Therefore the error is at most $Q(t)+2^{-35}$. Since $x>0.7$, $t<0.83$ and the standard normal density exceeds 0.27 up to 0.83, subtracting from $Q(x)$ gives the claimed strict margin. One operational sense of measurability is that 200000 independent binary trials per arm put the two empirical error rates simultaneously within 0.005 each with failure probability below 0.001 by Hoeffding. Those repetitions are for validation, not part of the single-decision resource budget.

## An upper bound for the optimum difference

A useful genie also bounds arbitrary joint signal-idler probes in this parallel model. Heterodyne the signal before the channel, obtaining $u$, with $E\|u\|^2=M(n+1)$. Under presence prepare the coherent amplitude $\sqrt\kappa u$ plus circular Gaussian noise of variance $B-\kappa$. This exact measure-and-prepare description follows on coherent inputs by adding the heterodyne variance $\kappa$ and hence on all inputs by informational completeness of coherent projectors. Under absence use the same measurement with fresh amplitude noise of variance $B$ and no displacement. Giving the receiver $u$ and the prepared amplitude dominates access to the return and idler, since the conditional idler given $u$ is identical for both hypotheses.

For an upper bound on the difference it suffices to lower-bound this genie error. Replace the absence variance by $B-\kappa$. The resulting equal-variance error is at least $Q(\sqrt{M\kappa(n+1)/(2(B-\kappa))})$ by Jensen. The replacement changes the equal-prior error by at most half the total variation distance of the two noise laws. By Pinsker this costs at most
$$
p=\tfrac12\sqrt{M(r-1-\log r)/2},\qquad r=B/(B-\kappa).
$$
Consequently the optimum advantage is bounded above by
$$
Q(x\sqrt{B/(B+1/2)})-Q(\sqrt{M\kappa(n+1)/(2(B-\kappa))})+p .
$$
The bounds certify a gap without assuming the specific measurement attains the collective quantum optimum. Unknown phase, fading, background mismatch or severe storage loss require a new comparison.
