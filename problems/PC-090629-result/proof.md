# A quenched window equivalence for microscopic sine statistics in one parity sector of quartic SYK

[PC-90629](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90629)

Qingyun Qian

## Improvement and scope

Off zero, provided the specified spacing is o(N^−2), fixed-energy convergence to Sine₂ is equivalent to convergence in probability of a random local-statistics law on the fixed-radius coupling sphere. One averages centers over a relative N^−2 window but keeps each test at the individual spacing. This is a reduction, not a proof of sine statistics. The spacing hypothesis is explicit and is not inferred from a mesoscopic local law.

## Argument

### Statement

Use only the prescribed positive-parity block. Put $m=\binom N4$, $a=(2m)^{-1/2}$ and $d=2^{N/2-1}$. Write the Gaussian coupling vector as $R\Theta$, where $\|\Theta\|=\sqrt m$, R is positive, $mR^2$ is chi-square with m degrees of freedom and the two variables are independent. Let $s_j$ be the eigenvalues at $\Theta$, so the original eigenvalues are $R s_j$. No relation between parity blocks is needed.

For a fixed $E\ne0$ take $\delta=(d r_N(E))^{-1}$ as in the question. Suppose $\delta/a\to0$. This is automatic under even a subexponential lower bound $r_N(E)\ge e^{-o(N)}$. We keep it as a hypothesis. Write
$$
 X_\Theta(x)=\sum_j\delta_{(e^{ax}s_j-E)/\delta}.
$$
Here the deltas in the sum denote point masses. For a fixed nondegenerate bounded interval I define the random **probability measure on point configurations**
$$
 Q_\Theta(I)=|I|^{-1}\int_I\delta_{X_\Theta(x)}\,dx .
$$
Then the following are equivalent.

1. The original Gaussian point process at E converges in law to the unit-intensity sine determinantal process.
2. For every such I the random measure $Q_\Theta(I)$ converges in probability, in the weak topology over vague point configurations, to that same deterministic law.

It suffices in the second condition to use intervals with rational endpoints. This tests spacing-scale patterns on one random sphere sample, not a count of levels divided by the window width. In energy coordinates the center is $Ee^{-ax}$ and the tested spacing is $\delta e^{-ax}$. No unknown unfolded density at neighboring centers enters. See [Benigni and Cipolloni](https://arxiv.org/abs/2608.03771) for mesoscopic results on this ensemble.

### Radial smoothing and the reverse implication

The density $g_N$ of $\log R/a$ converges in total variation to the standard normal density g and uniformly on compact intervals. In fact
$$
 g_N(x)=\frac{2a(m/2)^{m/2}}{\Gamma(m/2)}\exp(ma x-(m/2)e^{2ax}).
$$
Use Stirling at zero and Taylor expansion of the logarithmic ratio to the value at zero to obtain local uniform convergence. Since all densities have mass one, total variation convergence follows by integrating their minima with g. The Gaussian ensemble law is exactly the average of $X_\Theta(x)$ against this density and the angular draw. Approximate g in integrable norm by finite linear combinations of bounded rational interval indicators. For every bounded continuous configuration test, condition 2 gives convergence of the corresponding averages in expectation as well. This proves 1, with the same approximation even giving convergence in probability of the conditional mixture over the radial variable.

### A deterministic translation bound for each angular draw

For any fixed microscopic translation h let
$$
 u_N=a^{-1}\log(1+\delta h/E).
$$
It tends to zero by hypothesis, and
$$
 X_\Theta(x+u_N)=(y\mapsto (1+\delta h/E)y+h)_*X_\Theta(x).
$$
Consequently for **every** angular draw, the distance in total variation between $Q_\Theta(I)$ and its pushforward by this affine map is at most $|u_N|/|I|$. The map on point configurations converges continuously to translation by h. Indeed inverse images of a common compact test support remain in a common compact, test functions converge uniformly there and vaguely converging locally finite measures have bounded mass on that compact. This observation also shows that every tight Gaussian subsequential limit is stationary, by replacing the interval bound with the translation continuity of $g_N$ in integrable norm.

### From the Gaussian law to one angular sample

Assume 1. Fix I. Since $g_N$ is bounded below on I, the barycenters $\mathbb E_\Theta Q_\Theta(I)$ are dominated as measures by a fixed multiple of the Gaussian ensemble laws. They are tight. Every weak limit is dominated by the same multiple of the sine law, by testing nonnegative bounded continuous functions. These limits are stationary by the preceding translation estimate and tightness.

The sine law is ergodic. For completeness, its bounded-window Laplace functionals mix under translations: expand the joint functional for two nonnegative continuous compactly supported tests by the determinant series. The off-diagonal blocks tend uniformly to zero as separation tends to infinity, and the determinants are bounded by one by positivity and unit diagonal. The integrated terms are dominated by the exponential series in the sum of the two support lengths. The limiting series factors. These Laplace tests generate the configuration sigma field and bounded-function approximation gives ergodicity. An invariant probability law dominated by a multiple of the sine law must therefore equal it, by invariance of its Radon–Nikodym derivative. In particular the barycenters converge to that law.

Finally the laws of $Q_\Theta(I)$ as random probability measures are themselves tight. Given $\epsilon>0$, choose compact configuration sets $K_j$ with barycenter mass outside at most $\epsilon 2^{-2j}$ for every $j\ge1$. With probability at least $1-\epsilon$ the random measures put at most $2^{-j}$ outside each $K_j$ simultaneously by Markov and a union bound. These constraints give a tight closed family. In any subsequential distributional limit, almost every random law is stationary by the deterministic bound, first for countably many rational shifts and then by continuity. Its barycenter is the sine law. Ergodicity makes the latter extreme among invariant laws. Explicitly, conditioning on any event of positive probability gives a stationary barycenter dominated by the sine law divided by that event probability. It must equal the sine law, and a countable determining test class forces the random law to be constant. Hence convergence in probability follows.

The argument identifies an equivalent angular target under the scale hypothesis and shows that an annealed sine limit would imply self-averaging of these microscopic pattern frequencies. It does not supply angular universality, prove the required density bound at every fixed energy, or handle zero by dilation.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
