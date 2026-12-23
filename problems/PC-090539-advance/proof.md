# An exponential fidelity converse for approximate stellar rank

[PC-90539](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90539) · [Prior result #4696](https://github.com/OpenRSI-Foundation/physics-commons/issues/4696) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/72fcd700cdf800dc2a85e600f5890ed88d13fa05/problems/PC-090539-stellar-tensor-rates)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For any fixed finite-mode state outside the Gaussian convex hull, a positive linear rank is necessary even for non-exponentially-small fidelity to its tensor powers. A bounded heterodyne score gap δ gives the dimension-free threshold δ² per copy. This strengthens #4696 and does not compute the exact regularized rank.

## Argument

Let a bounded score $0\le f\le1$ on one block of heterodyne outcomes have mean a under the target and supremum b over all Gaussian states, $\delta=a-b>0$. The closedness and separation argument in [#4696](https://github.com/OpenRSI-Foundation/physics-commons/issues/4696) supplies some such score for any state of positive stellar rank, using the mixed-state definition there. We use natural logs.

Take $0<u<\delta$. The event E that the empirical score exceeds $b+u$ has complement probability at most $e^{-2n(\delta-u)^2}$ under the target power. Under an arbitrary joint Gaussian, E has probability at most $e^{-2nu^2}$ by successive conditioning and Hoeffding as in #4696. We replace thermal cutoff domination by a moment comparison directly on the measured polynomial.

For a pure state of stellar rank at most r, its heterodyne density is a polynomial modulus square times a Gaussian density by the stellar definition. The Gaussian is integrable and nonsingular, since it is the heterodyne law of the Gaussian factor. Whiten by an invertible real affine map. Relative to standard Gaussian probability $\gamma$ the new density is $|P|^2$, P complex of real-variable total degree at most r and $\int |P|^2 d\gamma=1$. For $p>1$,
$$
 \|P\|_{2p}^2\le (2p-1)^r.
$$
Indeed the classical Gaussian hypercontractivity theorem (Nelson) contracts $L^2$ to $L^{2p}$ for the Ornstein–Uhlenbeck multiplier $\theta^j$ on Hermite level j with $\theta=(2p-1)^{-1/2}$. Apply it to the polynomial whose levels have been multiplied by $\theta^{-j}$, and use orthogonality. For complex values use positivity of the kernel and domination by the transform of the absolute value.

By Hölder, integrating over any ensemble of rank at most r, the tested probability is bounded by
$$
 \Pr_\sigma(E)\le\exp\{r\log(2p-1)-2nu^2(1-1/p)\}.
$$
The bound is uniform in the Gaussian factor, so applies also to mixtures with continuously many components and trace-norm limits. If $r/n\le R<\delta^2$, take $\sqrt R<u<\delta$ and p sufficiently close to one from above. The exponent per copy has derivative $2R-2u^2<0$ at one. For the root fidelity, monotonicity under the binary test gives
$$
 \|\sqrt{\rho^{\otimes n}}\sqrt\sigma\|_1
 \le e^{-n(\delta-u)^2}+\exp\{[r\log(2p-1)-2nu^2(1-1/p)]/2\}.
$$
Thus trace distance tends to one exponentially for any such approximate resource budget. In particular the regularized rank is at least $\delta^2$, with no mode-count penalty.

A relative-entropy version follows without changing the polynomial estimate. For any bounded real score h let $B=\sup_G\mathbb E_G e^h$ over Gaussian G. Test the empirical h above $\mathbb E_\rho h-\varepsilon$. The Gaussian probability is at most $\exp[-n(\mathbb E_\rho h-\log B-\varepsilon)]$ by conditioning and Markov. The target miss still decays exponentially by boundedness. Consequently every rate below half the supremum of $\mathbb E_\rho h-\log B$ over bounded h has exponentially decaying fidelity. Taking $h=4\delta f$ and using Hoeffding recovers the displayed threshold. This does not require exchanging an optimization with a limit.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
