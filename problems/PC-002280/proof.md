# Sharp occupation bounds from two X-ray visits with heterogeneous accretion

[PC-2280 · Central massive black hole occupation fraction in dwarf galaxies and host-galaxy mass threshold](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2280) · Partial result

## Two-visit identification

In a stellar mass bin specify a nuclear black-hole mass floor, e.g. $10^5$ solar masses. Count only true accretion signals assigned to objects above that floor. Model unrelated stellar sources, lower-mass leakage and chance matches as an independent false flag of probability $c<1$ per visit. This requires calibration, e.g. with offset apertures plus a separate below-floor model. Persistent stellar sources cannot simply be assigned this independent rate.

For an occupied fraction $f$ allow each occupied galaxy its own true detection probability $p\in[a,b]$ incorporating sensitivity and duty cycle. For an empty galaxy put $p=0$. Require independent visits conditional on $p$, with identical exposure response. For the observed indicators $X_1,X_2$ form $Y_i=(X_i-c)/(1-c)$. Define $\mu=E[(Y_1+Y_2)/2]$ and $s=E[Y_1Y_2]$. They equal $f E_{\rm occ} p$ and $f E_{\rm occ}p^2$.

For $\mu>0$ and $0<a<b\le1$ the exact feasible interval is
$$\max(\mu/b,\mu^2/s)\le f\le\min(1,\mu/a,[(a+b)\mu-s]/(ab)).$$
Require $s>0$, equal single-visit marginals and a nonempty interval. The lower bound follows from variance, the upper from $(p-a)(p-b)\le0$. For sufficiency, at each candidate $f$ mix a point mass at $\mu/f$ with a distribution on the two endpoints having that same mean. Their second moments bracket $s/f$. Matching these two moments reproduces the whole exchangeable binary table. If $a=0$, drop the last two upper bounds and require $s\le b\mu$. Arbitrary extra occupation can then be completely dark. A vanishing mean forces $f=0$ only if $a>0$.

## Cutoff and uncertainty

In each of $J$ bins with $N_j$ independent galaxies, for $c\le1/2$ each moment score has range length at most $1/(1-c)$. Use simultaneous half widths
$$\epsilon_j=\sqrt{\log(4J/\alpha)/(2N_j)}/(1-c)$$
by Hoeffding and the union bound. Intersect each rectangle with the moment inequalities, including the zero point, then project to $f$. A cutoff predicting zero in any bin with positive lower bound is excluded. Conversely a gradual curve with prescribed minimum occupation in each bin is excluded if it exceeds any upper bound. Without a minimum or shape restriction a positive tail can approach zero arbitrarily closely. For nondecreasing occupation, replace each lower endpoint by the maximum to its left including itself, and each upper by the minimum to its right. These intervals are jointly feasible exactly when none crosses.

For $a=0.1,b=0.8,\mu=0.08,s=0.04$ the identified interval is $[0.16,0.40]$. The code builds two different latent populations with that same observable table including contamination.

## Scope

The bound assumes conditional independence between visits and a calibrated response above a chosen black-hole mass floor. The two-visit example is synthetic. Published single-catalog estimates are not reinterpreted as repeated observations.

## Sources

- [Central Massive Black Holes Are Not Ubiquitous in Local Low-Mass Galaxies](https://arxiv.org/abs/2510.05252)
