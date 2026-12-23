# Exponential decay at every positive temperature for H at least 12, with a sharp worst-field threshold

The strong-field region of SRO for the full thermal and disorder average. The proof includes the endpoint at each finite inverse temperature, and a high-temperature strip at every field.

In chord distance the conditional kernel contracts with coefficient strictly below $`1/|W|`$ at every nonzero local field. This gives SRO for $`H\ge12`$ at every finite positive inverse temperature and for $`\beta<\sqrt2/6`$ at every field. At $`H>12`$ the bound is uniform down to zero temperature. The number 12 is sharp for temperature-uniform mixing for arbitrary deterministic directions.

## A chord-metric estimate

For a planar vector $`W`$ the single-spin conditional density relative to uniform measure is proportional to $`\exp(\beta W\cdot S)`$. Put $`k=\beta |W|`$ and $`m=m(k)=\mathbb E_k\cos\theta`$, angle relative to $`W`$. Integration of the derivative of $`\sin\theta\, e^{k\cos\theta}`$ and differentiation in $`k`$ give

```math
\operatorname{Var}(\sin\theta)=m/k,\quad m'=\operatorname{Var}(\cos\theta)=1-m^2-m/k .
```

The covariance is diagonal. We need

```math
m'<m/k\le 1/2,\qquad b(k)=km(1-m^2)<1\quad(k>0).
```

Indeed $`m=k/2-k^3/16+O(k^5)`$ by integration. Thus $`D=1-m^2-2m/k`$ starts negative. At a zero one would have $`m'=m/k`$ and $`D'=-2m^2/k<0`$, preventing a first zero. This proves the first estimate by decreasing $`m/k`$. It also gives $`b<2m^2`$, sufficient up to $`m^2=1/2`$. At any later first contact $`b=1`$, substitution in the differential equation gives

```math
m'=(1-m^2)^2,\qquad b'=(1-m^2)(1-2m^2)/m<0,
```

again impossible.

For a 1-Lipschitz test $`f`$ in Euclidean chord distance the independent-copy formula bounds its variance by $`1-m^2`$. In any unit direction the derivative of its expectation in $`W`$ is a covariance times $`\beta`$. By Cauchy–Schwarz its absolute value is bounded by

```math
d_\beta(|W|)=\beta\sqrt{(1-m^2)m/k}\le\beta/\sqrt2,
 \qquad d_\beta(|W|)=\sqrt{b(k)}/|W|<1/|W|\quad(W\ne0),
```

using the continuous first expression at zero. Integrate along a line segment and use Kantorovich duality. The entire segment between any two Weiss fields at a given site lies in the disk of radius six centered at $`H n_u`$, including when several neighbors change. Thus with

```math
q=6\max_{w\in[\max(0,H-6),\,H+6]}d_\beta(w)
```

the conditional Wasserstein distance is at most $`q/6`$ times the sum of neighbor chord distances. In particular $`q<1`$ throughout the stated finite-temperature regions, including $`H=12`$ by compactness. For $`H>12`$ one can take $`q=6/(H-6)`$ independently of temperature.

## From contraction to the full correlation

For a finite region with two exterior assignments and the same internal fields, couple single-site heat bath updates, choosing the same uniform random vertex and optimal chord couplings. Start from the two Gibbs marginals, which remain stationary separately. Time-averaging the expected site distances gives on a subsequence numbers $`d_i\le2`$ bounding the distances of the spin means. Telescoping the expected change at each site gives

```math
d_i\le(q/6)\sum_{j\sim i}d_j
```

with exterior distances set to two. Optimal conditional couplings can equivalently be replaced by measurable near-optimal couplings on successively finer finite partitions of the circle and the vanishing error taken to zero. Iterating up to the distance $`l`$ from the complement bounds mean differences by $`2q^l`$.

Let $`r`$ be the periodic sup distance of the two sites. For $`r\ge1`$ use sup balls of radius $`\lfloor(r-1)/3\rfloor`$ around them. For $`r\ge2`$ these balls have no edges between them. Given their exterior the interior laws factor. Replace each conditional center mean by the mean obtained by fixing its immediate exterior spins to the local exterior field directions, or instead by averaging over independent uniform boundary spins. Use the latter choice to ensure the replacement depends only on the fields strictly in its own ball. Each replacement costs at most $`2q^{1+\lfloor(r-1)/3\rfloor}`$. The new means are independent and have mean zero by rotational covariance of their construction. Hence

```math
|G_{\beta,H,L}(x)|\le 4 q^{r/3}\quad(r\ge2)
```

uniformly in $`L`$. Small distances are trivial. For $`H>12`$ the deterministic alignment map itself is also a contraction, since normalization has derivative norm $`1/|W|`$ along the same segments. Thus the finite-volume ground state is unique and the uniform estimate passes to it.

## Obstruction for worst-case fields

On even tori take directions $`+e_1`$ and $`-e_1`$ on opposite sublattices. Split the field equally among incident edges. For an edge ordered from plus to minus its energy is

```math
-1+\tfrac12 |S_i-S_j|^2-\tfrac H6 e_1\cdot(S_i-S_j).
```

For $`0<H<12`$ the minimum requires $`S_i-S_j=(H/6)e_1`$, attained simultaneously by taking first coordinates $`\pm H/12`$ and a common second coordinate $`\pm\sqrt{1-(H/12)^2}`$. Connectivity gives exactly these two configurations. Reflection interchanges them, so the zero-temperature limit of the transverse covariance at every pair is $`1-(H/12)^2`$. No deterministic bound uniform in volume and temperature with a fixed positive decay rate and bounded prefactor can hold below 12. The same obstruction to uniform mixing follows by fixing the two different ground-state boundary assignments. This example concerns the uniform method only.

## Context and sources

The proposal sketches an angular-distance estimate above about 14.945 and cites [Feldman's ground-state argument](https://arxiv.org/abs/cond-mat/0002109) above about 14.485. Here a scalar Riccati barrier bounds the simultaneous response to radial and angular changes. I use the usual Dobrushin coupling principle and include the finite-volume argument.

[Proposal #5345](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345) · [arXiv cond-mat/0002109](https://arxiv.org/abs/cond-mat/0002109)
