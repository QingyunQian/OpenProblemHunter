# A rare-fold threshold for the quarter-power law with actual adjacent saddles

A criterion on the thermodynamic joint intensity and a family of finite-dimensional interacting soft-coordinate models with equilibrium initial sampling and deterministic quenching.

In this class the double-well frequency law is asymptotically proportional to $`\omega^4`$ and $`B/\omega^4`$ converges in probability at low frequency to $`1/16`$. Nevertheless, a population of relative order $`\omega^r`$ produces the barrier exponent $`\min(1/4,(r-1)/6)`$ for any $`r>0`$. This uses actual index-one saddles counted once, with bounded polynomial coefficients in the local wells.

## An intensity criterion

Assign a positive frequency to each distinct adjacent saddle of each quenched minimum, without replication. Put $`y=B/\omega^4`$. Suppose the limiting per-particle count measure is $`\omega^4 f(\omega,y)\,d\omega\,d\mu(y)`$ for a fixed positive reference measure in $`y`$, possibly with atoms. Then its barrier density satisfies

```math
p(B)/B^{1/4}=\tfrac14\int_0^\infty y^{-5/4} f((B/y)^{1/4},y)\,d\mu(y).
```

This follows by substitution at fixed $`y`$ and includes quench and multiplicity weights. Thus pointwise convergence of $`f`$ at zero frequency with a dominating function integrable against $`y^{-5/4}d\mu`$ and nonzero limiting integral suffices. Control on compact intervals of positive $`y`$ alone can miss mass moving toward zero. The following model analyzes such a moving component directly without assuming it has a joint density.

## Landscape and quench

In any fixed lattice dimension $`d`$ use periodic cubes with one real coordinate per site and independent labels $`s`$ of density $`5s^4/s_0^5`$ on $`(0,s_0)`$, $`s_0=1/10`$. Conditional on $`s`$, mark a site rare with probability $`s^r`$. Use onsite energies

```math
U_{\rm ordinary}(x)=x^2(x-\sqrt2 s)^2/4,\qquad
 U_{\rm rare}(x)=s^2 x^2/2-x^3/3+x^4/4.
```

To couple nearest neighbors add $`J\sum_{i\sim j} G(U_i)G(U_j)`$ over undirected edges. Use a smooth nondecreasing function zero through energy one and equal to one above two. Take inverse preparation temperature $`\beta>0`$ and $`J>0`$ with $`2d(e^{2\beta J}-1)<1`$. Sample the Gibbs law and quench by Euclidean gradient flow.

The partial derivative in each coordinate equals its onsite derivative times a factor between one and a bounded positive constant, since $`G'\ge0`$. Hence each coordinate follows its one-variable descent with a time change. Basin boundaries have zero probability. Critical points are products, and all onsite stationary energies are below one (the rare stationary positions lie in $`[0,1]`$). The coupling vanishes identically near each stationary point. Hessian indices therefore add, and every index-one saddle joins the two minima differing at its one unstable coordinate. Conversely each starting minimum has exactly one such adjacent saddle per site. There are no other stationary points or multiplicity corrections. We assign that site's harmonic frequency, with unit mass.

The coupling affects preparation but does not create additional low saddles. The thermodynamic averaged single-site probabilities used below exist. Indeed changing one neighbor in a one-site conditional density changes its normalized likelihood ratio by at most a factor $`e^{2\beta J}`$, giving total-variation influence at most $`e^{2\beta J}-1`$. Iterating the single-site coupling inequality from the boundary makes its influence at distance $`l`$ at most $`\sum_{k\ge l}[2d(e^{2\beta J}-1)]^k`$: couple heat-bath updates in the interior maximally at each site, use the sum of neighbor influences for a disagreement, and iterate the resulting stationary inequality. One may take time averages of the disagreement probabilities starting with the two finite Gibbs marginals, since the endpoint error divided by time vanishes. This is uniform in the labels, so the limit commutes with label averaging.

## Competing powers

At an ordinary site both minima have frequency $`s`$ and barrier $`s^4/16`$. At a rare site the maximum and deeper minimum are

```math
x_\mp=(1\mp\sqrt{1-4s^2})/2 .
```

The minimum at zero has frequency $`s`$ and the barrier there is

```math
B_0=U_{\rm rare}(x_-)=x_-^3/6-x_-^4/4=s^6/6+O(s^8),\qquad B_0'=s x_-^2.
```

The other minimum has frequency tending to one and barrier tending to $`1/12`$, both bounded away from zero on the specified range. The probability $`w(s)`$ of quenching into the zero well at a rare site tends to a strictly positive number. To see this, in a finite box integrate the event $`x<x_-(s)`$ in the Gibbs law; dominated convergence follows from uniform quartic confinement and bounded interaction. The convergence to the thermodynamic single-site probability is uniform by the previous paragraph, and the finite-temperature conditional probability of a fixed interval strictly to the left of zero is bounded below uniformly by bounded interaction. The same statements hold after averaging the other labels.

Consequently the low-frequency density is $`(5/s_0^5)\omega^4[1-\omega^r+\omega^r w(\omega)]`$. The rare fraction there tends to zero. In the barrier count the ordinary contribution is asymptotic to a positive constant times $`B^{1/4}`$, while the rare contribution equals

```math
{5\over s_0^5}\,{s^{4+r}w(s)\over s x_-^2}\bigg|_{s=B_0^{-1}(B)}
 \sim {5w(0)\over s_0^5}(6B)^{(r-1)/6}.
```

The crossover is $`r=5/2`$, with both coefficients contributing at equality. For example $`r=1`$ gives a positive constant limiting barrier density although a conditional typical soft site obeys the quartic law exactly. No claim that this rare branch occurs in the same proportion in structural glasses is needed.

## Context and sources

[Suda, Lerner and Bouchbinder](https://arxiv.org/abs/2610.09619) motivate the quarter-power prediction. I separate typical mode scaling from the negative moment needed to transfer an intensity and give an explicit competing saddle population under a Gibbs quench.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3253) · [arXiv 2610.09619](https://arxiv.org/abs/2610.09619)
