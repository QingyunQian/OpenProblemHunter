# A pair constraint forcing a discontinuous conditional law

Take any $`d\ge1`. Set $`g(0)=0` and $`g(z)=5/4` elsewhere. This uses the freedom to have nondecaying correlations in the stated question.

## Feasibility

If the density is $`a>0`, joint occupation at any two distinct sites gives $`(5/4)a^2\le a`. At $`a=4/5` choose the full configuration with probability $`4/5` and the empty configuration otherwise. Independent thinning gives the whole interval below, preserving $`g` at positive density. Thus $`\bar\rho=4/5`.

At $`\rho=1/2` take the probability law


```math
\mu_*=\tfrac12 B_{1/4}+\tfrac12 B_{3/4},
```


where $`B_t` is the homogeneous Bernoulli product law. Its joint occupation at distinct sites is $`5/16` as required.

## Optimality and rigidity

Let $`\mu` be any invariant realization at this density. In its ergodic decomposition let $`X` denote the one-site density of the random ergodic component $`\nu`. The averages of occupation over growing cubes converge to $`X` in mean square by the mean ergodic theorem. Squaring the average over $`m` sites gives expectation $`(1/2)/m+(1-1/m)5/16`. Consequently


```math
E X=1/2,\qquad E X^2=5/16,\qquad E[X(1-X)]=3/16.
```


With natural logs let $`h` be binary entropy. It is a strictly concave function **of the Bernoulli variance**, meaning $`h(t)=F(t(1-t))` where on $`[0,1/4]`


```math
F(v)=\log 2-\sum_{k\ge1}\frac{(1-4v)^k}{2k(2k-1)} .
```


Indeed expand $`h((1+z)/2)` by integrating the log series for its derivative, then extend to the endpoints by uniform convergence. All the subtracted terms are convex, and the quadratic is strictly convex.

By the ergodic decomposition formula for entropy of the finite-alphabet lattice shift, block subadditivity and Jensen,


```math
s(\mu)=E s(\nu)\le E h(X)\le F(3/16)=h(1/4).
```


For clarity, the decomposition formula here also follows by conditioning on the invariant sigma field. The conditional block entropies per site converge by bounded convergence to the component average. The lexicographic past determines the invariant field modulo null sets, by ergodic averages on cubes translated into the past (or by approximating invariant events by shifted cylinders). The entropy chain rule on cubes gives the same limiting per-site entropy with or without that conditioning. Indeed the conditional entropy of a site given its entire past bounds each chain term below, and conditioning on any fixed finite past bounds all but a vanishing boundary fraction above. Exhaust the past.

The mixture attains the bound. Equality forces $`X(1-X)=3/16` almost surely, and the mean fixes the two probabilities to $`1/2`. Also $`s(\nu)=h(X)` almost surely. For any finite cube, tiling by translates bounds the entropy rate by that cube's entropy per site, itself at most $`h(X)`. Hence every cube has independent sites by equality in entropy subadditivity. Taking all cube sizes gives $`\mu=\mu_*`.

## Obstruction at one site

The exterior empirical density determines which Bernoulli product was chosen, even after deleting the origin. The conditional probability of occupation at the origin therefore equals $`1/4` almost everywhere under the first exterior law and $`3/4` almost everywhere under the second. Both exterior laws have full support. Any continuous version would equal each constant on a dense set and so everywhere, an impossibility.

A summable translation-invariant pair interaction with finite chemical potential gives a continuous conditional probability by uniform convergence of the exterior field followed by the logistic function. Hard exclusions cannot occur with these positive pair probabilities. This rules out the specified DLR representation of the unique optimizer strictly below the ceiling. The example leaves open questions with extra decay or clustering requirements.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
