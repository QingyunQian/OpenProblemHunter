# A necessary and sufficient nested-integral test for compact Vlasov equilibria

All three isotropic systems, with a separate rest-energy convention and a uniform-on-central-intervals characterization of the profiles giving compact support for every positive central depth.

A strict inequality on an even iterate of explicit quadratures in the microscopic profile is necessary and sufficient. Each positive certificate has finite depth and finite outer radius. In the Einstein case a second strict inequality certifies the absence of an artificial denominator cutoff. The all-depths class is a countable intersection of unions of such tests.

## Inputs and convention

Use central depth $`a=\kappa`$ for Newtonian and Einstein models. For relativistic Poisson with the energy printed in the question one must subtract the unit rest energy. Use $`a=\kappa-1`$ if $`\kappa=E_0-U(0)`$ literally. Matter ends at $`E_0-U=1`$, not zero. Equivalently use the shifted cutoff and let $`\kappa=a`$ denote the positive depth as in a first-zero formulation. Below I characterize all nonempty equilibria $`a>0`$. Literal unshifted $`\kappa\le1`$ gives vacuum and no nontrivial ball.

For a nonnegative argument $`y`$ form functions $`G,P`$, zero at and below zero. In Poisson models set $`P=0`$. The Newtonian density is

```math
G(y)=4\pi\int_0^y\phi(t)\sqrt{2(y-t)}\,dt.
```

For relativistic Poisson use $`4\pi\int_0^y\phi(t)E\sqrt{E^2-1}\,dt`$ with $`E=1+y-t`$. For Einstein use $`E=e^y(1-t)`$,

```math
(G,P)(y)=4\pi e^y\int_0^{1-e^{-y}}\phi(t)
\left(E^2\sqrt{E^2-1},(E^2-1)^{3/2}/3\right)\,dt.
```

These are velocity integrals by energy substitution (energy density and isotropic pressure in the last case). All are nondecreasing without assuming monotone $`\phi`$. They are locally Lipschitz even at zero because the endpoint kernels vanish and their first derivatives have at worst integrable inverse square root singularities uniformly on compact depth intervals.

## Criterion involving no unknown equilibrium

Choose integers $`R\ge1`$, $`j\ge2`$. On $`0\le r\le R`$ start from $`z_0(r)=a`$. Define recursively

```math
b_n(r)=4\pi\int_0^1 u^2G(z_n(ru))\,du,\quad
z_{n+1}(r)=a-\int_0^r
\frac{s[b_n(s)+4\pi P(z_n(s))]}{D_n(s)}\,ds,
```

where $`D_n=1`$ for Poisson and $`D_n(s)=\max(1/j,1-2s^2 b_n(s))`$ for Einstein. All finite expressions involve only the input, elementary operations and quadratures over bounded intervals.

Accept precisely if for some $`R,j,n`$,

```math
z_{2n}(R)<0,\qquad
\max_{[0,R]}2s^2 b_{2n}(s)<1-1/j
```

with the second test omitted for Poisson. For the class working at every positive depth require for each integer $`l\ge1`$ a single successful triple with both strict inequalities uniform over $`1/l\le a\le l`$ (take maxima also over that interval). Thus the profile criterion uses only countably many tests with compact extrema. Strict margins can also be certified by interval subdivision given effective uniform evaluation of the input.

## Proof of equivalence

The integral map reverses pointwise order. Every iterate is at most $`a`$. Odd iterates increase, even ones decrease, and they enclose the fixed point. For clarity, on bounded $`R,a,j`$ the difference between two outputs up to radius $`r`$ is bounded by

```math
C\int_0^r s\sup_{u\le s}|z(u)-\tilde z(u)|\,ds.
```

This follows directly from the Lipschitz estimates, bounded density and clipped reciprocal. Iteration gives the factorial factor $`(Cr^2/2)^n/n!`$. Thus both sequences converge uniformly to the unique clipped solution, uniformly also over compact central-depth intervals. The width of the odd-even bracket is an a posteriori error certificate.

At a successful test positivity of the metric denominator follows from the even upper bound. The fixed point therefore solves the actual equations, since $`r^3 b(r)`$ is the enclosed mass and the integrand is exactly minus the radial derivative of the depth. The depth crosses zero by continuity. Bounded density on the bounded ball gives finite mass. After crossing, mass is constant and the vacuum continuation has decreasing depth and, for Einstein, increasing metric denominator. Its additive lapse normalization fixes the asymptotic cutoff.

Conversely suppose there is a regular finite boundary with mass $`M>0`$. The outgoing depth derivative is strictly negative there by the enclosed mass equation. Extend by vacuum to an integer $`R`$ strictly beyond it. The metric denominator on this compact interval has positive minimum in the regular Einstein solution. Choose $`j`$ with reciprocal smaller than that minimum. The true solution is then the clipped fixed point. Uniform convergence proves both strict tests eventually. No assumption on the fate of solutions that fail the test enters this direction.

For a compact interval of successful central depths, the same strict test at a given depth persists nearby by continuity of finite iterates. Each such neighborhood gives a common radius upper bound and Einstein denominator margin, extending after the boundary by vacuum. Take a finite subcover, enlarge $`R`$ beyond all radii and choose a common smaller reciprocal cutoff. The new clipped solutions coincide with the true solutions throughout. Continuity and compactness give strict uniform negative terminal depth and positive metric slack. The uniform factorial convergence then gives one common iterate, proving the stated all-depths characterization.

## Two checks on the distinction

For Newtonian $`\phi(t)\propto t^{7/2}`$ on positive inputs one gets $`G=C y^5`$. The exact solution $`a(1+4\pi C a^4 r^2/3)^{-1/2}`$ has no finite zero despite finite total mass. No even iterate can pass. Conversely for $`G=C y^2`$ (profile exponent one half), a forever positive solution has $`y(\infty)=0`$ by the density equation and $`y(r)\ge M(r)/r`$ by integrating the force to infinity. Hence $`M'\ge4\pi C M^2`$, impossible globally. This illustrates both sides without relying on numerical stopping near zero.

## Context and sources

The equilibrium review gives context for the standard radial construction. The increment is an input-only hierarchy of one-sided integral tests including a uniform quantifier swap and a metric safety check. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2447) · [arXiv 2305.02098](https://arxiv.org/abs/2305.02098)
