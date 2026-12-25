# A profile-only linear integral criterion for compact Vlasov equilibria

All three isotropic constructions, at one positive central depth or uniformly over compact depth intervals. I use the rest-energy shift for relativistic Poisson as detailed in the proof.

On a compact depth interval the admissible profiles form a countable union of sets defined by strict linear integral inequalities on the microscopic profile. The test uses rational polynomials in radius, depth and mass, evaluated on fixed boxes. It needs no solution iterates. Intersect over $`[1/l,l]`$ for all positive depths. A separate sufficient test is $`\int_0^\epsilon\phi(t)t^{-5/2}\,dt=\infty`$. It includes the critical power $`3/2`$ and logarithmically weaker tails.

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

## A linear integral characterization in the profile alone

Fix a closed interval $`I=[a_-,a_+]`$ of positive central depths (possibly a singleton). Put $`K=a_+`$. The following family of tests depends on the system and interval only. Each member defines a convex set of profiles. The union is **exactly** the set with finite radius and finite mass throughout the interval.

1. Choose rational $`C>0`$ with $`C>4\pi G(K)/3`$ and $`C>4\pi P(K)`$. Take rational $`0<\delta<e^{-2K}`$. For Poisson set $`D=1`$. For Einstein write $`s=1-2m/r`$ and set $`D(s)=s`$ for $`s\ge\delta`$, $`D(s)=\delta/2+s^2/(2\delta)`$ for $`0\le s\le\delta`$, and $`D(s)=\delta/2`$ below zero. This positive extension is continuously differentiable.
2. Choose rational $`0<\epsilon<R`$ with $`2C\epsilon^2<\min(a_-,1/2)`$. Use the fixed test region $`\epsilon\le r\le R,\ 0\le y\le K,\ 0\le m\le Cr^3`$.
3. Seek a rational-coefficient polynomial $`V(r,y,m)`$ positive at $`r=\epsilon`$ over $`a_- -2C\epsilon^2\le y\le K,\ 0\le m\le C\epsilon^3`$, negative on the entire terminal face $`r=R`$, and satisfying throughout the region
```math
 D V_r +4\pi r^2 D V_m\,G(y)
 - (m/r^2+4\pi r P(y))V_y >0. \tag{A}
```

For fixed certificate data, (A) tests affine functionals of $`\phi`$ using just the one-dimensional kernels displayed above. Even the region is independent of $`\phi`$. The central and terminal sign tests are profile independent. Every inequality is strict on a compact set. No derivative or nonlinear combination of the unknown profile is needed. Feasibility here means passage of **one** member of the countable family, with no uniform degree restriction. For all depths take the intersection of the resulting unions for $`I=[1/l,l]`$, $`l=1,2,\ldots`$.

### Why this test is equivalent

Use the extended flow $`m'=4\pi r^2G(y)`$, $`-y'=(m/r^2+4\pi rP(y))/D`$, starting at $`(a,0)`$ in depth and mass. Regular local existence follows from the integral contraction below near zero where $`m/r=O(r^2)`$. Subsequently positive $`D`$, monotonicity and bounded sources give continuation on every finite interval. The mass stays in the stated bound, and up to $`\epsilon`$ the denominator is at least $`1/2`$, so $`0\le a-y(\epsilon)\le 2C\epsilon^2`$.

The extended and physical problems have the same classification. For the physical Einstein flow a first vanishing denominator at finite positive radius while $`y\ge0`$ is impossible. Its derivative is bounded there by the mass equation, so the force is bounded below by a positive multiple of the reciprocal remaining distance, with divergent integral. Before a first visit to $`s=\delta`$ the flows agree. If that visit occurs at $`r_0`$ while still positive, let $`m_0=m(r_0)`$. For either flow thereafter, as long as the depth remains positive, the denominator at $`r\ge r_0`$ is at most $`1-2m_0/r`$, by monotonicity of the extension and of mass. Remaining positive forever would cost a depth drop of at least
```math
 \int_{r_0}^\infty \frac{m_0\,dr}{r^2(1-2m_0/r)}
 =-\tfrac12\log\delta>K .
```
Both must therefore cross in finite radius. A crossing at finite radius gives finite mass by bounded density. The two radii need not agree. The Poisson systems require no clipping.

On the extended flow the left side of (A) equals $`D\,dV/dr`$. A positive solution lasting through $`R`$ would go from positive to negative certificate values while they increase. This proves sufficiency.

For necessity suppose all depths in $`I`$ cross. Continue into vacuum. By continuous dependence and compactness there are a common rational $`R`$ and a margin $`\gamma>0`$ with terminal depth below $`-4\gamma`$ for every central depth in $`I`$. We need the same sign for arbitrary initial points of the small box at $`\epsilon`$. Compare each to a center solution with $`a`$ the nearest point of $`I`$ to its initial depth. If $`Z(r)`$ is the running supremum of their absolute depth difference, the mass difference is bounded by $`C\epsilon^3+C_1r^3 Z(r)`$. On this bounded interval the force difference is at most
$`C_2(|\Delta m|/r^2+r|\Delta y|)`$
by the common mass bound and Lipschitz reciprocal. All constants here are independent of $`\epsilon`$. Integrating gives $`Z(r)\le C_3\epsilon^2+C_4\int_\epsilon^r t Z(t)dt`$. Thus all initial box points give terminal depths below $`-3\gamma`$ for small enough rational $`\epsilon`$.

Let $`Y(r,y,m)`$ be the terminal depth of the extended flow from that point. On the enclosing rectangle with $`0\le m\le CR^3`$ and $`r\ge\epsilon`$ this function is continuously differentiable. Indeed the kernels give continuous first derivatives even at zero by the integrable square-root bound and the vanishing integration interval. The extended vector field is $`C^1`$ for positive radius, and solutions from this compact rectangle stay bounded until $`R`$. The variational equation gives the asserted flow regularity on a neighborhood. The function
$`-Y(r,y,m)-\gamma+\gamma(r-R)/(2R)`$
has the two strict face signs and derivative $`\gamma/(2R)`$ along the flow. Approximate it in $`C^1`$ on that rectangle by rational polynomials. For example tensor Bernstein approximants on a rescaled cube converge with first derivatives because their derivatives average first difference quotients of the function, which converge uniformly to continuous derivatives. Rational rounding of the finitely many coefficients preserves strict margins. This proves existence of a witness. The terminal flow is used only to prove completeness of the polynomial library. It never appears in the tests.

### A direct sufficient condition near the cutoff

The same three systems obey the following implication for every central depth:
```math
 \int_0^\epsilon \phi(t)t^{-5/2}\,dt=\infty
 \quad\Longrightarrow\quad \text{finite radius and mass}.
```

Suppose instead that the regular physical solution remains positive. Its limiting depth is zero by the mass and force equations. In particular $`y(r)\ge m(r)/r`$. The metric factor thus tends to one, and $`4\pi r^3P(y)\le 4\pi r^3G(y)\le3m(r)`$ by monotonicity. Eventually $`-r y'\le8y`$. Consequently
```math
 -\frac{d m^{-2}}{d\log r}
 =8\pi r^3G(y)/m^3\ge8\pi G(y)/y^3,
 \qquad \int_0^{y(r_*)}G(y)y^{-4}dy<\infty .
```
The integral follows by changing variable using $`-d\log y\le8d\log r`$ past a fixed large $`r_*`$. But all three kernels give $`G(y)\ge c\sqrt y\int_0^{y/4}\phi(t)\,dt`$ at small depth, including Einstein since $`1-e^{-y}\ge y/2`$. Interchange nonnegative integrals and restrict to $`4t\le y\le8t`$ to obtain a lower bound proportional to $`\int_0^{y(r_*)/8}\phi(t)t^{-5/2}dt`$, a contradiction.

This recovers the isotropic power hypothesis of [Ramming and Rein, finite extension, Theorem 4.1](https://arxiv.org/pdf/1203.2590#page=16) for $`0<k<3/2`$. It also covers $`\phi(t)=t^{3/2}/\log(e/t)`$ near zero. The sufficient condition is not necessary. The Newtonian power $`\phi(t)=t^{5/2}`$ gives $`G=c y^4`$ and compact solutions despite convergence of this integral. Indeed in a hypothetical infinite solution $`-y'\ge c_1 r y^4`$ gives $`y=O(r^{-2/3})`$ and $`m\le ry=O(r^{1/3})`$. With $`K_0=4\pi c`$, the Pohozaev quantity
$`r^3(y'^2/2+K_0 y^5/5)+r^2yy'/2`$
has derivative $`K_0 r^2 y^5/10>0`$ yet goes to zero at both endpoints, impossible.

## Earlier iteration as an equivalent numerical reformulation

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

## A local classification at the critical cutoff

The general certificate above has no a priori degree bound. Here is an analytic way to decide a delicate family without searching that certificate. It includes cases in which the **same microscopic profile** gives opposite answers for different force laws.

Use $`h=y`$ in both Poisson models, with rest energy removed as above, and $`h=1-e^{-y}`$ in Einstein. Set $`\rho(h)=G(y)`$ and $`F(h)=\int_0^h\rho(x)\,dx`$. For Einstein one has $`P=F/(1-h)`$. Indeed differentiating the pressure kernel gives $`P_y=G+P`$, and $`P(0)=0`$. The central value of $`h`$ is denoted by $`H`$.

**Theorem.** Suppose that for some $`A>0`$ and $`k>0`$, $`\phi(t)\sim A t^k`$ at zero. For every sufficiently small positive $`H`$ there is a finite boundary if $`k<7/2`$, and there is no finite boundary if $`k>7/2`$. At equality write, when the expansion is available,
```math
 \phi(t)=A t^{7/2}(1+b t+c t^2+o(t^2)).
```
For each row in the table compare $`(b,c)`$ lexicographically with the displayed pair. A smaller pair implies finite radius and mass for every sufficiently small central depth. A larger pair implies infinite radius there. When the slopes differ only the expansion through first order with remainder $`o(t)`$ is needed.

| model | critical $`b`$ | critical $`c`$ at this slope |
|---|---:|---:|
| Newtonian Poisson | 0 | 0 |
| relativistic Poisson | $`-5/12`$ | $`115/1056`$ |
| Einstein | $`-11/4`$ | $`1211/1056`$ |

Equality through the two displayed orders alone is inconclusive. For profiles with analytic prefactor at the critical power we give a decision rule at **every** order below. In particular the profile $`t^{7/2}e^{-t}`$ gives finite stars at small depth in both Poisson models and infinite extent in Einstein. With $`e^{-t/4}`$ in place of $`e^{-t}`$ only the Newtonian stars have finite extent there.

### A common sign test in areal radius

The virial sign criterion is related to [Heinzle's spherically symmetric fluid criteria](https://arxiv.org/abs/gr-qc/0204034) and [Simon's fluid conditions](https://arxiv.org/abs/gr-qc/0204037). In particular $`6F-h\rho`$ in the Einstein case is $`(1-h)(6P-(e^y-1)\rho)`$. We give the radial calculation to specify the required hypotheses, then evaluate the sign through the microscopic kernels.

Write $`\Delta=6F-h\rho`$. If $`\Delta\le0`$ throughout $`0<h\le H`$, there is no finite boundary. If $`\Delta\ge0`$ there, is positive somewhere in that interval, and
```math
 \limsup_{h\downarrow0}F(h)/(h\rho(h))<1/2 ,
```
there is a finite boundary. All assertions are about positive masses and the isotropic equations. No asymptotic falloff assumption is imposed.

Use $`s=1,\ a=m/r`$ for Poisson and $`s=\sqrt{1-2m/r},\ a=1-s`$ for Einstein in the remainder of this calculation. Set $`u=4\pi r^2\rho`$, $`v=4\pi r^2 F`$, and
```math
 Q=\frac r s\left(\frac{a(a-h)}2+v\right).
```
A dot denotes differentiation in $`\log r`$. In Poisson, $`\dot a=u-a,\ \dot h=-a`$. In Einstein, $`\dot a=(u-m/r)/s,\ \dot h=-((1-h)m/r+v)/s^2`$. Substitution using $`\dot v=2v+u\dot h`$ gives
```math
 Q'=\frac{2\pi r^2}{s}\Delta-\chi\frac{a}{2rs}Q,
 \qquad \chi={\bf1}_{\mathrm{Einstein}}.
```
Here the prime means $`d/dr`$. At the center $`Q\to0`$ and the integrating factor is regular. At any finite matter boundary $`Q=r a^2/(2s)>0`$. This proves the nonpositive case. The earlier continuation argument rules out a premature horizon.

Suppose the solution under the positive hypothesis were global and positive. Then $`h\to0`$, since a positive limiting density would force at least cubic mass growth. In Poisson, integrating the exterior force gives $`h\ge m/r`$. In Einstein, use the mass presently enclosed as a lower bound for all later masses and omit pressure. Integration gives $`y\ge-\log s`$, so $`h\ge1-s`$. Thus $`0<z=a/h\le1`$ and $`s\to1`$. The integrating factor stays bounded at infinity since $`\int^\infty (m/r^2)dr<\infty`$ by the force equation and $`a\le2m/r`$ in Einstein. It follows that $`Q`$ eventually has a strictly positive lower bound.

Set $`U=u/h`$ and $`R=F/(h\rho)`$. Positivity of $`Q`$ gives $`z(1-z)<2 R U`$. For Poisson $`\dot z=U-z(1-z)`$, whereas for Einstein
```math
 \dot z=\frac{U}{s}-\frac{1+s}{2s^2}z(1-z)+\frac{z v}{s^2 h}.
```
Thus eventually $`\dot z\ge c_0 U`$ for some $`c_0>0`$. In particular $`U`$ is integrable in log radius and $`z`$ increases to one, since a smaller positive limit would contradict $`z(1-z)<2RU`$. Now $`-\dot h/h`$ equals $`z`$ in Poisson and is at least $`(1-h)z(1+s)/(2s^2)`$ in Einstein. Both lower bounds tend to one. Hence $`rh^2\to0`$. Along a subsequence $`U\to0`$ and $`Q\le rh^2 R U/s\to0`$, a contradiction. This establishes the test.

### Passing from the kinetic profile to the sign

After omitting the same constant $`4\pi\sqrt2`$, the density is
```math
 \int_0^h \phi(t)\sqrt{h-t}\,K(h,t)\,dt
```
where the three kernels, in table order, are
```math
 1,\quad (1+h-t)\sqrt{1+(h-t)/2},\quad
 (1-h)^{-4}(1-t)^2\sqrt{1-(h+t)/2}.
```
All are analytic and equal one at the origin. Thus $`\rho\sim C h^{k+3/2}`$ with $`C>0`$, so $`R\to1/(k+5/2)<1/2`$. Comparing this with $`1/6`$ proves the noncritical assertions.

At criticality substitute $`t=hX`$ and divide by $`Ch^5`$. This gives an average of the prefactor times $`K(h,hX)`$ for $`X`$ of beta law $`(9/2,3/2)`$, with $`\mathbb EX=3/4,\ \mathbb EX^2=33/56`$. The first two kernel coefficients are zero for Newtonian, and respectively
```math
 \frac54(1-X),\quad \frac7{32}(1-X)^2
 \qquad\text{and}\qquad
 \frac{15-9X}4,\quad\frac{287-274X+47X^2}{32}.
```
Call these $`K_1,K_2`$. The first two density coefficients are $`\mathbb E(K_1+bX)`$ and $`\mathbb E(K_2+bXK_1+cX^2)`$. Setting them successively to zero yields the table. Remainders are uniform under this averaging because $`0\le t\le h`$.

More generally let the prefactor have coefficients $`b_i`$, with $`b_0=1`$. Then
```math
 d_j=\sum_{i=0}^j b_i\mathbb E[X^i K_{j-i}(X)],\qquad K_0=1.
```
At the first nonzero $`d_j`$ for $`j>0`$, $`\Delta\sim-C j d_j h^{6+j}/(6+j)`$ by integration. The coefficient of $`b_j`$ is strictly positive, giving the asserted ordered comparison. If all vanish for an analytic prefactor, analyticity under the integral gives $`\rho=Ch^5`$ locally. The nonpositive branch applies with equality. This last implication would not follow from a merely formal series.

For depth intervals spanning a change of sign the sign test alone makes no decision. The input-only polynomial criterion remains applicable there. In the Newtonian model the same proof gives a global statement for pure powers since the kernel is constant.

## Context and sources

The equilibrium review gives context for the standard radial construction. The new test uses linear functionals of the profile with a polynomial certificate. The previous radial iteration is retained only as an equivalent numerical reformulation. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2447) · [arXiv 2305.02098](https://arxiv.org/abs/2305.02098)
