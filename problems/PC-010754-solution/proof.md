# A split heteroclinic intersection prevents unique continuation

**No under the definition in the question.** The starting point is allowed to be a nontransverse intersection, and extension along a path requires a *unique* continuous choice with that initial value. We construct an example where every sufficiently close path has at least two continuous choices on the **entire** interval.

There is a distinction here from [Buzzard, Hruska and Ilyashenko, Theorem 1.5](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf#page=3). Their conclusion gives a continuous choice of intersections along a nearby path. The two choices below are consistent with such existence. The argument concerns the stated uniqueness property and makes no claim against the existence theorem.

The [extension to all degrees](branches.md) produces a growing number of endpoint choices and full symmetric monodromy of the split intersections.

## 1. A scalar equation in a full coefficient neighborhood

Let $`n\ge3`$, write $`h\in\mathbb C^{n-2}`$ and consider

```math
g_{b,t}(x,y,h)=(x^2-2+t-by,\ x,\ h/2).
```

For $`b\ne0`$ this is a polynomial automorphism of degree two, with inverse

```math
(X,Y,H)\longmapsto (Y,(Y^2-2+t-X)/b,2H).
```

We first work near the limit map $`g_{0,0}`$ to construct an orbit equation. All the maps used in the counterexample itself have nonzero $`b`$ or are nearby automorphisms.

Define a real sequence by

```math
x_0=0,\quad x_1=-2,\quad x_i=2\ (i\ge2),\qquad
x_{-j-1}=-\sqrt{x_{-j}+2}\quad(j\ge0).
```

After its first application the negative inverse branch stays on
$`[-\sqrt2,-\sqrt{2-\sqrt2}]`$, an invariant interval on which its derivative has modulus at most $`1/(2\sqrt{2-\sqrt2})<1`$. The negative-time limit is $`-1`$. Thus $`Z_i=(x_i,x_{i-1},0)`$ is an entire orbit from $`p_0=(-1,-1,0)`$ to $`q_0=(2,2,0)`$. Both fixed points are simple. Their continuations for nearby automorphisms are hyperbolic saddles with one unstable direction each, by the limiting eigenvalues $`-2`$ or $`4`$, zero, and $`1/2`$ in the additional directions.

Let $`\mathcal E`$ be the complex Banach space of bounded two-sided sequences of vectors with a limit at each end, in the supremum norm. For an arbitrary quadratic polynomial map $`g`$ near $`g_{0,0}`$, solve for $`Y\in\mathcal E`$ near $`Z`$ the equations

```math
g(Y_i)-Y_{i+1}=0
```

with just the **first component at time zero** replaced by $`(Y_0)_x=u`$. These equations give a holomorphic map of Banach spaces with the coefficients and $`u`$ as parameters. Its derivative in $`Y`$ at the base solution is invertible, as follows.

* For a prescribed right side, the first coordinate increment at time zero is given. For $`i\ne0`$ the remaining first-coordinate equations have the form $`2x_i X_i-X_{i+1}=r_i`$. Divide by $`2x_i`$ and put the known $`X_0`$ on the right where needed. The shift on the remaining entries has norm at most $`1/(2\sqrt{2-\sqrt2})<1`$ after this division. The Neumann series gives a bounded inverse on the space with limits at both ends, since division, the cut shift and uniform limits preserve this property.
* The second coordinate increments are determined directly by $`X_i`$ and the prescribed residual, since the second output is $`x`$.
* On the additional coordinates the derivative is one half the identity minus the bilateral shift, invertible by factoring the shift and using the Neumann series once more.

By the implicit function theorem there is a holomorphic solution $`Y(g,u)`$, and the missing equation is the one scalar residual

```math
P(g,u)=\big(g(Y_0(g,u))-Y_1(g,u)\big)_x=0.
```

Every such zero gives a full orbit. Its end limits are the continued fixed points, by taking limits in the equations and using local uniqueness of each fixed point. For automorphisms it follows that $`Y_0(g,u)`$ is in $`W^u(p(g))\cap W^s(q(g))`$. Distinct $`u`$ give distinct points by their first coordinate. This construction holds in the **ambient coefficient space**, so a path leaving the two-parameter example is covered.

## 2. An actual invertible map with a double root

At $`b=0`$ let $`q(t)`$ be the scalar fixed point near 2, so $`q=q^2-2+t`$. The positive-time first coordinates from index two onwards equal $`q(t)`$, and the one at index one equals $`-q(t)`$. Indeed the forward tail stays near the expanding fixed point and must equal it by contraction of the local inverse. The negative branch at time one then gives the indicated sign. Thus

```math
P(g_{0,t},u)=u^2-2+t+q(t),\qquad q(0)=2,\quad q'(0)=-1/3.
```

At the origin $`P=P_u=0`$, $`P_{uu}=2`$ and $`P_t=2/3`$. The implicit function theorem applied to $`(P,P_u)`$ gives a double zero $`(t_b,u_b)`$ for every sufficiently small $`b`$, still with $`P_{uu}P_t\ne0`$.

Fix such a $`b\ne0`$, take $`f=g_{b,t_b}`$ and $`z=Y_0(f,u_b)`$. The dimensions are $`1`$ and $`n-1`$. The double zero really gives a nontransverse intersection. For example differentiating the orbit in $`u`$ at the double root gives a variational solution on the whole orbit, with first coordinate one at time zero. Its increments have zero limits at both ends since the limiting derivatives have no eigenvalue one. It is tangent to both invariant manifolds (equivalently, use the local stable and unstable graph characterizations on the two tails). Nontransversality also follows directly from the splitting below and uniqueness of local transverse intersections of the two continued plaques. The nearby orbits remain uniformly near both tails, so they lie in the same continued local plaques after fixed finite forward and backward times.

## 3. Every nearby path has two lifts

By Weierstrass preparation in $`u`$ about $`(f,u_b)`$, the two nearby roots, with multiplicity, are

```math
u=A(g)\ \pm\sqrt{B(g)},\qquad A(f)=u_b,\quad B(f)=0,
```

where $`A,B`$ are holomorphic on a full coefficient neighborhood. In fact $`B`$ has nonzero derivative along the $`t`$ direction, by writing $`P`$ as a unit times $`((u-A)^2-B)`$ and using $`P_t\ne0`$. Shrink so that both roots always stay inside the sequence construction and the marked saddles are on their simple local sheets.

Take an irreducible component containing the $`t`$-line at this $`b`$. Such a component exists by irreducibility of the line. In fact postcomposition by translations preserves any irreducible component, since the closure of the image of the component times the translation group is irreducible and contains the component. Thus this direction is available even with a component specified at $`f`$.

Choose the short marked path $`g_{b,t_b+s\delta}`$, $`0\le s\le1`$, with $`\delta`$ sufficiently small and nonzero that its image is inside this neighborhood and $`B`$ is nonzero at the endpoint. It is in the prescribed saddle-type domain on the local sheet. By compactness and openness, for some $`\epsilon>0`$ every admissible path $`\widetilde g(s)`$ within $`\epsilon`$ starting at the same marked map stays inside the neighborhood and ends where $`B\ne0`$.

Any continuous complex function on an interval admits a continuous square root. Choose a continuous argument on each interval of nonvanishing and set the square root to zero on the zero set. Continuity at every zero follows from its modulus. Apply this to $`B(\widetilde g(s))`$ and denote the resulting root by $`r(s)`$. Then

```math
z_\pm(s)=Y_0\big(\widetilde g(s),A(\widetilde g(s))\pm r(s)\big)
```

are continuous heteroclinic selections, both starting at $`z`$, and they have different endpoints. Further contacts with the discriminant, even infinitely many, do not obstruct either choice. Hence no path in this uniform neighborhood gives uniqueness, which disproves global persistence as defined.

The same issue with uniqueness is already local in two dimensions if the extra coordinates are dropped. Restricting the starting points to transverse ones, or asking only for the existence of a lift, would remove this particular obstruction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
