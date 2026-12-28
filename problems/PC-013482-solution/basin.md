# One connected basin over infinitely many fiber components

**Strengthening.** For every $`0<|\lambda|<1`$ and every degree $`d\ge4`$, there is a monic example with two distinct Julia critical values for which **one** two-dimensional attracting Fatou component meets the invariant fiber in the union of **all** the bounded one-dimensional Fatou components. There are infinitely many of them. This holds over every sufficiently small base disk. It also holds for the sextic in the [first proof](proof.md). There is a cubic version with just one Julia critical value.

The mechanism uses the permutations of inverse images around critical values. We construct loops inside the attracting basin in two dimensions that induce all the permutations needed for transitivity, including loops corresponding to critical values on the one-dimensional Julia set.

## 1. Fiber polynomials

Let $`d\ge4`$ and $`m=d-3`$. For $`c>0`$ set

```math
b=\frac{\int_0^1 x^2(x+c)^m\,dx}{\int_0^1 x(x+c)^m\,dx},\qquad
 A=\frac{1-b}{\int_0^b x(b-x)(x+c)^m\,dx}.
```

Here $`0<b<1`$ and $`A>0`$. Put

```math
P(0)=1,\qquad P'(x)=A x(x-b)(x+c)^m .
```

The integrals give $`P(1)=1`$ and $`P(b)=b`$. Choose $`c`$ so that

```math
A\int_{-c}^0 x(x-b)(x+c)^m\,dx=1 .
```

The left side is positive and continuous, tends to zero at zero and tends to infinity at infinity. Indeed at zero $`b`$ tends to $`(m+2)/(m+3)`$ and $`A`$ has a finite positive limit. At infinity $`b\to 2/3`$, $`A`$ is comparable to $`c^{-m}`$ and the integral is comparable to $`c^{m+3}`$ by scaling. Thus $`P(-c)=0`$ for a suitable $`c`$.

The critical points are $`b,0,-c`$ with values $`b,1,0`$. The polynomial decreases strictly from 1 to $`b`$ on $`[0,b]`$. On $`[b,1]`$ it increases and is strictly convex, as is seen from its derivative. Hence $`P'(1)>1`$, and all of $`(0,1)`$ converges to the superattracting fixed point $`b`$. Both 1 and its preimage 0 are on the Julia set. The cubic case uses $`m=0`$ with no condition at $`-c`$, so there are only the two critical values $`b,1`$.

Use

```math
F(z,x)=(\lambda z,P_z(x)),\qquad P_z(x)=P(x)+z(1-x)^2 .
```

To make the fiber monic set $`w=sx`$ with $`s^{d-1}`$ equal to the positive leading coefficient of $`P`$. All arguments below apply equally to the sextic of the first proof. The needed data there are the same real interval, the unique simple critical point 0 over 1, the superattracting fixed point $`b`$, and the remaining critical points over 0. The cubic factor of that sextic has no repeated root since it is nonzero at both stationary points.

## 2. Fiber components

Let $`V`$ be the one-dimensional immediate basin of $`b`$. It contains $`(0,1)`$. For small $`t>0`$ there are opposite-sign points $`x_\pm(t)`$ near the strict nondegenerate maximum at zero with $`P(x_\pm)=1-t`$. The negative one lies outside $`V`$. Indeed, if there were a path in $`V`$ joining them, concatenation with its reversed conjugate would have odd winding about 0. The maximum principle applied to $`P^j-b`$ on the bounded complementary region containing 0 would give convergence there as on the loop, impossible at 0. This is the argument in the first proof.

The map $`P:V\to V`$ is onto. The component of $`P^{-1}(V)`$ containing $`b`$ is $`V`$ by invariance and connectedness, and the map on that component is proper since $`P`$ is proper. The same surjectivity holds onto $`V`$ for each component of $`P^{-1}(V)`$. For a point in the component of $`x_-`$ take successive preimages of arbitrary depth. Their first entry times in $`V`$ are respectively $`1,2,\ldots`$ starting at $`x_-`$. These give infinitely many distinct components since on each basin component that entry time is constant. Indeed images of a connected set stay connected in the basin, so a first visit to $`V`$ for one point forces a visit for the entire component.

For clarity, every bounded fiber Fatou component here is in this basin. One way to check this is to use the hyperbolic surface

```math
X=\widehat{\mathbb C}\setminus\{0,1,b,\infty\}.
```

The omitted set is forward invariant and contains all critical values. The unbranched covering $`P:P^{-1}X\to X`$ is a local isometry of Poincaré metrics. The inclusion $`P^{-1}X\subset X`$ contracts those metrics strictly by Schwarz–Pick and the equality case, since there is an additional preimage of $`b`$ outside the omitted set ($`b`$ has local degree two). Hence $`P`$ expands the metric of $`X`$ strictly at every point of $`P^{-1}X`$, uniformly by a factor greater than one on compact subsets of $`P^{-1}X`$.

A Fatou point outside the basins of infinity and $`b`$ could never land on the omitted set, since 1 is repelling and 0 maps to it. Its orbit must visit some compact subset of $`X`$ infinitely often. To see this, take disjoint small neighborhoods of the omitted points, the ones at $`b,\infty`$ inside the two basins. A point close to 0 maps near 1, and a point close to 1 cannot stay there forever unless it equals 1, by local expansion. Choose these neighborhoods so that transitions within their union from 0 or 1 can go only to the neighborhood of 1. Each return to the compact complement has a predecessor in its compact preimage inside $`P^{-1}X`$. Thus the derivative norms in the $`X`$ metric become unbounded along the return sequence, and so do spherical derivative norms by compactness of the endpoints. This contradicts normality. Convergence to $`b`$ on a nonempty open part of a Fatou component forces convergence on the entire component by normality and the identity theorem. The escape basin of a polynomial is connected, also seen by the maximum principle since any bounded component would have uniformly bounded boundary iterates. This proves the assertion.

## 3. A sector and two kinds of loops

Let $`\mathcal B`$ be the basin of $`(0,b)`$. There are constants $`\eta,\epsilon,\delta>0`$ such that

```math
0<t<\delta,\quad |z|<\epsilon,\quad |x-(1-t)|<\eta t
 \quad\Longrightarrow\quad (z,x)\in\mathcal B.                    \tag{1}
```

For the relative error recursion of the [first proof](proof.md), now $`e_0<\eta`$. The same bound on the sum of the real comparison distances gives $`e_j\le C(\eta+|z|)`$ up to the first exit. Choosing both constants sufficiently small puts the exit point in a fixed neighborhood of the compact real exit segment inside the basin. This proof needs only $`P(1)=1`$, $`P'(1)>1`$ and the real basin interval up to 1.

Fix a regular value $`x_*\in(b,1)`$. In target coordinates $`(Z,X)`$ the preimages under $`F`$ have base $`Z/\lambda`$ and satisfy $`P_{Z/\lambda}(x)=X`$. Off the critical values they form an ordinary degree-$`d`$ covering. We realize in $`\mathcal B`$ based loops at $`(0,x_*)`$ inducing the fiber monodromies about the finite critical values. All loops can be kept over arbitrarily small target base disks. A path to a small circle, the circle, and the path reversed are understood in each case.

**Value $`b`$.** Use a little circle in the invariant line contained in $`V`$, approached along the interval from $`x_*`$.

**Value 1.** Approach $`(0,1-t)`$ along the interval. The unique critical point over 1 at $`Z=0`$ is simple, so its continued critical value is $`v(Z)=1+Z/\lambda+O(Z^2)`$ by differentiation. Keeping $`X=1-t`$, encircle the unique nearby solution of $`v(Z)=1-t`$ once in the $`Z`$-plane, within $`|Z|=O(t)`$. The loop and its connector from $`Z=0`$ are in the basin by (1). Near this critical value the discriminant has just one smooth sheet. In coordinates $`(Z,X-v(Z))`$ the loop has winding one in the second coordinate and thus gives the same permutation as the positive fiber circle around 1. The comparison homotopy only needs to lie in the regular-value space.

**Value 0 when present.** Let $`t>0`$ be small and $`a=t^{3/4}`$. Approach $`(0,a)`$ along $`(0,1)`$ with a small semicircular detour around $`b`$ inside $`V`$. Then move $`Z`$ along $`[-t,0]`$ from 0 to $`-t`$ with $`X=a`$. This connector is in the basin. Indeed $`P(a)+Z(1-a)^2`$ is real and just below 1, so (1) applies after a single step. At $`Z=-t`$ use the circle $`|X|=a`$. On it

```math
P(X)-t(1-X)^2=1-t+O(a^2+ta)=1-t+o(t).
```

Again (1) applies after one step, since $`|\lambda|t`$ is small.

All the critical values of $`P_{Z/\lambda}`$ coming from 0 as a **value** lie at distance $`O(t)`$ from 0 when $`|Z|\le t`$. Indeed near a critical point $`x_c`$ of multiplicity $`j`$ as a zero of $`P'`$, the perturbed critical points have $`|x-x_c|=O(t^{1/j})`$ by the derivative equation. Then $`P(x)-P(x_c)=O(t^{1+1/j})`$ and the direct perturbation is $`O(t)`$. The remaining critical values stay away from 0. Since $`t=o(a)`$, both the connector at $`X=a`$ and the circle at every intermediate $`Z`$ avoid all critical values. Sliding the circle back along the connector therefore gives exactly the monodromy around 0 on the invariant line. This works even for a multiple critical point or several critical points sharing that value.

The indicated one-dimensional loops generate the fundamental group of the plane punctured at these critical values. For example choose the connector to 0 to bypass $`b`$ above its small circle, with the connectors separated slightly into a system of arcs disjoint except at $`x_*`$. The corresponding circles on the ends of the arcs give the usual generators. The polynomial covering of this punctured plane is connected, since its domain is the plane with finitely many points removed. Hence the permutations act transitively on the $`d`$ inverse points.

## 4. Pulling the connectivity back through the entire basin

Fix a sufficiently small disk $`|z|<r`$. Construct the target loops above inside $`|Z|<|\lambda|r`$. Their lifts all stay in $`|z|<r`$ and lie in $`\mathcal B`$ by backward invariance. One inverse point of $`(0,x_*)`$ is in $`\{0\}\times V`$, for example by the strictly increasing branch on $`[b,1]`$. Transitivity now puts **every** inverse point in the same component of the restricted basin as $`(0,b)`$. This conclusion holds for each smaller $`r`$ as well.

Take any $`(z,x)`$ in the restricted basin. For large $`N`$ the $`N`$-th iterate can be joined to $`(0,x_*)`$ in the basin over $`|Z|<|\lambda|^N r`$. First go to $`(0,b)`$ by a straight segment in a small convex attracting neighborhood, then follow the invariant real interval. Lift this path starting at the preceding iterate. The base radius increases by just the factor $`1/|\lambda|`$. Continuous lifting is possible even at a multiple root, since the roots of a continuous path of polynomials of fixed degree with constant leading coefficient can be enumerated continuously on an interval. Indeed continuity as unordered multisets follows by small separating circles and Rouché's theorem. Split into smaller clusters near every nontotal collision and induct on degree, gluing along successive intervals by permutations. At a total collision all roots approach the same point, permitting the enumerations on the complementary intervals to join continuously.

The lifted path ends at an inverse point of $`(0,x_*)`$. Connect that point back to $`(0,x_*)`$ in the new disk by the preceding paragraph. Iterating this construction $`N`$ times connects the initial point to $`(0,x_*)`$ inside the prescribed disk. Thus the whole restricted basin is connected.

This open basin is a Fatou component. On a Fatou component meeting it, every subsequential normal limit must equal the attracting fixed point by the identity theorem, so the entire component belongs to it. Its slice is exactly the fiber basin described in Section 2. In particular there are infinitely many bounded fiber components in this one slice. All statements concern the intersection equality in the problem. The example has no implication of wandering.

Finally degree four is minimal for such a construction requiring a finite attracting fixed point and two distinct Julia critical values. The immediate basin must contain a critical point. Otherwise its proper self-map would be an unbranched covering and hence a local isometry in the hyperbolic metric of that bounded domain, impossible at the attracting fixed point. Two further critical points are needed for the two Julia values. The cubic variant has two distinct finite critical points and lies outside the family $`w^d+c(z)`$ in [Ji and Shen, Theorem 1.1](https://ems.press/content/serial-article-files/52483).

The same local examples occur at regular polynomial skew products by changing the first coordinate to $`Q(z)=\lambda z+z^d`$. In the base linearizing coordinate, normalized to derivative one as in the first proof, the perturbation coefficient is $`z+O(z^2)`$. The estimate (1) is unchanged after adjusting constants. In the argument at 0 the connector now introduces an additional $`O(|Z|^2)`$, uniformly negligible relative to the real distance from 1 which is bounded below by a positive constant times $`a^2+|Z|`$. The circle estimate likewise changes by $`O(t^2)`$. The moving value at 1 has the same derivative. Thus all the arguments apply in sufficiently small linearizing disks. The highest homogeneous coordinate forms are nonzero multiples of $`z^d,x^d`$, so the map extends regularly to the projective plane.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
