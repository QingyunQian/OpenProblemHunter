# Hidden-basin seeds from certified boundary cycles or a supplied trapping block

Part I replaces the boundary search by the return-map cycle problem only on the stated class, where determining those repellers already maps the basin boundaries. In Part II, pulling a neighborhood back from the supplied block gives certified exterior seeds but presupposes a region in the target basin.

**Block-free result.** On the spherical flows below, a cycle is hidden exactly when it lies between two repelling periodic orbits. Consecutive repellers single out one such attractor and directly give initial conditions. No attracting block, point on the target, or previously labelled basin is an input. I give a more general test with a different input requirement in Part II.

## I. A property that also locates seeds

Consider smooth autonomous fields on the two-sphere with just two equilibria, both hyperbolic sources. Off them suppose there are known cylindrical coordinates $`(\theta,z)\in S^1\times(-1,1)`$ approaching the poles uniformly as $`z\to\pm1`$, with positive angular speed bounded above and away from zero. There is a global transverse meridian at $`\theta=0`$. Assume its one-turn return $`T`$ extends to a $`C^1`$ map on $`[-1,1]`$ with $`T(\pm1)=\pm1`$, $`T'(\pm1)>1`$ and all interior fixed points hyperbolic. Require at least two attracting cycles. Use individual attracting periodic orbits as the attractors in this class. These conditions allow angular dependence and noncircular periodic orbits. Assume convergent validated enclosures of $`T,T'`$ on section intervals, including one-sided polar estimates. This is a **one-turn** data requirement. For example, a smooth scalar equation $`dz/d\theta=f(\theta,z)`$ on the closed cylinder with invariant ends gives these data by finite-time integration and the scalar variational equation.

**Criterion.** An attracting cycle is hidden if and only if there is a repelling cycle on each of its two sides. In particular each ordered pair of *consecutive repellers* gives exactly one hidden attracting cycle, all hidden cycles occur this way, and every point of the open meridian interval between the two repellers is a seed for that same cycle.

**Proof.** Uniqueness in the scalar equation gives increasing $`T`$ and the inverse is the backward turn. There are no higher-period section orbits. The zeros of $`D=T-\mathrm{id}`$ are simple and therefore finite by compactness. Immediately above the lower end $`D>0`$, and immediately below the upper end $`D<0`$. The zeros alternate, starting and ending with an attracting one in the interior. In each open gap between zeros the iterates move monotonically to the adjacent zero in the indicated direction, by continuity and monotonicity. Convergence on the meridian implies approach to the entire cycle by continuous dependence over the bounded time of a turn. The first and last attracting cycles therefore have seeds arbitrarily close to a pole. An interior attracting cycle has intervening repelling invariant circles shielding it from **both** poles. The polar components beyond these circles are open equilibrium neighborhoods. No trajectory from them crosses a repeller. Between two consecutive repellers there is precisely one attracting zero, and all section points between them approach it. This proves both assertions.

**Finite certificate without locating the attracting orbit.** Seek two disjoint ordered rational intervals each with strict negative and positive values of $`D`$ at its left and right endpoints and $`D'>0`$ throughout. On the closed gap between the intervals certify by a finite cover the disjunction $`D>0`$ or $`D<0`$ or $`D'<0`$. This excludes any further repeller while allowing the attracting zero anywhere inside. The two tests use only strict inequalities and must succeed for sufficiently small brackets of consecutive repellers, by hyperbolicity and compactness. The midpoint of the **gap between the brackets** is already an initial state. To ensure an off-orbit seed, choose a rational point there where $`D\ne0`$ by enumeration. A short open section interval and a finite flow box through it give open sets of seeds as well. This construction searches for the two repellers, without asking for inward-facing boundaries around the target. If there is a single repeller there is no hidden cycle.

For a decision with the candidate specified by ordinal position, isolate the repelling zeros only. Use the same disjunction on all remaining compact intervals beyond the polar collars, which are separately certified by $`D'>0`$. Strict signs at the ends of each repeller bracket and a strict derivative on it prove uniqueness. Enumerating finite lists and covers terminates, even if the requested cycle is self-excited. With $`k`$ repellers the attracting cycles are indexed $`1,\ldots,k+1`$ in order. Indices $`2,\ldots,k`$ pass the test. No grid of forward asymptotic destinations is needed. The argument uses the order structure of the section and does not assume a general position of numerically sampled basin boundaries.

## II. A broader separation theorem with a supplied block

Let $`\phi_t`$ be a smooth structurally stable flow on a closed connected smooth manifold with a Riemannian metric. Require hyperbolic equilibria, at least one unstable equilibrium and at least two attractors. For definiteness consider attractors given by nonempty compact trapping blocks $`U`$ with $`U=\overline{\operatorname{int}U}`$, $`U\ne M`$,


```math
\phi_t U\subset U\quad(t\ge0),\qquad
F(U)\subset\operatorname{int} U,\qquad F=\phi_1 .
```


The attractor is $`A=\bigcap_{n\ge0} F^n(U)`$. This is a local description. A compact domain with strictly inward field at its smooth boundary is an example. The nested images converge to $`A`$ in the sense of eventual containment in every neighborhood, by compactness. Its basin consists exactly of the points reaching the interior of $`U`$ at some nonnegative integer time. Here convergence to the attractor means distance tending to zero.

**Theorem.** Write $`X`$ for the vector field and $`P`$ for the finite equilibrium set. The following property of the surrounding geometry is necessary and sufficient for $`A`$ to be hidden in the sense of PC-14984. There is a smooth function $`g`$ with


```math
g|_P>0,\qquad g|_U<0,\qquad Xg>0\quad\text{on }g^{-1}(0).
\tag{1}
```


Thus the separator is a compact regular hypersurface, possibly disconnected. Only the direction of the field **on it** is tested. In the other case there is an orbit approaching an equilibrium in backward time that enters $`\operatorname{int}U`$ in forward time, allowing the constant orbit if the equilibrium is in $`A`$.

The condition is sufficient even without structural stability. The positive side cannot be left in forward time, so it supplies an open neighborhood of every equilibrium from which the target cannot be reached.


### What follows from the converse barrier literature

Equation (1) is a barrier certificate in exactly the positive-safe convention of [Ratschan, Definition 10 and Theorem 1](https://arxiv.org/pdf/1701.03948). His theorem assumes robust safety, disjoint closures of initial and unsafe sets, and bounded safe region in Euclidean space. He discusses the robust Morse–Smale converse of Wisniewski and Sloth, *IEEE Transactions on Automatic Control* 61, 1356–1361 (2016), reference 17. Here a small closed neighborhood of the equilibria plays the initial role, and the trapping block plays the unsafe role. They are separated for a hidden attractor.

In fact the shadowing step below upgrades hiddenness to exclusion of sufficiently small chains. This supplies robust safety in the usual bounded-velocity-error interpretation: start close enough to $`P`$ to allow the first jump, use uniform finite-time continuous dependence to bound the one-step errors, and if the perturbed path contacts $`U`$ between samples, follow the true field from contact to the next sample. The endpoint is in $`U`$ and all jumps can still be kept strictly below the excluded tolerance. In charts the one-step error is bounded by a constant times the velocity error by Gronwall and compactness. Thus where a converse applies, barrier existence is already expected from shadowing and that converse. I claim no new general converse theorem. I give a direct compact-manifold construction from time-one chains, with an explicit transverse smooth level. Enumerating positive witnesses is also standard once strictness is available. The additional decision argument identifies and computes a **complementary** positive witness on a local unstable disk without a supplied robustness radius. Part I is independent of this machinery and gives seeds from repelling geometry alone.

### Why the separator must exist

By the Lipschitz shadowing theorem for flows of [Palmer, Pilyugin and Tikhomirov](https://arxiv.org/pdf/1103.3210), structurally stable flows here shadow sufficiently accurate two-sided pseudotrajectories, even discontinuous ones, up to increasing time changes fixing zero. The error in space tends to zero with the local error on time intervals of length at most one.

A $`\delta`$-chain is a finite list starting in $`P`$ with $`d(Fx_i,x_{i+1})<\delta`$. Allow length zero. If arbitrarily fine chains end in $`U`$, join their nodes by following the true flow for one unit then jumping. Extend to negative times by the initial equilibrium and to future times by the orbit from the last node. Take the right-continuous convention. Any interval of length at most one sees at most one jump after its start. The resulting shadowing input error is at most $`L\delta`$, where $`L\ge1`$ bounds the Lipschitz constants of $`\phi_t`$ for $`0\le t\le1`$.

At one step beyond the last node the approximate orbit is in $`F(U)`$, a positive distance inside $`U`$. A sufficiently close shadow therefore enters its interior. The whole negative half of the true orbit stays arbitrarily close to the initial equilibrium because the time change maps that half-line onto itself. With a sufficiently small fixed error this even forces convergence to the equilibrium in backward time by hyperbolicity (see the local argument below). Pulling such an orbit back gives basin points arbitrarily close to the equilibrium. Conversely, if an equilibrium is in the closure of the basin, one jump from it to a nearby basin point and exact steps thereafter give chains of every accuracy.

Suppose now that $`A`$ is hidden. Choose $`\delta>0`$ for which **no** such chain ends in $`U`$. Let $`D`$ be the set of chain endpoints and $`K=\overline D`$. Each equilibrium is interior to $`D`$, and for $`x\in K`$ the open $`\delta`$-ball about $`F x`$ lies in $`D`$ by continuity and appending one jump. Hence $`F(K)\subset\operatorname{int}K`$ and $`K\cap U=\varnothing`$, the latter because $`U`$ is forward invariant and $`D`$ misses $`U`$. This construction proves existence. It will not be necessary to compute $`D`$.

Put $`S=\bigcup_{0\le t\le1}\phi_t K`$. It is compact, forward invariant and satisfies $`F(S)\subset\operatorname{int}S`$ since $`F`$ commutes with the flow. It misses $`U`$, as any intersection would imply $`F(K)\cap U\ne\varnothing`$. Take a smooth bump $`0\le\rho\le1`$, equal to one on $`S`$, with support disjoint from $`U`$ and mapped by $`F`$ into $`S`$. Such a neighborhood exists by the strict inclusion. Set


```math
G(x)=\int_0^2 e^{-t}\rho(\phi_t x)\,dt,\qquad
g=G-\tfrac12(e^{-1}-e^{-2}).
```


On the support of $`\rho`$ the integral is at least $`e^{-1}-e^{-2}`$ from times 1 to 2. On $`U`$ it vanishes. Differentiating by moving the endpoints gives


```math
XG=G-\rho+e^{-2}\rho\circ\phi_2 .
```


Where $`g=0`$ one has $`\rho=0`$, so $`Xg>0`$. This proves necessity. The exponential weighting produces strict transversality without regularizing a basin boundary.

## Finite tests without a known shadowing constant

Here are explicit data assumptions for the algorithm. Use an effective compact manifold with computable smooth charts, finite covers with arbitrarily small mesh, and an enumerable family dense in $`C^1`$ with computable first derivatives (for example rational trigonometric polynomials on a torus, or restrictions of rational polynomials on the sphere). The vector field and its first derivatives admit convergent uniform enclosures, as do the flow and its derivative on each fixed finite time interval. Give the equilibria with certified isolating charts and the trapping block with compact covers and effective open interior. These are local input data and regularity assumptions. Structural stability is a promise. No numerical rate for shadowing is required.

Run the following two searches in parallel, giving every finite candidate increasing precision.

* **Hidden certificate.** Enumerate the dense family for $`g`$. Certify the two strict sign conditions and cover the manifold by boxes on each of which either $`g>0`$, $`g<0`$, or $`Xg>0`$ is verified. These open conditions have a finite subcover when (1) holds. Compactness also gives strict positivity of $`Xg`$ on a thin closed band around zero, so sufficiently close $`C^1`$ approximations work. A successful test uses only field values, local signs and a hypersurface witness.
* **Self-excited certificate.** Search local unstable disks for a point entering the block after finitely many steps. The next paragraph explains why this is an effective positive test. A true witness exists for every self-excited case by the chain and shadowing argument.

### Computing a backward-asymptotic witness

In a hyperbolic equilibrium chart write $`F(u,s)=(Au+a(u,s),Bs+b(u,s))`$ in unstable and stable coordinates with adapted norms giving $`\max(\|A^{-1}\|,\|B\|)<r<1`$. Such norms follow, for example, by summing the squared norms of the iterates of each contracting matrix to obtain its positive Lyapunov form. The splitting and strict bounds are computable by separation from the unit circle. Use the maximum product norm and shrink to a closed ball where both remainders vanish at the origin and have Lipschitz bound $`\eta<1-r`$.

Prescribe a small unstable coordinate $`u_0=v`$. On sequences $`z_j=(u_j,s_j)`$ in this ball for $`j\ge0`$, with $`j`$ counting **backwards**, set


```math
u'_0=v,\quad
u'_j=A^{-1}(u_{j-1}-a(z_j))\ (j\ge1),\qquad
s'_j=B s_{j+1}+b(z_{j+1})\ (j\ge0).
```


The map sends the closed sequence ball into itself and contracts with constant at most $`r+\eta<1`$. Its unique fixed point is a backward orbit. Iterating from the zero sequence preserves convergence to zero as $`j\to\infty`$, hence so does the uniform limit. This proves the local assertion used above and gives continuous dependence on $`v`$. A finite number of iterations for the zeroth entry uses finitely many coordinates and has a geometric error bound from the ball radius. Continuous-time convergence follows by uniform continuity for one unit of time. Zero-dimensional blocks are simply omitted.

Enumerate rational $`v`$ and nonnegative integers $`n`$ and verify $`F^n z_0\in\operatorname{int}U`$ by finite enclosures. An orbit converging backward can first be pulled back far enough that the whole past is in the chart and $`v`$ is interior. Entry is open, so a rational parameter succeeds. Thus precisely one search terminates successfully. This proves a decision procedure without mapping the basins. It gives no uniform running-time estimate.

## Seeds and a nonvacuous example

For Part II alone, the barrier does **not** identify points of the target basin on its negative side. The following open set of exterior seeds follows from the supplied block alone, even in a self-excited case,


```math
F^{-1}(\operatorname{int}U)\setminus U .
```


Indeed for a boundary point of $`U`$ its preimage lies outside $`U`$ by strict trapping. Approximate the boundary point from inside and pull back. An open ball with closure outside $`U`$ and image strictly inside can be certified by enumeration. It lies on the negative side of the separator, since the positive side is trapped and a point of the separator immediately enters the positive side. The entire negative side need not be the target basin.

For an example satisfying both sets of assumptions, on the unit sphere take


```math
\dot{\mathbf x}=e_z\times\mathbf x+
 P(z)(e_z-z\mathbf x),\qquad
P(z)=-z(z^2-1/4)(z^2-9/16).
```


Both poles are hyperbolic sources, with real expansion rate $`21/64`$. Away from them longitude has speed one and $`\dot z=(1-z^2)P(z)`$. There are attracting cycles at $`0,\pm3/4`$ and repelling cycles at $`\pm1/2`$. The outer attracting cycles are self-excited by their respective poles. For the central cycle take $`U=\{|z|\le1/8\}`$, $`g=z^2-(5/8)^2`$. The separating flux is $`96525/8388608>0`$. All points with $`1/8<|z|<1/2`$ are exterior seeds, while $`1/2<|z|<5/8`$ illustrates the warning above.

This is a Morse–Smale flow. Its nonwandering set consists just of the listed hyperbolic elements by strict drift in each intervening strip. Connecting trajectories go from a repeller to an attractor and the invariant manifolds intersect transversely. Thus it belongs to the structurally stable class by the standard Morse–Smale structural stability theorem. The flux checks themselves are elementary and remain strict under small field perturbations. The general criterion uses shadowing for necessity, and need not apply to attractors with only a measure-theoretic basin or to nonhyperbolic bifurcations.

To apply **Part I** forget $`U`$ and $`g`$. At each simple interior zero of $`b(z)=(1-z^2)P(z)`$ the return derivative is $`\exp(2\pi b'(z))`$, also valid one-sided at the poles. The two repellers are at $`\pm1/2`$. They alone select the hidden cycle. To make the section geometry asymmetric, push this field forward by preserving longitude and changing latitude to


```math
\zeta=z+(1-z^2)y/8,\qquad
 (x',y')=(x,y)\sqrt{1-zy/4-(1-z^2)y^2/64},
```


where $`y`$ is the Cartesian second coordinate on the unit sphere. This is smooth including at the poles. The square root is positive and at fixed longitude $`\partial_z\zeta\ge1-3/16`$ since $`|z|\sqrt{1-z^2}\le1/2`$. The inverse is smooth by the nonzero latitude derivative and the nonsingular pole differentials. The pushforward is an angularly varying example of the same class.

Choose the meridian of original longitude $`\pi/2`$ as angular origin. The two repellers cut it at $`\pm1/2+3\sqrt3/64`$. Since $`.08<3\sqrt3/64<.09`$, every latitude in $`[.08,.09]`$ on that meridian is a seed. Only afterwards, for validation, the attracting cycle crosses at $`.125`$, so none is on the attractor. [Exact rational checks](check.py) give the brackets in [output.txt](output.txt).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
