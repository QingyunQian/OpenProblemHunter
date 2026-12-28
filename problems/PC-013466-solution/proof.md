# Continuation of homoclinic intersections in a bounded stable region

**Theorem.** In a holomorphic family of polynomial automorphisms of $`\mathbb C^2`$ of fixed dynamical degree $`d\ge2`$ with $`|\operatorname{Jac}|<1`$, every saddle bifurcation is a limit, within the family, of parameters with homoclinic tangency.

We prove the contrapositive locally. Dissipation is used to put one end of a homoclinic intersection in an intrinsically bounded stable region with escaping boundary. If there are no tangencies the incidence curve projects locally biholomorphically to the parameter. **Local invertibility alone does not give continuation.** The main point of this proof is a bound on escape of the other intrinsic coordinate, proved in Sections 2–6.

### Plan

For the unstable coordinate $`u`$ the required bound is

```math
\left|\frac{1}{u}\frac{du}{d\lambda}\right|
 \le C(1+\log^+|u|). \tag{1}
```

Large values of the logarithm of this derivative allow motion in $`\log u`$ at very little parameter cost. A hole in the forward filled set then forces growth. A coarse upper bound obtained from finite order limits how often the growth can be very fast. At the remaining steps, many unstable coordinates hit the same bounded part of the stable manifold at different times, up to very small errors at a common parameter. These sets must be disjoint after spacing the times, contradicting a planar area bound.

The [localized theorem](window.md) proves the stopping estimates by deterministic comparison as well. It allows a prescribed pair of saddles and detects tangencies approached by transverse hits even in the presence of persistent tangencies.

## 1. The incidence curve

First work locally with holomorphic compositions of generalized Hénon maps of fixed multidegree. Assume the family contains no homoclinic tangencies on this neighborhood. We use the following facts, with references to [DL] and [BS] below.

* The sets $`K_\lambda^\pm`$ of bounded forward and backward orbits are closed with open escape in the combined parameter and point variables. The two-sided bounded set $`K_\lambda`$ is locally uniformly bounded, by the usual Hénon filtration.
* For a continuing saddle $`p_\lambda`$, write $`F_\lambda`$ for the return iterate, $`U_\lambda(u),V_\lambda(v)`$ for injective entire unstable and stable parametrizations, zero at the saddle in intrinsic coordinates. They vary holomorphically locally and

```math
F_\lambda U_\lambda(u)=U_\lambda(a_\lambda u),
 \qquad F_\lambda V_\lambda(v)=V_\lambda(b_\lambda v),
 \qquad |b_\lambda|<1<|a_\lambda|.
```

* At a dissipative map the stable slice $`V^{-1}(K^-)`$ has a bounded component. This is stable disconnectedness in [DL, Section 4.2], by [BS, Theorem 7.3 and the proof of Corollary 7.4] applied to the inverse. In particular, unstable connectedness would force the modulus of the Jacobian to be at most one, which is impossible for the inverse.
* The intrinsic boundary of this slice is the intrinsic closure of transverse homoclinic points, by [DL, Lemma 4.1] applied to the inverse. In the ambient topology the transverse homoclinic points of any one saddle are dense in $`J^*`$, the closure of saddle periodic points [DL, Section 1.1].

Fix a base parameter and a saddle. Choose a bounded open $`D`$ in the stable coordinate with compact closure disjoint from zero, boundary entirely in backward escape and containing a transverse homoclinic intersection. Here are details. A bounded component of the slice containing zero could only be a singleton by invariance under $`b`$ and $`b^{-1}`$. In that case take a bounded neighborhood of the singleton with boundary missing the slice. The neighborhood contains nonzero homoclinic points by scaling, giving a bounded component away from zero. A bounded component can always be surrounded inside any prescribed neighborhood by an open set with boundary missing the slice. Intersect the closed slice with a sufficiently large closed ball, use equality of components and quasi-components for compact spaces to take a relatively clopen neighborhood of the component, then separate the two compact parts with an open neighborhood in the plane. Applied away from zero, this construction and the intrinsic boundary assertion give $`D`$ as claimed. Simple connectivity of $`D`$ is unnecessary.

Shrink parameter space so that the boundary continues to escape, and the chosen transverse point continues inside $`D`$. All estimates will be uniform on smaller compact parameter balls. We first restrict to a complex parameter line, with coordinate $`\lambda`$. Consider

```math
S=\{(\lambda,u,v):U_\lambda(u)=V_\lambda(v),\quad v\in D\}.
```

This is a Riemann surface, possibly disconnected, on which $`\lambda`$ is a local coordinate. Indeed $`u\ne0`$ and the two curve tangents are independent by hypothesis. Over compact parameter sets, $`v`$ stays in a fixed compact subset of $`D`$ since $`U_\lambda(\mathbb C)\subset K^-_\lambda`$. Also $`|u|`$ is bounded away from zero by compactness and injectivity of $`V_\lambda`$. Thus the part with parameter in a compact set and $`|u|`$ bounded is compact. Estimates on a line will use only uniform constants on parameter balls and unit-speed line coordinates.

## 2. A stopping estimate on the surface

Put

```math
h=\log|u'/u|,\qquad X=1+\log^+|u|,
```

where prime is differentiation with respect to $`\lambda`$. At a zero of the derivative set $`h=-\infty`$. At a point $`P=(\lambda_0,u_0,v_0)`$ of finite height $`H=h(P)`$ use the logarithmic coordinate

```math
w=\log(u/u_0),\qquad w(P)=0.
```

Use the pullback of the logarithm covering, so $`w`$ is single-valued there. Stop at the first of

```math
h=B<H,\qquad |w|=r,\qquad |\lambda-\lambda_0|=\delta. \tag{2}
```

The parameter disk is inside the working neighborhood. In the region before stopping $`w`$ is a local coordinate, and

```math
|d\lambda/dw|\le e^{-B}.
```

The stopped region has compact closure by Section 1 and bounded $`w`$. On it $`h`$ is harmonic, also at the finite lower threshold.

Use planar Brownian motion from zero in $`w`$, lifting it until stopping. Equivalently this is Brownian motion for the flat metric $`|dw|`$ on the lifted region. It exists up to the stop since there are no critical points on the compact closure. The projection is ordinary Brownian motion until then and the stop occurs by the first exit of the planar disk. The following facts will be used repeatedly.

1. The expected exit height is $`H`$ by bounded harmonic stopping.
2. The probability of reaching the parameter cutoff is at most

```math
r^2 e^{-2B}/\delta^2. \tag{3}
```

Indeed $`e^{-2B}|w|^2-|\lambda-\lambda_0|^2`$ is subharmonic in the flat charts and starts at zero. Apply the stopped submean inequality.
3. The probability of exiting at the circle in a set of angles is at most its normalized angular length. Continue the planar motion after any earlier stop and use the uniform first-exit law. If an open subdisk strictly inside $`|w|<r`$ is forbidden before the stop, the probability of a circle exit is at most one minus the probability that free planar motion visits that subdisk before exiting.

In particular if the upper bound for $`h`$ on the closed region is $`M`$, the probability of exiting at the circle or the parameter cutoff is at least

```math
(H-B)/(M-B). \tag{4}
```

These estimates allow multiple sheets. No global inverse in the logarithmic coordinate is assumed.

## 3. Two estimates at a fixed parameter

Use compact parameter sets slightly larger than the one under consideration. Constants may increase when these sets change. Choose $`D'\Subset D`$ compact containing all the $`v`$ coordinates under consideration. Put $`E_\lambda=V_\lambda(D')`$.

**Logarithmic distance.** There are uniform $`C,A`$ such that for $`s\ge1`$

```math
\int_{|u|\le s}\log^-\operatorname{dist}(U_\lambda(u),E_\lambda)\,dA(u)
 \le C s^{A},\qquad \log^- t=\max(0,-\log t). \tag{5}
```

Here $`dA`$ is planar area. To see this, along the compact portion of the embedded stable curve use a function $`L_\lambda`$ with local expression $`\log|g|`$ plus a smooth function near the curve, for $`g`$ a reduced local defining equation. It can be taken nonpositive, zero outside a bounded neighborhood, with

```math
dd^c L_\lambda\ge -C\omega_{\rm FS}
 \quad\text{near } K^-_\lambda,\qquad
 L_\lambda(z)\le \log\operatorname{dist}(z,E_\lambda)+C
 \quad\text{near }E_\lambda.
```

In detail, use the embedded disk pieces on a slightly enlarged compact parameter region in the $`v`$-plane. On overlapping charts the logarithms differ by smooth functions since defining equations differ by nonvanishing factors. Patch by a smooth partition of unity equal in sum to one near the curve. Cut off transversally away from it, and at the ends of the pieces only in the open backward-escape region near $`V_\lambda(\partial D)`$. Thus every cutoff where a logarithmic singularity would be multiplied by a varying total weight is disjoint from $`K^-_\lambda`$. The regular parts have uniformly bounded second derivatives on the required compact neighborhoods. This construction can be made locally in parameter and then estimated on a finite cover. The saddle is separated from the compact stable portion, so $`L_\lambda(p_\lambda)`$ is bounded below uniformly.

Pull back to $`U_\lambda(\mathbb C)\subset K^-_\lambda`$. The function

```math
L_\lambda(U_\lambda(u))+C'\log(1+\|U_\lambda(u)\|^2)
```

is subharmonic for large $`C'`$ and is uniformly bounded below at zero. Moreover $`\log(1+\|U_\lambda(u)\|^2)\le C s^{A_0}`$ on $`|u|\le s`$. Indeed divide $`u`$ by $`a_\lambda^k`$ to put it in a fixed disk with $`k=O(1+\log s)`$ and iterate the fixed-degree polynomial $`F_\lambda`$ with bounded coefficients. Apply the disk submean inequality at zero and the distance bound for $`L_\lambda`$ to get (5), increasing the exponent to include the area factor.

**Freezing a hit.** Suppose $`(\lambda,u,v)\in S`$ and $`k\ge0`$ with $`|u/a_\lambda^k|`$ bounded by a fixed constant. At a nearby parameter $`\mu`$ with $`k|\mu-\lambda|\le1`$, the normalized arguments $`u/a_\mu^k`$ stay bounded too. For sufficiently large uniform $`C`$,

```math
\operatorname{dist}(U_\mu(u),E_\mu)\le C e^{Ck}|\mu-\lambda|
 \quad\text{if } C e^{Ck}|\mu-\lambda|<1. \tag{6}
```

Indeed start at $`U_\lambda(u/a_\lambda^k)`$ and $`U_\mu(u/a_\mu^k)`$, with initial error at most $`C(1+k)|\mu-\lambda|`$. The orbit at $`\lambda`$ up to and including time $`k`$ is in $`K_\lambda`$. On a fixed larger compact set both first derivatives of the dynamics in space and parameter are bounded. Iterating the Lipschitz estimate, enlarging $`C`$ so the second orbit stays in that set, and comparing $`V_\lambda(v)`$ with $`V_\mu(v)`$ proves (6). The same argument through time $`k+l`$ bounds the error at that time relative to $`V_\mu(b_\mu^l v)`$ by $`C e^{C(k+l)}|\mu-\lambda|`$ whenever this bound is small. This last assertion also follows by comparing $`F_\mu^l`$ from the two nearby points at time $`k`$.

## 4. A coarse height bound

We first show on compact parameter subsets that

```math
h(P)\le C e^{C X(P)}. \tag{7}
```

Start at large height. At a center of height $`H`$ consider all points of $`S`$ with

```math
|\log|u/u_0||\le H^{-1/8},\qquad
 |\lambda-\lambda_0|\le e^{-H/4}.
```

If a point of height greater than $`2H`$ occurs there, restart at it. This must terminate. The total change in log modulus is bounded, and the sum of parameter displacements is arbitrarily small for large starting height. On the resulting compact part of $`S`$ the derivative is bounded. This reasoning applies on each line, and the displacement budgets are uniform. At termination it suffices to bound the final height as in (7), since $`X`$ changed by a bounded amount.

Apply (2) with $`B=H/2`$, $`\delta=e^{-H/4}`$ and any radius in $`[H^{-1/8}/2,H^{-1/8}]`$. Equations (3)–(4) and $`M=2H`$ give circle-exit probability at least $`1/4`$ for large $`H`$. Thus at least that fraction of every such circle occurs with an incidence point at parameter distance at most $`\delta`$. The resulting set of $`w`$ has area at least $`c H^{-1/4}`$. These sets are measurable, for instance by projecting the compact constraints with non-strict inequalities.

Write $`X_0=X(P)`$ at the final center. If $`H`$ is at most a fixed large multiple of $`X_0`$, (7) already holds. Otherwise (6) with $`k=O(X_0)`$ implies on the indicated set that

```math
\operatorname{dist}(U_{\lambda_0}(u_0 e^w),E_{\lambda_0})\le e^{-H/8}.
```

We can choose $`k`$ by dividing the hitting coordinate by the unstable multiplier at its actual parameter until bounded. The change of variables is injective on $`|w|\le1`$ with area factor comparable to $`|u_0|^2`$. Equation (5), with $`s=\max(1,e|u_0|)`$, therefore gives

```math
c |u_0|^2 H^{3/4}\le C s^A .
```

Since $`|u_0|`$ is bounded away from zero this proves (7), uniformly also for the initial center.

## 5. An escaping disk forces growth of $`h`$

Shrink the working parameter neighborhood if necessary. At the base parameter there is a nonzero unstable coordinate with forward escaping image. Otherwise the entire unstable curve lies in the compact two-sided bounded set, contrary to Liouville's theorem. Thus there is a fixed small disk about $`\zeta_*\ne0`$ of escaping unstable coordinates throughout this neighborhood.

At any incidence center put $`k=\lfloor\log^+ |u_0|/\log |a_{\lambda_0}|\rfloor`$. The modulus of $`u_0/a_{\lambda_0}^k`$ belongs to a fixed compact subinterval of $`(0,\infty)`$. Consequently there are fixed $`R>2`$, $`\eta>0`$ and $`\gamma>0`$ with the following property. Inside $`|w|<R-1`$ there is a disk of radius $`\eta`$ on which

```math
u_0 e^w/a_\lambda^k
```

belongs to the escaping disk whenever $`|\lambda-\lambda_0| X_0<\gamma`$. Indeed choose a logarithm sending the center to $`\zeta_*`$ at $`\lambda_0`$, with imaginary part bounded by $`\pi`$. Use boundedness of the logarithmic derivative of $`a_\lambda`$ and $`k=O(X_0)`$. This disk is forbidden to (2), since forward iteration of an escaping point cannot hit $`V_\lambda(D)`$. For free planar motion from zero the probability of encountering this disk before exiting radius $`R`$ is bounded below by $`\beta>0`$ independent of the center. This follows, for example, by covering the compact set of possible disk centers by a finite net at mesh $`\eta/4`$ and using positivity of the hitting probabilities for the smaller disks.

Fix nested parameter balls with room for the displacements below. Suppose (1) fails on the inner ball. We can start at a point with $`H-\log X_0`$ arbitrarily large.

**First stage.** Use $`r=R`$, $`B=H-1`$, $`\delta=A_1 e^{-H}`$ with $`A_1`$ so large that (3) is at most $`\beta/2`$. The hole applies when $`\delta X_0<\gamma`$. The probability of a circle or parameter exit is then at most $`1-\beta/2`$. Taking $`M`$ to be the maximum height over all incidence points with

```math
|\log|u/u_0||\le R,\qquad |\lambda-\lambda_0|\le\delta \tag{8}
```

and using (4) shows $`M\ge H+c_1`$ with a fixed $`c_1>0`$. Compactness gives such a maximizing point. Move the center there. This step need not follow a specified sheet.

The construction can continue since after $`l`$ steps $`X\le X_0+Rl`$ and $`h\ge H+c_1 l`$. Hence every $`\delta X`$ is small and the sum of displacements is small, with the initial excess chosen sufficiently large. In particular one reaches a center with

```math
H\ge 8\log(2+X_0)+C_1
```

for any prescribed large fixed $`C_1`$, now using $`H,X_0`$ at the new center.

**Second stage.** Use $`r=R`$, $`B=H/2`$, $`\delta=e^{-H/4}`$. Again the parameter cutoff costs at most $`\beta/2`$ and the hole applies. This time (4) gives $`M\ge(1+c_2)H`$ for a fixed $`c_2>0`$. Move to a maximum in (8) at each step. The linear bound on $`X`$ and geometric increase of the heights keep the hole condition valid for all steps and keep the parameters in a compact subball, taking $`C_1`$ large. Denote these centers by $`P_i=(\lambda_i,u_i,v_i)`$ and their heights by $`H_i`$, indexed from the start of the second stage. Then

```math
H_{i+1}\ge(1+c_2)H_i,\qquad
 |\log|u_{i+1}|-\log|u_i||\le R,\qquad
 |\lambda_i-\lambda_\infty|\le 2e^{-H_i/4} \tag{9}
```

for a common limiting parameter, by summing the displacement bounds.

## 6. Too many separated visits to a bounded stable region

Normalize **at the limiting parameter** $`\mu=\lambda_\infty`$. Let

```math
k_i=\left\lfloor\frac{\log^+|u_i|}{\log |a_\mu|}\right\rfloor .
```

By (7) and (9) there are constants $`c,C,L>0`$ such that for all sufficiently large $`i`$

```math
ci\le k_i\le Ci,\qquad |k_{i+1}-k_i|\le L,
 \qquad \log H_i\le Ci. \tag{10}
```

Indeed the lower exponential growth of $`H_i`$ and its upper bound exponential in $`X_i`$ force a linear lower bound on $`X_i`$. Its linear upper bound comes from (9).

Call a step moderate if $`H_{i+1}\le T H_i`$, where $`T>1+c_2`$ is a large **fixed** number to be chosen. For each moderate step repeat (2) at $`P_i`$ with $`B=H_i/2`$, $`\delta=e^{-H_i/4}`$ and $`1/2\le r\le1`$. The upper bound $`M=H_{i+1}`$ applies because we took a maximum over (8). Thus (3)–(4) give circle-exit probability bounded below by a positive constant depending on $`T`$, for all sufficiently large $`i`$. The same angular argument as in Section 4 produces a set of area at least $`c_T>0`$ of coordinates

```math
\zeta=u_i e^w/a_\mu^{k_i},\qquad 1/2\le |w|\le1,
```

in a **fixed finite annulus**, for which $`u_i e^w`$ hits the stable region at some parameter $`\lambda`$ with $`|\lambda-\mu|\le3e^{-H_i/4}`$. The Jacobian of this change from $`w`$ is bounded above and below uniformly and the map is injective on that disk.

For all those $`\zeta`$, (6) and its forward version give for $`0\le l\le c_3 H_i`$

```math
\big\|F_\mu^{k_i+l} U_\mu(\zeta)-V_\mu(b_\mu^l v)\big\|=o(1) \tag{11}
```

uniformly, with $`v\in D'`$ from the hit and a sufficiently small fixed $`c_3>0`$. Indeed $`k_i=O(i)`$, $`H_i`$ grows geometrically, and the multiplier normalization at $`\lambda`$ differs from that at $`\mu`$ by a factor tending to one. Thus at time $`k_i`$ the orbit is close to $`E_\mu`$. For all $`l`$ from a fixed integer $`l_0`$ through $`c_3 H_i`$ it is in a neighborhood of the saddle separated from $`E_\mu`$, by uniform contraction of $`b_\mu^l D'`$ to zero. This is the reason the stable region was chosen away from the saddle.

We spell out the count of indices because the $`k_i`$ need not increase monotonically. Choose a fixed integer $`Q`$ large enough that

```math
k_{Qm}-k_m\ge c Qm/2
```

for large integers $`m`$, by (10). The number of nonmoderate steps from $`m`$ to $`Qm-1`$ is at most $`C Qm/\log T`$, by multiplying their growth factors and using (10), increasing $`C`$ if needed. Choose $`T`$ so large that $`LC/\log T<c/4`$. Each integer level between the two endpoint indices has a first upward crossing in that interval. At most $`L`$ levels are crossed by any one step, so at least $`c Qm/4`$ levels have a moderate first crossing. The starting indices of those steps are within $`L`$ of the levels. Thus there are unboundedly many distinct moderate starting indices, even after spacing them by at least $`l_0`$.

For this block all those indices differ by at most $`C Qm`$, smaller than $`c_3 H_m`$ for large $`m`$. By (11) the sets of $`\zeta`$ for any two selected indices are disjoint. The earlier hit keeps the orbit near the saddle at the later hit time. Each set has area at least $`c_T`$, contradicting the fixed finite annulus. This rules out the first stage starting with arbitrarily large excess and proves (1).

## 7. From the bound to stability

On a smaller parameter ball, take any local intersection in $`S`$ and continue on a finite piecewise smooth path. In any unit complex direction (1) applies with uniform constants as observed in Section 1. Along the path $`X=1+\log^+|u|`$ has upper growth at most $`CX`$ per unit length. Gronwall's inequality bounds it on the entire path. By compactness on bounded parts of $`S`$ and the implicit function theorem the lift cannot stop. More explicitly, at a putative endpoint take a convergent subsequence along the lift. The local inverse at its limit contains one of the late lift points and continues it over the whole remaining short path, by local uniqueness. The same reasoning applies in several parameters, using line restrictions for the derivative and the full implicit function theorem for continuation. Monodromy on the ball gives holomorphic graphs over the whole ball. Their values in phase space are homoclinic points in $`K_\lambda`$.

Include all forward and backward return iterates of these graphs. At the base parameter this set is dense in $`J^*`$. In fact the disk in $`V(D)`$ through the chosen transverse homoclinic point is transverse to $`W^u(p)`$. Its backward return iterates approximate arbitrary compact local disks of $`W^s(p)`$ in $`C^1`$ by the inclination lemma, first at $`p`$ and then by further fixed backward iterates. Consequently every transverse homoclinic point is approximated by intersections of $`W^u(p)`$ with these iterated disks. Moving them forward to $`V(D)`$ identifies them with points of $`S`$ at the base. This proves the density assertion using Section 1.

Apply [DL, Proposition 3.14]. A family with Jacobian of modulus strictly below one is substantial in its terminology. We have a branched holomorphic motion in the two-sided bounded sets, dense in $`J^*`$ at one parameter, exactly the required hypothesis. The conclusion is weak stability. In particular no uniform choice of intrinsic bounds for all initial intersections was required. The **parameter ball** was common to them.

## 8. General holomorphic families of fixed dynamical degree

We include the passage across exceptional parameters. In a parameter ball without tangencies, [DL, Proposition 1.1] gives local holomorphic polynomial conjugacies to compositions of fixed multidegree off a proper analytic subset. Apply Sections 1–7 there. Conjugacy preserves both the intersection condition and periodic multipliers.

Fix a period test $`n`$. Each map has exactly $`d^n`$ fixed points of its $`n`$-th iterate counted with multiplicities [FM, Section 3]. One can see the count in Hénon coordinates by writing cyclic recurrence equations with one variable per factor for the repeated composition. Each leading equation is a nonzero pure power of its respective variable. There are no intersections at infinity, and eliminating the successive coordinates recovers the fixed-point scheme. Thus the intersection count is the product of the factor degrees. Individual polynomial conjugacy preserves multiplicities.

The number of saddle points for this period test is locally constant off the exceptional subset, hence constant there in the ball, since the complement of a proper complex analytic subset is connected. At an exceptional parameter restrict to a complex line whose small punctured disk misses that subset. All fixed points remain locally bounded at the puncture. Indeed isolate the finitely many central fixed points in disjoint bounded neighborhoods and use conservation of local multiplicity. Their counts already exhaust $`d^n`$. On the punctured disk the saddle points continue locally without changing type and form a finite covering by constancy of count and simplicity. A finite power substitution kills their monodromy, and each bounded branch extends through the center. Its unstable multiplier and stable multiplier, distinguished by modulus off the center, are bounded holomorphic functions and also extend. The stable multiplier and the reciprocal unstable multiplier have modulus strictly below one at the center by the maximum principle. Thus every extended saddle remains simple and no two can merge. Conversely each central saddle persists locally. The same count therefore holds throughout the ball.

This works for every $`n`$ on the **same** ball. Simplicity, local constancy of each count and monodromy on the ball give persistence of all saddles without type change. This is weak stability, proving the contrapositive and the theorem.

## Sources

* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of C²](https://arxiv.org/abs/1305.2898), especially Sections 1, 3, 4 and 6. The proof above replaces the critical-point argument in the semi-parabolic basin by an estimate on the incidence curve.
* [BS] E. Bedford and J. Smillie, [Polynomial diffeomorphisms of C² VI, Connectivity of J](https://arxiv.org/abs/math/9612203). We use the implication in the proof of Corollary 7.4 as explained in [DL, Section 4.2]. See the audit on the direction of the implication.
* [FM] S. Friedland and J. Milnor, [Dynamical properties of plane polynomial automorphisms](https://deserti.perso.math.cnrs.fr/biblio/FriedlandMilnor_dynamicalpropertiesofplanepolynomialautomorphisms.pdf), Sections 2–3.
* G. Buzzard, S. Hruska and Yu. Ilyashenko, [Kupka–Smale theorem for polynomial automorphisms of C² and persistence of heteroclinic intersections](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf). Related continuation question. Here the no-tangency assumption and the stable region are essential to our proof of actual continuation over a ball.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
