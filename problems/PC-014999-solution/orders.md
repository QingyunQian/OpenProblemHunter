# The smallest exceptional set, varying targets and the distribution of orders

This supplement gives a second route to the fixed-target result and three refinements. We use the [inverse-island estimates proved with PC-15000](https://github.com/QingyunQian/OpenProblemHunter/blob/6785b2187e268d5d929985baae7b3fd309eee7be/problems/PC-015000-solution/islands.md), called the island lemma below. Those estimates do not depend on the boundary argument of the [original proof](proof.md). In particular this route avoids the dynamical regularization preprint.

Write $`T=T_c`$, $`F_n=f_\lambda^n(c)`$, $`D_n(a)=[F_n=a]`$, with equation multiplicities, and $`[z,w]`$ for chordal distance.

## 1. Optimal exclusions for the problem as stated

Omit finitely many entire-base coincidences as allowed in the question.

* If there is no identical orbit relation and $`T\ne0`$, the **minimal** exceptional set is precisely the constant points exceptional for every map. It has size at most **one**.
* If there is no identical orbit relation and $`T=0`$, the minimal set is empty.
* For an identical orbit relation, take just the constant values among the eventually periodic part of the sequence of maps $`F_j`$. These and only these have infinitely many entire-base coincidences.

Indeed two persistent exceptional points exhaust the critical multiplicities of each map. The mark must then stay in their two-point set, forcing an identical relation. A single persistent exceptional point for a generically one-exceptional family is a totally invariant fixed point. It is never hit by a nonpersistently preperiodic critical mark. Otherwise, by total invariance the mark meets the point itself. Near that collision the persistent point already accounts for all $`d-1`$ critical multiplicities near it, so coincidence persists. Thus its divisors are zero, proving necessity exactly when $`T\ne0`$. Sufficiency follows from the fixed-target theorem, proved again below when $`T\ne0`$ and in Section 2 of the original proof when $`T=0`$. If the orbit maps repeat identically, the remaining divisors are from a finite list and $`T=0`$.

There is no absolute bound in the third case under this convention. In $`z^2+t`$ the marked zero has exact period $`p`$ at some parameter for each prime $`p`$. The return polynomial at time $`p`$ has degree $`2^{p-1}`$ and a simple root at zero by the recursion, so another root gives period $`p`$. Taking that map constant over a base yields $`p`$ recurring constant values.

## 2. A sharp uniform statement for constant targets

Assume $`T\ne0`$. For any sequence of points $`a_n`$ in the sphere,

```math
d^{-n}D_n(a_n)\longrightarrow T
\tag{1}
```

if there is no constant persistent exceptional point. If there is such a point $`b`$, the necessary and sufficient condition is

```math
-d^{-n}\log[a_n,b]\longrightarrow 0.
\tag{2}
```

In particular convergence is uniform in the constant target on compact sets disjoint from the minimal exceptional set, tested against each smooth compactly supported form. Only finitely many $`F_n`$ can be constant by convergence of $`d^{-n}F_n^*\omega`$ to $`T`$.

For a subsequence with target limit $`a`$ not persistently exceptional, the inverse-island argument applies on every generic chart. Indeed one works away from the proper analytic locus where $`a`$ is exceptional. In polynomial coordinates the targets then stay in a bounded set locally. The earlier area cost in (4) of the island lemma is zero in the original coordinates and bounded in moving coordinates. The lower bound is $`T`$ and the negative-defect contradiction in Section 3 there applies without change, using chordal distance in the original coordinates. Alternatively use Section 3 below. Compactness of the sphere proves the assertion in the first case.

In the second case use a fixed spherical rotation taking $`b`$ to infinity. All maps are polynomials and the finite marked orbit has escape function $`G=\lim d^{-n}\log^+|F_n|`$ with $`dd^cG=T`$. For a subsequence tending to infinity, put $`\tau_n=d^{-n}\log^+|a_n|`$ and take a further subsequence with $`\tau_n\to\tau\in[0,\infty]`$. These numbers differ from the expression in (2) by $`O(d^{-n})`$ for finite targets. In fact the limiting current is

```math
dd^c\max(G,\tau)\quad\text{for finite }\tau,\qquad
 0\quad\text{for }\tau=\infty.
\tag{3}
```

For infinite rate, eventually there are no coincidences on any prescribed compact set by the local escape estimate. This includes exact targets at infinity. For finite rate the plurisubharmonic potentials $`d^{-n}\log|F_n-a_n|`$ are locally bounded above and converge pointwise to the indicated maximum where $`G\ne\tau`$. When $`\tau=0`$ they also converge on $`\{G=0\}`$, since those orbits are bounded and $`a_n\to\infty`$. For $`\tau>0`$ the equality locus has volume zero. On the escape set $`G`$ is pluriharmonic by the locally uniform limit of scaled log moduli. No component can be constant positive, by continuity at its relative boundary and connectedness of the base with $`T\ne0`$. The real analytic level set assertion follows. Plurisubharmonic compactness now gives local $`L^1`$ convergence, proving (3). When $`\tau>0`$ the limit vanishes near each point of $`\operatorname{supp}T\subset\{G=0\}`$ and cannot be $`T`$. This proves both directions of (2).

## 3. Targets of small area

Let $`T\ne0`$. Allow holomorphic targets $`a_n:\Lambda\to\mathbb P^1`$ with

```math
S_n=d^{-n}a_n^*\omega\longrightarrow0
\tag{4}
```

as currents, where $`\omega`$ is spherical area of mass one. For generically no exceptional point, (1) always holds. For a generic exceptional point $`b=b(\lambda)`$ we impose the following sufficient hypothesis on inner compact sets $`K`$ in charts. Here $`\sigma`$ is the trace measure of $`T`$ using Euclidean coordinates.

```math
\lim_{\delta\downarrow0}\limsup_{n\to\infty}
 \sigma\{\lambda\in K:[a_n(\lambda),b(\lambda)]\le\delta\}=0.
\tag{5}
```

It suffices to check this locally off proper analytic sets. The section $`b`$ continues on generic charts by the simple fixed-point equation. In particular a fixed holomorphic target which is not persistently exceptional qualifies by the noncharging of proper analytic sets by the trace measure of a continuous-potential current. There can be only finitely many indices $`n`$ with an entire-base equality, by (4) and convergence of $`d^{-n}F_n^*\omega`$ to $`T\ne0`$.

### Lower bound

We prove the lower bound of $`T`$ against nonnegative directional tests, meaning integration of the transverse parameter coordinates against volume and of the chosen complex line coordinate against the sliced current. First take a parameter disk, and fix a small allowed loss $`\eta>0`$. Use the domains $`U_i`$, sheet numbers and interior subdisks from Sections 1–2 of the island lemma, locally at a generic parameter. Take $`j=n-k`$ with $`k`$ fixed and sufficiently large. The sum of areas of $`a_n`$ on the univalent islands is $`o(d^j)`$ by (4). Thus (6)–(7) of that lemma give the lower bound $`(1-7\eta)T`$ locally when there are no exceptional points, with no bound required on the target in a sphere chart.

In the polynomial case choose the domains, the interior subdisks and a small round disk in each interior **before** choosing a tolerance $`\delta`$. Discard remaining sheets where the target at one reference point in that round disk has distance at most $`\delta`$ to $`b`$ at the corresponding parameter. On all retained sheets the target is then bounded in polynomial coordinates on the interior subdisk, uniformly for fixed $`\delta`$ and large $`n`$, by small oscillation. The fixed $`k`$ can be chosen after this bound is known. On every discarded sheet of small oscillation the whole reference disk has distance at most $`2\delta`$ to $`b`$, since the parameter oscillation also tends to zero. Thus the estimate on an inner parameter disk $`V`$ is

```math
\liminf_n\left(
 d^{-n}D_n(a_n)(V)
 +C\int_{V\cap\{[a_n,b]\le2\delta\}} T_j
 \right)\ \ge\ (1-7\eta)T(V),
 \qquad T_j=d^{-j}F_j^*\omega .
\tag{6}
```

Here use $`F_j`$ in local polynomial coordinates if applicable. Indeed each discarded sheet over the reference disk costs at most $`d^{-j}`$ in the lower estimate, and carries $`d^{-j}`$ times its fixed reference area there. Hence $`C`$ is independent of $`\delta,k`$. The same inequality with $`C=0`$ works in the first case. The boundary length requirement on $`V`$ holds for almost all radii simultaneously for all fixed $`k`$.

For completeness we justify passage to the base and removal of the extra term. In a coordinate product take a fixed direction, slice along parallel lines and, on any subsequence, pass to one with summable local masses of $`S_n`$ on an exhaustion. Thus (4) holds on almost all slices by Fubini, including after any fixed local moving coordinate change by the derivative bound and $`d^{-n}\to0`$. On almost every slice all generic hypotheses continue to hold. Restricted continuous potentials give the sliced activity, and the divisors have their usual slices by local holomorphic equations. Apply (6) for almost every line and almost every radius, using a common sufficiently small parameter neighborhood, fixed domains, fixed $`\delta`$ and the same $`k`$. Integrate over the transverse coordinates by Fatou's lemma.

The error integral on an inner product of disks is bounded above using a compactly supported cutoff on a slightly larger chart times a smooth proximity cutoff supported where $`[a_n,b]\le3\delta`$. After this integration we may replace $`T_j`$ by $`T`$ with error tending to zero. The potential of their difference is $`O(d^{-j})`$ by (2) of the island lemma. The integrated cost of the second derivatives in the line direction of the test is

```math
O_\delta\left(1+\int_{K'}\operatorname{tr}(a_n^*\omega)\right)
 =O_\delta(1)+o_\delta(d^n)
```

on a slightly larger compact $`K'`$, by the chain rule on the sphere and (4). Multiplication by $`d^{k-n}`$ proves the assertion for fixed $`k,\delta`$. The upper bound on the remaining integral tends to zero by (5), since the directional measure is bounded by the trace.

This gives the lower estimate on inner products of a line disk and a transverse polydisk, for almost all radii. More explicitly, for a positive weak limit on a chart use the estimate on products with null boundary for both that limit and $`T`$, then approximate any smaller product from inside by such products. This implies the measure inequality on all open sets, for instance by differentiation on shrinking products of bounded eccentricity. In one dimension omit the transverse integration. Let $`\eta\downarrow0`$. We obtain the lower bound by $`T`$ for any cluster current. No mass of $`T`$ is lost at the nongeneric analytic sets.

### Excluding a negative limit despite very close coincidences

The normalized area assumption does not require the normalized target potentials to be uniformly small. We detail the compactness argument for this reason. On smaller balls we can take smooth local potentials $`u_n`$ of $`S_n`$ with $`u_n\le0`$ and

```math
\|u_n\|_{L^1}+\|\nabla u_n\|_{L^1}\to0.
\tag{7}
```

Indeed solve the trace equation with the Euclidean fundamental solution and a cutoff equal to one on an intermediate ball, with the Laplacian normalized to be the trace of $`dd^c`$. The kernel and its first derivatives are locally integrable. Subtracting $`dd^c`$ of this solution leaves closed trace-free $`(1,1)`$ forms tending to zero distributionally. Their coefficients are harmonic by closedness, since tracing the second derivatives interchanges indices with differentiation of the trace. Thus they tend smoothly to zero. They have real potentials tending smoothly to zero on a still smaller ball. For example expand their real analytic coefficients in $`z,\bar z`$ using the interior estimates for harmonic functions. For the coefficient terms of bidegree $`(r,s)`$ contract with $`z_i\bar z_j`$ summed against their $`i,\bar j`$ entries and divide by $`(r+1)(s+1)`$, with the scalar for the convention on $`dd^c`$. Differentiation gives back the coefficients by closedness and Euler's identities. The series converge with derivatives on a common smaller ball by the harmonic estimates. Finally the submean inequality permits subtraction of a constant tending to zero to ensure nonpositivity.

In the original coordinates $`T_n=d^{-n}F_n^*\omega`$ have locally uniformly bounded potentials. For compact subsets of the smaller balls we have

```math
\int |u_n|\operatorname{tr}(T_n)=o(1)
\tag{8}
```

with the integral restricted to the compact subset. Indeed insert a cutoff, move $`dd^c`$ from the potential to the product of cutoff and $`u_n`$, and use (4) and (7). All forms used for taking the trace are constant.

Put $`h_n=d^{-n}\log[F_n,a_n]`$. Then $`h_n+u_n`$ plus a locally uniformly converging potential of $`T_n`$ is plurisubharmonic with current $`d^{-n}D_n(a_n)`$. Suppose $`h_n+u_n<-\epsilon`$ on an open ball meeting $`\operatorname{supp}T`$ along a subsequence. Wherever $`u_n\ge-\epsilon/2`$ the two maps are uniformly close. On the product of spheres take a smooth one-form $`P`$ agreeing near the diagonal with a primitive of the difference of the two area forms, by short-geodesic homotopy and a cutoff. Pull back by $`(F_n,a_n)`$ and divide by $`d^n`$. The derivative of the pulled back, scaled form tends distributionally to zero since its primitive has local $`L^1`$ norm $`O(d^{-n/2})`$ by the area bounds. The error between that derivative and $`T_n-S_n`$ is supported where $`u_n<-\epsilon/2`$ and bounded in mass by a constant times the trace of $`T_n+S_n`$ there. It tends to zero by (4) and (8). This contradicts $`T_n-S_n\to T`$ on the ball.

Thus there is no collapse to minus infinity at activity, and any finite local $`L^1`$ limit of $`h_n+u_n`$ is zero on the activity support, by the plurisubharmonic upper limit estimate. It is nonpositive and plurisubharmonic by the lower bound just proved, using a dense set of directions for positivity. The upper semicontinuous representative here agrees with that of the plurisubharmonic potential limit minus its continuous reference potential by taking small-ball means. The maximum principle gives zero. The same conclusion extends over overlapping passive balls by connectedness and (7), since a nonempty open subset of convergence there excludes collapse. This proves (1), and also $`h_n\to0`$ locally in $`L^1`$.

## 4. An order distribution for a fixed target

Fix a holomorphic target $`a`$ which is generically nonexceptional, with $`T\ne0`$. At a parameter generic for **all** finite inverse trees of $`a`$, write $`f=f_\lambda`$ and start $`Y_0=a(\lambda)`$. Draw a backward path by choosing each preimage $`y`$ of the current point with probability $`\deg_y f/d`$, with $`\deg_y f`$ its local degree. Define

```math
B_k=\prod_{i=1}^k \deg_{Y_i} f,\qquad
 B=\lim_k B_k,\qquad \pi_b=\Pr(B=b).
```

Then $`B<\infty`$ almost surely. The law does not depend on the choice of generic parameter. Let $`D_{n,b}`$ denote just the components of order $`b`$ in $`D_n(a)`$, **retaining** their weight $`b`$. Then

```math
d^{-n}D_{n,b}\longrightarrow \pi_b T,\qquad
 d^{-n}D_n(a)_{\rm red}\longrightarrow
 \mathbb E(1/B)\,T .
\tag{9}
```

The simple components therefore give $`\pi_1T`$. In particular almost all mass is simple exactly when no critical point maps to $`a`$ at any positive time for the generic map. This criterion allows parameters with exceptional coincidences on proper analytic subsets.

Indeed the probability of $`Y_k=y`$ is $`\deg_y(f^k)/d^k`$. Write $`M_k`$ for the maximum of these individual probabilities. By the three-step argument in Section 2 of the island lemma,

```math
M_k\le (1-d^{-3})^{\lfloor k/3\rfloor}.
```

In the polynomial case none of the inverse tree reaches the exceptional point. Hence $`\Pr(Y_k\text{ critical})\le(2d-2)M_k`$, a summable bound. This proves eventual stabilization. All finite laws are fixed generically by the multiplicities in the fibers and along their paths, which are locally constant up to permutation off proper analytic subsets. The countable union of jumping sets may be avoided simultaneously. The event $`B>1`$ is exactly that of at least one critical visit, and every given finite inverse path has positive probability.

To prove (9) on a disk, fix $`k`$ large. On generic sufficiently small charts the distinct sections $`y`$ of $`f_\lambda^{-k}(a)`$ move inside pairwise disjoint Jordan disks. The generic order $`b_y=\deg_y(f_\lambda^k)`$ is constant on each branch. The argument giving (10) of the island lemma supplies, over each such disk, one simple coincidence of $`F_{n-k}`$ with $`y`$ on every univalent island. This has order exactly $`b_y`$ for the full equation with $`a`$. For any set $`I`$ of positive integers, keep only the target sections with $`b_y\in I`$. By (3) of the island lemma the lower limit of their contribution on an admissible inner parameter disk $`V`$, divided by $`d^n`$, is at least

```math
\big(\Pr(B_k\in I)-4 M_k\big)\,T(V).
```

The bound is uniform in the choice of $`I`$. Disjoint disk selection inside open sets is permitted since the excluded sets have zero $`T`$-mass. Let $`k\to\infty`$ and use the same lower estimate for the complementary orders. The full current has limit $`T`$ by Section 3, so the desired mass proportion is exactly $`\Pr(B\in I)`$. In arbitrary base dimension take generic transverse line slices as in Section 6 of the island lemma. One can first extract summable local $`L^1`$ errors for the potentials in Section 3. The sliced total then converges almost everywhere, including to zero on slices without activity. Applying Fatou's lemma to both sets of orders and polarizing gives the same proportions in the base. Finally the reduced divisor weights these contributions by $`1/b`$, and the tail past $`b=L`$ costs at most $`1/L`$ of the total mass. This proves (9).

**Checks.** In the family $`z^2+t`$ with marked zero, the target $`a=t`$ has $`B=2`$ almost surely. The equation is exactly $`F_{n-1}^2=0`$. For $`a=t^2+t`$ the two first inverse options are $`t`$ and $`-t`$. Only the first has a critical predecessor, and there are no further critical visits generically. Thus $`\pi_1=\pi_2=1/2`$ and the reduced limit is $`3T/4`$. This also follows by factoring $`F_{n-1}^2-t^2`$. For target zero the whole mass is asymptotically simple. In these examples the absence of other persistent critical hits follows already from the degrees and leading coefficients of the nonconstant iterates.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
