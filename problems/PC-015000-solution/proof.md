# Removing the parameter-curve condition for critical return divisors

**Theorem.** In the setting of PC-15000, for every $`0\le m(n)<n`$,

```math
\frac{[F_n=F_{m(n)}]}{d^n+d^{(1-e)m(n)}}\ \longrightarrow\ T_c .
```

The divisors have equation multiplicities. In particular no restriction on the growth of the preperiod, or on the topology of the passivity components, is needed.

We use [Dujardin–Favre](https://arxiv.org/abs/math/0601612), especially Theorem 4, Proposition 2.4, and the local part of the proof of Theorem 4.2, and [Bianchi–He](https://arxiv.org/abs/2612.35111), Theorem 1.2. The replacement for the global maximum-principle step is the [boundary lemma, with proof](boundary.md). It uses the latter preprint's almost-everywhere derivative and orbit results on arbitrary holomorphic parameter disks.

A [second proof and exact portrait results](islands.md) use inverse islands. That proof is independent of the boundary lemma and of Bianchi–He.

## 1. Local reductions

Write $`m=m(n)`$ and use chordal distance $`[z,w]`$. First take $`e=0`$. Set

```math
h_n=\frac{\log [F_n,F_m]}{d^n+d^m}.
```

By Poincaré–Lelong the current in the theorem is $`dd^c h_n`$ plus

```math
\frac{F_n^*\omega+F_m^*\omega}{d^n+d^m}.
```

The latter has local continuous potentials converging locally uniformly to a potential $`G`$ of $`T_c`$. Indeed for local homogeneous lifts the log norms divided by $`d^j`$ converge with error $`O(d^{-j})`$ by telescoping, and the weighted expression has error $`O(d^{-n})`$ even if $`m`$ stays bounded. Here and below $`dd^c\log |z|=\delta_0`$ in one variable.

If $`e=1`$, use local Möbius coordinates sending the persistent totally invariant point to infinity. To see the local assertion even at special maps, such a point is a simple root of the fixed-point equation with multiplier zero. Its total invariance is an analytic condition. By compactness, local continuation of the finitely many candidates and generic uniqueness, one branch persists on each small connected chart. The mark cannot meet it: its local degree is already $`d`$, accounting for all $`d-1`$ critical multiplicities nearby, and coincidence would force persistent coincidence. The mark is therefore finite in these polynomial coordinates. Moving Möbius coordinates preserve the equation divisor, and change a homogeneous potential of the iterated mark by a bounded log-norm correction before normalization, hence preserve the activity current. With $`F_j`$ now in polynomial coordinates use

```math
h_n=d^{-n}(\log |F_n-F_m|-\log^+|F_n|).
```

Now the divisor divided by $`d^n`$ is $`dd^c h_n+dd^c(d^{-n}\log^+|F_n|)`$, and the second term again has uniformly convergent continuous potentials locally. The final factor $`d^n/(d^n+1)`$ tends to one. On compact parameter subsets, $`h_n\le O(d^{-n})`$ by an escape radius common to the polynomials: outside this radius the modulus grows by a factor at least two at each step. On the escape locus $`h_n\to0`$.

In either case $`h_n`$ plus the indicated potential is plurisubharmonic and locally bounded above. A finite $`L^1_{\rm loc}`$ cluster limit $`h`$ satisfies

```math
h\le0,\qquad dd^c h\ge -T_c,
\tag{1}
```

using the upper semicontinuous representative after adding $`G`$ and subtracting it again. At points where $`h_n\to0`$ along this subsequence, $`h=0`$ by the submean inequality (Hartogs' lemma).

## 2. Where the error is zero

On any open attracting locus $`h=0`$. Here are details covering variable $`m`$. On a dense set there are no orbit coincidences and the map has the generic exceptional count. In the polynomial case escape has already been handled. Let $`l`$ be the attracting period and $`b`$ the local degree of the return at one point of this cycle. Then $`b<d^l`$, since equality would make the whole cycle exceptional. Along each phase, negative log distance to the limit point is $`O(1+n)`$ for $`b=1`$ and $`O(b^{n/l})`$ for $`b>1`$, directly from the Taylor expansion of the return. In a small contracting coordinate the difference between two late visits in the same phase is at least a fixed fraction of the earlier distance to the center, uniformly for any positive number of returns between them. Distinct phases stay apart, and any fixed earlier visit is off the cycle. Thus the scaled negative log separation goes to zero for all the preperiod choices. Upper semicontinuity and $`h\le0`$ finish the argument. These same parameters rule out convergence of the plurisubharmonic potentials to $`-\infty`$ on an open set meeting the attracting locus.

The error also vanishes on entry into persistent parabolic petals. At a fixed such parameter, for a return iterate tangent to the identity, the petal coordinate $`Z=-1/(ka w^k)`$ in the [boundary lemma](boundary.md) advances by $`1+O(|Z|^{-1/k})`$, and $`|w|`$ is comparable to the inverse $`k`$-th root of the visit number. Two late visits separated by a positive number of these returns have real $`Z`$ separation at least $`1/2`$. The explicit inverse-power formula therefore gives at least polynomial separation in $`n`$ in the original coordinate (use $`|w_1^{-k}-w_2^{-k}|\le C n^{1+1/k}|w_1-w_2|`$ for the two visits). For visits to the same cycle point in different phases of the multiplier, the limiting attracting directions are distinct, so the separation is again at least inverse polynomial. This follows by taking the return with the exact order of the root-of-unity multiplier: intermediate returns rotate the limiting direction by its nontrivial powers. Different cycle points or finitely many early visits cause no problem. The marked orbit in an open petal is not eventually periodic.

Every neighborhood of an active parameter contains an open attracting region by Dujardin–Favre, Proposition 2.4. Hence $`h=0`$ throughout $`\operatorname{supp}T_c`$. On a connected chart with activity the potentials are relatively compact in local $`L^1`$: the alternative of local uniform divergence to $`-\infty`$ is ruled out by the attracting regions.

We also need the local statement that the normalized divisors tend to zero on the passivity set. This is Claim 3 and Lemma 4.4 in the proof of Dujardin–Favre, Theorem 4.2, before using the global curve condition. To recall the argument, in a passive neighborhood with no preperiodicity the divisors are absent. In the attracting case the preceding cluster argument applies on that neighborhood itself. In the remaining case of their Theorem 4, the preperiodic set is a proper closed analytic set and the mark eventually enters a persistent irrational linearization domain. The local multiplicity bound can be seen directly along the generic point of each divisorial component. There a fixed entry $`F_a`$ lands on a periodic point of exact period $`l`$, with multiplier $`\rho`$ not a root of unity. Such an entry and period can be fixed generically by the countable union of the relation sets, using minimal preperiod and period there. In a local coordinate centered on the moving periodic point, $`F_a`$ has positive finite transverse order $`b_0`$. The return is locally invertible, and two later entries agreeing on the component have matching phase. Their difference has the same transverse order, since the leading coefficients differ by a nonzero factor proportional to $`\rho^i-\rho^j`$ for distinct return numbers. This yields locally bounded multiplicities on the locally finite analytic support. Persistent relations were excluded. This argument works in arbitrary base dimension.

## 3. Parameter dimension one

On a passive disk the local statement already proves the theorem. On a disk with activity, take any finite cluster limit from Section 1. By the passive statement $`h`$ is harmonic off $`\operatorname{supp}T_c`$. It is continuous: $`h+G`$ is subharmonic, its Laplacian is supported on $`\operatorname{supp}T_c`$, and its restriction there equals the continuous $`G`$. The one-variable continuity principle for logarithmic potentials applies locally, exactly as in Claim 4 of the proof of Dujardin–Favre, Theorem 4.2.

Put $`v=-h`$. It is nonnegative, harmonic off the activity locus, and zero on that locus. Thus it is subharmonic there as well, by the submean inequality at a zero. By (1),

```math
0\le dd^c v\le T_c .
```

Section 2 checks both basin hypotheses of the [boundary lemma](boundary.md). It follows that $`dd^c v=0`$. In particular $`dd^c h=0`$, which gives the asserted current limit for the chosen subsequence. All cluster limits give this same answer.

## 4. General parameter manifolds

Work in a coordinate ball. Entirely passive neighborhoods have already been treated. Otherwise, pass along any subsequence to a finite $`L^1_{\rm loc}`$ limit of the local plurisubharmonic potentials of the normalized divisors (using $`d^n`$ in polynomial coordinates). Take a further subsequence with summable local $`L^1`$ errors on a compact exhaustion. For each of finitely many fixed complex directions, Fubini now gives local $`L^1`$ convergence on almost every parallel line to the restriction of the limit. Almost all these disks have no identical relation for any pair, since there are only countably many proper analytic relation sets. The generic exceptional count is also unchanged on almost all such disks: the jumps are proper analytic conditions, expressible using totally ramified fixed points and two-cycles and projection from the compact sphere. Local continuous activity potentials restrict to the line potentials.

By the curve case the distributional complex second derivative along these lines of the limiting potential minus $`G`$ vanishes. Test and integrate on parallel lines to obtain the corresponding directional derivative identity on the ball. Use the coordinate directions and their pairwise sums with coefficients $`1`$ and $`i`$ to recover all mixed entries by polarization. We have shown that every cluster current is $`T_c`$, proving convergence. $`\square`$

The only substitutions for the original global argument are local to parameter disks and the final slicing step. In particular no existence of a relatively compact passivity component is assumed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
