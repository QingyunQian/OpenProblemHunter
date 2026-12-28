# Finite exceptional targets for a marked critical point

We answer [Dujardin, Question 2.12](https://arxiv.org/abs/1111.3989) affirmatively. Write $`F_j(\lambda)=f_\lambda^j(c(\lambda))`$ and $`T=T_c`$.

**Theorem.** If the mark is not persistently preperiodic, one may take for $`E`$ the constant points $`a`$ exceptional for **every** $`f_\lambda`$ (exceptional means finite full backward orbit). Thus $`|E|\le2`$. In fact let $`a(\lambda)`$ be a holomorphic target section that is not persistently exceptional. Omitting any entire-base equality,

```math
d^{-n}[F_n=a]\longrightarrow T .
\tag{1}
```

This counts all equation multiplicities. If the mark is persistently preperiodic, a finite $`E`$ suffices as well.

For the last assertion there are only finitely many distinct maps $`F_j`$, so $`T=0`$ and the divisors come from a finite list after excluding values of constant orbit maps. Hence assume no persistent preperiodicity. An entire-base equality with a given section can occur for at most one index. The parameter set where $`a`$ is exceptional is a proper analytic set: equivalently $`f_\lambda^2(a)=a`$ with local degree $`d^2`$ there. Indeed a rational exceptional cycle is totally ramified and has length at most two, and the converse follows immediately from total invariance under the square.

See [Sharp exclusions and order distribution](orders.md) for the minimal set, the sharp threshold for sequences of constant targets and a second proof for active families. With no persistent orbit relation the bound of two below improves to one.

## 1. Local potentials

Let $`[z,w]`$ denote chordal distance. With $`dd^c\log|z|=\delta_0`$, define

```math
h_n=d^{-n}\log[F_n,a],\qquad
d^{-n}[F_n=a]=dd^c h_n + d^{-n}(F_n^*\omega+a^*\omega).
\tag{2}
```

The last summand has continuous local potentials $`G_n`$ tending uniformly on compact sets to a potential $`G`$ of $`T`$. Use the log norm of the homogeneous iterate on a local lift of $`c`$, plus the log norm of a local lift of $`a`$, all divided by $`d^n`$. Compact convergence follows from telescoping. Thus $`h_n+G_n`$ are plurisubharmonic and locally bounded above.

On any open region of attraction of $`c`$ to an attracting cycle the functions $`h_n`$ tend to zero in local $`L^1`$. Indeed on a dense set of parameters the orbit has no repetitions and the target is not exceptional. At such a parameter the only possible subsequences with distance tending to zero are in a phase of a cycle containing the target. For return period $`l`$, the local degree $`b`$ of the return is strictly less than $`d^l`$, or that target would be exceptional. By the local Taylor expansion the negative log distance is $`O(1+n)`$ if $`b=1`$, and $`O(b^{n/l})`$ otherwise. Thus $`h_n\to0`$ on the dense set. Plurisubharmonic compactness rules out divergence to $`-\infty`$ there, and for any finite cluster limit $`h`$ after subtracting $`G`$, the upper bound $`h\le0`$ and the submean inequality give $`h=0`$ first on the dense set, then everywhere by upper semicontinuity.

We also have $`h_n\to0`$ at entry into a parabolic petal. Off the limiting cycle the distance stays bounded below for all late visits. For a target on the cycle the corresponding phase approaches at inverse polynomial rate by the tangent-to-identity expansion. More explicitly, in a suitable return $`w\mapsto w+b w^{k+1}+\cdots`$ with $`b\ne0`$, the coordinate $`-1/(kb w^k)`$ advances by $`1+o(1)`$ within an attracting petal, so the negative log distance is $`O(\log n)`$. Open petals exclude landing on the periodic point.

## 2. The passive locus, including coincidence multiplicities

We claim that (1) holds locally wherever the critical point is passive. Here $`T=0`$. We use the passive critical point classification in [Dujardin–Favre, Theorem 4](https://arxiv.org/abs/math/0601612). The attracting case has just been treated. In the other cases the orbit either never repeats or its repetitions lie in a proper closed analytic set $`Z`$, with preperiodic parameters landing on the center of a persistent irrational linearization domain. Use $`Z=\varnothing`$ in the first case.

Pass from any sequence to a locally uniformly convergent subsequence of the normal family $`F_n`$ on a small connected passive neighborhood. If the limit is not identically $`a`$, the unscaled divisors have locally bounded mass by convergence of holomorphic equations in target charts to a nonzero equation (or disjointness near unequal limit values).

Suppose therefore that the limit is identically $`a`$. Off $`Z`$ any two different orbit graphs are disjoint. For any fixed orbit graph from the subsequence, every later graph avoids it there. Hurwitz applied in charts shows that the fixed graph avoids $`a`$ off $`Z`$: otherwise it would agree with $`a`$ on an open set, hence identically. The same argument in several variables follows by restriction to a line at a purported isolated-in-the-line zero. Thus **all these divisors are supported on $`Z`$**, even if the convergence to the target is extremely fast.

Only the locally finitely many hypersurface components of $`Z`$ matter. Along a given such component choose a generic smooth point and a transverse disk. One may fix the minimal landing index $`b`$ and exact period $`l`$ at the generic point: the countably many orbit relations cover the component, some relation holds identically on it by Baire, and accidental earlier relations can be avoided. The cycle continues analytically since its multiplier $`\rho`$ at the point is irrationally neutral. Work in one phase $`b+j+kl`$, $`0\le j<l`$, and denote the corresponding moving periodic point by $`P`$. If the phase does not equal the target generically on the component it contributes nothing. Otherwise $`F_{b+j}-P`$ has some finite positive order $`h_0`$ on a generic transverse disk (in a common affine chart). Infinite order as a germ would contradict nonpersistent preperiodicity. Its leading coefficient $`A`$ is nonzero. The leading term of $`F_{b+j+kl}-P`$ on the disk is

```math
A\rho^k z^{h_0}.
```

This follows by composition at the moving center. In subtracting $`a-P`$, a different order gives a uniform bound immediately, including when $`a=P`$ identically. At equal orders the coefficient can cancel for at most **one** $`k`$, since the powers of $`\rho`$ are distinct. Even that divisor has finite multiplicity as an analytic equation after the omitted entire-base case. Thus the multiplicities are locally bounded on the finite list of components, proving the claim. No small-divisor estimate for the irrational multiplier is needed.

## 3. The boundary and slicing

Work first on a parameter disk with nonzero activity. The relatively compact potential alternatives from Section 1 apply because every neighborhood of an active parameter contains an open attracting locus by [Dujardin–Favre, Proposition 2.4](https://arxiv.org/abs/math/0601612). For any subsequential $`L^1_{\rm loc}`$ limit $`h+G`$ of $`h_n+G_n`$, Section 1 and upper semicontinuity give $`h=0`$ on $`\operatorname{supp}T`$. By Section 2 the function $`h`$ is harmonic on its complement. The one-variable continuity principle applied to the subharmonic function $`h+G`$, continuous on the support of its Laplacian since there it equals $`G`$, gives continuity everywhere. See also Claim 4 in the proof of Dujardin–Favre, Theorem 4.2.

Then $`v=-h`$ is continuous nonnegative, zero on $`\operatorname{supp}T`$, and harmonic elsewhere. At its zeros the submean inequality is automatic, and hence (2) and positivity give

```math
0\le dd^c v\le T .
```

Section 1 verifies the attracting and parabolic conditions, the latter by the submean bound for the upper limit of $`h_n`$. Apply the [local boundary lemma proved with PC-15000](https://github.com/QingyunQian/OpenProblemHunter/blob/be8d79e442080f2ccc23440c0ada2d7c6191de0f/problems/PC-015000-solution/boundary.md), which uses [Bianchi–He, Theorem 1.2](https://arxiv.org/abs/2612.35111). It gives $`dd^c v=0`$. To recall why this step is local: a positive density of the defect at a typical activity parameter would rescale to a potential with Laplacian a positive multiple of the dynamical equilibrium measure. It vanishes on the Julia set and on attracting and parabolic basins. For an eventual rotation component, extend its part by zero and localize its Laplacian with a small cutoff. Mixing spreads that mass over the Julia set, whereas rotation recurrence and integration by parts force its forward image to remain localized along a subsequence. The linked proof gives the scales and the fixed-degree bounds at the possibly irregular boundary. We need only this lemma, not the return-divisor theorem.

Thus (2) has limit $`T`$ for every cluster limit. An entirely passive disk was treated in Section 2. In arbitrary dimension, work in a coordinate ball. On passive balls Section 2 already applies. On any ball with activity, the existence of an attracting open set again excludes collapse of the plurisubharmonic potentials to $`-\infty`$. For any cluster limit take a further subsequence with summable local $`L^1`$ errors on a compact exhaustion. For each of finitely many directions, Fubini gives local $`L^1`$ convergence on almost every parallel complex line. The countably many proper analytic relations (including exceptional-target and orbit relations) remain nonidentical on almost every such line. Apply the disk result, noting that continuous potentials for $`T`$ restrict to give the corresponding activity potentials. The difference between the limit potential and $`G`$ therefore has zero directional complex second derivative, by integrating the distributional identity on parallel lines. The coordinate directions and their pairwise sums with coefficients $`1`$ and $`i`$ suffice by polarization. This proves (1) in general. $`\square`$

**Sharpness in the sense of a real obstruction.** For $`f_\lambda(z)=z^d+\lambda`$ and $`c=0`$, the constant exceptional target at infinity is never reached on the affine parameter line. The activity current is nonzero since its escape-rate potential is zero on the attracting region near zero and positive for large parameters, so it cannot be harmonic on the plane. Thus a general assertion with no exclusions would fail.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
