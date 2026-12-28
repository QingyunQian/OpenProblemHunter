# PC-15663 · Continuous scalar coboundaries on the original frame space

**Limitation of (L).** When the testing measure gives no mass to compact leaves, the construction of H0 below works for every continuous F, including the constant 1. For the uniform criterion, the obstruction on noncompact leaves and transfer bounds independent of accuracy, see [the new main proof](uniform.md).

Here are two characterizations of the closed-period kernel. One uses **exact equality on large sets**, the other a **single sequence, independent of any measure**. Both use just the geodesic and one horocycle direction. The topology of approximation matters. In particular, neither assertion postulates a single primitive solving the equation exactly everywhere.

## The operator and the conclusions

Write $`M`$ for the original marked frame space modulo deck transformations, $`G=\mathrm{PSL}_2(\mathbb R)`$, and $`M_j`$ for the compact saturated part with quasicircle constant at most $`j`$, for positive integers $`j`$. Use the uniformizing right action. Let $`D_R`$ be the closed radius $`R`$ ball at the identity in a fixed left invariant Riemannian metric on $`G`$. It is compact. The notation $`xD_R`$ allows wrapping and self-overlap.

Use independent real random variables $`s,t`$. Let $`s`$ be uniform on $`[-1,1]`$ and let the law of $`t`$ be the mixture of the uniform laws on $`[-2,-1]`$ and $`[1,2]`$ with weights $`3/4,1/4`$. Set


```math
u_s=\begin{pmatrix}1&s\\0&1\end{pmatrix},\qquad
a_t=\begin{pmatrix}e^{t/2}&0\\0&e^{-t/2}\end{pmatrix},\qquad
PH(x)=\mathbb E H(xu_sa_t).
```


Write $`\Delta H=H-PH`$. This operator on **scalar functions of one frame** uses the same compactly supported probability on the upper triangular group everywhere. It knows neither the surface subgroup nor the periods.

**Theorem.** For a real Hölder potential $`F`$ the following conditions are equivalent.

1. All the closed periods vanish.
2. For every Borel probability $`\mu`$ on $`M`$, every finite $`R>0`$ and every $`\epsilon>0`$, there are a continuous real $`H`$ on $`M`$ and a compact $`A\subset M`$ with $`\mu(A)>1-\epsilon`$ such that

```math
F(xg)=\Delta H(xg)\qquad (x\in A,\ g\in D_R).
   \tag{L}
```

3. There is a sequence of continuous real functions $`H_n`$ on $`M`$ such that for **each** $`j,R,\eta>0`$ (with $`j`$ integral)

```math
\lim_{N\to\infty}\ \sup_{x\in M_j}
   \frac1N\#\left\{1\le n\le N:
   \sup_{g\in D_R}|F(xg)-\Delta H_n(xg)|>\eta\right\}=0.
   \tag{S}
```

4. Either (equivalently both) of (L) and (S) holds with each scalar coboundary replaced by a sum $`Xb+Uc`$. Here $`X,U`$ are the derivatives along $`a_t,u_s`$ respectively, the coefficients are continuous, and the indicated directional derivatives exist and are continuous on every $`M_j`$, including transversally.

Thus in (S) at every frame, a fraction tending uniformly to one of the approximants works on its **entire prescribed orbit ball**. The order of the supremum and count is as printed. No bound on the size of the transfers as the approximation is refined is asserted. For equality of two period lists apply the theorem to the difference.

For (L) there is also a sequential reading. For each $`\mu`$ one may choose a sequence such that for $`\mu`$-almost every starting frame, on each compact subset of its intrinsic leaf, equality holds **identically for all sufficiently large indices**. Take $`R=n,\epsilon=2^{-n}`$ and use the summability of the exceptional masses. Any compact part of the homogeneous leaf is contained in one such ball by local sections and a finite subcover. Conversely this sequential property already forces zero periods by taking a point mass on each compact orbit.

The proof of (L) uses Hölder regularity only along individual compact leaves, in the smooth frame coordinates. Even if continuity alone is assumed, (S) and its derivative version hold equivalently to zero periods, and (L) holds equivalently with an arbitrarily small positive uniform error on the indicated sets. We give an exact version for continuous data with a different walk at the end.

## Marked geometry and necessity

We use [Alvarez, Lowe and Smith, Sections 2.1.5–2.1.6, especially Theorem 2.2](https://arxiv.org/pdf/2412.14389). The bounded strata are compact metrizable laminations, the framed action is continuous there including across leaves, and quotienting by rotations gives the corresponding compact lamination $`Z_j`$ by hyperbolic surfaces. Its projection is denoted by $`\pi`$. These facts use the framed Plateau problem and simultaneous uniformization. In particular a change of oriented uniformizing frame gives exactly the action used here. In the marked local smooth topology the strata are closed. The scalar functions constructed on a stratum can be extended continuously to $`M`$ by Tietze. To spell out the topology, the pointed smooth topology upstairs is metrizable by local charts on compact exhaustions. Deck translations act properly by the marked basepoint, so the second countable quotient is locally metrizable and Hausdorff, hence metrizable. If one works with the final topology of the increasing strata, use successive Tietze extensions instead. All averaging and transverse continuity estimates below are on the compact saturated strata.

A leaf is $`L=\Gamma_D\backslash G`$ for the stabilizer of the oriented disk $`D`$. Haar measure, with the indicated normalization, is uniformizing area times rotation probability. A closed surface in the question covers a compact full quotient with finite degree. Conversely, for a compact quotient the orbit of a point on the disk stays within bounded Hausdorff distance of the disk, by cocompactness. Hence its limit set is the prescribed quasicircle and the stabilizer is a closed surface group of the required kind. This identifies the periods up to finite covering degree. Moreover there are only countably many compact leaves. The ambient deck group is countable, the subgroup in question finitely generated, and its limit set fixes the boundary. The oriented boundary determines the disk by Plateau uniqueness, with at most the two orientation choices. Each compact leaf is closed in the marked space. Compactness of a frame leaf is equivalent to compactness of its base surface by the circle bundle.

A compact leaf equals $`xD_R`$ for some $`R`$. Integrating $`\Delta H`$ on it gives zero by right invariance. The same holds for $`Xb+Uc`$ by differentiation under the integral, justified by continuity of the derivatives on the compact leaf. For (L) take $`\mu=\delta_x`$ and $`\epsilon<1`$. For (S) there is a uniformly good index on this whole leaf for each prescribed accuracy $`\eta`$. Integration followed by $`\eta\downarrow0`$ gives the desired necessity. In particular the conditions do not become vacuous through concentration of errors on tiny moving sets within a closed surface.

## The scalar equation on compact leaves

On any one compact $`L`$ with normalized Haar probability $`m_L`$, the effective horocycle estimate gives, for smooth $`f`$ and $`T\ge1`$,


```math
\sup_{y\in L}\left|T^{-1}\int_0^T f(yu_v)\,dv-m_L(f)\right|
\le C_L \|f\|_{W^6}T^{-\beta_L},\qquad \beta_L>0.
\tag{1}
```


Indeed [Ravotti, Theorem 2](https://arxiv.org/pdf/2107.02090) bounds the sum of the supremum norms of the expansion coefficients by this Sobolev norm times a leaf constant. The compact surface has a positive first nonzero Laplace eigenvalue, so all the decaying powers have exponent bounded away from zero. Decrease the exponent to absorb the logarithms. A shift of the starting time just changes $`y`$. For $`\alpha`$-Hölder $`f`$, mollify at scale $`h`$ in a finite atlas using a partition of unity. The uniform error is $`O_f(h^\alpha)`$ and the resulting $`W^6`$ norm is $`O_f(h^{-6})`$ by differentiating the mollifiers. Taking $`h=T^{-\beta_L/12}`$ gives (1) with a possibly smaller positive exponent and a constant depending on $`L,f`$.

In a product of $`n`$ independent steps put $`S_i=t_1+\cdots+t_i`$. The product is

```math
a_{S_n}u_{\exp(-S_n)(s_1+e^{S_1}s_2+\cdots+e^{S_{n-1}}s_n)}.
```

This follows from $`a_tu_sa_{-t}=u_{e^t s}`$. Condition on everything except $`s_1`$. The conditional average runs uniformly over a horocycle interval of length $`2e^{-S_n}`$. Since $`\mathbb E t=-3/4`$ and $`|t|\le2`$, the probability of $`S_n>-n/4`$ is exponentially small. For example choose $`\lambda>0`$ small so that $`\mathbb E e^{\lambda(t+1/4)}<1`$ and take the $`n`$-th power. On the complementary event (1) gives exponential decay in $`n`$ for mean-zero Hölder data. Thus

```math
H_L=\sum_{n=0}^\infty P^n(F|_L)
```

converges uniformly to a continuous solution of $`\Delta H_L=F|_L`$. No exponent uniform in the surface is required. For continuous mean-zero data smooth approximation and contractivity still give $`\|P^n F\|_{\infty,L}\to0`$, so partial sums give solutions with arbitrarily small uniform error.

## Keeping holes in the noncompact leaves

Fix $`j`$. We first construct Borel subsets $`M^{\prime}_n`$ of the noncompact part of $`Z_j`$ with two properties.

* Every noncompact base leaf meets every $`M^{\prime}_n`$.
* For any fixed $`r<\infty`$ their closed intrinsic $`r`$-neighborhoods are Borel and decrease to the empty set.

Here is a proof. Take a finite covering by shrunken lamination boxes and let $`\mathcal T`$ be the union of the center transversals of the closed smaller boxes, restricted to noncompact leaves. This restriction is Borel by countability of compact leaves. Before restriction these transversals are compact and lie inside the respective larger charts. They intersect every intrinsic compact set in only finitely many points. Indeed a convergent sequence in intrinsic topology near a point of such a transversal eventually stays in a single local plaque there, which has a unique center. Every point of every noncompact leaf is within bounded leaf distance $`r_0`$ of $`\mathcal T`$, by the finite choice of smaller boxes and continuous local metrics.

The relation of distance at most $`r`$ along a leaf of $`Z_j`$ is closed. It is the image under $`(x,g)\mapsto(\pi x,\pi(xg))`$ of $`M_j`$ times the compact set $`\{g:d_{\mathbb H^2}(i,gi)\le r\}`$. This description uses completeness and lifting a minimizing segment. Sections in the second coordinate restricted to $`\mathcal T`$ are finite, by intrinsic properness. Thus all projections with that coordinate restricted to a Borel subset of $`\mathcal T`$ are Borel by [Lusin–Novikov, e.g. Theorem 2.2 here](https://math.berkeley.edu/~weilacher/Borel_LLL_for_finite_asi.pdf).

Starting with $`E_0=\mathcal T`$, take a Borel maximal subset $`E_n\subset E_{n-1}`$ with distinct points on a common leaf at distances greater than $`n`$. For clarity, join distinct candidates at distances at most $`n`$. Give each the first basic open set in a countable basis containing it but none of its finitely many neighbors. This is a Borel coloring by the projection assertion. Process colors in order, accepting all points without an already accepted neighbor. This gives the required Borel maximal set. Inductively $`E_n`$ comes within $`r_0+1+\cdots+n`$ of every point on every noncompact leaf. Hence it has infinitely many points there, since such a proper leaf is unbounded. The intersection of all the $`E_n`$ has at most one point per leaf. Delete that intersection from every $`E_n`$ to obtain $`M^{\prime}_n`$. Every fixed intrinsic closed ball contains only finitely many candidates and eventually none of the remaining markers. This proves the two properties, including the assertion for neighborhoods by the same Borel projection.

## Solving on whole orbit balls with one continuous transfer

Assume zero periods. Choose $`j`$ sufficiently large that mass less than $`\epsilon/4`$ lies outside $`M_j`$. Take a finite union $`Y`$ of compact leaves in $`M_j`$ accounting for all but less than $`\epsilon/4`$ of the mass on its compact leaves. On noncompact leaves apply the preceding construction with

```math
r=\max_{g\in D_R} d_{\mathbb H^2}(i,gi).
```

The inverse images of the indicated neighborhoods eventually have mass less than $`\epsilon/4`$. Fix such an $`n`$. By inner regularity take a compact subset $`A_0`$ of the remaining noncompact part, losing less than another $`\epsilon/4`$. Then $`A=A_0\cup Y`$ has the required mass. The compact set $`K=A_0D_R`$ lies on noncompact leaves and its projection misses $`M^{\prime}_n`$.

Let $`W`$ be the support of the law of $`u_sa_t`$. Its finite products exhaust the upper triangular group $`B`$. Indeed the diagonal parameters from the support generate a neighborhood of zero by addition, with both signs available. Taking a compensating diagonal step also gives the short $`u_s`$, which generate all translations. The group $`B`$ is transitive on $`\mathbb H^2`$, since $`u_sa_t i=s+ie^t`$. In particular for every $`x\in K`$ there is a finite product moving $`x`$ outside $`K`$, by moving its projection to a marker on its base leaf.

On $`M_j`$ choose a continuous $`0\le\chi\le1`$ equal to one precisely on $`K`$ and vanishing on $`Y`$. For nonempty $`K,Y`$ one may use $`d(x,Y)/(d(x,K)+d(x,Y))`$ in a compatible ambient metric. Use zero for empty $`K`$ and $`1/(1+d(x,K))`$ for nonempty $`K`$ and empty $`Y`$. Set $`T=\chi P`$. Then $`T^m1`$ decreases with $`m`$, and at each point it is strictly less than one for some $`m`$. Outside $`K`$ this holds immediately. On $`K`$ use the escape product just found. Continuity gives a positive probability of escape in its length, with the next factor of $`\chi`$ strictly below one. By compactness and continuity, $`\|T^m\|=\|T^m1\|_\infty<1`$ for some common $`m`$. Consequently

```math
H_0=\sum_{\ell\ge0} T^\ell(\chi F)
```

is uniformly convergent on $`M_j`$, continuous across leaves, zero on $`Y`$, and satisfies $`\Delta H_0=F`$ on $`K`$ because $`H_0=\chi(F+PH_0)`$.

On the closed set $`Y\cup K\cup KW`$ prescribe $`H_1`$ by the compact-leaf solutions on $`Y`$ and by zero on $`K\cup KW`$. The two prescriptions have disjoint compact domains since $`Y`$ is saturated. Extend continuously by Tietze. Then $`\Delta H_1=0`$ on $`K`$, and $`\Delta H_0=0`$ on $`Y`$. Extend $`H_0+H_1`$ from $`M_j`$ to $`M`$. Saturation preserves the equations on $`K\cup Y`$, proving (L). The proof allows arbitrarily singular measures, with no invariance assumption.

## One sequence on the original space

Fix $`j,R`$ and a positive tolerance $`\delta`$. The continuous losses on $`M_j`$

```math
e_H(x)=\min\left(1,\ \max_{g\in D_R}|F(xg)-\Delta H(xg)|\right)
```

have integrals arbitrarily close to zero against **each** probability on $`M_j`$, by (L). The small-error version for merely continuous $`F`$ works as well. The convex hull of these losses therefore contains a function bounded strictly above by $`\delta`$ everywhere. Otherwise separate that hull from the open convex set $`\{f:\max f<\delta\}`$ in the real space $`C(M_j)`$. The separating nonzero functional, taken lower on the open set, is positive since the open set is closed under subtraction of any nonnegative function and its positive multiples. Normalizing and applying Riesz representation gives a probability for which all the integrals are at least $`\delta`$, a contradiction.

Approximating the finite weights by rationals, we obtain a finite list of transfers (repetitions allowed) with average loss everywhere below $`\delta`$. Take lists for $`j=R=k`$ and $`\delta=2^{-k}`$, of lengths $`l_k`$. Concatenate whole copies in increasing stages, repeating each list at least once and often enough that the total length through stage $`k`$ is at least $`k l_{k+1}`$. For any fixed $`j,R`$ the average loss of a complete list at a sufficiently late stage $`k`$ is bounded by $`2^{-k}`$. At stage $`k>1`$ the last incomplete copy contributes at most $`1/(k-1)`$ to the running average, and any fixed finite initial segment contributes a vanishing fraction. The average truncated loss therefore tends uniformly to zero. Dividing by $`\min(1,\eta)`$ bounds the fraction in (S).

Only the **losses** have been averaged. Large signed errors cannot be discarded in an ordinary linear average of the coboundaries. The simultaneous control on orbit balls is essential to the converse.

## Two derivatives and the regularity convention

Write $`S`$ and $`D`$ for averaging by $`u_s`$ and $`a_t`$. With $`P=SD`$, define

```math
b(x)=-\mathbb E_t\int_0^t H(xa_v)\,dv,\qquad
c(x)=-\mathbb E_s\int_0^s (DH)(xu_v)\,dv.
```

Shifting the integration interval gives $`Xb=(I-D)H`$, $`Uc=(I-S)DH`$, so $`Xb+Uc=\Delta H`$. All these formulas are continuous across leaves on each compact stratum. This suffices also for continuity in the final topology. In the marked smooth topology the following observation also justifies continuity of the coefficients on the union.

For a sequence converging smoothly on compact sets to an actual marked disk, the normalized uniformizers converge locally smoothly. Indeed the source disks of any fixed radius map into uniformly bounded intrinsic balls by the Schwarz comparison in [the return estimate](proof.md). Under pointed smooth convergence these balls lie inside a larger compact coordinate disk of the limiting surface transported to the approximants. To see the containment, take its boundary at intrinsic distance greater than the bound with room to spare. A first exit path of length at most the bound is impossible by convergence of metrics there. In these coordinates take the uniformizers and their inverses on compact subsets. They form normal families by local conformal charts for the smoothly converging metrics. More explicitly, take a global conformal disk coordinate on the limiting disk. On a smaller concentric disk solve the Dirichlet problem for each pulled back metric with boundary values the real coordinate. The solutions converge smoothly in the interior to the real coordinate by the maximum principle and interior elliptic estimates applied to their differences from it (the forcing tends to zero smoothly and a fixed multiple of the quadratic disk barrier controls the sup norm). Their harmonic conjugates, normalized at the center, converge smoothly there to the imaginary coordinate by integrating the rotated differentials. Together these give conformal charts converging to the identity on each still smaller disk, injective there by uniform closeness of the derivative to the identity. Montel in these charts and diagonal extraction give the two limiting maps. The inverse maps take values in the unit disk and fix the origin, so their limits stay inside by the maximum principle. Both compositions pass to the limit on compact sets and are identities. Frame normalization makes the limit unique. This proves joint continuity for compact group ranges, also after taking local deck lifts. Thus the displayed coefficients are continuous on the original space as well.

Finally, to get (L) with exact equality even for arbitrary continuous $`F`$, one may replace $`P`$ throughout (L) by averaging with a smooth compactly supported probability density on $`G`$ strictly positive near the identity. On a compact leaf a convolution power has continuous kernel strictly positive everywhere by connectedness and compactness (products of an identity neighborhood cover the group, and steps near the identity allow padding). It minorizes a positive multiple of normalized Haar, giving geometric contraction in blocks on mean-zero functions. The same proof of (L) works with this walk, since the escape property remains true. The specific upper triangular walk above gives the two stated derivatives and exact equality already for the Hölder data of the problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
