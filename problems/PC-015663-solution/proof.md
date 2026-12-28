# PC-15663 · A uniform local return test and a bounded coboundary

## Scope of the return test

See [the new main proof](uniform.md) for the uniform approximation and coefficient bounds on the original space. For the older [large-set criterion](single-frame.md), (L) holds for every continuous F, including 1, when the probability ignores compact leaves. This file supplies a complementary estimate. Test (2) in the theorem is precisely the zero-period condition read as a large-n limit with a uniform rate. For bounded F on a compact leaf of area V, T_n F tends to V^(-4) times the integral of F. On noncompact leaves it tends to zero. The uniform error bound is O(||F||_infinity n^(-3/2)). For this argument the k-surface geometry enters essentially only through a uniform injectivity radius, apart from identifying the leaves to be tested. It needs no Hölder regularity and works for general PSL(2,R) laminations with the same bound and compact-orbit periods. The product transfer here has only Borel transverse dependence.

## Statement

There is a test on the original marked frames using just finite walks. It also admits an exact coboundary interpretation. The latter uses coefficients in functions of **three additional frames on the same leaf**. In particular no choice of a presentation of any surface group enters the test.

Use the curvature minus one uniformization to move frames by $`G=\mathrm{PSL}_2(\mathbb R)`$. Write $`L=xG`$ in its intrinsic topology and use Haar measure $`dy`$ normalized to hyperbolic area times angle probability. Pick a smooth, symmetric probability density $`q`$ supported sufficiently close to the identity and positive there. Write $`Q`$ for right averaging by $`q`$, $`P=Q^2`$, and $`p_j`$ for the Haar kernel of $`P^j`$. Put $`p=p_1`$. These choices are fixed once for the entire problem.

For a bounded potential define on **one** marked frame


```math
T_nF(x)=\int_L p_n(x,y)p_{n+1}(x,y)^3 F(y)\,dy,\qquad n\ge1.
```


All integrals here can be taken on bounded sets. For example $`p_j(x,y)`$ is the sum of $`q^{*2j}(g)`$ over $`g`$ with $`xg=y`$. For a version using only group integrals, draw four independent endpoints from $`x`$ after $`n`$ steps of $`P`$, multiply $`F`$ of the first by $`p`$ from the first to each of the other three, and take the expectation.

**Theorem.** The following are equivalent.

1. All the periods in the question vanish.
2. $`\sup_x |T_nF(x)|=O(n^{-3/2})`$.
3. On the space of ordered quadruples of marked frames in a common orbit, put

```math
JF(z)=F(x_1)\prod_{i=2}^4 p(x_1,x_i),\qquad A=P^{\otimes4}.
```

   There is a bounded Borel $`U`$, continuous on each $`L^4`$, satisfying the pointwise equation

```math
(I-A)U=JF.
```

4. $`JF`$ is a sum of the twelve infinitesimal frame derivatives on that space, applied to bounded Borel coefficients continuous on each $`L^4`$. Derivatives in this statement may be weak on $`L^4`$.

When these hold, the constant in (2) is at most $`C\|F\|_\infty`$ and one can take

```math
U=\sum_{n\ge0} A^n JF,\qquad
\left\|\sum_{n\ge N}A^n JF\right\|_\infty
\le C\|F\|_\infty N^{-1/2}\quad(N\ge1).
```

In particular the kernel is an actual bounded range condition with a uniformly controlled right inverse on the lifted data. Equality of periods is the relation (3), or (4), on the difference. The actions in $`A`$ are independent. Moving all frames by a single group element would give a different condition.

The bounded formulation suffices even with a convention allowing unbounded Hölder potentials. For the difference $`F`$ under test use

```math
F_b(x)=F(x)/(1+\sup_{g\in G}|F(xg)|)
```

with value zero for infinite denominator. The supremum is Borel by a countable dense set, and the multiplier is constant along each orbit and strictly positive on every compact orbit. Apply (2)–(4) to $`F_b`$. The proof below only needs bounded Borel data continuous along orbits. For bounded potentials one can always work linearly with $`F`$ itself.

## Geometry and uniform local control

We use the framed uniformization and closed surface conventions of Alvarez, Lowe and Smith, [Sections 2.1–2.3 and Question 1.10](https://doi.org/10.5802/jep.309). On a given oriented disk a uniformizing isomorphism from the hyperbolic plane is fixed by the image of one frame, with the conformal change of scale understood. Changing this parametrization gives the right action. The Gauss equation gives induced curvature at most $`-(a-k)`$, so the conformal disk is hyperbolic and its induced length element is at most $`(a-k)^{-1/2}`$ times the uniformizing one. Indeed on any smaller coordinate disk compare the induced conformal factor with that of its complete curvature $`-(a-k)`$ metric. At an interior maximum of the log ratio above zero its Euclidean Laplacian would be strictly positive by the curvature inequality. Exhaustion proves the claim and also rules out conformal type plane by using disks with radii tending to infinity.

A leaf is $`\Gamma_D\backslash G`$ for the full stabilizer of the oriented disk. It acts freely on the disk by deck transformations of the ambient cover. Each nonidentity displacement on the uniformizing plane is at least $`\sqrt{a-k}\operatorname{sys}(X)`$ by projecting a joining path into $`X`$. Equip $`G`$ with a left invariant metric for which projection to the plane is a Riemannian submersion. Thus on every quotient a common positive radius embeds with model geometry. Haar measure is a fixed multiple of Riemannian volume. The quotients are complete. Noncompact ones have infinite volume by disjoint small balls. All volumes are bounded below by some $`v_0>0`$.

The compact leaves are precisely the objects needed for the tests, up to finite covering. If the quotient by a surface subgroup is compact, its map to the full quotient is a finite covering. Conversely a compact full quotient gives a closed hyperbolic surface group. The ideal boundary of the disk is the limit set of that group, since an orbit of a point of the disk is at bounded ambient distance from every point of it by cocompactness. It is the prescribed quasicircle. The resulting surface therefore qualifies. Haar integrals are the periods, with a covering simply multiplying them by the degree.

Choose the support of $`q`$ so small that the support of $`q*q`$ lies in a common embedded chart and a logarithm chart. Symmetry uses unimodularity. The transition density $`p`$ is symmetric, uniformly bounded, supported at a uniformly small distance, and bounded below by a positive constant for distances below some fixed $`\delta>0`$. It is smooth on each leaf product. The kernels are Borel also in the marked variables. For instance, on any compact group piece of small enough diameter, $`(x,g)\mapsto(x,xg)`$ is injective and continuous in the marked frame model on each bounded quasicircle stratum. Its inverse on its image is Borel (or use compact exhaustion of the strata). Countably many such pieces, disjointized, give the orbit relation and the kernel sum. The same reasoning applies to quadruples.

## Uniform diffusion estimate

Here are details to avoid any assumption of uniform expansion of the closed surfaces. Set $`V=|L|`$ and $`v=1/V`$, including $`v=0`$ for infinite volume. We prove, with constants independent of $`L`$,


```math
|p_n(x,y)-v|\le C n^{-1/2},\qquad
|p_n(x,y)-v|\le C V^{-1}e^{-c n/V^2}
\quad(V<\infty,\ n\ge V^2).
\tag{1}
```


For real $`h\in L^2`$ let

```math
E(h)=\langle h,(I-P)h\rangle
=\tfrac12\iint p(s,t)|h(s)-h(t)|^2\,ds\,dt.
```

Write $`E_B`$ for the same nonnegative integral restricted to $`B\times B`$. For $`d(x,y)`$ sufficiently small,

```math
|Ph(x)-Ph(y)|^2\le C E_{B(x,r)}(h)
```

for a fixed embedded radius $`r`$ containing both kernel supports with room to spare. To see this, cover those supports by finitely many balls of radius below $`\delta/8`$ in the model chart, connected by finite chains of such balls with neighboring centers less than $`\delta/2`$ apart. The squared deviations from each ball mean integrate to at most $`C E_B`$ by the pair formula for variance. Squared differences between neighboring means are at most $`C E_B`$ by averaging over the two balls. Thus the squared deviations on both supports from one common mean integrate to at most $`C E_B`$. Use the bounded densities and their unit masses. The cover and constants can be fixed in the model.

Subdivide a minimizing geodesic from $`x`$ to $`y`$ into equal short pieces. For lengths larger than the subdivision threshold the step is bounded below as well as above. The $`r`$-balls of consecutive centers have bounded overlap because distance along this arc equals intrinsic distance. Summing and using Cauchy–Schwarz gives

```math
|Ph(x)-Ph(y)|\le C\sqrt{(1+d(x,y)) E(h)} .
```

For nonnegative $`h`$ of mass one, average over $`B(x,R)`$ for $`R\ge1`$. If this ball does not exhaust the leaf, disjoint small balls along a radial segment give volume at least $`cR`$. Otherwise the average is $`v`$. Hence

```math
\|Ph\|_\infty\le v+C/R+C\sqrt{R E(h)} .
```

For $`h=p_j(x,\cdot)`$, $`j\ge1`$, the energies are bounded by the uniform kernel bound. Taking $`R=\max(1,E(h)^{-1/3})`$ gives $`v+C E(h)^{1/3}`$, by passage to the limit when energy is zero.

Fix $`x`$, put $`h_j=p_j(x,\cdot)`$ and $`b_j=\|h_j\|_2^2-v\ge0`$. Since $`P=Q^2`$ is a positive self-adjoint contraction in the operator sense,

```math
b_j-b_{j+1}=\langle h_j,(I-P^2)h_j\rangle\ge E(h_j),
\qquad b_{j+1}\le C E(h_j)^{1/3}.
```

The second inequality uses the unit mass of $`h_{j+1}`$. Thus $`b_j\le C/\sqrt j`$. Indeed until zero is reached the increments of $`1/b_j^2`$ are bounded below by a positive constant. For $`b_{j+1}\ge b_j/2`$ use $`b_j-b_{j+1}\ge c b_{j+1}^3`$, and otherwise use the uniform upper bound on $`b_j`$.

The even kernel at $`2j`$, minus $`v`$, is the inner product of the two centered kernels at time $`j`$ based at $`x`$ and $`y`$. This proves the first bound in (1), using averaging for odd times and the initial bound for $`n=1`$. For finite $`V`$, at $`m=\lceil C_0 V^2\rceil`$ with $`C_0`$ large enough, $`|p_m-v|\le v/2`$. Then $`P^m`$ is half the projection to constants plus half a mass preserving Markov operator. Each further block contracts the supremum of a mean-zero function by at least a factor of two. This proves the second bound since $`m\le C'V^2`$, with the first bound covering any initial interval $`V^2\le n<m`$.

## Resolvent and necessity

By symmetry and composition,

```math
A^n JF(z)=\int_L F(y)p_n(x_1,y)\prod_{i=2}^4 p_{n+1}(x_i,y)\,dy .
```

Let $`B_F(L)=V^{-4}\int_L F`$ on compact leaves and zero elsewhere. Then

```math
|A^nJF(z)-B_F(L)|\le C\|F\|_\infty n^{-3/2}\qquad(n\ge1).
\tag{2}
```

Indeed for $`V\ge\sqrt n`$ the three trailing factors are individually $`O(1/\sqrt n)`$ and the first is a probability density. Also $`|B_F|\le\|F\|_\infty V^{-3}`$ on the compact leaves. For smaller $`V`$, telescope the four factors against $`v^4`$ using (1). After integration the error is bounded by

```math
C\|F\|_\infty V^{-3} e^{-c n/V^2}\le C'\|F\|_\infty n^{-3/2}.
```


On the diagonal (2) proves both directions of the single-frame test, including necessity of zero periods if $`T_nF`$ even just tends pointwise to zero. If the periods vanish, (2) gives the asserted absolutely uniform series and tail bound. Each summand is continuous along the product leaf by finite group averaging and Borel globally. Telescoping proves (3). The integral of the right side in (3) over a compact $`L^4`$ is exactly $`\int_L F`$, by the three unit masses. The integral of the left side is zero by invariance, so (3) also implies (1) of the theorem.

## Frame derivatives

Let $`D_i`$ be the derivatives for right multiplication by the one-parameter subgroups of a basis of the Lie algebra of $`G^4`$. Let $`K(g)`$ be the product step density for $`A`$, write $`X(g)=\log g`$ in the small support chart, with components $`X_i(g)`$. Define

```math
B_i(z)=-\int K(g) X_i(g)\int_0^1 U(z\exp(sX(g)))\,ds\,dg.
```

These coefficients have the stated regularity and uniform bounds. For fixed $`g`$, the combined derivative $`\sum_i X_i(g)D_i`$ differentiates along the same group as the inner integral. Its action on that integral is $`U(zg)-U(z)`$, by shifting the integration interval. This identity holds weakly by Haar invariance against any smooth compactly supported test. Integrate against $`-K`$ to obtain $`\sum_i D_i B_i=(I-A)U`$. Conversely testing any such divergence against one on a compact product leaf gives zero, recovering the original period. This proves (4).

The conclusion characterizes exactly the given period data. The transfer in (3) has a fixed coefficient space and a uniform bound. No claim of a transversally Hölder primitive on the original single-frame space, or of a reduction to a specified proper subgroup, is needed or made.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
