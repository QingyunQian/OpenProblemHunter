# PC-7757 | A local mass inequality and nonrepresentable periodic densities

**Answer.** Not every density in the question is representable. We give a necessary condition and construct periodic counterexamples, even smooth and positive almost everywhere. The condition concerns arbitrarily small islands of mass. It is local in the bulk, independent of the box size, and passes through the exact $`L^1_{\rm loc}`$ convergence in the question. No convergence of kinetic energies or two-body densities is required.

Use a fixed positive coefficient of $-\Delta$ for the kinetic energy, absorbing it in constants. Write $`B_s=B(z,s)`$. There are $`c,C>0`$ such that for every sufficiently small $R\le1$ and $`0<r<c R^2`$ a representable density must obey

$$
 \boxed{\displaystyle \int_{B_r}\zeta\ \le C\int_{B_{4R}\setminus B_r}\zeta .} \tag{1}
$$

Centers may vary in a fixed compact set. The threshold for $R$ may depend on the potential and background. We do not propose sufficiency. See [the motivating discussion in the introduction of The non-uniform electron gas](https://arxiv.org/abs/2603.21200). For background on kinetic constructions with prescribed density see [Lewin, Lieb and Seiringer, Theorem 3](https://arxiv.org/abs/1903.04046). We supply the fixed-number trial construction here.

## 1. Finite-volume comparison

Prove (1) for any normalized ground vector with $`B_{4R}`$ inside the box, then average for mixtures. Let $E$ be its energy. Denote by $W$ the potential of the **negative** constant background, so $\Delta W=4\pi\bar\rho$ in the ball. The additional potential $v$ satisfies, for orbitals supported there,

$$
 \int |v|\,|f|^2\le C_{\rm Sob}\|v\|_{L^{3/2}(B_{4R})}\int|\nabla f|^2 .
$$

The coefficient can be made smaller than half the kinetic coefficient uniformly on the compact set. This works also with other variables fixed and with spin.

Translate $z$ to zero in the proof. Fix $`t\in[2,3]`$ and a dyadic integer $K\ge1$. Consider an antisymmetric vector supported where exactly $k\le8K$ particles are inside $`B_{tR}`$, at least $K/2$ are in $`B_{2r}`$ and all particles are at distance at least $`R/(8K)`$ from the cutting sphere. Impose also the following layer condition on the inside positions $`y_i`$. Group them by dimensionless distance $`s_i=t-|y_i|/R`$ to the sphere. For dyadic $\ell$ from $`1/(8K)`$ up to $1/8$, the layer $`[\ell,2\ell)`$ has at most $`C_0K\ell`$ particles. Use one more group for $`s_i\ge1/4`$. Constants below can depend on the fixed $`C_0`$.

We claim that the energy of any such vector is at least

$$
 (E+c_1 K/r^2)\,\|\text{vector}\|^2 \tag{2}
$$

if $`r<cR^2`$. The vector lies in the tensor product of the $`k`$-particle interior and the complementary exterior antisymmetric spaces, identified by normalized exterior product. The gap gives Dirichlet support at the cutting sphere. We prove the claim for a normalized vector.

### Replacing the interior at fixed positions

Condition on the inside coordinates and spins $Y$, retaining the normalized exterior slice. In the comparison **keep this exterior slice**. Average afterward with the original inside distribution. The exterior kinetic and potential energies are unchanged on average by Fubini. This use of slices is legitimate on the form domain for almost every $Y$.

For each $`y_i`$ take a smooth radial probability density $`|f_i|^2`$ about $`y_i`$, the square of a rescaled fixed smooth compactly supported unit orbital. Use radius $\ell R/16$ in layer $\ell$ and $R/64$ in the last group, called scale one. Write $`\rho_Y=\sum_i|f_i|^2`$. We will use a mixed state of exactly $k$ fermions with this density, kinetic energy $\le C K^2/R^2$ and pair energy bounded above by $`\frac12 D(\rho_Y,\rho_Y)`$, where $D$ uses the kernel $`|x-y|^{-1}`$ without a half.

Here is a direct construction. For a group of size $m$ at scale $\ell$ average each rank-one projector on $`e^{ip\cdot x}f_i(x)`$ over the momentum ball of radius $`B m^{1/3}/(\ell R)`$ with normalized volume, using just one spin direction. Sum all these operators. For a test vector $g$, Plancherel bounds the contribution of this group to its quadratic form by

$$
 C(\ell R)^3(B^3m)^{-1}\sum_{i\ {\rm in\ group}}\int |g|^2|f_i|^2
 \le C B^{-3}\int_{\rm enlarged\ layer}|g|^2.
$$

The enlarged layers overlap boundedly since the supports have radii a small fraction of the layer thickness. Take $B$ a sufficiently large fixed number. Thus the sum is a positive contraction of trace $k$ with density $`\rho_Y`$. The kinetic trace is at most

$$
 C R^{-2}\sum_\ell m_\ell^{5/3}\ell^{-2}
 \le C R^{-2} K^{5/3}\Big(1+\sum_{\ell\ge1/(8K)}\ell^{-1/3}\Big)
 \le C K^2/R^2
$$

where the sum is over the indicated dyadic scales.

For clarity, diagonalize this contraction. Round its eigenvalues to occupation indicators with unchanged means and pair expectations at most products of means. In finite dimension take two fractional entries at a time and move randomly to either endpoint of the segment preserving their sum, preserving expectations. Their product is concave along the segment, and other pair products are affine or fixed. Iterate to the integral point. For a summable sequence use finite initial lists and dummy entries in $`[0,1]`$ of total mass the omitted tail, then take a subsequential limit on the original coordinates. There are at most $k$ ones almost surely and the expected sum is $k$ by the preserved means. Mixing Slater determinants of the selected orbitals gives the desired state. Indeed the pair coefficient for two distinct orbitals is direct minus exchange, nonnegative by antisymmetrization and at most direct by Coulomb positivity. The pair expectation bound and summation give the asserted Hartree upper bound.

### Energy saved

Newton's theorem preserves the Coulomb field of every packet at every exterior particle, so even the **conditional** cross energy is unchanged. The background energy changes by at most $C\bar\rho k R^2$ because $`W(x)-(2\pi\bar\rho/3)|x|^2`$ is harmonic there. In particular no size-dependent norm of $W$ is used.

Two radial packets have mutual Coulomb integral at most the point interaction at their centers by applying Newton twice. Each self term is $`O(1/(\ell R))`$, totaling at most $`C K(1+\log(2K))/R\le C K^2/R`$. For the core pairs in $`B_{2r}`$ the packet interaction is at most $C/R$, whereas the original point interaction is at least $`1/(4r)`$. For $K\ge4$ there are at least $`c_2 K^2`$ such pairs. Thus one saves at least $`c_3K^2/r`$ there, after allowing the $`O(K^2/R)`$ cost. More precisely the new pair energy minus the old one is at most $`C K^2/R-c_3\mathbf1_{K\ge4}K^2/r`$.

The original inside kinetic energy plus $v$ controls at least $`c_4 K/r^2`$ by the three-dimensional Hardy inequality at the center, since at least $K/2$ interior particles lie in $`B_{2r}`$. The new kinetic energy and $v$ cost at most $C K^2/R^2$. For each slice the new product trial has energy at least $E$, so the original energy minus $E$ is at least

$$
 c_4 K/r^2+c_3\mathbf1_{K\ge4}K^2/r-C K^2/R^2 .
$$

All estimates on the trial are pointwise in $Y$, so one can integrate the resulting scalar inequalities without a measurable choice of orbitals. For $K\ge4$ absorb the last term by the pair saving, and for $`K<4`$ by half the Hardy term. This proves (2) with universal small $c$ once $R$ is sufficiently small.

## 2. A moving cut that handles rare large occupations

Let $M$ count particles in $`B_r`$ and $A$ count those in $`B_{4R}\setminus B_r`$. Take $u$ smooth, between zero and one, equal to one on $`B_r`$ and zero off $`B_{2r}`$ with $`|\nabla u|\le C/r`$. Put $`D=\sum_i u(x_i)^2`$. For each dyadic $K=1,2,4,\ldots$ use a smooth cutoff $`\chi(D/K)`$, equal to one on $`[1,2]`$, zero off $`(1/2,4)`$ and bounded by one.

We describe a symmetric multiplier $`F_{K,t}`$, all factors in $`[0,1]`$. Multiply this cutoff by the following factors.

1. Require the count inside $`B_{tR}`$ to be at most $8K$, using its indicator. Multiply by a product over particles of smooth gap cutoffs on $`|t-|x_i|/R|`$, vanishing below $`d_K=1/(8K)`$, equal to one above $`2d_K`$, derivative bounded by $`C/d_K`$. The indicator changes only in the zero region of the product.
2. For each dyadic $`\ell=d_K,2d_K,\ldots,1/8`$ put

$$
 N_\ell(t)=\sum_i \varphi((|x_i|/R-t)/\ell),
$$

where the smooth function $\varphi$ is one on $`[-2,2]`$, supported in $`[-3,3]`$, between zero and one. Multiply by a smooth cutoff of $`N_\ell(t)/(K\ell)`$ equal to one up to $`C_0/2`$, zero from $`C_0`$ on. Take for example $`C_0=64`$.

On the support the hypotheses of (2) hold in each count sector. Different sectors have separated supports due to the gap, so their form contributions add. For the ground vector $\Psi$, testing its eigen-equation with the squared multiplier gives

$$
 c_1 K r^{-2}\,\mathbb E F_{K,t}^2
 \le \langle F_{K,t}\Psi,(H-E)F_{K,t}\Psi\rangle
 = c_{\rm kin}\mathbb E |\nabla F_{K,t}|^2 ,
$$

where expectations use its configuration law and $\nabla$ includes all particle gradients.

We record both deterministic estimates for this inequality. First,

$$
 \sum_K K^{-1}\int_2^3|\nabla F_{K,t}|^2\,dt
 \le C A(r^{-2}+R^{-2}). \tag{3}
$$

Only boundedly many $K$ are active at any configuration by $\chi$. The inner cutoff costs at most $`C A/(K^2 r^2)`$ before weighting. The gap product has squared gradient bounded by $`C/(R d_K)^2`$ times the number of particles in a $`2d_K`$ radial band, by separate particle coordinates. Integrating and dividing by $K$ costs at most $CA/R^2$. For the layer cutoffs write $`n_\ell`$ for the count in the $3\ell$ band. The squared gradient of one factor is at most $`C n_\ell/(R^2 K^2\ell^4)`$. In squaring the sum over layers use weighted Cauchy–Schwarz with weights $K\ell$ multiplying the squares, since $`\sum_\ell (K\ell)^{-1}\le16`$. As $`\int_2^3 n_\ell dt\le6\ell A`$, the weighted integrated cost after division by $K$ is bounded by $`C A R^{-2}\sum_\ell(K\ell)^{-2}`$. All the bands are in the annulus. This proves (3).

Second, whenever $M\ge1$ and $A\le\epsilon M$ for a sufficiently small absolute $\epsilon$,

$$
 \sum_K\int_2^3 F_{K,t}^2\,dt\ge1/2 . \tag{4}
$$

Choose $`K\le D<2K`$. Then $M\le D\le M+A$, the count cutoff holds and the gap removes length at most $`4d_K A`$. If any layer factor differs from one then an interval of radius $3\ell$ about $t$ contains more than $`(C_0/2)K\ell`$ radial points of the annulus. The one-dimensional maximal inequality for this counting measure bounds the union of these bad $t$ by $C A/K$ (select disjoint intervals and triple them). This is small uniformly over all layers together. Since $A/K\le2\epsilon$, (4) follows.

### From probability to particle count

The weight $1/K$ in (3) alone would give control of an event probability from (2). To bound the **first moment** uniformly, keep the stronger lower bound already obtained in Section 1. After reducing $c$ it is

$$
 c_6(K/r^2+K^2/r)
$$

on each sector (for $`K<4`$ the second term is absorbed into the first). Weight the ground-state identity by $`1/(1+rK)`$. The lower bound becomes $`c_6 K/r^2`$. The inner-cutoff contribution to the weighted gradient still costs at most $CA/r^2$ since the weight is at most one. For the gap and layer factors the weight is at most $`1/(rK)`$, so their cost by the proof of (3) is at most $`CA/(rR^2)\le CA/r^2`$. Hence

$$
 \mathbb E\sum_K K\int_2^3 F_{K,t}^2\,dt\le C\mathbb E A .
$$

On the event in (4) the selected $K$ is at least $M/2$ and its integrated square at least $1/2$. On $`A>\epsilon M`$ use $`M<A/\epsilon`$. This proves $\mathbb E M\le C\mathbb E A$, including rare configurations with large $M$. It passes first to ground-state mixtures by linearity and then to the proposed bulk limit by local $L^1$ convergence. This proves (1).

## 3. A smooth periodic counterexample

Choose an interior point $`z_*`$ of a cell (or work in a small chart of the flat torus), and centers $`z_j=z_*+d_j e_1`$ with $`d_j=2^{-j}`$ for sufficiently large $j$. Set $`R_j=d_j/100`$ and $`r_j=R_j^3`$. The balls $`B(z_j,4R_j)`$ are disjoint. Let $`g_0`$ be a smooth nonnegative periodic function, strictly positive except at $`z_*`$ modulo the lattice and equal to $`\exp(-1/|x-z_*|^2)`$ near that point with value zero there. Take a fixed nonnegative, nonzero smooth bump $\phi$ supported in the unit ball and put, periodically,

$$
 g=g_0+\sum_j e^{-1/d_j}\phi((x-z_j)/r_j),\qquad \zeta=g^2 .
$$

Every derivative series converges uniformly since exponential decay dominates all inverse powers of $`d_j`$. Thus $\sqrt\zeta=g$ is smooth and $\zeta$ is positive almost everywhere. Multiplication by a positive constant can set any desired mean.

The inner mass at $`z_j`$ is at least $`r_j^3 e^{-2/d_j}\int\phi^2`$. On the annulus from $`r_j`$ to $`4R_j`$ only $`g_0`$ contributes, giving mass at most $`C R_j^3 e^{-c_7/d_j^2}`$. The ratio tends to infinity while $`r_j/R_j^2\to0`$, contradicting (1) for any proposed fixed potential. This rules out universal representability without assuming a uniform density bound on the finite systems. The class of densities bounded below by a strictly positive constant is not decided by this example.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
