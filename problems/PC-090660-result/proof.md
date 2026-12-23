# The Debye–Hückel limit for canonical fermionic jellium by screened splitting and cell-count trials

The fixed-temperature three-dimensional Task and milestones 1–3, including the classical point plasma.

For every fixed positive inverse temperature, $`\lim_{\rho\downarrow0}\beta(f-f_0)/\kappa^3=-1/(12\pi)`$. The proof gives both classical bounds and an antisymmetric trial density matrix for the quantum upper bound.

## 1. Scale, sign and reference measure

Fix $`\beta>0`$. Use $`x=\kappa x_{\rm phys}`$ and write $`D`$ for a rescaled cube, $`n=\rho/\kappa^3`$. Thus $`n\to\infty`$, $`\kappa=(4\pi\beta n)^{-1}`$ and the number is $`n|D|`$. Set $`G(x)=1/(4\pi|x|)`$. For a symmetric translation invariant kernel $`J`$ use

```math
U_J=\frac1{2n}\left[\sum_{i\ne j}J(x_i-x_j)-2n\sum_i\int_D J(x_i-y)\,dy+n^2\int_{D^2} J(x-y)\,dx\,dy\right].
```

Then $`U_G`$ is exactly the interaction multiplied by $`\beta`$. The classical reference is iid uniform at fixed number. The quantity sought for it is the limit of $`-|D|^{-1}\log\mathbb E\exp(-U_G)`$. Volume tends to infinity first. Write $`dk_* = d^3k/(2\pi)^3`$ and $`F(x)=x-\log(1+x)`$. The answer will be

```math
-\frac12\int F(|k|^{-2})\,dk_*=-\frac1{12\pi}.
```

Indeed replacing 1 in the numerator by $`t`$ gives derivative $`\sqrt t/(4\pi)`$ for the integral without the prefactor by radial integration.

## 2. Lower bound, controlling the short-range part

In this section take a Poisson reference of intensity $`n`$ in $`D`$, keeping the background fixed. Conditioning on exactly $`n|D|`$ particles costs only $`o(|D|)`$ in the logarithmic upper bound for the exponential moment, by Stirling. Split $`G=W+J`$, where

```math
W(x)=G(x)e^{-M|x|},\qquad \widehat J(k)=(|k|^2+|k|^4/M^2)^{-1},\qquad J(0)=M/(4\pi).
```

Here $`M`$ is a large fixed number. We need the estimate, with an absolute constant,

```math
\log\mathbb E e^{-tU_W}\le C t^2 |D|/M,\quad 0\le t\le \sqrt M . \tag{1}
```


For the tilted probability at $`t`$, put

```math
u(x)=n^{-1}\sum_i W(x-x_i)-\int_D W(x-y)\,dy,\qquad b(x)=n e^{-t u(x)}\le n e^{t/M^2}.
```

This is the conditional birth intensity, meaning that the expected sum over points of a test of the point and the remaining configuration equals the expected integral of the same test against $`b(x)dx`$. This follows by cancellation of factorials. We first justify the Poincaré estimate

```math
\operatorname{Var}_t H\le 2\mathbb E_t\int_D b(x)(D_xH)^2 dx,\quad D_x H(\omega)=H(\omega+x)-H(\omega).
```

One can cap the particle number at $`m`$, suppress births at the cap and use unit death rates. The reversible generator $`\mathcal L`$ is then bounded on $`L^2`$ by bounded total rates, and $`-\langle H,\mathcal L H\rangle`$ is the integral on the right without 2. In the expansion of $`\mathbb E_t(\mathcal L H)^2`$ at the cap-truncated law the diagonal death term gives this form. The remaining terms are the integrated sum, with weights $`b(x)b(y)`$ using capped rates, of

```math
c(D_yD_xH)^2+(1-c)D_xH\,D_yH,\qquad c=e^{-tW(x-y)/n}
```

with $`c=0`$ when a second birth would exceed the cap. Indeed changing deaths into insertions gives the two-death product $`c(A+B)(A'+B)`$, the mixed terms $`-c[A(A'+B)+A'(A+B)]`$ and the birth product $`AA'`$, for $`A=D_xH`$, $`A'=D_yH`$, $`B=D_yD_xH`$. A blocked second difference is unused. At number $`m-1`$ the integrated last term is a nonnegative square. Elsewhere its negative part after integration is bounded by $`e^{t/M^2}t/M^2`$ times the Dirichlet form using $`2|AA'|\le A^2+A'^2`$ and $`\int W=M^{-2}`$. This coefficient is below $`1/2`$. The spectral theorem gives the estimate since the kernel consists only of constants by successive deaths. Remove the cap by convergence for bounded tests, then use truncation for the linear statistic $`u`$. At fixed volume the tilt is bounded by an exponential in the count and $`W`$ is locally square integrable, so these limits are legitimate.

Consequently $`\operatorname{Var}_t u(x)\le C/(nM)`$ by $`\int W^2=1/(8\pi M)`$. The insertion identity yields $`\mathbb E_t u=W*(\mathbb E_t b/n-1)`$ with the source restricted to $`D`$. On $`u\ge-M^{-2}`$, $`|e^{-tu}-1|\le t e^{t/M^2}|u|`$. Young's inequality thus bounds $`\|\mathbb E_t u\|_{L^2(D)}`$ by at most half $`(\int_D\mathbb E_t u^2)^{1/2}`$. Hence $`\int_D\mathbb E_t u^2\le C |D|/(nM)`$. Finally

```math
\mathbb E_t U_W=\tfrac12\int_D \mathbb E_t[(b-n)u]\,dx\ge -C t|D|/M
```

by the same identity and Lipschitz bound. Integrate the log derivative from zero to get (1). Differentiation needs only a first moment, by the lower bound on $`U_W`$ linear in the count and integrability of $`W`$.

## 3. Lower bound, long waves

Let $`p=\sqrt M`$, $`q=p/(p-1)`$. Use Hölder with $`p`$ for $`W`$, $`q`$ for $`J`$. The former contributes at most $`Cp/M`$ per volume to the log moment. Write $`\xi=(\sum_i\delta_{x_i}-n1_D dx)/\sqrt n`$. Then

```math
U_J=\tfrac12\langle\xi,J\xi\rangle-\#\omega\,J(0)/(2n).
```

Absorb the diagonal exponential in the Poisson law. Its log cost per volume is $`n(e^{qJ(0)/(2n)}-1)`$, and the new intensity is $`n'=n e^{qJ(0)/(2n)}`$. The centering in $`\xi`$ stays unchanged.

Tile by fixed cubes of side $`A`$ ignoring the incomplete boundary layer. For any finite real $`L^2`$-orthonormal family $`\phi_j`$ in one cube, zero-extended in $`H^2(\mathbb R^3)`$, diagonalizing on its span the form

```math
B(\phi)=\int |\nabla\phi|^2+M^{-2}|\Delta\phi|^2
```

with positive values $`b_j`$, we have

```math
\langle\xi,J\xi\rangle\ge\sum_{\text{cubes}}\sum_j |\xi(\phi_{j,\text{cube}})|^2/b_j .
```

This is the Fourier dual variational inequality (optimize twice the pairing minus $`B`$), since distinct cubes have orthogonal derivatives. The kernel has integrable transform and point evaluations are legitimate. The right side separates independent Poisson boxes. At fixed $`A,M`$ the vector of tests in a box tends to independent standard real normals as $`n\to\infty`$: expansion of the Poisson characteristic functional gives identity covariance and the mean shift is $`O(n^{-1/2})`$. The negative quadratic exponential is bounded. Thus after the volume limit then density limit the log moment per volume, including Hölder's powers, is bounded above by

```math
Cp/M+J(0)/2-\frac1{2qA^3}\sum_j\log(1+q/b_j).
```


To exhaust modes take the Dirichlet sine basis on the cube with frequencies $`\pi m/A`$, $`m\in\mathbb N^3`$, in a fixed annulus $`l\le |k|\le H`$, $`l>0`$. Impose vanishing normal derivative on each face as well. This removes at most $`O_H(A^2)`$ dimensions by the tangential sine expansion. The retained functions have zero extension in $`H^2`$ by integration by parts. Before compression the form is diagonal with entries $`|k|^2+|k|^4/M^2`$. Interlacing bounds the lost log sum by $`O_{H,l,q}(A^2)`$. Divide by volume and take $`A\to\infty`$, obtaining the integral of $`\log(1+q\widehat J)`$ over the annulus against $`dk_*`$. Exhaust momentum space. Using $`J(0)=\int\widehat J\,dk_*`$ leaves

```math
Cp/M+\frac1{2q}\int F(q\widehat J)\,dk_* .
```

Let $`M\to\infty`$. Dominated convergence uses $`F(2/|k|^2)`$, integrable in three dimensions. This proves the classical lower bound.

For the quantum lower bound use the reduction in the question. Golden–Thompson and the determinant bound by the product of diagonal entries for each spin give the interacting canonical partition function at most

```math
Z_{\rm MB}\mathbb E_{\rm iid} e^{-U_G},\qquad
 Z_{\rm MB}=\frac{(|D|\kappa^{-3}(2\pi\beta)^{-3/2})^N}{((N/2)!)^2} .
```

Dirichlet heat kernels are dominated by free ones. One can first truncate the positive singular repulsion then take the monotone form limit. The ideal Fermi free energy per physical volume differs from this Maxwell–Boltzmann reference by $`O_\beta(\rho^2)`$, negligible here. Indeed in the thermodynamic limit the two-spin pressure in units of temperature is $`2\int\log(1+z e^{-\beta k^2/2})dk_*`$, and its density is $`z`$ times the derivative. Both have first term $`2z(2\pi\beta)^{-3/2}`$ with $`O_\beta(z^2)`$ remainder. Inverting and Legendre transforming gives the assertion by ideal-gas equivalence of ensembles.

## 4. Upper bound, one neutral box

All lengths are still rescaled unless specified. Let $`l=\lceil\log n\rceil`$. Choose an even integer $`N`$ nearest to $`nl^6`$, let $`R=(N/n)^{1/3}`$, and use one cube of side $`R`$. Here and below $`P`$ in error bounds denotes some fixed polynomial in $`l`$, allowed to increase between occurrences. In particular $`R\sim l^2`$. Divide the cube into $`K=l^9`$ congruent cells of side $`a=R/l^3`$. Let $`\nu=N/K=na^3`$. At fixed total number write

```math
y_j=(N_j-\nu)/\sqrt\nu,\qquad \sum_j y_j=0 .
```

Let $`A`$ be the matrix of the free-space Coulomb kernel $`G`$ compressed to the normalized cell indicators $`a^{-3/2}1_j`$. It is positive and $`\|A\|\le C R^2`$ by the integral bound. Write $`A_0`$ for its compression to the zero-sum plane. Choose counts by tilting the uniform multinomial law by

```math
1_{\|y\|\le l^{12}}\exp(-y^t A y/2)
```

and normalizing. Given counts, assign labels uniformly and choose independent positions uniformly inside their cells for now. Write $`D_{\rm cnt}`$ for the relative entropy of counts from the reference multinomial. We need

```math
D_{\rm cnt}+\tfrac12\mathbb E y^t A y
 =\tfrac12\log\det(I+A_0)+O(P/\sqrt n),\qquad
 \|\mathbb E y\|\le P/\sqrt n . \tag{3}
```

Here are details to make the joint limit explicit. On the cutoff the multinomial mass is a constant times $`\exp(-\|y\|^2/2)`$ with uniform relative error $`O(P/\sqrt n)`$ by Stirling with cubic Taylor remainder, since $`K,l^{12},n/\nu`$ grow only polynomially in $`l`$. For the tilted or untilted Gaussian sum, tile the plane by the translated fundamental cells generated by $`(e_i-e_K)/\sqrt\nu`$ for $`i<K`$, centered at each lattice point (including the common shift for noninteger $`\nu`$). Their diameter is at most $`2K/\sqrt\nu`$. The log density varies by $`O(P/\sqrt n)`$ inside each retained cell. The omitted Gaussian probability and first absolute moment are smaller than any power of $`1/n`$ by a chi-square tail with covariance bounded by identity and radius at least $`l^{12}/2`$. The original multinomial mass omitted is likewise negligible by a union bound and a binomial Chernoff bound at deviation $`\sqrt\nu\,l^{12}/\sqrt K`$. Comparing integrals **relatively**, the common constants cancel in the ratio of sums, even for a small normalizing factor. The same comparison with the vector $`y`$ and its bounded first absolute moment gives the mean estimate. Taking minus log of the normalizer proves (3).

With the uniform positions, conditional expected energy is

```math
\mathbb E[U_G\mid y]=\tfrac12 y^t A y-\tfrac12\sum_j A_{jj}N_j/\nu . \tag{4}
```

Indeed the conditional mean density minus background is $`\sqrt n\sum_j y_j a^{-3/2}1_j`$. Subtract the product-law contribution of pairing each label with itself in this quadratic density. The sum in (4) equals $`\operatorname{Tr} A`$ since the diagonal is constant. Hence (3) and (4) give an upper bound on cost plus energy

```math
-\tfrac12\operatorname{Tr} F(A_0)+O(P/\sqrt n) . \tag{5}
```

Dropping the extra negative constant-mode contribution is harmless.

For the trace lower bound take any fixed annulus $`0<b\le |k|\le B`$ and the frequencies $`k=2\pi m/R`$ in it. The normalized vectors constant on each cell with phase at the cell center are orthonormal for large $`n`$ and orthogonal to constants by discrete Fourier summation. They differ in $`L^2`$ by $`O(Ba)`$ from the normalized plane waves restricted to the box. The latter have Fourier mass tending to one in every fixed-radius ball about their frequency by dilation and Plancherel, uniformly in the annulus. For radius $`\delta>0`$, positivity and the Fourier multiplier of $`G`$ therefore give diagonal entries at least $`(1-o(1))/(|k|+\delta)^2`$. By scalar Jensen in each spectral measure for increasing convex $`F`$ and positivity on the remaining basis,

```math
\liminf R^{-3}\operatorname{Tr}F(A_0)\ge\int F(|k|^{-2})\,dk_*
```

after Riemann summation, $`\delta\downarrow0`$ and exhaustion. No periodic Coulomb interaction is being substituted.

## 5. Separation of centers and estimates for their law

We adapt the classical trial for fermion packets. Put $`b=\kappa l`$ in rescaled units. Keep the same count distribution, but choose positions independently within each cell trimmed only where within $`b`$ of the **outer box wall**. Next condition on pair distances at least $`b`$, separately for every count vector and assignment. Denote the resulting symmetric labeled law by $`P_c`$.

The conditional wall entropy cost is at most $`C n R^2 b=O(R^2 l)=o(R^3)`$: each trimmed cell loses relative volume at most $`C b/a`$ and the counts are at most $`2\nu`$. Under trimmed sampling before separation the total density is at most $`C n`$. By a union bound the probability of failure of separation is at most $`C N n b^3\le P/n`$, uniformly. Thus the separation cost is $`O(P/n)`$. In particular

```math
D(P_c\Vert{\rm iid})=D_{\rm cnt}+o(R^3).
```


We justify that (4) changes by $`o(1)`$ in mean. For signed densities $`\gamma`$ supported in this box,

```math
\sup_x (G*|\gamma|)(x)\le C\|\gamma\|_1^{2/3}\|\gamma\|_\infty^{1/3}
```

by splitting the integral at an optimized radius. At fixed counts the wall change in the mean density has $`L^1`$ norm at most $`C nR^2 b\le P`$ and supremum at most $`Cn`$. Its Coulomb quadratic form divided by $`n`$ is $`O(P n^{-2/3})`$. The preexisting mean charge form divided by $`n`$ is polynomial in $`l`$ by the cutoff. Cauchy–Schwarz for the positive Coulomb form controls the cross term. Each single-label probability density has supremum at most $`C/a^3`$ and changes in $`L^1`$ by at most $`C b/a`$, so its self-product energy changes by at most $`C b/a^2`$. Summing with prefactor $`1/n`$ is still $`o(1)`$.

Before separation the conditional second moment of $`U_G`$ is at most $`P`$. To see this fix the cell assignment and write $`\xi_i=\delta_{X_i}-p_i`$ for the independent centered label measures with densities $`p_i`$ for their means. Expand about the conditional energy. The linear terms are

```math
n^{-1}\sum_i\langle \xi_i,G*(\sum_j p_j-n1_D-p_i)\rangle .
```

The potentials here are bounded by $`P\sqrt n`$, since the untrimmed density discrepancy has supremum at most $`P\sqrt n`$, the wall correction has potential at most $`P n^{1/3}`$ and $`\int_{D-x} G\le C R^2`$. The variance of the sum is at most $`P`$. The pair terms $`n^{-1}\langle\xi_i,G\xi_j\rangle`$ for $`i<j`$ are mutually uncorrelated by centering, with individual second moments at most $`P/n^2`$ by the density bounds and local square integrability. Together with the conditional mean bound this proves the assertion. Cauchy–Schwarz now makes the separation correction $`O(P/\sqrt n)`$.

Two further facts will control interactions between boxes. The **unconditional** center density $`m_c`$ satisfies

```math
\|m_c-n1_D\|_1\le P,\qquad \|m_c\|_\infty\le C n . \tag{6}
```

Before trimming this follows from (3), since each mean count differs from $`\nu`$ by at most $`P`$. The wall change was just bounded. Separation changes the total density by at most $`2N`$ times the conditional failure probability in $`L^1`$, and increases it pointwise by at most a factor $`(1-P/n)^{-1}`$.

## 6. The quantum trial and its cost

Use physical coordinates in this paragraph. On the Dirichlet box of side $`R/\kappa`$, let $`T`$ be the free many-body kinetic energy for $`N/2`$ particles of each spin in separate exterior powers. At a labeled configuration $`X`$ form the normalized column of $`e^{-\beta T/2}`$ in this representation. Equivalently use for each spin the normalized Slater determinant of the one-body heat columns $`e^{-\beta T_1/2}(\cdot,X_i)`$, $`T_1=-\Delta_D/2`$. Mix these pure states against $`P_c`$ (converting centers to physical coordinates) to get $`\Gamma`$.

The free Gibbs state is the same mixture using the diagonal density of $`e^{-\beta T}`$ divided by its trace. This follows by inserting a labeled position resolution in the antisymmetric projection. The unnormalized diagonal is the product of the two heat determinants divided by $`((N/2)!)^2`$. On our separated configurations it equals

```math
\frac{(2\pi\beta)^{-3N/2}}{((N/2)!)^2}(1+O(P e^{-c_\beta l^2})).
```

Indeed the one-body diagonal differs from its free value by $`O(e^{-c_\beta l^2})`$ by the image formula and the off-diagonal entries satisfy this same bound by free Gaussian domination. The separation and wall distance are $`l`$ in physical units. Matrix size grows as $`nP`$, so any fixed power of it can be absorbed by decreasing $`c_\beta>0`$.

Monotonicity of relative entropy under the preparation channel from classical centers to normalized columns now gives

```math
\operatorname{Tr}\Gamma(\log\Gamma+\beta T)+\log Z_{\rm MB}
 \le D(P_c\Vert{\rm iid})+o(1).
```

Indeed subtract the free log partition function on both sides of the relative entropy inequality and use the unnormalized diagonal above. The continuous mixture version follows also by finite partitions, joint convexity and lower semicontinuity, approximating the preparation by simple states under both measures. Kinetic expectations are finite by the heat kernels and uniform Gram bound at each fixed box size.

Return to rescaled coordinates. A normalized one-body column squared can be replaced by the translated free Gaussian probability kernel truncated at radius $`b/3`$ and renormalized, with $`L^1`$ error $`O(e^{-c_\beta l^2})`$ by Gaussian tails and the Dirichlet image formula. The density kernels for the Slater states have the same accuracy as sums of independent packets for the one-body density and as sums over **distinct** packet labels for the diagonal two-body density. Here are details for the singular interaction. Use the truncated normalized amplitudes as orthonormal orbitals since their supports are disjoint. Each original normalized amplitude differs in $`L^2`$ by $`O(e^{-c_\beta l^2})`$ and has supremum $`O_\beta(\kappa^{-3/2})`$ in rescaled units. Orthonormalization by the inverse square root of the Gram matrix preserves these estimates after possibly reducing the exponent constant. Products of two orbitals thus have $`L^1`$ error exponentially small in $`l^2`$ and supremum at most $`C_\beta\kappa^{-3}`$. The direct and exchange terms are Coulomb pairings of such products. The potential estimate of Section 5 and telescoping give total error $`o(1)`$ even after summing all pairs and including the background. In the truncated system distinct-label exchange vanishes and diagonal self terms cancel.

The truncated densities are radial about their centers. The pair Coulomb energy is exactly the center value by Newton's theorem. The background potential $`G*(n1_D)`$ has Laplacian $`-n`$ within every packet ball, so by the harmonic mean-value property the background correction to $`U_G`$ is bounded by $`C N b^2=o(1)`$. Thus the quantum interaction expectation agrees with the center expectation to $`o(1)`$. The one-body mean density also satisfies (6): convolution contracts the $`L^1`$ error, and smearing the constant box changes mass in a boundary layer by at most $`C n R^2 b`$. For the supremum use $`m_c\le C n`$ and the negligible heat-kernel errors. More explicitly the image formula inside the box gives pointwise amplitude error bounded by $`C_\beta\kappa^{-3/2}e^{-c_\beta l^2}`$ after truncation, and Gram corrections obey the same estimate with a smaller exponent.

## 7. Tiling and the order of limits

At fixed density fill a large cube by an integer number of these identical boxes along each axis. Use independent fixed-count boxes for the classical trial with uniformly randomized labels. For fermions take the tensor product in the orthogonal one-particle subspaces of the boxes, embedded by exterior multiplication for each spin. Dirichlet functions extend by zero in the kinetic form domain. The kinetic and entropy terms add, and cross-box pair densities factor because the subspaces have disjoint supports and fixed numbers. The ideal reference cost of fixing the counts per box is $`O(\log N)`$ **per box** by Stirling, both for the classical multinomial and for the two Maxwell–Boltzmann factorials. In the latter case compare the product of the single-box reference partition functions with that of the full cube. This cost is $`o(R^3)`$ since $`R\sim l^2`$.

Cross-box electrostatic energy only involves the mean signed charges $`\gamma`$ in each box. They have integral zero and the bounds (6). For any number of boxes, with $`\gamma_{\rm tot}`$ their union,

```math
\langle\gamma_{\rm tot},G\gamma_{\rm tot}\rangle
 \le C\sum_{\text{boxes}}\|\gamma\|_{6/5}^2\le \#\text{boxes}\cdot P n^{1/3}.
```

Indeed test against smooth compactly supported functions, subtract their mean in each box and use Sobolev–Poincaré into $`L^6`$ with scale-independent constant, followed by Cauchy–Schwarz and the dual Dirichlet principle. The second inequality interpolates (6). Subtracting the nonnegative within-box mean forms only lowers the cross contribution. Its upper bound per box after division by $`2n`$ tends to zero, uniformly in the size of the tiling.

Apply the classical entropy variational bound and the quantum Gibbs variational principle with these trials. The comparison with the ideal gas in Section 3 is negligible on this scale. Taking the thermodynamic limit first along the tilings is sufficient by existence of the thermodynamic limit in the question. In the classical case the same argument also covers arbitrary larger cubes: tile by full boxes and distribute a remaining integer count uniformly on the leftover boundary region with exactly its expected count (the difference of the two integer totals). Its mean charge vanishes and its expected internal interaction is nonpositive by the missing diagonal, with only a logarithmic fixed-count cost for this additional region. Empty remainders require no term.

Finally send $`n\to\infty`$. Equations (3)–(6) show that the upper limit of the excess in temperature units per rescaled volume is at most $`-\frac12\int F(|k|^{-2})dk_*`$. Together with the lower bound this proves the asserted constant. Dividing by $`n`$ gives $`-\Gamma^{3/2}/\sqrt3`$ to leading order per particle with the coupling convention of the problem.

## Scope of the checks

The script checks finite algebraic identities and examples in the proof. It is not a simulation of the limiting plasma. The analytic ingredients used above include Fourier inversion and Plancherel, Sobolev–Poincaré on a cube, the spectral theorem, Stirling's formula, Gaussian integration, elementary Poisson convergence, the heat-kernel image formula, Golden–Thompson, the Gibbs variational principle and data processing for quantum relative entropy.

## Context and sources

[Proposal #5223](https://github.com/OpenRSI-Foundation/physics-commons/issues/5223) credits an audit for the Golden–Thompson reduction. [Challenge #5571](https://github.com/OpenRSI-Foundation/physics-commons/issues/5571) clarifies the Lieb–Narnhofer reference. The classical lower bound has been attributed to Mermin. We give a separate limiting lower-bound proof and construct the upper bounds by tilting cell counts in neutral boxes and mixing separated Dirichlet heat-kernel columns. No earlier Commons solution was located.

[Proposal #5223](https://github.com/OpenRSI-Foundation/physics-commons/issues/5223) · [arXiv cond-mat/9904122](https://arxiv.org/abs/cond-mat/9904122) · [arXiv 2202.09240](https://arxiv.org/abs/2202.09240) · [Source 3](https://collaborate.princeton.edu/en/publications/the-thermodynamic-limit-for-jellium/)
