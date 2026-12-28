# Uniform-in-time raw-doublet recovery at fixed particle number and volume in the basis limit

The limiting argument supplies no cutoff-specific rate. At small cutoffs the projected time correlation can exceed the unprojected one because a norm contraction does not order unequal-time bilinear forms.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9015#issuecomment-8103123346) points to [Eqs. (11)–(17) and the conclusion](https://arxiv.org/abs/2408.11579) for force membership and exact orthogonalized-pair projection. The additions are closure for raw pairs excluding both zero legs and bounds in terms of the finite projection residual.

For the Brownian pair-potential system the full-Gram kernel converges **uniformly in time in absolute error** to the unprojected force kernel. This includes the raw doublets in the question, even when the zero mode is omitted. Hence in a converged comparison of these two steps the projection contributes zero of any persistent overestimate. There is also an exact finite-basis split. At time zero the finite full-Gram projection can only underestimate.

## Exact comparison with the same dynamics

Work first at fixed finite particle number $`N`$ and volume with periodic boundaries, canonical equilibrium, diagonal constant Brownian diffusivity $`D_0`$ and backward generator

```math
L=D_0\sum_i(\Delta_i-\beta\nabla_i U\cdot\nabla_i),
 \qquad U=\sum_{i<j}V(x_i-x_j).
```

Use real even pair potentials, including WCA. Write $`\rho_k=\sum_i e^{ikx_i}`$ with dot products implicit, $`R=(1-P_{\rho_k})L\rho_k`$, $`T_t=e^{tL}`$ and $`c=ND_0 |k|^2`$. Use equilibrium inner products, with $`T_t`$ a positive self-adjoint contraction by reversibility. For a finite set of unordered pairs let $`B`$ be the synthesis operator with the given raw columns $`B_q`$, and define

```math
G=B^\dagger B,\quad b=B^\dagger R,\quad F(t)=B^\dagger T_t B,\quad
 D_{qq}=(1+\mathbf1_{2q=k})N^2 S(q)S(k-q),\quad
 S(q)=\langle|\rho_q|^2\rangle/N .
```

This $`D`$ is the Gaussian static normalization, including the repeated-vector factor. Use one copy per orbit and take both legs nonzero. A zero leg, if kept, gives $`N\rho_k`$ with zero force overlap. For ordinary Gibbs densities positive almost everywhere at $`N\ge2`$ the nonzero-leg columns are independent by their distinct Fourier characters on two different particles. More generally take independent columns for the full projection.

With no change to the dynamics, the three kernels are

```math
K_R=\langle R,T_t R\rangle/c,\qquad
 K_G=b^\dagger G^{-1}F(t)G^{-1}b/c,\qquad
 K_D=b^\dagger D^{-1}F(t)D^{-1}b/c.
```

In particular $`K_D`$ still contains the full dynamic four-point function. Only $`BG^{-1}B^\dagger`$ is guaranteed to be an orthogonal projector. The two additive errors are $`K_G-K_R`$ and $`K_D-K_G`$ in that order. A direct diagnostic avoiding the large dynamic matrix is to evolve just the two static linear combinations $`BG^{-1}b`$ and $`BD^{-1}b`$ along the same ordinary dynamics.

Write $`r=R-BG^{-1}b`$ and $`d=\|r\|^2/\|R\|^2`$, assuming nonzero force. Then

```math
d=1-\frac{b^\dagger G^{-1}b}{\langle R,R\rangle},\quad
 K_G(0)-K_R(0)=-dK_R(0),\quad
 \sup_{t\ge0}|K_G(t)-K_R(t)|\le2\sqrt d\, K_R(0).
```

The last bound follows by replacing one leg at a time. More sharply, the *positive* projection error divided by $`K_R(0)`$ cannot exceed $`(\sqrt{4d-3d^2}-d)/2`$. Indeed pair $`T_t`$ with the difference of rank-one matrices of projected and true force, divided by the original squared norm. On the projected and residual directions the difference has trace $`-d`$ and determinant $`-d(1-d)`$, so its positive eigenvalue bounds the trace pairing.

## Why no projection error survives

A subtlety is that the doublets contain the self part $`\rho_k`$. Even if the zero leg is excluded, $`\rho_k`$ lies in their closed span. Average $`B_q`$ over expanding reciprocal-lattice boxes, ignoring $`0,k`$. For distinct particles the Fourier averages in

```math
B_q=\rho_k+\sum_{i\ne j}e^{ikx_j}e^{iq(x_i-x_j)}
```

go to zero almost surely. The averages are bounded by $`N^2`$ so convergence holds in equilibrium $`L^2`$. Combine duplicate coefficients to respect the unordered convention. This argument uses access to arbitrarily large wave vectors.

Direct differentiation gives

```math
L\rho_k=-D_0|k|^2\rho_k-iD_0\beta\sum_{i\ne j}
 e^{ikx_i} k\cdot\nabla V(x_i-x_j).
```

Approximate the radial force component by trigonometric polynomials in $`L^2`$ of the pair separation distribution. This is valid also for WCA, whose short-distance force singularity is square integrable against the Gibbs weight because of exponential suppression. Each approximation error in the sum is bounded by the one-pair norm times the finite number of ordered pairs. Each monomial sum is $`B_q-\rho_k`$ with the appropriate sign of $`q`$. Since subtracting the density projection only changes the $`\rho_k`$ term, $`R`$ lies in the raw closed span. Thus for any nested exhaustion $`d\to0`$, proving the uniform statement. The proof also gives a computable bound from any trial coefficients, by replacing $`\|r\|`$ with the norm of that trial residual.

For clarity, convergence of the diagonal calculation can be defined with a smooth cutoff even when unsmoothed pointwise Fourier sums would need care. For bounded smooth pair potentials or WCA at finite $`N`$, $`b_q`$ is a Fourier coefficient of a continuous function of the pair separation. The self term vanishes by $`\langle\rho_k,R\rangle=0`$. For the distinct terms integrate the force times the equilibrium density over the other coordinates, extending force times Boltzmann weight by zero at coincidence. Likewise $`S(q)-1`$ comes from a bounded separation density. Hence $`b_q`$ and $`D_{qq}^{-1}-N^{-2}`$ are square summable, the latter since $`S(q)\to1`$ and is positive. Their product is absolutely summable. Sum over ordered $`q`$ with weight one half and the appropriate single repeated-vector correction. For $`BD^{-1}b`$ the distinct-particle parts converge in $`L^2`$ by Parseval and the bounded Gibbs density. The common self part requires the sum of coefficients. Use product Fejér weights in $`q`$, symmetrized with $`k-q`$. For the leading $`b_q/N^2`$ term this evaluates the continuous Fourier function at zero, and the correction is absolutely convergent. This gives a convergent diagonal kernel by contraction as well. The full-Gram conclusion holds regardless of diagonal cutoff convention.

## Explicit numerical inversion and propagation

To make the off-diagonal calculation reproducible without sampling error, use two overdamped colloids on a circle of circumference $`2\pi`$, $`D_0=1`$, $`V`$ in thermal units equal to $`a\cos(x_1-x_2)`$, and $`k=2`$. The repulsion favors opposite positions. This is a finite benchmark for the calculation. The preceding closed-span proof applies independently to the original many-particle liquid.

Factor out $`e^{ikX}`$ with $`X=(x_1+x_2)/2`$, and set $`x=x_1-x_2`$. The relative weight is proportional to $`e^{-V}`$. The density is $`f=2\cos x`$, the unordered columns are $`f+2\cos(nx)`$ for $`q=1+n`$, $`0\le n\le J`$ excluding $`n=1`$, and

```math
R=k^2(S(k)^{-1}-1)f+2k\sin(kx/2)V'(x).
```

Multiplying by the square root of the normalized equilibrium weight takes $`-L`$ to $`-2\partial_x^2+k^2/2+(V')^2/2-V''`$. The checker integrates on 2048 periodic nodes and diagonalizes this same cosine-basis operator with 320 and 384 harmonics. It forms and solves the dense static systems independently for each cutoff.

For $`a=3`$, $`K_R(0)=2.180312`$ and $`K_R(.1)=.749609`$. Here are the kernel ratios to $`K_R`$.

| $`J`$ | $`\sqrt d`$ | full at 0 | Gaussian at 0 | full at .1 | Gaussian at .1 |
|---|---:|---:|---:|---:|---:|
|2|.43246|.81298|6.20752|1.28965|9.77723|
|4|.05195|.99730|7.34401|.99445|10.28082|
|16|.01223|.99985|7.35048|.99959|9.83042|
|64|.00555|.99997|7.35048|.99992|9.83042|
|256|.00271|.99999|7.35048|.99998|9.83042|

At $`J=256`$ and $`.1`$ the projection changes the ratio by about $`-0.0000203`$ and the normalization by $`+8.83044`$. The saturation of the diagonal result alone is a poor diagnostic of the convergence of the full projector. The [output](output.txt) includes a second interaction amplitude, condition numbers and later times.

## Scope of the attribution

The original comparison in Sec. 3.2 of the source uses unprojected evolution. For this pair-force problem its complete-basis doublet kernel with exact static inverse is $`K_R(t)`$ itself. Thus **all persistent excess** in that two-step comparison with fixed overlaps comes from replacing the static inverse. This is a statement at fixed finite volume with the wave-vector limit first. The source also uses production cutoffs, including a separate approximation to triplet data in Appendix B. At a particular finite cutoff one must retain the residual terms above. No percentage extracted from the circle example is assigned to that finite WCA dataset. Nor does the result identify errors from replacing projected dynamics, dynamic diagonalization or later MCT closures.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
