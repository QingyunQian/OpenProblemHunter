# Exact-density Slater determinants attain the Thomas–Fermi leading term for fixed full-contrast profiles

Milestone 3 at leading order for the whole-space benchmark, including nonseparable profiles. The gradient coefficient remains open.

For each smooth positive probability density with Gaussian bounds on the density and its derivatives and finite Fisher information, $`T_S[\rho_N]/N\to c_{\rm TF}\int\rho^{5/3}`$. The construction works with a genuine rank-$`N`$ projection, exact diagonal, and every sufficiently large integer $`N`$.

## 1. The mass map including its tails

In macroscopic variables the desired density is $`N\rho(x)`$. Physical orbitals are obtained from these by the unitary dilation with length $`N^{1/3}`$, so we must estimate macroscopic kinetic energy divided by $`N^{5/3}`$.

Use the successive conditional distribution functions

```math
F_i(x)=\int_{-\infty}^{x_i}p_i(t\mid x_1,\ldots,x_{i-1})\,dt,\qquad 1\le i\le3.
```

Here $`p_i`$ is the ratio of the first $`i`$ and first $`i-1`$ marginals, the zeroth being one. This is a smooth triangular diffeomorphism to the open unit cube with Jacobian $`\rho`$. Regard the cube as the flat torus up to its null seam. With $`y=F(x)`$ put

```math
A(y)=DF(x)DF(x)^t,\qquad \det A(y)=\rho(x)^2.
```

We need $`\int\operatorname{tr}A\,dy<\infty`$ even when conditional densities become narrow. Each marginal has Fisher information bounded by that of the original density, by Cauchy–Schwarz in the integrated variables. Thus the conditional scores $`\partial_j\log p_i`$, differences of marginal scores, have finite second moments under $`\rho`$. For $`j<i`$, $`|\partial_j F_i|^2`$ is bounded by the conditional second moment of that score, by differentiation and Cauchy–Schwarz. For $`j=i`$ integrate $`p_i^3`$ in the last variable. It is bounded by $`\|p_i\|_\infty^2\le 4\int|(\sqrt{p_i})'|^2`$ using the fundamental theorem of calculus and normalization. This proves the required integrability. Gaussian upper bounds for derivatives justify the differentiations on compact sets of preceding coordinates. There is no truncation of the physical density.

## 2. A uniform-diagonal frame on the torus

Fix any smooth positive symmetric periodic matrix $`B(y)`$ with $`\det B=1`$. Let $`u_j`$ be real orthonormal eigenfunctions of $`1-\operatorname{div}B\nabla`$ in increasing order, taking any real orthonormal basis at ties. Set $`k=(6\pi^2 M)^{1/3}`$ and $`d=M^{-1}\sum_{j\le M}u_j^2`$. Uniformly on the torus,

```math
d=1+O_B(k^{-1}),\quad \nabla d=O_B(1),\qquad
 {1\over Mk^2}\sum_{j\le M}\nabla u_j\nabla u_j^t
 ={1\over5}B^{-1}+O_B(k^{-1}).
```

These are the diagonal differentiated local Weyl law, e.g. [Rivera, Theorem 2.3](https://arxiv.org/pdf/1801.07598) at weight exponent zero. At frequency $`r`$ the principal integrals have factor $`(2\pi)^{-3}`$ over $`\xi^t B\xi\le r^2`$, with integrands $`1`$, the vanishing simultaneous derivative symbol, and $`\xi\xi^t`$, respectively. The remainders are $`O(r^2),O(r^3),O(r^4)`$. The counting law places the cutoff within bounded distance of $`k`$. The whole bounded-width frequency shell has diagonal mass $`O(k^2)`$ and diagonal gradient-square sum $`O(k^4)`$ by subtraction. Positivity and Cauchy–Schwarz give the same needed errors for any partial shell, also for the first derivative.

Take $`X=\nabla\Delta^{-1}(1-d)`$ with zero mean. The integrable gradient Green kernel gives $`\|X\|_\infty=O_B(k^{-1})`$, and Schauder estimates give $`\|DX\|_\infty=o(1)`$ since $`1-d\to0`$ in any fixed Hölder norm of order strictly between zero and one by interpolation. Put $`d_t=1+t(d-1)`$. The vector field $`X/d_t`$ has uniformly vanishing $`C^1`$ norm. Its time-one map $`\Phi`$ converges to the identity in $`C^1`$ and satisfies $`d(\Phi)\det D\Phi=1`$ by the continuity equation.

Set $`v_j=(u_j/\sqrt d)\circ\Phi`$. Change of variables shows these are orthonormal and $`\sum v_j^2=M`$ pointwise. The normalized derivative tensor still tends uniformly to $`B^{-1}/5`$. Indeed before composition the unnormalized tensor is

```math
d^{-1}\sum\nabla u_j\nabla u_j^t - {M\over4d^2}\nabla d\nabla d^t .
```

Composition conjugates by a Jacobian tending to the identity and shifts the smooth limiting tensor by a vanishing distance. In particular no estimate of second derivatives of the transport is necessary.

## 3. Exact physical orbitals and optimization

In one spin sector take $`\sqrt\rho\,v_j(F)`$ for $`j\le M`$. They are orthonormal, with exact density $`M\rho`$. The mass-map estimate and the bounded torus functions give finite kinetic energy. The cross term in the sum vanishes by differentiation of the constant diagonal. Therefore the sector energy divided by $`M^{5/3}`$ tends to

```math
{(6\pi^2)^{2/3}\over10}\int_{\mathbb T^3}\operatorname{tr}(A B^{-1})\,dy .
```

Indeed the pure amplitude term is only $`M\int|\nabla\sqrt\rho|^2/2`$, and uniform tensor convergence pairs with the integrable matrix $`A`$.

The pointwise optimizer $`B_*=A/(\det A)^{1/3}`$ need not extend smoothly to the torus. Use $`B=\exp(\chi\log B_*)`$ with smooth cutoffs $`0\le\chi\le1`$ compactly supported in the open cube tending to one there. This gives determinant one. Each eigenvalue contribution to $`\operatorname{tr}(A B^{-1})`$ is a geometric interpolation between an eigenvalue of $`A`$ and $`(\det A)^{1/3}`$. The total is bounded by $`\operatorname{tr}A`$ by weighted AM–GM. Dominated convergence gives the infimum $`3\int\rho^{5/3}dx`$. Taking the large-$`M`$ upper limit first is legitimate since the determinant functional is an infimum for each $`M`$. Fill the two spin sectors with $`\lfloor N/2\rfloor`$ and $`\lceil N/2\rceil`$, yielding exactly the claimed coefficient.

For the reverse bound restrict any competitor to finitely many disjoint fixed macroscopic cubes with Neumann kinetic forms. Each restriction is a positive contraction with trace $`N\int_Q\rho`$, so its energy dominates the sum of the lowest Neumann levels with fractional last occupancy and spin two. The elementary cube Weyl law after division by $`N^{5/3}`$ gives $`c_{\rm TF}|Q|(|Q|^{-1}\int_Q\rho)^{5/3}`$ per cube. Exhaust and refine to obtain the matching lower bound.

## Context and sources

[Lewin, Lieb and Seiringer](https://arxiv.org/abs/1912.10424) discuss the leading-order gap for determinants. [#626](https://github.com/OpenRSI-Foundation/physics-commons/issues/626) and [#2806](https://github.com/OpenRSI-Foundation/physics-commons/issues/2806) concern pure-state representability. Here I combine triangular probability coordinates, a determinant-one auxiliary metric, [Rivera's local Weyl estimates](https://arxiv.org/abs/1801.07598) and an exact common transport correction of the occupied orbitals. I do not use the small-contrast expansion of [Csirik](https://arxiv.org/abs/2612.07447).

[Proposal #5224](https://github.com/OpenRSI-Foundation/physics-commons/issues/5224) · [arXiv 1912.10424](https://arxiv.org/abs/1912.10424) · [arXiv 1801.07598](https://arxiv.org/abs/1801.07598) · [arXiv 2612.07447](https://arxiv.org/abs/2612.07447)
