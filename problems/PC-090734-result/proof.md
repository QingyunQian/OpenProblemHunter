# A uniform positive lower bound for the Coulomb charge gap at filling one

The open lower-bound problem stated at the end of the proposal. The result holds in the entire charged Hilbert space at zero Zeeman energy, with no restriction to trial textures, Slater determinants or bounded numbers of spin flips.

I obtain $`\liminf_{2Q\to\infty}\Delta_c(Q)\ge 1/\sqrt{10e}>0.191`$. The proof transfers the integer occupation defect of a coherent orbital into low angular momenta by estimating the off-diagonal occupation block in a rotated frame. This establishes strict positivity but leaves the proposed sharp value $`\sqrt{\pi/8}`$ open.

## A relative derivative inequality

Use $`n=2Q`$, $`d=n+1`$, $`N=d-1`$ and $`R=\sqrt{n/2}`$. Write $`D(B)`$ for second quantization of the orbital matrix $`B`$ acting equally on both spins. With angular area measure $`d\Omega`$ of total mass $`4\pi`$, let $`P_x`$ be the normalized rank-one coherent projector at direction $`x`$. Thus the Toeplitz operator of $`f`$ is $`d\int f(x)P_x\,d\Omega/(4\pi)`$, by the orbital formula in the question.

Take any density matrix in this particle sector and average it under orbital rotations. This preserves the energy and does not assume the original state was a singlet. Write $`\|A\|_*^2=\operatorname{Tr}\rho A^*A`$ in the averaged state. Introduce

```math
B(x)=D(P_x)-1,\quad v=\|B(x)\|_*^2,\quad
 u=\|D(P_x)-N/d\|_*^2=v-1/d^2.
```

Rotation invariance and resolution of the identity give $`\langle B(x)\rangle=-1/d`$. As $`D(P_x)`$ counts two spin modes, $`B(x)`$ has spectrum in $`\{-1,0,1\}`$, so $`v\ge1/d`$ and $`u\ge n/d^2`$.

I claim that on the **unit** sphere

```math
\|\nabla B\|_*^2\le 5 e n v .
```

Here the left side sums the two orthonormal tangent derivatives. Fix a north pole with orbital $`|0\rangle`$. Denote by $`P`$ the many-body projection onto occupation one at this orbital and $`L=1-P`$. Since $`L=B({\rm north})^2`$, $`\|L\|_*^2=v`$. For any other direction $`y`$ let $`O(y)=LB(y)P+PB(y)L`$. The two outputs are orthogonal. We have

```math
\|LB(y)P\|_*\le \|B(y)\|_*+\|B(y)L\|_*\le2\sqrt v,\qquad
 \|PB(y)L\|_*\le\sqrt v ,
```

using only that $`B(y)`$ is a contraction. In particular $`\|O(y)\|_*^2\le5v`$. No right multiplication by a projection was assumed contractive in the state seminorm.

In stereographic coordinate $`z=r e^{i\phi}`$, up to complex conjugating the coordinate, the coherent vector is

```math
(1+r^2)^{-n/2}\sum_{j=0}^n\sqrt{\binom nj} z^j |j\rangle .
```

Every term moving a particle into or out of orbital zero changes the occupation by exactly one and so goes between $`P`$ and $`L`$. All other terms preserve it. Therefore with $`A_j=D(|j\rangle\langle0|)`$,

```math
O(y)=(1+r^2)^{-n}\sum_{j=1}^n\sqrt{\binom nj}(z^j A_j+\bar z^j A_j^*) .
```

This removal of the occupation-preserving block prevents higher radial powers at the first azimuthal harmonic. Orthogonality in $`\phi`$ gives

```math
\frac{n r^2}{(1+r^2)^{2n}}\left(\|A_1\|_*^2+\|A_1^*\|_*^2\right)\le5v.
```

At the pole the unit sphere metric is $`4|dz|^2`$, so the squared gradient is $`n/2`$ times the parenthesis by the parallelogram identity. Set $`r^2=1/(2n)`$ and use $`(1+1/(2n))^{2n}\le e`$. This proves the claim everywhere by rotation.

## Keeping the Coulomb weight

Expand $`D(P_x)-N/d`$ in orthonormal spherical harmonics. If $`w_\ell`$ is the sum of squared state seminorms of the degree $`\ell`$ coefficients divided by $`4\pi`$, Parseval and integration by parts give

```math
\sum_{\ell=1}^n w_\ell=u,\qquad
 \sum_{\ell=1}^n\ell(\ell+1)w_\ell\le5 e n v .
```

In the notation of the proposal the coefficient of $`Y_{\ell m}`$ is $`(4\pi/d)\bar\rho_{\ell m}^\dagger`$. In particular the order of the two density operators in the squared norm agrees with that in $`K_{N,Q}`$. Thus

```math
2\langle K_{N,Q}\rangle=\frac{d^2}{R}\sum_{\ell\ge1}\frac{w_\ell}{2\ell+1}
 \ge \frac{d^2}{R}\frac{u}{\sqrt{1+20 e n v/u}}
 \ge \frac{n}{R\sqrt{1+20 e d}}.
```

The first inequality is Jensen for $`(1+4s)^{-1/2}`$ with $`s=\ell(\ell+1)`$, the second uses $`v/u\le d/n`$. These estimates apply to the minimizing state as well.

For completeness, the reduction used here comes from expanding the Coulomb kernel into multipoles with coefficient $`4\pi/[R(2\ell+1)]`$, projecting each density and subtracting the one-particle self-contraction. The latter is scalar per electron by rotations. The expansion can first be Abel regularized and then integrated by dominated convergence since the chord singularity is integrable and only degrees up to $`n`$ survive projection. The constant mode contributes $`N^2/(2R)`$. All other modes annihilate the filled spin-polarized shell because their one-body traces vanish. Particle-hole conjugation replaces each traceless density by minus the density of the transposed matrix. In a real spherical harmonic basis this transposition on Hermitian matrices is complex conjugation, leaving the spectrum of the sum of squares unchanged. Hence the charge second difference equals $`1/R+2\min K_{d-1,Q}`$, as in the proposal.

Combining gives the finite-size inequality

```math
\Delta_c(Q)\ge \frac1R+\frac{n}{R\sqrt{1+20e(n+1)}} .
```

The second term tends to $`1/\sqrt{10e}`$. The estimate is useful because even a defect as small as $`1/d`$ cannot be carried predominantly at angular frequencies of order $`d`$. A bound on the gradient independent of the defect would not suffice.

## Context and sources

I use the proposal's positive multipole decomposition, particle-hole symmetry and hedgehog upper bound. Girvin describes the continuum prediction, MacDonald, Fertig and Brey study skyrmions, and Wójs and Quinn give numerical evidence. The new step is a state-dependent derivative estimate for the microscopic occupation field. No earlier Commons solution was found.

[Proposal #5723](https://github.com/OpenRSI-Foundation/physics-commons/issues/5723) · [arXiv cond-mat/9907002](https://arxiv.org/abs/cond-mat/9907002) · [arXiv cond-mat/9510080](https://arxiv.org/abs/cond-mat/9510080) · [arXiv cond-mat/0109548](https://arxiv.org/abs/cond-mat/0109548)
