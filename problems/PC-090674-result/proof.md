# A one-mode criterion for the zero-flux variance bound and an unconditional linear bound

Milestone 1, upper side. I reduce its universal constant to a single sequence of diagonal Fourier variances and prove a weaker unconditional bound.

Write $`D_L(m)`$ for the plane wave variance of component 1 at integer frequency $`(0,m,m)`$. The upper half of milestone 1 is equivalent to bounded $`D_L(m_L)`$ for some $`m_L\to\infty`$ with $`m_L=o(L)`$. Bounded variances separately for all smooth tests are equivalent to bounded $`D_L(1)`$. Unconditionally, $`\limsup \operatorname{Var}X_L(f)/L\le (5/3)\|f\|_2^2`$.

## Spectrum

Take even $`L\ge 4`$, with the conventions of the question. Set

```math
S_i(k)=L^{-3}\mathbb E_0\left|\sum_x B_i(x)e^{ik\cdot x}\right|^2,\qquad D_L(m)=S_1(0,2\pi m/L,2\pi m/L).
```

Use grid angles in $`[-\pi,\pi]`$. The covariance is stationary since the extra sign under translation cancels in products. Distinct momenta are orthogonal in the complex second moment. The spectral matrix is positive semidefinite with trace $`\sum_i S_i(k)`$. By Parseval, $`L^{-3}\sum_k S_i(k)=5/36`$ by cubic symmetry. Each $`S_i(0)`$ vanishes by the flux constraint.

## Reflection in a sector

Cut the torus along the two seams perpendicular to direction $`j`$, between layers $`-1,0`$ and $`L/2-1,L/2`$. A half specifies which seam edges are used, together with a perfect matching of the remaining half vertices. Pair two such descriptions by reflecting the second across the cuts. Retain identical seam patterns. Normal flux is tested on the first seam, hence is a condition on that pattern. For each $`a\ne j`$ record the half sum of $`B_a`$ over the slice $`x_a=0`$. Under reflection the sublattice sign reverses and edge orientation in $`a`$ is unchanged. Thus zero total transverse flux requires *equal* records. Conversely these tests suffice since full flux is slice independent. For a complex observable $`F`$ of a half, including both seams, the reflection form is therefore a sum over admissible records of squared absolute sums of $`F`$, divided by the positive number of sector matchings.

Hold the two other momenta fixed. Let $`Y_r`$ be $`L^{-1}`$ times the tangential Fourier sum of $`B_i`$ on layer $`r`$ in direction $`j`$, indexed by starting vertices for $`i\ne j`$ and by bond layers (seam at index zero, starting at $`r-1`$) for $`i=j`$. Write $`c_l=\mathbb E_0 Y_l\overline{Y_0}`$. These numbers are real, even and periodic by translation and reflection. In the normal case the reversal of edge direction cancels the sublattice sign. Applying the form to linear combinations gives

```math
[-c_{r+s+1}]_{r,s=0}^{L/2-1}\succeq0\quad(i\ne j),\qquad [c_{r+s}]_{r,s=0}^{L/2}\succeq0\quad(i=j).
```

In either case $`S_i(k)=\sum_{l=0}^{L-1}c_l\cos(l k_j)`$.

## A finite moment argument

Any positive semidefinite real Hankel matrix $`[a_{r+s}]_{0\le r,s\le n}`$ is a limit of positive combinations of $`[t^{r+s}]`$ with real $`t`$. Indeed perturb by small Gaussian moments to get a positive definite polynomial inner product. Multiplication by the variable on degrees below $`n`$ extends to a symmetric operator on degrees through $`n`$: symmetry is already satisfied on the prescribed domain, and one diagonal entry is free in an adapted orthonormal basis. Its spectral measure at the constant polynomial realizes all moments through $`2n`$ by splitting each power between the two factors. Pass to the limit in linear inequalities.

For a transverse direction the nonconstant part of the spectrum is consequently a limit of positive combinations of *minus*

```math
H_t(u)=\sum_{l=1}^{L-1}t^{l-1}\cos(l\theta)=\frac{(1+t^L)u-t-t^{L-1}}{1-2tu+t^2},\qquad u=\cos\theta.
```

The rational formula uses the grid. Its interpolation has derivative $`(1-t^2)(1-t^L)/(1-2tu+t^2)^2\ge0`$. Singular cases follow by limits in $`t`$ at fixed grid points. Thus $`S_i`$ increases with each transverse absolute angle. Moreover for $`0<a\le b\le\pi/2`$ on the grid, writing $`S`$ as a function of that angle,

```math
S(b)\le 4\frac{1-\cos b}{1-\cos a}S(a).
```

Indeed the derivative of $`-H_t(1-x)`$ at any later $`x\in[0,1]`$ is at most four times its earlier value. For $`t\ge0`$ it decreases and for $`t<0`$ the denominator before squaring changes by at most a factor two. Integrate first on $`[0,1-\cos a]`$, then up to $`1-\cos b`$, and use $`S(0)\ge0`$.

For the normal direction use **both** end moments, with half weight each since $`c_L=c_0`$. The summands are
$`G_t(u)=\frac{1+t^L}{2}+\sum_{l=1}^{L-1}t^l\cos(l\theta)=\frac{(1-t^2)(1-t^L)}{2(1-2tu+t^2)}.`$
For $`u\ge0`$, $`G_t(u)\le 2G_t(1)`$. For positive $`t`$ compare terms in the sum. For $`t=-s<0`$ the denominator ratio $`(1+s)^2/(1+2su+s^2)`$ is at most two, and the numerator is nonnegative for all real $`t`$. Singular cases follow by continuity in $`t`$ on the grid. Hence at low normal angles $`S_i(k)\le2 S_i(k|_{k_i=0})`$.

## Consequences

* If both transverse absolute angles are at most $`\pi/2`$, at least half of each transverse grid has larger or equal absolute angle. Summing at fixed normal angle gives $`S_i(k)\le 4L(5/36)`$ by Parseval. This gives the announced trace bound in the low-frequency cube.
* In that cube at integer frequency $`h`$ the three comparisons give $`S_i(2\pi h/L)\le 32(1+|h|)^4 D_L(1)`$, using $`\sin(na)\le n\sin a`$ for the relevant positive small angles and cubic symmetry. For $`\max|h_j|\le m\le L/4`$ we also have $`S_i\le2D_L(m)`$.
* For a fixed smooth test expand in ordinary Fourier series. Terms outside $`\max|h_j|\le L/4`$ have combined random $`L^2`$ norm $`O_f(L^{-N})`$ for every $`N`$, by the trivial $`O(L^{3/2})`$ bound per wave and rapid decay, including aliases. Inside, orthogonality and the trace estimate prove the linear bound. Bounded $`D_L(1)`$ gives bounded variance for each test by summability with the polynomial weight. Conversely the first diagonal cosine with unit $`L^2`$ norm has variance $`D_L(1)`$ for all large $`L`$.
* If $`D_L(m_L)\le M`$ as stated, the sum over frequencies above $`m_L`$ in the cube tends to zero by the polynomial estimate and $`D_L(1)\le M`$. The limsup variance is at most $`6M\|f\|_2^2`$. Conversely apply the universal upper bound to $`\sqrt2 e_1\cos(2\pi m(x_2+x_3))`$ for each fixed positive $`m`$. It is a smooth divergence-free mean-zero unit test with variance $`D_L(m)`$ once $`L>2m`$. Choose increasing thresholds $`L_m\ge 4m^2`$ beyond which this bound holds, and use the largest eligible $`m`$ for each $`L`$. This proves the equivalence with the quantifiers in the question.

## Context and sources

I use the flux observable of Huse et al. and address a fluctuation question of Chandgotia, Sheffield and Wolfram. Taggi uses reflection positivity for monomers. Here the reflection form is directly in the fixed sector, for occupied edges, with opposite Hankel signs for normal and transverse components.

[Proposal #5285](https://github.com/OpenRSI-Foundation/physics-commons/issues/5285) · [arXiv cond-mat/0305318](https://arxiv.org/abs/cond-mat/0305318) · [arXiv 2304.08468](https://arxiv.org/abs/2304.08468) · [arXiv 1909.06558](https://arxiv.org/abs/1909.06558)
