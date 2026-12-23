# A uniform Slater bound for disjoint log-concave products with arbitrary fractional masses

The single-determinant question for a density class with no bound on the number, relative scales, masses, or separation of components. Each component is a rotated product of one-dimensional log-concave probabilities with peak heights within a factor two of each other, times its mass. Their interiors are disjoint. Only the total mass must be integral.

For this class the requested inequality holds with $`B_{d,q,\varepsilon}`$ independent of the density and particle count. I also give a sufficient compactness condition in mass coordinates. The determinant can have coherent matrix elements between different components even though its spatial diagonal has exactly the specified pieces.

## Reduction to a uniform family on a torus

Write a component as $`m p`$, $`p(x)=\prod p_i(x_i)`$ in its own orthonormal axes. Write $`h_i=\|p_i\|_\infty`$, $`h=\max h_i`$, and $`I(p)=\int|\nabla\sqrt p|^2`$. Then $`h^2\le4I(p)`$ by the fundamental theorem of calculus and Cauchy–Schwarz in the maximizing coordinate. Use coordinates $`y_i=F_i(x_i)`$, the marginal cumulative probabilities. The measure $`p\,dx`$ goes to Lebesgue probability on the unit cube viewed as a torus. Define

```math
A(y)=h^{-2}\operatorname{diag}(p_i(F_i^{-1}(y_i))^2),\qquad
 J(A)=\int(\det A)^{1/d}=h^{-2}\int p^{1+2/d}.
```

The functions $`p_i(F_i^{-1}(t))/h_i`$ are concave: their a.e. derivatives are the nonincreasing logarithmic derivatives of $`p_i`$ evaluated at quantiles. This uses local absolute continuity inside the support and needs no differentiability at its ends. Each is bounded by one, has supremum one and dominates $`\min(t,1-t)`$ by the chord inequality. Thus $`J(A)`$ has a positive dimension-only lower bound. The matrices are precompact in $`L^1`$ by the one-dimensional variation bound two and compactness of the height ratios. Every limit is positive definite almost everywhere by the same lower envelopes.

Given $`\sigma>0`$, a finite list of smooth periodic positive matrices $`B`$ with $`\det B=1`$ suffices so each $`A`$ has one with

```math
\int\operatorname{tr}(A B^{-1})\le (1+\sigma)dJ(A).
```

Indeed for each member of the closure take $`B=(A+\delta I)/\det(A+\delta I)^{1/d}`$. The integrand is bounded by $`d\det(A+\delta I)^{1/d}`$ and approaches the optimum pointwise. Smooth the bounded matrix logarithm for fixed $`\delta`$ by periodic convolution, keeping it traceless, and exponentiate. Dominated convergence permits a strict margin. Both functionals for a fixed smooth choice are continuous in $`L^1`$ on this bounded family. Finish by a finite subcover. This step is where uniformity in the shape enters.

## Weighted local frames

For each spin use mass $`s=m/q`$. Write $`s=l+f`$ with $`l`$ integral, $`0\le f<1`$. We want orthonormal real functions $`v_j`$ on the torus with weights $`w=(1,\ldots,1,f)`$, dropping the last entry if zero, and $`\sum w_j v_j^2=s`$ identically. For large $`s`$ we can achieve uniformly

```math
(s K^2)^{-1}\sum w_j\nabla v_j\nabla v_j^t=(d+2)^{-1} B^{-1}+o(1),
 \qquad K=2\pi(s/|B_1^d|)^{1/d},
```

where $`B_1^d`$ is the Euclidean unit ball.

Here are details of the weighted adaptation. Use the lowest real orthonormal eigenfunctions $`u_j`$ of $`1-\operatorname{div}B\nabla`$. For $`D=\sum w_j u_j^2/s`$ the local Weyl law gives

```math
D=1+O(1/K),\quad \nabla D=O(1),\qquad
 {\sum w_j\nabla u_j\nabla u_j^t\over s K^2}
 ={B^{-1}\over d+2}+O(1/K).
```

In [Rivera, Theorem 2.3](https://arxiv.org/pdf/1801.07598) the diagonal principal integrals use the ellipsoid $`\xi^t B\xi\le K^2`$, with symbols one, zero for the simultaneous derivative, and $`\xi\xi^t`$. The errors before normalization have orders $`K^{d-1},K^d,K^{d+1}`$. Counting places the last frequency in a bounded-width shell at $`K`$. Subtraction across that shell bounds its diagonal and gradient-square mass by the same respective error orders. Positivity and Cauchy–Schwarz extend the estimates to partial occupancy uniformly in $`f`$. Only finitely many operators are needed.

Let $`X=\nabla\Delta^{-1}(1-D)`$, with the inverse on mean-zero functions. The integrable gradient kernel gives $`\|X\|_\infty=O(1/K)`$. Interpolation gives $`D\to1`$ in a fixed Hölder norm of exponent between zero and one, so Schauder estimates give $`DX=o(1)`$ uniformly. The time-one flow $`\Phi`$ of $`X/(1+t(D-1))`$ tends to identity in $`C^1`$ and $`D(\Phi)\det D\Phi=1`$ by continuity of transported mass. Set $`v_j=(u_j/\sqrt D)\circ\Phi`$. Substitution proves orthonormality and the weighted diagonal identity. Before composition the derivative tensor is the original tensor divided by $`D`$ minus $`s\nabla D\nabla D^t/(4D^2)`$. The latter divided by $`sK^2`$ vanishes uniformly, proving the desired estimate after composition.

For bounded $`s`$ simply use distinct complex Fourier characters in a fixed frequency box big enough for the bounded count. The diagonal identity still holds with absolute squares and the weighted gradient-square sum is at most $`C s`$.

## Exact density and energy

Pull back by $`F`$ and multiply by $`\sqrt p`$, attaching the chosen spin basis vector. These orbitals are orthonormal inside the component. The product rule is valid since the marginal distribution functions extend as Lipschitz maps and the periodic functions are smooth. In the weighted kinetic sum the real cross term vanishes by the constant diagonal. The cost per spin is

```math
{s\over2} I(p)+{h^2\over2}\int\operatorname{tr}\left(A\sum w_j\nabla v_j\nabla v_j^*\right).
```

For sufficiently large $`s`$ the second term is bounded by
$`(1+\varepsilon)c_{\rm TF}(d)s^{1+2/d}\int p^{1+2/d}`$, by choosing $`\sigma<\varepsilon`$ and using the uniform lower bound on $`J`$. For bounded $`s`$ it is at most $`C_{d,\varepsilon}s I(p)`$. The threshold depends only on dimension and tolerance. Summation gives the stated constants because $`q s^{1+2/d}=q^{-2/d}m^{1+2/d}`$.

To realize these numbers by a **single** determinant keep all full orbitals. On the list of fractional orbitals the desired diagonal lies in $`[0,1]`$ and sums to an integer $`r`$. For a finite list it is majorized by $`r`$ ones followed by zeros, so is the diagonal of a rank-$`r`$ orthogonal projection by Schur–Horn. For a countable list lump the tail into one number once it is below one, then split its coordinate isometrically into the tail coordinates with amplitudes proportional to the square roots of the tail weights. Omit a zero tail. Different fractional orbitals have disjoint supports or orthogonal spins. Thus every off-diagonal term disappears from the spatial density and kinetic trace. Choosing a basis of the range gives occupied orbitals in $`H^1`$, also for an infinite list by the finite summed gradient bound and orthogonality of the gradient pieces. The rank including full orbitals is exactly $`N`$. The Fisher terms sum to the original one by locality of weak derivatives on the disjoint positive sets, with zero gradient a.e. on the zero set.

More generally the proof uses only the mass coordinate identity, the pullback product rule, $`h^2\lesssim I(p)`$ and precompactness of $`DF\,DF^t/h^2`$ in $`L^1`$ with bounded matrices, positive definite a.e. limits and uniformly positive $`J`$. The constant then depends on the family. The main class above needs no profile parameter.

## Context and sources

[#626](https://github.com/OpenRSI-Foundation/physics-commons/issues/626) and [#2806](https://github.com/OpenRSI-Foundation/physics-commons/issues/2806) treat the pure-state option. My [#5679](https://github.com/OpenRSI-Foundation/physics-commons/issues/5679) treats a fixed profile asymptotically. Here the uniformity comes from a finite choice of metrics, and fractional occupations are coupled across components and spin by a single projection. I use the differentiated local Weyl law of Rivera and the finite-dimensional Schur–Horn theorem.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5584) · [arXiv 1801.07598](https://arxiv.org/abs/1801.07598) · [arXiv 1912.10424](https://arxiv.org/abs/1912.10424)
