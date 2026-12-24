# An exact sparse constrained localizer and a mass-perturbation margin without operator inverses

Arbitrary positive-definite mass matrix, including noncommuting positions. I give an exact constrained sparse Hermitian form and an ordinary sparse saddle realization with a known inertia offset. A shorter certified polynomial option avoids computing the entire scalar spectrum.

On its constraint space the form has exactly the reference inertia including nullity. Each auxiliary vector in the ordinary realization adds only one known positive-negative block pair. Its ordinary spectral gap is a lower bound on the gap of the physical congruence and yields a mass stability radius.

## Exact construction

Suppress identity tensor factors on Clifford space. Set $`B=\kappa\sum_j(X_j-x_j I)\otimes\Gamma_j`$, $`D=(W-\omega M)\otimes\Gamma_{d+1}`$ and $`S=\sqrt M\otimes I`$ for analysis only. Congruence of the reference by $`S`$ gives $`A=D+SBS`$ without moving $`M`$ past any position.

For the distinct scalar mass eigenvalues $`\mu_1,\ldots,\mu_r`$ use the Newton interpolant

```math
p(t)=\sum_{j=0}^{r-1} c_j\prod_{i=1}^j(t-\mu_i),\qquad p(\mu_i)=\sqrt{\mu_i}.
```

Only scalar roots and differences are needed. They can for example be obtained by scalar polynomial root isolation from the characteristic polynomial for exact algebraic inputs. Hermitian diagonalizability gives $`p(M)=\sqrt M`$ including repeated eigenvalues. Do not form the matrix polynomial.

Let $`x`$ be the physical vector (distinct from the probe coordinates), $`y_0=x`$. Introduce $`y_1,\ldots,y_{r-1},z`$ of the same length, with constraints

```math
y_j-(M-\mu_j I)y_{j-1}=0,\qquad z-\sum_{j=0}^{r-1}c_j y_j=0.
```

Take the Hermitian form $`x^\dagger D x+z^\dagger Bz`$ on this graph. Its sparse specification uses only copies of the input matrices and scalar identities. It has precisely the physical dimension and inertia because projection onto $`x`$ is an isomorphism and substitution yields $`A`$. This also works for $`r=1`$.

## Plain Hermitian matrix and gap

Write the auxiliary tuple as $`y`$ of total length $`h`$ and the residuals as $`Cx+Ty`$ with unit lower triangular block matrix $`T`$. Write $`E`$ for the auxiliary matrix with only the $`z`$ block $`B`$. Use

```math
K=\begin{pmatrix}D&0&C^\dagger\\0&E&T^\dagger\\ C&T&0\end{pmatrix}.
```

Changing variables from $`y`$ to the residual $`w=Cx+Ty`$ is invertible. The transformed form equals $`x^\dagger Ax+2\operatorname{Re}\ell^\dagger w`$ plus terms bilinear in $`x,w`$ or quadratic in $`w`$. Translate the multiplier $`\ell`$ by a linear function of $`x,w`$ to absorb them. Hence the ordinary positive and negative counts of $`K`$ each exceed the reference counts by $`h`$, and nullity agrees. This also proves signature equality at singular inputs.

For nonsingular $`K`$, solving with right-hand side $`(b,0,0)`$ returns $`Ax=b`$ in the first variable, by the constraint and testing against graph variations. Hence $`A^{-1}`$ is a principal compression of $`K^{-1}`$ and $`\operatorname{gap}(A)\ge g=\operatorname{gap}(K)`$. This is a proof, not an inverse computation. One can certify a lower bound for $`g`$ by shifted sparse inertia comparisons. If $`M\le b_0 I`$, the original reference gap is at least $`g/b_0`$ by the same norm inequality under congruence.

## Stability for changed mass at fixed positions and stiffness

Take certified $`0<aI\le M\le b_0 I`$ and $`\delta=\|\Delta M\|<a`$. For the new square root $`S'`$,

```math
\|S'-S\|\le\frac{\delta}{\sqrt a+\sqrt{a-\delta}} .
```

Indeed $`Y=S'-S`$ satisfies $`S'Y+YS=\Delta M`$ with tensor identities understood. Integrate $`e^{-tS'}\Delta M e^{-tS}`$ from zero to infinity. Thus unchanged inertia is certified whenever

```math
|\omega|\delta+\|B\|\frac{(\sqrt{b_0+\delta}+\sqrt{b_0})\delta}{\sqrt a+\sqrt{a-\delta}} < g .
```

This bounds $`\|A'-A\|`$ directly, so no stability assumption on the interpolation nodes is required. Scalar norm bounds such as row sums suffice.

For a cheaper version use any polynomial with uniform scalar error $`e`$ on $`[a,b_0]`$ and the same graph recurrence, with arbitrary Newton nodes. The physical compression error is at most $`\|B\|e(2\sqrt{b_0}+e)`$. Subtract this from the measured auxiliary gap before the test. A positive remainder certifies the inertia. For example truncate the binomial series for $`\sqrt{b_0}\sqrt{1-(1-t/b_0)}`$ at degree $`l`$, using the geometric tail $`\sqrt{b_0}(1-a/b_0)^{l+1}b_0/a`$.

## Context and sources

The localizer tutorial motivates the generalized pencil question. I combine scalar spectral interpolation with sparse recurrence constraints and a saddle-point inertia calculation. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3283) · [arXiv 2411.03515](https://arxiv.org/abs/2411.03515)
