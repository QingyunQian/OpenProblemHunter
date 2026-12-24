# A scaled sparse localizer with a factor-seven gap guarantee and explicit polynomial cost

Sparse realizations of a generalized localizer, including noncommuting mass and positions. The exact form may have quadratic dimension. The approximate form has a certified inertia and controlled gap at a specified accuracy.

A scaled power recurrence gives an auxiliary gap between one seventh and one times the polynomial physical gap. The degree for a fixed physical accuracy grows at most linearly in the mass condition number times a logarithm. This suffices for near-linear storage at bounded condition number and fixed relative accuracy.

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

## Scaling removes the uncontrolled auxiliary gap loss

Here is a specific scaling for the polynomial alternative. Put $`Q=I-M/b_0`$, $`\chi=b_0/a`$, and $`p(M)=\sqrt{b_0}\sum_{j=0}^l \beta_j Q^j`$, where the $`\beta_j`$ are Taylor coefficients of $`\sqrt{1-u}`$. They satisfy $`\beta_0=1`$, $`\beta_j<0`$ for $`j\ge1`$ and $`\sum_{j\ge1}|\beta_j|=1`$ by the monotone limit at $`u=1`$. In particular $`0\le p(M)\le\sqrt{b_0}I`$ and the uniform root error is at most $`\sqrt{b_0}(1-1/\chi)^{l+1}`$.

For $`l\ge1`$ impose the residuals

```math
y_1-Qx/\sqrt l,\quad y_j-Qy_{j-1}\ (2\le j\le l),\quad z-x-\sqrt l\sum_{j=1}^l\beta_j y_j.
```

Use $`E`$ zero except for $`b_0 B`$ on $`z`$. On the graph $`y_j=Q^jx/\sqrt l`$, $`z=p(M)x/\sqrt{b_0}`$, so $`A_p=D+p(M)Bp(M)`$. For residual matrix $`[C,T]`$ put $`R=T^{-1},\,F=-RC`$ for analysis only. Then $`\|F\|^2\le2`$ from the stored vectors. We have $`\|R\|\le r_l=1+l(1+\sqrt l)`$ because the first $`l`$ outputs of the inverse are a sum of at most $`l`$ block shifts of norm at most one applied to the residual tuple. The last output adds its own residual and a row of norm at most $`\sqrt l`$ times that tuple of outputs.

Take $`U\ge\|D\|+b_0\|B\|`$ positive and multiply the whole constraint block and its adjoint by $`\rho=r_l U`$. Call the result $`K_\rho`$. It has the same inertia offsets as before. For nonsingular $`A_p`$, direct block multiplication gives

```math
K_\rho^{-1}=J A_p^{-1}J^\dagger+
\begin{pmatrix}0&0&0\\0&0&R/\rho\\0&R^\dagger/\rho&-R^\dagger E R/\rho^2\end{pmatrix},\qquad
J=\begin{pmatrix}I\\ F\\-R^\dagger E F/\rho\end{pmatrix}.
```

Now $`\|J\|^2\le5`$, the second term has norm at most $`2/U`$, and $`\|A_p\|\le U`$. Taking norms and using the physical compression for the other direction proves

```math
\operatorname{gap}(A_p)/7\le\operatorname{gap}(K_\rho)\le\operatorname{gap}(A_p).
```

Singular cases follow from nullity. Increasing the constraint scale may worsen the largest singular value, so this statement is about the absolute gap.

## Cost and a nonvacuous stopping criterion

Writing $`\delta_l=2b_0\|B\|(1-1/\chi)^{l+1}`$, the physical error is at most $`\delta_l`$ by factoring the difference and using both root norm bounds. It suffices to take $`l\ge1`$ with $`l+1\ge\chi\log(2b_0\|B\|/\epsilon)`$ for positive $`\|B\|`$, by the exponential bound. For $`B=0`$ omit the auxiliaries. If the true physical congruence has gap $`g_A>0`$ and $`\delta_l<g_A/8`$, then the measured gap is at least $`(g_A-\delta_l)/7>\delta_l`$. Hence the original subtraction test eventually **must** succeed. The positive difference can also replace $`g`$ in the mass-change test. If $`g_{\rm ref}`$ is the nonsingular original reference gap then $`g_A\ge a\,g_{\rm ref}`$ by congruence.

With $`n`$ physical coordinates including Clifford multiplicity the matrix dimension is $`(2l+3)n`$ and its nonzero count is $`O(\mathrm{nnz}(D)+\mathrm{nnz}(B)+l(\mathrm{nnz}(M\otimes I)+n))`$. Scalar coefficients need only a linear recurrence. These are also bounds on the arithmetic to assemble or multiply the matrix up to constants. Factorization fill and finite precision are separate issues. Exact interpolation with $`r=n`$ can require quadratic size.

## Context and sources

In response to the [review of #6625](https://github.com/OpenRSI-Foundation/physics-commons/issues/6625), I add a scaled graph realization with a two-sided gap estimate and bound the approximation cost. The localizer tutorial motivates the generalized pencil question. I combine scalar spectral interpolation with sparse recurrence constraints and a saddle-point inertia calculation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3283) · [arXiv 2411.03515](https://arxiv.org/abs/2411.03515)
