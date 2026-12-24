# An order lambda squared negative eigenvalue on the naturally correlated Redfield domain

Counterexample to the uniform little-o claim under the stated thermal and two-point integrability assumptions. The reservoir has a continuous distribution of two-level splittings.

A positive joint preparation cancels the transient for every nonnegative time. Nevertheless a nonsecular coherence feeds population at order $`\lambda^4`$ per unit time. At $`t=1000/\lambda^2`$ the negative part divided by $`\lambda^2`$ tends to a strictly positive constant exceeding 140.

## Thermal model

Use Pauli matrices, $`H_S=Z/2`$, $`H_I=A\otimes X_B`$ with $`A=X+Z`$. In reservoir fiber $`w`$ take $`H_B=w Z_B/2`$ and Gibbs state $`r_w`$ at inverse temperature $`0.1`$. Use probability density $`p`$ given by the following mixture, zero elsewhere.

* Mass 0.01 on $`w=v/4`$ with density $`(15/8)(1-v^2)^2`$ in $`0\le v\le1`$.
* Mass 0.99 on $`w=1.5+v/2`$ with density $`30v^2(1-v)^2`$ in $`0\le v\le1`$.

Expectations integrate the fiber traces against $`p`$. This is a thermal state on the direct-integral algebra, since each fiber satisfies the same KMS condition and the center is static. Equivalently approximate by finite direct sums of doublets with multiplicities distributed according to $`p(w)/(2\cosh(0.05w))`$ and take the continuum limit before the time integral. Ordinary density matrices below denote conditional densities with the mixture weights included in the expectation. The interaction is centered. Its correlation is

```math
F(u)=\int p(w)[\cos(wu)-i\tanh(0.05w)\sin(wu)]\,dw .
```

It is absolutely integrable: the even extension of $`p`$ and odd extension of $`p\tanh(0.05w)`$ are compactly supported, continuously differentiable with integrable piecewise second derivatives. Two integrations by parts suffice.

## Exact natural correlation

Write $`\varepsilon=\lambda^2`$ and $`\rho={\rm diag}(1-100\varepsilon,100\varepsilon)`$ for sufficiently small coupling. In the joint energy basis let $`D_w=\rho\otimes r_w`$ and define

```math
(Y_w)_{mn}=-\frac{[H_I,D_w]_{mn}}{E_m-E_n},\qquad X_{\lambda,w}=D_w+\lambda Y_w .
```

Put zero on uncoupled entries. Here $`E_m`$ are free joint energies. A bath flip always occurs. For flips of both spins the denominators have magnitude at least $`1/2`$ and each entry is bounded by 2. For bath flips alone the thermal population difference cancels the small denominator, giving a bound $`0.05`$ with a removable limit at zero. The correction is Hermitian and has zero partial trace over the bath. The family converges to its corresponding products even in integrated trace norm.

For positivity split into the two system blocks. Bath eigenvalues exceed 0.45. The diagonal corrections in each block have norm at most $`0.05|\lambda|`$ times its system weight. Thus the upper block is bounded below by $`0.4 I`$ for small coupling and the lower by $`40\varepsilon I`$. The off-diagonal block is anti-diagonal in bath indices with norm at most $`2|\lambda|`$. Its Schur cost is at most $`10\varepsilon I`$. This proves positivity uniformly in the fibers.

In reservoir contractions $`Y`$ equals

```math
-i\lim_{\eta\downarrow0}\int_0^\infty e^{-\eta u}[H_I(-u),D]\,du .
```

Indeed the multiplier on a matrix element is $`-i/(\eta+i(E_m-E_n))`$ and the same uniform bounds apply. Taking the commutator with $`H_I(s)`$ and the bath trace gives the required identity with sign $`(-i)^2=-1`$ for **every** $`s\ge0`$. The Abel limit agrees with the ordinary contracted integral by absolute integrability of $`F(s+u)`$. Thus the state used in the cancellation is precisely the actual marginal, including its order-$`\varepsilon`$ population.

## Semigroup dynamics

Let $`G=\int_0^\infty F(u) A(-u)du=R+iS`$ for Hermitian $`R,S`$. The dissipative term divided by $`\varepsilon`$ is

```math
-[A,[R,\rho]]-i[A,\{S,\rho\}].
```

Here $`A(-u)=X\cos u+Y\sin u+Z`$. Direct sine and cosine transforms (or Abel integration) give

```math
R=bY+dZ,\quad S=s_x X+s_z Z,\qquad
d=\pi p(0)/2=0.075\pi/2,\quad
b=\int\frac{p(w)}{1-w^2}\,dw,\quad
c=s_x-s_z=\int\frac{p(w)\tanh(0.05 w)}{w(1-w^2)}\,dw .
```

The resonant cosine and sine-sine transforms at frequency one vanish by the gap. For example $`s_z=-\int p(w)\tanh(0.05 w)/w\,dw`$ and $`s_x=-\int p(w)w\tanh(0.05 w)/(w^2-1)\,dw`$. On the given support $`b\le0.01(16/15)-0.99/3<-0.319`$ and $`|c|\le0.05(16/15)<0.054`$.

For Bloch components and $`e=4\varepsilon`$ the equation becomes

```math
\dot x=-y-edx,\quad
\dot y=(1+eb)x-ed y+e(bz+c),\quad
\dot z=ed x.
```

In particular no first-order-in-$`e`$ transition rate acts directly on $`z`$.

## Uniform slow-time estimate

Fix $`a>0`$. The initial data are $`(0,0,1-200\varepsilon)`$. Up to $`a/\varepsilon`$ the solution is bounded uniformly in $`\varepsilon`$ by variation of constants around the free rotation and Gronwall. Write $`w_0=(x,y)^T`$ and $`M`$ for the upper two-by-two block. Its inverse is bounded and $`e^{Mt}`$ is bounded for all positive times by a uniformly conditioned rescaling to a damped rotation. In the convolution of this propagator with $`(0,e(bz+c))^T`$, integrate by parts using $`M^{-1}`$ once. The endpoints cost $`O(e)`$ and the integral costs $`O(e\int|\dot z|)=O_a(e)`$ by the preliminary bound. Hence $`x,y=O_a(e)`$ and $`z=1+O_a(e)`$ throughout.

Integrate the second equation to remove $`x`$ from the third. At $`t=a/\varepsilon`$,

```math
z(t)-z(0)=\frac{ed}{1+eb}\left[y(t)-e\int_0^t(bz+c)\,du+ed\int_0^t y\,du\right]
=-16ad(b+c)\varepsilon+O_a(\varepsilon^2).
```

Since the smaller eigenvalue is $`(1-\sqrt{x^2+y^2+z^2})/2`$, its negative part divided by $`\varepsilon`$ tends to $`[-100-8ad(b+c)]_+`$. For $`a=1000`$ the elementary bounds above give a value greater than 140. This one time disproves the proposed supremum estimate.

## Numerical cross-check

The script uses midpoint quadrature for the bath coefficients, then high-precision scaling and squaring of the affine evolution lifted to a four-dimensional linear system. The analytic argument uses the coarse integral bounds alone.

## Context and sources

Mori introduced natural correlation and the cancellation condition. The construction below separates cancellation of the initial transient from a secular error of the exponentiated second-order generator. I found no earlier Commons solution to this question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5593) · [arXiv 1310.5453](https://arxiv.org/abs/1310.5453) · [arXiv 2203.16358](https://arxiv.org/abs/2203.16358)
