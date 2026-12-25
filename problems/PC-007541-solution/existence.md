# A stable finite-layer mean in four spacetime dimensions

**Answer.** Yes. Real finite-layer coefficients exist for which the mean symbol has the required infrared normalization and no extra zeros anywhere on the physical sheet, including its two cut edges. I give an existence proof with a terminating selection rule. There is no bound on the smallest number of layers claimed here. The stability in question is plane-wave stability of the sprinkling mean.

The construction uses an auxiliary kernel with a simple rational Laplace transform. Three moments are kept **exactly** zero during approximation. This is important for controlling the spectrum uniformly all the way down to the double zero in the square-root variable.

## 1. Transform of the layer weights

Use the conventions of Aslanbeigi, Saravani and Sorkin [1], Eqs. (3.1)–(3.6), with signature $`(-+++)`$. Put $`C=\pi/24`$, $`Z=p\cdot p/\sqrt\rho`$, $`t=\sqrt Z`$ with $`\Re t>0`$, and use $`x`$ for the square of the timelike proper distance in sprinkling units (lengths multiplied by $`\rho^{1/4}`$). For coefficients on layers $`0,\ldots,N`$, define


```math
f(x)=e^{-Cx^2}\sum_{n=0}^N b_n\frac{(Cx^2)^n}{n!},\qquad
H_f(u)=2\pi\int_0^{u^2}(u^2-x)^{1/2}f(x)\,dx .
```


The dimensionless mean symbol is


```math
G_f(t)=\rho^{-1/2}g_\rho(p)=a+\int_0^\infty e^{-tu} H_f(u)\,du. \tag{1}
```


Indeed the probability of layer $`n`$ at a displacement is the Poisson weight with mean $`Cx^2`$. First take imaginary momentum along the time axis. With dimensionless time $`u`$ on the future cone of displacements and radial distance $`r`$, the wave factor is $`e^{-tu}`$, and $`4\pi r^2 dr`$ becomes $`-2\pi\sqrt{u^2-x}\,dx`$ under $`x=u^2-r^2`$. This proves (1) there. Real Lorentz covariance gives the whole open set of purely imaginary future timelike momenta. Both sides are holomorphic on the connected future tube, by exponential damping on compact subsets and the principal square root. They agree throughout by uniqueness on that totally real open patch. In the rest frame of the imaginary part, $`Z`$ can be real only when the real part of the time component vanishes, in which case $`Z>0`$. Thus an unstable wave would give a zero in $`\Re t>0`$.

## 2. A model with a quantitative margin

Consider


```math
H_*(u)=e^{-u}u^3(5-u)/60,\qquad
G_*(t)=\int_0^\infty(e^{-tu}-1)H_*(u)\,du
=\frac1{10}\left(\frac{1+5t}{(1+t)^5}-1\right)
=-\frac{t^2 p_3(t)}{10(1+t)^5},
```


where $`p_3(t)=t^3+5t^2+10t+10`$. The moments of $`H_*`$ of orders $`0,1,2`$ are $`1/10,0,-2`$. All cubic roots are strictly on the left by the cubic Hurwitz criterion ($`5\cdot10>10`$). On the imaginary axis


```math
|p_3(iy)|^2-|1+iy|^6=2y^4-3y^2+99>0.
```


The maximum modulus principle applied to $`(1+t)^3/p_3(t)`$ on growing right half-disks, using its limit one at infinity, gives


```math
|G_*(t)|\ge\frac{|t|^2}{10|1+t|^2}\ge\frac1{40}\min(|t|^2,1)\qquad(\Re t\ge0). \tag{2}
```


Write $`M_j(H)=\int_0^\infty u^j H(u)\,du`$ and $`\|H\|_Y=\int(1+u^2)|H(u)|du`$. Suppose a finite-layer kernel satisfies


```math
M_1(H_f)=0,\qquad \|H_f-H_*\|_Y<1/100 . \tag{3}
```


Choose $`a=-M_0(H_f)`$. The difference of symbols is bounded by $`2\|H_f-H_*\|_Y`$ everywhere on the closed half-plane. By the vanishing first moment we can also replace $`e^{-tu}-1`$ in that difference by $`e^{-tu}-1+tu`$, whose modulus is at most $`|tu|^2/2`$ by the integral remainder. The smaller of these bounds is strictly below (2) at every $`t\ne0`$. Furthermore $`M_2(H_f)<0`$, and dominated convergence gives $`G_f(t)=M_2(H_f)t^2/2+o(|t|^2)`$ up to the boundary. Multiplying **all** coefficients including $`a`$ by $`-2/M_2(H_f)`$ now gives $`-Z+o(|Z|)`$ with no extra zero. The boundary values in (1) exist absolutely in $`u`$.

## 3. Inverting the auxiliary kernel

Let $`h(y)=H_*(\sqrt y)`$ and


```math
f_*(x)=\frac1{\pi^2}\int_0^x\frac{h''(y)}{\sqrt{x-y}}\,dy .
```


Here $`h(0)=h'(0)=0`$ and $`h''(y)=O(y^{-1/2})`$ at zero. Thus $`f_*`$ stays bounded near zero. Direct substitution, using
$`\int_y^v (v-x)^{1/2}(x-y)^{-1/2}dx=(\pi/2)(v-y)`$,
gives $`H_{f_*}(\sqrt v)=\int_0^v(v-y)h''(y)dy=h(v)`$. Absolute integrability on finite triangles justifies the interchange.

At infinity $`f_*(x)=O(x^{-7/2})`$. In fact


```math
\int_0^\infty y^j h''(y)dy=0\quad(j=0,1,2).
```


For the first two this follows from the boundary data. For the last, integrating by parts twice gives $`2\int h(y)dy=4M_1(H_*)=0`$. On $`y\le x/2`$ expand $`(x-y)^{-1/2}`$ through degree two in $`y/x`$, with remainder bounded by a constant times $`x^{-7/2}y^3`$. The missing tails of the three moments and the integral over $`x/2<y<x`$ are exponentially small in $`\sqrt x`$ times polynomial factors. This proves the estimate. In particular


```math
f_*\in X=L^1((0,\infty),(1+x^{9/4})\,dx).
```


## 4. Why three cancellations suffice

Put $`m_j(f)=\int_0^\infty x^j f(x)dx`$, $`j=0,1,2`$. They are continuous on $`X`$. For all $`v\ge0`$,


```math
\left|(1-v)_+^{1/2}-1+v/2+v^2/8\right|\le C_0 v^{9/4}
```


with a fixed finite $`C_0`$, by Taylor expansion near zero, continuity on compact intervals and quadratic growth at infinity. Consequently


```math
H_f(u)=2\pi\left(um_0-\frac{m_1}{2u}-\frac{m_2}{8u^3}\right)
 + O(\|f\|_X u^{-7/2}) \qquad (u\ge1).
```


Since $`H_{f_*}=H_*`$ decays exponentially, each of the three moments of $`f_*`$ vanishes successively. On the subspace $`X_0=\bigcap_{j=0}^2\ker m_j`$, $`f\mapsto H_f`$ is bounded into $`Y`$, by the displayed tail and $`|H_f(u)|\le 2\pi u\|f\|_X`$ below one.

On this same subspace $`M_1(H_f)=0`$ **automatically**. Integrate to a finite $`R`$ before interchanging,


```math
\int_0^R u H_f(u)du=\frac{2\pi}{3}\int_0^\infty (R^2-x)_+^{3/2} f(x)dx .
```


Subtract $`R^3-3Rx/2`$ inside the integral. The remainder is bounded by a constant times $`x^2/R`$, since $`(1-v)_+^{3/2}-1+3v/2=O(v^2)`$ uniformly for $`v\ge0`$. The result tends to zero. This step prevents a spurious term proportional to $`\sqrt Z`$.

## 5. Density with exact cancellations

The finite spans of $`e^{-Cx^2}x^{2n}`$ are dense in $`X`$. To see this, any continuous functional annihilating their union is represented by a bounded $`b(x)`$ against the weight of $`X`$. The finite complex measure


```math
d\nu=b(x)(1+x^{9/4})e^{-Cx^2}\,dx
```


has zero even moments. Its cosine transform is entire by the Gaussian and has all Taylor coefficients zero, so vanishes identically. Fourier uniqueness for the even extension implies $`\nu=0`$. This proves density by duality.

The approximants can be kept in $`X_0`$. In the layer basis set


```math
P(z)=\sum_{n=0}^N b_n\frac{(z)_n}{n!},\qquad
m_j(f)=\frac{\Gamma(z_j)}{2C^{z_j}}P(z_j),\qquad z_j=(j+1)/2 ,
```


where $`(z)_n`$ is the rising factorial. This follows by substituting $`Cx^2`$ in the integral. The first three basis functions map invertibly to the three moments because evaluation of quadratics at three distinct nodes is invertible. For any sequence approaching $`f_*`$ in $`X`$, correct these three coefficients to set the moments exactly to zero. The corrections tend to zero, since the three moments converge to zero. The corrected finite-layer functions converge in $`X_0`$, and their images converge in $`Y`$ by Section 4. In particular (3) holds at some **finite** degree. Sections 1 and 2 finish the proof.

## 6. A finite selection rule and conversion to the original coefficients

Here is one way to specify the coefficients without an unknown convergence rate. It may be expensive.

1. Enumerate polynomials $`P(z)=(z-1/2)(z-1)(z-3/2)Q(z)`$ with rational $`Q`$, by increasing bounds on degree, numerator magnitude and positive denominators. Expand in the rising factorial basis above. The moment cancellations hold exactly. This enumeration is still dense among the corrected approximants, by rational approximation of the quotient at each fixed degree.
2. Test (3) with successively more accurate upper bounds for the $`Y`$ distance, dovetailing candidates so equality or a failed test never blocks the search. Return the first strict success. The search terminates by density and the strict margin.
3. Set $`a=-3P'(1)`$, then multiply $`a`$ and every $`b_n`$ by $`-2/[(3\sqrt6/4)P'(3/2)]`$.

For clarity the test in step 2 needs only integrals with effective tail bounds. One may use $`C_0=10`$ above (Taylor on $`[0,1/2]`$, elementary bounds on $`[1/2,1]`$ and $`[1,\infty)`$). For $`R\ge1`$ a tail bound for $`H_f`$ in $`Y`$ is $`20\pi\|f\|_X[(2/5)R^{-5/2}+2R^{-1/2}]`$, with $`\|f\|_X`$ bounded by summing absolute layer coefficients times the two gamma integrals for $`j=0,9/4`$. The target has an elementary exponential tail. On a compact interval use
$`H_f(u)=4\pi u^3\int_0^1 v^2 f(u^2(1-v^2))dv`$.
This has a smooth integrand on a rectangle. Interval Riemann sums with increasing precision converge there, including after the outer absolute value. Thus each strict success can be detected using finite operations.

For step 3, at a finite upper cutoff $`R`$ the inner primitives for $`M_0,M_2`$, from $`\sqrt x`$ to $`R`$, with $`A=\sqrt{R^2-x}`$, $`L=\log((R+A)/\sqrt x)`$, are respectively


```math
(RA-xL)/2,\qquad [RA(2R^2-x)-x^2 L]/8 .
```


Expanding for $`x\le R^2/2`$ and using Gaussian decay beyond that, all polynomial terms up to degree two in $`x`$, including their $`\log R`$ coefficients, drop out. Remainders after the constant-order terms vanish by Gaussian integrability. What remains is


```math
M_0=\frac\pi2\int x\log x\, f(x)dx=3P'(1),\qquad
M_2=\frac\pi8\int x^2\log x\,f(x)dx=\frac{3\sqrt6}{4}P'(3/2).
```


The last equalities differentiate the gamma integral, using the roots of $`P`$. This also checks the sign and scale against the standard four-layer coefficients in [1]. Those coefficients are used only for the normalization check.

## Scope and references

The argument gives existence and a terminating specification, not a short list of optimized weights. It concerns the exact expectation at any fixed sprinkling density, not fluctuations of an individual random realization, stability for arbitrary boundary data, or positivity of a quantized propagator. `check.py` independently verifies algebraic constants, the cubic margin, the primitive identities and layer convention. The existence proof is analytic and requires no numerical root-count extrapolation.

1. [Aslanbeigi, Saravani and Sorkin, *Generalized Causal Set d'Alembertians*](https://arxiv.org/abs/1403.1622), especially Sections 3.1–3.2 and 3.5.
2. [Surya, *The causal set approach to quantum gravity*](https://arxiv.org/abs/1903.11544), discussion of the stability question.
3. [Saravani and Aslanbeigi, *Dark Matter From Spacetime Nonlocality*](https://arxiv.org/abs/1502.01655), related continuum stability criteria. Here the approximating kernels stay in the finite-layer class.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
