# Sharp smooth complex Hobby–Rice variation

For every $`\epsilon>0`$ and every $`f=(f_1,\ldots,f_n)\in L^1([0,1];\mathbb C^n)`$ there exists a **real polynomial** $`P`$ such that

```math
\int f e^{iP}=0,\qquad \int_0^1 |P'(x)|\,dx<n\pi+\epsilon.
```

There is no degree bound asserted for $`P`$. Since the modulus of the multiplier is one, the infimum in the question is $`1+n\pi`$. For $`n\ge1`$ this infimum is not itself a valid universal constant.

## 1. First get the variation budget with possible jumps

Let $`p`$ run over the unit coefficient sphere of complex polynomials of degree at most $`n`$. The map

```math
p\longmapsto\int f(x)\frac{p(x)}{|p(x)|}\,dx
```

is continuous by dominated convergence, since a limiting polynomial on the sphere has only finitely many real zeros. Values at those zeros are immaterial. The map is odd from $`S^{2n+1}`$ to $`\mathbb R^{2n}`$, so it has a zero by Borsuk–Ulam (one may restrict to an equator).

Fix such a polynomial and write $`h_0=p/|p|`$ almost everywhere. A nonreal root $`a+ib`$ costs at most $`\pi`$ in lifted phase variation, since its absolute argument derivative is $`|b|/((x-a)^2+b^2)`$. An interior real root costs a step of $`\pi`$ per odd multiplicity after even powers cancel. Endpoint roots cost nothing. Thus $`h_0=e^{i\theta_0}`$ almost everywhere with $`\theta_0`$ a smooth function plus finitely many steps, total lifted variation at most $`n\pi`$.

It is essential to preserve **exact** cancellation in removing the steps. The next lemma supplies enough independent controls even when the usual derivative is singular.

## 2. Regularization of a zero at arbitrarily small variation cost

Let $`g=f h_0`$, so $`\int g=0`$. Work in the complex span $`E`$ of its essential values, viewed as a real Euclidean space. It equals the complex span for $`f`$. All moment maps below take values there. If $`E=0`$ the theorem is immediate. Fix any finite forbidden set of points, here including all jumps and endpoints. All test phases in this section are real smooth functions compactly supported off that set.

**Lemma.** There are test phases $`\phi`$ arbitrarily small in $`C^1`$ with

```math
\int g e^{i\phi}=0
 \quad\text{and}\quad
 \psi\mapsto\int i g e^{i\phi}\psi
 \quad\text{onto }E\text{ over }\mathbb R .
```


Let $`V`$ be the real span of essential values of $`g`$. The image of the derivative at zero is $`I=iV`$. Indeed any real functional annihilating its integrals against the allowed test functions annihilates $`ig`$ almost everywhere, by the fundamental lemma for distributions. Take tests $`\chi_b`$ whose derivatives $`L_b=\int ig\chi_b`$ form a basis of $`I`$. Write $`\Pi`$ for orthogonal projection onto $`W=E\ominus I`$. If $`W=0`$, take $`\phi=0`$.

The values $`\Pi g(x)`$ at Lebesgue points positively span $`W`$. They span linearly since $`V+iV=E`$. A real functional nonnegative on these values would have integral zero, hence vanish almost everywhere and on their span. Here one can restrict to Lebesgue points with the representative given by Lebesgue differentiation, outside the forbidden set. To get a **finite** robust set, for each unit functional choose a point where it is strictly negative, then use compactness of the unit sphere. The resulting finite list still has a strictly negative minimum for every unit functional, uniformly bounded away from zero. Equivalently its convex hull has zero in its interior in $`W`$.

At those distinct points construct tests $`\psi_j`$ with pairwise disjoint supports such that

```math
\int g\psi_j=0,\qquad \int\psi_j^2=1,\qquad
 b_j=\Pi\int g\psi_j^2
```

still positively span $`W`$. Here are the details for merely integrable $`g`$. In a small interval of length $`\delta`$ about the selected point take $`\dim_{\mathbb R}E+1`$ disjoint dilates of fixed smooth bumps, each normalized in $`L^2`$. Some real unit combination of them kills $`\int g\psi_j`$ by dimension. Its squared norm integrates to one by disjointness and its square is bounded by $`C/\delta`$ uniformly in the coefficients. Thus $`\int g\psi_j^2`$ approaches the selected Lebesgue value as the interval shrinks. Take sufficiently small disjoint intervals and use the robustness above.

Choose $`\lambda_j>0`$ with $`\sum_j\lambda_j b_j=0`$. For instance represent $`-\sum b_j`$ by nonnegative coefficients in this positive span and then add one to each coefficient. With real parameters $`s_j,c_b`$ define

```math
\Phi=t\sum_j s_j\psi_j+t^2\sum_b c_b\chi_b,\qquad
 {\cal F}(t,s,c)=t^{-2}\int g e^{i\Phi}.
```

The map extends smoothly to $`t=0`$ by Taylor expansion, since both the constant and linear moments vanish identically in $`(s,c)`$. Bounded test functions and $`g\in L^1`$ justify all parameter derivatives. Disjointness gives

```math
{\cal F}(0,s,c)=\sum_b c_b L_b-\tfrac12\sum_j s_j^2\int g\psi_j^2.
```

At $`s_j=\sqrt{\lambda_j}`$ the projection onto $`W`$ vanishes. Choose $`c`$ to cancel the remaining component in $`I`$. At this zero the $`c`$ derivatives span $`I`$ and the projected $`s`$ derivatives are $`-s_j b_j`$, spanning $`W`$. Fix surplus parameters and apply the implicit function theorem to a nonsingular square minor. For all sufficiently small positive $`t`$ there are nearby exact zeros with that minor still nonsingular. For such a fixed $`t`$ the parameter derivatives are nonzero scalar multiples of moment derivatives along the test phases. Thus the unscaled moment map is onto at $`\phi=\Phi`$, while $`\|\phi\|_{C^1}\to0`$. This proves the lemma.

## 3. Remove jumps and then make the phase polynomial

Choose the lemma's $`\phi`$ with $`\int|\phi'|<\epsilon/4`$. Let $`\eta_1,\dots,\eta_m`$ be test controls giving an invertible derivative in $`E`$, where $`m=\dim_{\mathbb R} E`$. The map

```math
F(a)=\int f\exp\left(i\left[\theta_0+\phi+\sum_{j=1}^m a_j\eta_j\right]\right)
```

has a regular zero at $`a=0`$. Replace each step in $`\theta_0`$ by a monotone smooth transition on a shrinking interval, leaving the smooth part untouched. This gives smooth lifts $`\theta_\nu`$ with $`\int|\theta_\nu'|\le n\pi`$ and almost everywhere convergence to $`\theta_0`$. The corresponding maps $`F_\nu`$ converge to $`F`$ in $`C^1`$ on bounded parameter balls by domination, uniformly since the controls are fixed and the variable exponential has modulus one.

There are zeros $`a_\nu\to0`$ for all sufficiently large $`\nu`$, with nonsingular derivatives. Explicitly, on a small fixed ball $`a\mapsto a-F'(0)^{-1}F_\nu(a)`$ is a contraction with factor below $`1/2`$ and displacement of the centre tending to zero. This proves persistence without assuming differentiability in the smoothing scale. Choose one resulting smooth phase $`\theta`$ with exact cancellation and $`\int|\theta'|< n\pi+\epsilon/2`$.

Finally approximate $`\theta`$ and each $`\eta_j`$ in $`C^1`$ by real polynomials (approximate the derivative uniformly and integrate with the correct initial value). The same contraction argument for the polynomial base phase plus a real linear combination of the polynomial controls gives exact cancellation with coefficients tending to zero. The resulting real polynomial $`P`$ meets the displayed variation budget. It also follows that one can retain surjectivity along finitely many polynomial controls.

## 4. Sharpness

As in the lower examples of Frick and Superdock, take the $`n`$ indicators of consecutive equal intervals. On each interval a continuous circle-valued annihilator must have lifted variation strictly greater than $`\pi`$. Otherwise its range lies in a closed semicircle. Projection on the central radius is nonnegative and has integral zero, hence vanishes everywhere by continuity. The image would consist of at most two antipodal points, so by connectedness it would be constant, impossible. Summing proves the strict lower assertion. For smooth multipliers the lifted variation equals $`\int|h'|`$.

This establishes the sharp infimum for the linear moment problem. It makes no assertion that a nonlinear equivariant mapping theorem has the same optimal constant. The accompanying symbolic example checks a deficient first derivative and the rank of the second-order rescaling. The proof above is independent of this illustration.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
