# A relative approximation in time polynomial in the dimension and inverse error

The exact series in [the first proof](proof.md) uses lattices and has an exponent in the size of its grid that grows with dimension. This proof gives a separate radial method. Throughout, $`d`$ denotes the dimension, $`r_*`$ the infimal radius and $`U=r_*^{-d}`$.

**Theorem.** Given positive integers $`d,M`$, there is a deterministic algorithm using $`\operatorname{poly}(d,M)`$ bit operations that encloses $`U`$, $`r_*`$ and the optimal Cohn–Elkies density bound in positive rational intervals, each with ratio of upper to lower endpoint at most $`1+1/M`$.

Here the running time is polynomial in the **values** of the two integers. It need not be polynomial in $`\log M`$. The estimates will give large programs. The result concerns the value of the infinite linear program and does not compute the actual sphere packing density.

Two issues arise if one simply discretizes radius. A bound by the volume of the sign ball can cost exponentially much **relative** to the optimum. And testing a Fourier sign on a bounded interval leaves the sign at every higher frequency unchecked. We address the first by a dimension-independent estimate on a one-dimensional projection. For the second we use two compact convolutions, with a small positive atom inserted between them.

## 1. A relative spatial cutoff

Recall the equivalent formulation in Section 2 of [the first proof](proof.md). Use the Fourier kernel $`\exp(-2\pi i x\cdot\xi)`$. Maximize $`I=\int f`$ over real radial Schwartz functions with

```math
f(0)=1,\qquad \widehat f\ge0,\qquad f(x)\le0\quad(|x|\ge1).
```

The supremum is $`U`$, and $`d^{-d}\le d^{-d/2}\le U\le 2^d`$ by the product tent trial and $`|f|\le1`$. It suffices to use trials with $`I>0`$.

For **every** such trial we have

```math
0\le\widehat f(\xi)\le2U,\qquad
I-\widehat f(\xi)\le600 U|\xi|^2. \tag{1}
```

Indeed multiply the trial by $`(1+\cos(2\pi x\cdot\xi))/2`$ and radialize. This preserves the constraints, by the nonnegative combination of translates on the Fourier side. Its integral is $`(I+\widehat f(\xi))/2`$.

For the second estimate let $`v=|\xi|`$, take the first axis along $`\xi`$ and put $`F(s)=\int f(s,x')\,dx'`$. Then $`F(s)\le0`$ for $`|s|\ge1`$ and $`\|\widehat F\|_\infty\le2U`$. Let $`\theta`$ be one on $`[-1,1]`$, zero outside $`[-2,2]`$ and linear in between. With $`H(s)=(1-\cos(2\pi v s))\theta(s)`$,

```math
I-\widehat f(\xi)\le\int F(s)H(s)\,ds\le 2U\|\widehat H\|_1.
```

The first inequality uses the sign on the discarded part. Now $`|H|\le8\pi^2 v^2`$ and $`|H'|\le16\pi^2 v^2`$ almost everywhere. Plancherel and Cauchy–Schwarz give

```math
\|\widehat H\|_1\le
\left(\int_{\mathbb R}\frac{du}{1+4\pi^2u^2}\right)^{1/2}
(\|H\|_2^2+\|H'\|_2^2)^{1/2}\le26\pi^2 v^2 .
```

This proves (1).

Set

```math
\eta=1/(32M),\qquad L=\lceil20d/\sqrt\eta\rceil .
```

There is a nonnegative window $`W`$ supported in the ball of radius $`L`$, with $`W(0)=1`$, $`\widehat W\ge0`$ of integral one and

```math
\int |\xi|^2\widehat W(\xi)\,d\xi=d^2/(4L^2).
```

Use the autocorrelation of the tensor product of $`d`$ copies of $`\sqrt{2/a}\cos(\pi s/a)`$ on $`[-a/2,a/2]`$, zero elsewhere, with $`a=L/\sqrt d`$. The tensor product has squared gradient norm is $`d\pi^2/a^2`$. The extensions by zero have square-integrable weak derivatives since the boundary values vanish. This proves the moment identity.

Multiply $`f`$ by $`W`$ and average over rotations, obtaining $`f_0`$. This continuous compactly supported function still has the sign constraint and a nonnegative integrable transform of integral one. By (1),

```math
\int f_0=\int\widehat f(\xi)\widehat W(\xi)\,d\xi
\ \ge\ I-\eta U. \tag{2}
```

Also $`\int |f_0|\le 2^{d+1}`$ since the integral is nonnegative and its positive part is at most one on the unit ball and zero elsewhere. The key feature of (2) is that $`L`$ is polynomial in $`d,M`$ despite the possible smallness of $`U`$.

## 2. A finite moment problem

Use the angular frequency variable $`t=2\pi|\xi|`$. Define

```math
B=2^{d+1},\qquad h=\eta/d,\qquad
K=4 n d^2/h,\qquad \delta=B4^{-n}.
```

Choose $`n`$ by doubling from one until $`\delta K^d\le\eta/10`$. This has $`n=O(d\log(2d/\eta))`$, since the negative term $`-n\log4`$ in the log of $`\delta K^d`$ dominates $`O(d\log(d/\eta))+d\log n`$ at a sufficiently large constant times that bound. Put $`m=\lceil2LK+n\rceil`$. Thus $`K,L,m`$ have polynomially bounded values.

Write

```math
c_d=\frac{\operatorname{vol}(B^d_1)}{(2\pi)^d}\le 1,
\qquad 1/c_d\le T\le(1+\eta)/c_d
```

with rational $`T`$. For example generate the volumes by $`V_0=1,V_1=2,V_d=(2\pi/d)V_{d-2}`$ and use rational enclosures of $`\pi`$ with relative width at most $`\eta/(10d)`$, refining if needed. This takes polynomial bit complexity, for instance by Machin's identity and the alternating arctangent series.

Use two lists $`z^\pm=(z^\pm_0,\dots,z^\pm_{2m})`$. For each impose the interval moment constraints

```math
(z_{i+j})_{i,j=0}^{m}\succeq0,\qquad
(z_{i+j+1}-z_{i+j+2})_{i,j=0}^{m-1}\succeq0. \tag{3}
```

Impose $`z^+_0+z^-_0\le B`$. Form the rational linear expressions

```math
a_k=\frac{(-1)^k (z^+_k-L^{2k}z^-_k)}{4^k k!(d/2)_k},
\qquad P(t)=\sum_{k=0}^{2m}a_k t^{2k},
```

where $`(d/2)_k`$ is the rising factorial. Require

```math
P(t)\ge-\delta\quad(0\le t\le K),\qquad
K^d\sum_{k=0}^{2m}\frac{d\,a_k K^{2k}}{d+2k}\le T+\delta K^d . \tag{4}
```

Only one univariate polynomial sign is needed. Denote the maximum of $`z^+_0-z^-_0`$ by $`V`$. We prove

```math
(1-\eta)U\le V\le(1+6\eta)U. \tag{5}
```


**Why these are moment constraints.** The two tests (3) characterize the moments through degree $`2m`$ of a nonnegative measure on $`[0,1]`$. Indeed, for any polynomial $`p`$ of degree at most $`2m`$ nonnegative there, $`(1+s^2)^{2m}p(s^2/(1+s^2))`$ is nonnegative on the real line. Factorization into conjugate pairs and even-multiplicity real roots makes this a sum of squares of two polynomials, each of degree at most $`2m`$. Average the squares at $`s`$ and $`-s`$ to split into even and odd parts. Dividing back and writing $`x=s^2/(1+s^2)`$ gives a sum of squares of polynomials of degrees at most $`m`$ plus $`x(1-x)`$ times a sum of squares of degrees at most $`m-1`$. The two matrices test exactly these squares. Separation now proves sufficiency, since the cone generated by $`(1,x,\ldots,x^{2m})`$ is closed by compactness of its section of mass one. Necessity follows by integration.

**The associated signed measure.** For any feasible lists take representing measures and distribute the positive one uniformly on shells of radii $`\sqrt x`$ and the negative one on shells of radii $`L\sqrt x`$, with their respective signs. Radius zero means a point mass. Denote the resulting signed measure by $`\mu`$. Its total variation is at most $`B`$, its total mass is the objective, and the positive measure is supported in the unit ball. Negative mass is allowed also at small radii. Write $`F_\mu(t)`$ for its Fourier transform at angular radius $`t`$.

The even moments of the first coordinate of a uniform unit vector are $`(1/2)_k/(d/2)_k`$, by separating the radius of a standard Gaussian. This holds also for $`d=1`$. Integrating the cosine Taylor polynomial of order $`4m+1`$ therefore gives $`P(t)`$ exactly. On $`[0,K]`$ the error **per unit of total variation** is at most

```math
\frac{(LK)^{4m+2}}{(4m+2)!}\le
\left(\frac{e LK}{4m+2}\right)^{4m+2}\le4^{-n}.
```

In particular $`|F_\mu-P|\le\delta`$. The integral of $`P(2\pi|\xi|)`$ on $`2\pi|\xi|\le K`$ is $`c_d`$ times the left side of the second constraint in (4).

Take $`\mu`$ to be $`f_0`$ times Lebesgue measure and use its positive and negative parts. The support, mass and moment conditions hold. Since its Fourier transform is nonnegative of integral one, the Taylor error and $`T\ge1/c_d`$ give (4). Using (2) and taking the supremum proves the lower inequality of (5).

## 3. Lifting every feasible pair

By (4) and the Taylor bound,

```math
F_\mu(t)\ge-2\delta\quad(0\le t\le K),\qquad
 \int_{2\pi|\xi|\le K} F_\mu(2\pi|\xi|)\,d\xi\le1+\eta+2\delta K^d . \tag{6}
```

At higher frequencies we only know $`|F_\mu|\le B`$.

Let $`\beta_a`$ be the uniform probability density of the origin-centered cube of side $`a`$. Use

```math
\psi=\beta_{h/(nd)}^{*2n},\qquad
\kappa=\beta_{h/d}^{*2}.
```

The powers are convolution powers. Both kernels have integral one, are nonnegative, are supported in the ball of radius $`h`$ and have Fourier transforms between zero and one. Also $`\kappa`$ is continuous, with $`\int\widehat\kappa=\kappa(0)=(d/h)^d`$. For $`2\pi|\xi|\ge K`$ some component has $`2\pi|\xi_i|\ge K/d`$. For this component the argument of the factor $`\sin u/u`$ for the first box satisfies

```math
|u|=\frac{2\pi|\xi_i|h}{2nd}\ge 2 .
```

Hence $`\widehat\psi\le 4^{-n}`$ there. This gives a nonnegative Fourier transform everywhere for the compactly supported continuous function

```math
g=\kappa*(\psi*\mu+2\delta\,\delta_0).
```

Here $`\delta_0`$ is the unit point mass. Indeed on low frequencies use (6) and on high frequencies use $`B4^{-n}=\delta`$. Moreover $`g\le0`$ for $`|x|\ge1+2h`$ by the supports and continuity, and $`\int g=\mu(\mathbb R^d)+2\delta`$.

Control of the central value is essential. On the low frequencies, $`F_\mu\widehat\psi\le F_\mu+2\delta`$ also where $`F_\mu<0`$. On the high frequencies the absolute product is at most $`\delta`$. Integrating with $`\widehat\kappa`$, using $`0\le\widehat\kappa\le1`$ on the nonnegative low-frequency majorant and keeping its integral for the atom and high frequencies, gives

```math
g(0)\le 1+\eta+4\delta K^d+3\delta(d/h)^d\le1+2\eta.
```

All Fourier integrals here converge absolutely after the final convolution.

For a positive objective, $`g(0)>0`$ by positive definiteness and positive integral. The compact smoothing and radialization argument in [Section 2](proof.md) gives

```math
\mu(\mathbb R^d)\le g(0)(1+2h)^d U
\le(1+2\eta)e^{2\eta} U\le(1+6\eta)U.
```

Nonpositive objectives are harmless. This proves (5) and does not require any limit theorem for optimizing measures.

## 4. Bit complexity and intervals

For completeness, the moment procedure needs only weak convex optimization with explicit radii. No exact optimum oracle for semidefinite problems is required.

* The variables number $`D=2(2m+1)`$. All rational data have polynomial bit size, including the integer powers in the integrated polynomial. The feasible body is closed, contained in the Euclidean ball of radius $`R_0=DB`$ since every moment has magnitude at most $`B`$.
* There is a computable rational inner ball of radius with polynomial bit size. For each list put equal mass $`w=\delta/(16(2m+1))`$ at each of the $`2m+1`$ points $`i/(2m+2)`$, $`1\le i\le2m+1`$. Let $`J`$ be the square Vandermonde matrix taking these masses to moments. Take radius $`\rho=w/(2(1+\|J^{-1}\|_\infty))`$, using maximum absolute row sum. Within that radius every weight in each list stays between $`w/2`$ and $`3w/2`$. The combined mass is at most $`3\delta/16`$. By the per-unit Taylor bound, $`|P|\le(1+4^{-n})3\delta/16<\delta`$ throughout the interval, which suffices for both parts of (4). Inversion and the radius have polynomial bit complexity by the determinant bounds for rational matrices.
* For a rational query, the mass and integrated constraints are linear. For a failed semidefinite constraint, rational symmetric elimination supplies a rational vector with negative quadratic form, giving a separating linear inequality. For example first use positive pivots and their Schur complements. A negative diagonal suffices, and if all remaining diagonals vanish a nonzero off-diagonal gives a negative vector on two entries. The pivots, residual entries and back substitution have polynomial bit size by minors or fraction-free elimination.
* For the univariate constraint, handle an identically zero $`P+\delta`$ directly. Otherwise clear denominators and isolate the real roots of $`t(t-K)(P(t)+\delta)`$ with disjoint rational isolating intervals. Test $`P+\delta`$ at rational points between consecutive roots in the specified interval and at its endpoints. The interval ends $`0,K`$ were included as roots of the product to ensure no interval of violation is missed. If necessary refine touching isolators by rational bisection on the square-free part. The usual root separation bound has polynomial bit size (for example, use the nonzero integer discriminant and the elementary Cauchy bound on the other root differences). A negative evaluation gives a separating hyperplane rational in the lists. Multiple roots are allowed. Polynomial bit complexity and endpoint sizes follow for example from [Diochnos, Emiris and Tsigaridas, Proposition 4](https://arxiv.org/pdf/1203.1017#page=4). Thus the body has a polynomial-time strong separation oracle. Normalize nonzero separating normals by their maximum absolute entry if needed.

Here is the passage to an actual value guarantee. Set $`\sigma=\eta d^{-d}`$. Use the ellipsoid weak optimization theorem, for instance [O'Donnell, Definition 9.4 and Theorem 9.6](https://www.cs.cmu.edu/afs/cs.cmu.edu/academic/class/15859-f11/www/notes/lecture09.pdf#page=6), with rational accuracy

```math
0<\epsilon\le\min\left(\frac\rho2,\frac{\sigma}{4+4R_0/\rho}\right).
```

The strong oracle above supplies the weaker cuts in that theorem. The eroded body (points with an $`\epsilon`$-ball inside) is nonempty. Mixing a maximizer with the inner-ball center in proportion $`\epsilon/\rho`$ toward the center gives a point in the eroded body and costs at most $`4R_0\epsilon/\rho`$ in objective, since the objective vector has norm below two. The output is within $`\epsilon`$ of the feasible body and within the theorem's one-sided objective tolerance of the eroded optimum. Its objective $`b`$ thus satisfies $`|b-V|\le\sigma`$. This uses time polynomial in $`d,M`$ since the logarithms of all required inverse tolerances have polynomial size.

As $`\sigma\le\eta U`$, (5) yields the certified interval

```math
\boxed{\qquad \frac b{1+7\eta}\le U\le\frac b{1-2\eta}.\qquad}
```

In particular $`b>0`$. The ratio is at most $`1+10\eta`$. Reciprocate for $`r_*^d`$, then take a positive $`d`$-th root for the radius or multiply by $`\operatorname{vol}(B^d_1)/2^d`$ for the density bound. Use outward rational approximations, each positive endpoint within a factor $`1+\eta`$. This is possible in polynomial time by bisection with rational power tests or the volume recurrence, using $`d^{-d}\le U\le2^d`$ to bound the starting scales. Since $`(1+10\eta)(1+\eta)^2\le1+1/M`$, all three intervals have the asserted precision.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
