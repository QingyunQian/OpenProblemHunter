# Sharp maximum layer for the four-dimensional mean

**Theorem.** In the indexing and normalization of [Aslanbeigi, Saravani and Sorkin](https://arxiv.org/abs/1403.1622), use

```math
\boxed{\ (a\,;\, b_0,b_1,b_2,b_3,b_4,b_5)=
\frac{16}{29\sqrt6}(-7\,;\,8,-102,348,-574,480,-160).\ }       \tag{1}
```

The mean has the required massless limit. It has no additional symbol zero on the physical sheet or either lip of the cut. Conversely, **every** normalized real operator supported on indices $`0,\dots,4`$ has an unstable zero. Hence five is the smallest possible *largest layer index*. Zeros among the coefficients are allowed in the lower bound. This makes no claim about the smallest number of nonzero weights if larger indices may be skipped.

The [first proof](existence.md) gives analytic existence independently of any computation. This strengthening gives usable weights and proves sharpness with a finite integer certificate. The certificate controls continuous intervals of frequencies and coefficients. Run `python3 -IB layers.py` with the standard library. It uses no floating-point arithmetic.

![Positive boundary margin for the six-layer weights and two rectangles isolating unstable modes in the shorter family](cutoff.svg)

The left panel illustrates the test of Section 2. The right panel shows the two contours for the nonnegative parameter range in Section 4. At each displayed sample, [figure.py](figure.py) also verifies winding one around a square centered on that point with half-side 0.0002. The limiting endpoint at one is included for the homotopy. All plotted values are illustrative. The certificate covers the full intervals.

## 1. Scaling and infrared constraints

Use signature $`(-+++)`$ and the dimensionless square-root momentum $`t=\sqrt{p\cdot p/\sqrt\rho}`$, $`\Re t>0`$. Define $`C=\pi/24`$, $`z=C^{-1/4}t`$ and scale the dimensionless symbol $`G`$ of the [first proof, Section 1](existence.md) by $`g(z)=C G(t)/(2\pi)`$. With $`r`$ the squared proper time in that proof times $`\sqrt C`$ and $`u`$ the elapsed time there times $`C^{1/4}`$, the formula becomes

```math
\begin{split}
f(r)&=e^{-r^2}\sum_{n=0}^N b_n r^{2n}/n!,\qquad
H(u)=\int_0^{u^2}\sqrt{u^2-r}\,f(r)\,dr,\\
g(z)&=\frac{C a}{2\pi}+\int_0^\infty e^{-zu}H(u)\,du
=\frac{C a}{2\pi}+\int_0^\infty \frac{\sqrt r}{z}K_1(z\sqrt r) f(r)\,dr .
\end{split}                                                   \tag{2}
```

The last equality follows by integrating the inner Laplace integral by parts and putting $`u=\sqrt r\cosh v`$. Every $`z`$ with positive real part occurs, for example at $`p^0=i\rho^{1/4}C^{1/4}z`$ with spatial momentum zero. This is important for the lower bound.

Write $`(l)_n=l(l+1)\cdots(l+n-1)`$ with $`(l)_0=1`$. Define

```math
P(l)=\sum b_n(l)_n/n!,\qquad
\int_0^\infty r^j f(r)\,dr=\tfrac12\Gamma((j+1)/2)P((j+1)/2)\qquad(j>-1).
```

The $`1/z^2,\log z,z^2\log z`$ terms in (2) require, respectively,
$`P(1/2)=P(1)=P(3/2)=0`$. The remaining constant term requires $`a=-3P'(1)`$. With these cancellations, put $`l=1+k/2`$ in each summand and write

```math
\begin{split}
d_k&=\psi(l)-2\psi(k+1)-2\psi(k+2),\\
g(z)&=\sum_{k=1}^\infty
\frac{(z^2/4)^k\Gamma(l)}{16\,k!\,(k+1)!}
\big\{P'(l)+[d_k+4\log(z/2)]P(l)\big\}.                         \tag{3}
\end{split}
```

Indeed the leading term $`1/w`$ of $`K_1(w)`$ gives the pole. For the rest use [DLMF 10.31.1](https://dlmf.nist.gov/10.31#E1) with $`w=z\sqrt r`$ and differentiate the displayed moment integral in $`j`$ for the $`\log r`$ term. Before constant cancellation the sum starts at zero. Its $`k=0`$ term with $`P(1)=0`$ is $`P'(1)/16`$. Termwise integration is justified on compact subsets away from zero by the Gaussian and the absolute Bessel series, growing at most exponentially in $`\sqrt r`$ times powers and logarithms. The logarithm has the principal branch. The series continues to the nonzero imaginary axis by continuity. For $`k=1`$ the coefficient of $`z^2`$ is $`\sqrt\pi P'(3/2)/256`$, giving

```math
G(t)=\frac{3\sqrt6}{8}P'(3/2)t^2+o(|t|^2).
```

Thus $`P'(3/2)<0`$ is necessary, and fixing the scale gives coefficient $`-1`$.

Factor the moment polynomial as

```math
P(l)=-64(l-1/2)(l-1)(l-3/2)Q(l).
```

For (1) use the **unscaled** $`Q(l)=1+(l-1)^2/7`$. This gives $`P'(1)=16`$, $`P'(3/2)=-232/7`$, $`a=-48`$ and

```math
7(b_0,\ldots,b_5)=(384,-4896,16704,-27552,23040,-7680).
```

These numbers follow by binomial inversion, $`b_n=\sum_{j=0}^n(-1)^j\binom nj P(-j)`$. Multiplying all weights by $`7/(87\sqrt6)`$ gives (1). In Sections 2 and 3 $`g`$ uses the unscaled weights.

## 2. A sufficient boundary test and its error bound

For any of our moment polynomials the first three moments of $`f`$ vanish. For $`v\ge0`$,

```math
\left|(1-v)_+^{1/2}-1+v/2+v^2/8\right|\le v^3 .
```

On $`[0,1]`$ the omitted binomial coefficients all have the same sign and their absolute sum is $`3/8`$. Above one use the polynomial. With $`v=r/u^2`$ this gives $`|H(u)|\le u^{-5}\int r^3|f|`$ for $`u\ge1`$. Below one use $`u\int |f|`$. In particular $`g`$ has two continuous derivatives up to the boundary, and

```math
\begin{split}
|g''|&\le\int_0^\infty u^2 |H|\,du\le \tfrac14\int|f|+\tfrac12\int r^3 |f|\\
&\le \sum_n\frac{|b_n|}{n!}\left[
\frac{2(2n)!}{8\,4^n n!}+\frac{(n+1)!}{4}\right]<M ,
\end{split}                                                    \tag{4}
```

where we used $`\sqrt\pi<2`$. Also $`g(z)\to -P'(1)/16`$ uniformly as $`|z|\to\infty`$ in the closed half-plane. Approximate $`H`$ in $`L^1`$ by step functions supported on bounded intervals and integrate those exponentials explicitly.

For the proposed $`Q`$ define

```math
F(z)=-(1+z)^2\, g(z)/z^2.
```

It extends continuously to zero by (3) and tends to 1 at infinity. It will suffice to prove

```math
\Re F(iy)>1/8\qquad (y\ge0).                                  \tag{5}
```

Indeed the coefficients are real. The minimum principle on arbitrarily large right half-disks then gives $`\Re F>1/8`$ throughout, implying the theorem's upper bound. In particular this supplies the quantitative margin $`|g(z)|\ge |z|^2/(8|1+z|^2)`$.

On a boundary segment the linear chord of a twice differentiable complex curve differs from the curve by at most the supremum of the absolute second derivative times the squared segment length divided by eight. This follows from the Dirichlet Green kernel of the second derivative, or by projecting onto the direction of the error and using scalar interpolation. By (3) and (4), $`|g'(z)|\le M|z|`$ and $`|g(z)|\le M|z|^2/2`$. The product rule gives

```math
|F''(iy)|\le M(1+8/y+8/y^2)\qquad (y>0).                        \tag{6}
```


## 3. Three frequency ranges

**Small.** For $`0\le y\le1/4`$, write $`g(z)/z^2`$ from (3) through $`k=127`$ as

```math
A(q)+B(q)\log(z/2),\qquad q=(z/24)^2 ,
```

up to the error in Section 5. Use coefficients $`A_j,B_j`$ numbered from $`j=0`$, so $`B_0=0`$ and $`A_0<0`$. For $`j\ge1`$, $`|q|^j\le9216^{-j}`$ and $`|q^j\log(iy/2)|\le4\cdot9216^{-j}`$ since $`y^2(\log(2/y)+\pi/2)`$ is increasing here. Thus a lower bound for (5) is

```math
-\tfrac{15}{16} A_0-\tfrac{17}{16}
\sum_{j=1}^{126} (|A_j|+4|B_j|)9216^{-j} -2^{-60}.
```

`extremes` verifies that this exceeds $`1/8`$.

**Intermediate.** On $`[1/4,24]`$ use (6) with $`M=12775`$ and a certified pointwise error $`2^{-60}`$ in the computed values of $`F`$. Starting with the full interval, bisect until the smaller endpoint real part minus the pointwise error and the chord bound exceeds $`1/8`$. Use the left endpoint in (6). `positive` verifies this with 3951 segments.

**Large.** For $`y\ge24`$ rotate $`r`$ in the last integral of (2) to $`r=e^{-i\pi/4}s`$. One can first fix $`\pi/4\le\arg z<\pi/2`$. The Gaussian has modulus at most one on the sector, the integrand is bounded near zero, and the arcs at infinity vanish by the Bessel decay. On the rotated ray, $`\Re(z\sqrt r)\ge |z|\sqrt s\sin(\pi/8)>(3/8)|z|\sqrt s`$. By [DLMF 10.32.9](https://dlmf.nist.gov/10.32#E9), $`|K_1(w)|\le K_1(\Re w)`$ for $`\Re w>0`$. This also provides a majorant for passage to $`z=iy`$. Dropping the oscillatory Gaussian and integrating the positive majorant via [DLMF 10.43.19](https://dlmf.nist.gov/10.43#E19) gives

```math
|g(iy)+1|\le\sum_{n=0}^5\frac{|b_n|\,2^{4n+2}(2n)!(2n+1)!}
{n!\,y(3y/8)^{4n+3}}<\frac1{12}.
```

The last comparison is rational at $`y=24`$ and improves thereafter. Hence
$`\Re F(iy)\ge1-y^{-2}-(1+y^{-2})/12>1/8`$. This proves (5) on the whole ray.

## 4. Why index 4 never suffices

Suppose $`N\le4`$. Then $`Q`$ is at most affine and $`Q(3/2)>0`$ by the infrared normalization. If $`Q(1)<0`$, the symbol is negative on the positive real axis just to the right of zero and approaches $`-Q(1)>0`$ at infinity. This gives an unstable real zero. Otherwise, up to a positive factor, the remaining family is

```math
Q(l)=s+(1-3s)(l-1),\qquad 0\le s<1 .
```

Indeed divide by $`Q(1)+2Q(3/2)`$ and take $`s`$ to be the resulting value at one. The endpoint $`s=1`$ is included only in the boundary tests. Let $`g_s`$ denote the symbol after the constant cancellation and before scale normalization. It is affine in $`s`$.

The following table gives two counterclockwise rectangles in the **open** right half-plane. In each row the entire family indicated has winding number one about zero on that rectangle. Overlap of the two rows at $`1/6`$ is intentional. The rectangles can capture different zeros.

| $`s`$ interval | real range | imaginary range | derivative bound $`M`$ in (4) | accepted segments | winding |
|---|---|---|---:|---:|---:|
| $`[0,1/6]`$ | $`[1/4,6]`$ | $`[21/2,14]`$ | 9433 | 9061 | 1 |
| $`[1/6,1]`$ | $`[1/4,4]`$ | $`[5,11]`$ | 20221 | 3002 | 1 |

Here is the finite certificate for the table. Start with each edge and the two parameter endpoints. On an edge segment of length $`h`$, compute the four approximate image points $`p_j`$ at the two spatial and two parameter endpoints. Accept the segment if a single real two-vector $`n`$ verifies

```math
\min_j n\cdot p_j > (|n_1|+|n_2|)(2^{-60}+Mh^2/8).
```

Otherwise bisect. A convenient choice uses the sum of the two normalized image directions at the first spatial endpoint. The implementation clears denominators and rounds lengths by integer square roots. Only the displayed exact inequality matters. In (4) take the larger endpoint bound. Affinity in $`s`$, the pointwise error and the chord estimate put **every** image point from this segment in the same open half-plane, as well as each corresponding polygonal chord of the approximate values.

Consequently the winding is constant in $`s`$, and at the first parameter endpoint straight interpolation from the true curve to the approximate polygon preserves winding. `rectangle` counts the signed crossings of the positive real ray on this polygon, using the half-open convention at vertices. This proves the table. The argument principle now supplies a zero of $`g_s`$ inside the rectangle for every allowed $`s`$, proving the lower bound. The conjugate zero is present as well.

## 5. Reproducing and auditing the integer certificate

The following details specify all analytic errors behind [layers.py](layers.py). All its decisions use integer or rational inequalities. No correctness assumption about a floating-point transcendental function or a root finder is needed.

**Series.** All nodes have $`1/4\le|z|\le24`$ in the closed first quadrant. For the tables the omitted terms of $`g/z^2`$ in (3) start at $`k=128`$. On this range $`|\log(z/2)|<4`$. In the small-$`y`$ test the same bound works for the product with $`(z/24)^{2k-2}`$ by Section 3. For $`k\ge128`$ the four polynomials used in the tests have $`|P(l)|,|P'(l)|\le k^6`$ directly from their factors. Also $`|d_k|\le10k`$ by the integer and half-integer harmonic sums below. Thus the absolute omitted term of $`g/z^2`$ is bounded by

```math
k^7\frac{\Gamma(1+k/2)\,144^k}{k!\,(k+1)!}.
```

The first bound is below $`10^{-50}`$ as checked by factorials. The ratio is at most

```math
(1+1/k)^7\frac{144\sqrt{1+k/2}}{(k+1)(k+2)}<1/8,
```

by Cauchy–Schwarz on the gamma integral. The expression decreases here. In particular the entire omitted sum is below $`10^{-48}`$.

**Elementary constants.** In `constants`, $`T=2^{480}`$. `series` evaluates $`\arctan x`$ or $`\operatorname{arctanh}x`$ by backward recurrence for $`0\le x\le1/2`$. At either precision used, the first neglected geometric tail is less than one unit of the last place. Each step incurs less than two units from the two integer divisions, propagated with factor at most $`1/4`$ per step. With the last multiplication the total is below six units. Use Machin's identity $`16\arctan(1/5)-4\arctan(1/239)`$, $`\log 2=2\operatorname{arctanh}(1/3)`$, and an integer square root for $`\sqrt\pi`$. For Euler's constant use

```math
\gamma=\sum_{j=1}^{2048}\frac{(-1)^{j-1}512^j}{j\,j!}-9\log 2-E_1(512)+R.
```

Here $`0<E_1(512)<2^{-512}`$ and the alternating tail $`|R|<1/T`$ by the checked factorial inequality. See [DLMF 6.2.4](https://dlmf.nist.gov/6.2#E4) and [6.6](https://dlmf.nist.gov/6.6). Even allowing one unit per summed term, the four rational approximations have individual errors less than $`1/U`$ with $`U=2^{384}`$.

**Coefficients.** Write $`H_j^{(1)}=\sum_{i=1}^j1/i`$. Use $`\psi(m+1)=H_m^{(1)}-\gamma`$ and $`\psi(m+1/2)=2H_{2m}^{(1)}-H_m^{(1)}-2\log 2-\gamma`$, with the usual half-integer gamma formula (see [DLMF 5.4](https://dlmf.nist.gov/5.4)). In `table` the factor multiplying the gamma and bracket in coefficient $`j=k-1`$ of $`g/z^2`$ is $`144^{k-1}/(64\,k!\,(k+1)!)`$. The uncertainty in $`d_k`$ is at most $`5/U`$. Evaluate the corners of the resulting two-factor interval for the bracket and the possible $`\sqrt\pi`$. This verifies coefficient errors at most $`2/S`$ on the grid $`S=2^{200}`$.

**Nodes.** A point is $`(x+iy)/D`$ for integers $`x,y`$ and $`D=2^{24}`$. For the real log in `loghalf` reduce $`|z/2|^2=2^e r`$ to $`1\le r<2`$ and use $`\log r=2\operatorname{arctanh}((r-1)/(r+1))`$. For the argument reduce the tangent to $`[0,1]`$ by complement and use $`\pi/4-\arctan((1-v)/(1+v))`$ for $`v>1/2`$. The same series bound as above with $`S`$ in place of $`T`$, including the rounding of constants and $`|e|\le7`$, gives absolute complex error below $`64/S`$.

Both Horner evaluations at $`q=(z/24)^2`$ use exact rational $`q`$, with each component rounded down on the grid after multiplication. Since $`|q|\le1`$, coefficient and rounding errors accumulate to less than $`600/S`$ per polynomial. The stored coefficients for $`B`$ have absolute sum below $`2^{100}`$ in unscaled units, checked in `table`. Thus the log product, the series error and all rounding, even after multiplication by $`z^2`$ or $`-(1+z)^2`$ of modulus at most 625, cost less than $`2^{-60}`$ in absolute complex error. This is the allowance used in every comparison.

**Second implementation.** [balls.py](balls.py) checks the compact intervals independently with 360-bit ball arithmetic in [python-flint](https://python-flint.readthedocs.io/en/latest/acb.html). It integrates the individual layers in (3) using $`\Gamma(l+n)`$ and $`\psi(l+n)`$, and uses $`g/z^2`$ for the winding test (the factor $`z^2`$ has zero winding on either rectangle). On $`z=c+dw`$, $`-1\le w\le1`$, it composes both polynomials exactly up to ball errors, then expands the logarithm through order 48 with remainder bounded by $`r^{49}/(49(1-r))`$, $`r=|d/c|<1/3`$. The sum of the absolute nonconstant coefficients bounds variation. The allowance for the infinite series is $`10^{-44}`$ before any prefactor. The same half-plane separation permits summing principal argument increments. This implementation uses 39, 24 and 53 segments respectively and confirms both windings. The [integer certificate](layers.py) is sufficient on its own.

## Scope

Equation (1) concerns the sprinkling mean and plane waves with the standard retarded prescription. The proof does not control a typical discrete realization, spectral positivity after quantization, or solutions with arbitrary boundary data. The six-layer example and the exclusion of all smaller maximum indices strengthen the earlier existence result in this same submission.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
