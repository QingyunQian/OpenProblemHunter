# An exact series for the Cohn–Elkies optimum in every fixed dimension

**Result.** The infimum in the question is the $`d`$-th root of the nonnegative series (4) below. Each coefficient uses only a finite rational linear program. The tail after $`j`$ has an explicit bound $`C_d 4^{-j}`$. In particular this determines a real number to arbitrary precision for every input dimension, without assuming convergence of candidate functions or making a prediction about an optimal zero pattern. The sizes of the finite programs can be very large. I do not obtain special-function simplifications in particular dimensions.

The forward discretization is Rupert Li's. The new step here is a **uniform reverse bound for the finite optima**. It also answers the convergence question in the last section of [Li](https://arxiv.org/abs/2206.09876) in the regime of fine mesh and growing physical period.

A [second proof by radial moments](radial.md) gives a uniform polynomial bit bound in dimension and inverse relative error. Its algorithm is independent of the lattice construction below.

## 1. Formula

Choose positive integers $`R,m`$ with $`m\ge 2R`$, and write $`A=(\mathbb Z/m\mathbb Z)^d`$. Use the Euclidean norm of the shortest representative, denoted $`|x|_m`$. Fix a rational $`0<\tau\le1`$. For each residue $`j`$ take rational $`c_j=c_{-j}`$ within $`\tau/(2m^d)`$ of $`\cos(2\pi j/m)`$, with $`c_0=1`$. For definiteness one may take the nearest multiple of $`1/(2m^d\lceil1/\tau\rceil)`$, rounding ties down. The cosines are real algebraic, so this prescription is finite. The bounds work for **any** such approximations.

Let $`B=B(d,R,m,\tau)`$ be the maximum of $`R^{-d}\sum_{x\in A}g(x)`$ subject to

```math
\begin{aligned}
 &g(0)=1,\quad g(x)=g(-x),\quad -1\le g(x)\le1,\\
 &g(x)\le0\quad (|x|_m\ge R),\\
 &\sum_{x\in A}c_{x\cdot y}\,g(x)\ge-\tau/2\quad (y\in A).
\end{aligned}
\tag{1}
```

This is a bounded rational polytope containing the unit mass at zero. Equivalently evaluate the formula by trying all bases, using determinants and rational comparisons.

Let $`r_*`$ be the requested infimum and set $`U=r_*^{-d}`$. Write $`n=\lceil m/2\rceil`$ and

```math
E=\frac{5R^2}{(n+1)^2}\left(\frac{2R+1}{R}\right)^d .
```

Then the enclosure is

```math
\boxed{\quad
 \max\left\{d^{-d/2},\frac{B/(1+\tau)-E}{(1+\sqrt d/R)^d}\right\}\le U\le B .
 \quad}
\tag{2}
```

For example, for $`j=0,1,\dots`$ use

```math
t=2^j,\quad R=t^2,\quad m=2t^3+1,\quad \tau=1/R,\quad
 b_j=B(d,R,m,\tau),\quad a_j=\max_{0\le i\le j}1/b_i .
\tag{3}
```

The exact answer for the radius and the optimal density bound are respectively

```math
\boxed{\displaystyle
 r_*=\left(a_0+\sum_{j=1}^\infty(a_j-a_{j-1})\right)^{1/d},\qquad
 \Delta_{\rm LP}=\frac{\pi^{d/2}}{2^d\Gamma(1+d/2)}
 \left(a_0+\sum_{j=1}^\infty(a_j-a_{j-1})\right).
 }
\tag{4}
```

The tail bound on the series inside parentheses is

```math
0\le r_*^d-a_j\le C_d4^{-j},\qquad C_d=d^d 3^d(6+d\sqrt d).
\tag{5}
```

Indeed $`B\le(2+1/R)^d\le3^d`$ by the sign constraint. Equation (2), $`1-(1+x)^{-d}\le dx`$ and $`E\le5\cdot3^d/t^2`$ give $`b_j-U\le 3^d(6+d\sqrt d)/t^2`$. Use $`U\ge d^{-d/2}`$ when taking reciprocals. One can always use the sharper two-sided (2) for stopping. This gives finite upper and lower certificates for the same optimum.

## 2. Normalization and the forward bound

Equivalently $`U`$ is the supremum of $`\int f`$ over real radial Schwartz functions with $`f(0)=1`$, $`\widehat f\ge0`$ and $`f(x)\le0`$ for $`|x|\ge1`$. Indeed for positive integral $`I`$, $`f(x/r)`$ has equal values of function and transform at zero when $`r=I^{-1/d}`$, and the rescaling is reversible. We use $`\exp(-2\pi i x\cdot\xi)`$.

We will use the following elementary smoothing fact. Let $`F`$ be a real even continuous compactly supported positive definite function with $`F(0)=1`$, positive integral $`I`$ and $`F\le0`$ for $`|x|\ge s`$. Then

```math
U\ge I/s^d.
\tag{6}
```

Convolve with the autocorrelation of a nonnegative smooth function of integral one supported in the radius-$`\epsilon/2`$ ball. This kernel has integral one, is nonnegative, has nonnegative Fourier transform and is supported in the radius-$`\epsilon`$ ball. The result is smooth compactly supported with the sign constraint beyond $`s+\epsilon`$, has unchanged integral and central value tending to one. Average over rotations, normalize the central value, rescale to radius one and take $`\epsilon\downarrow0`$. Applying this to the product tent $`\prod_i (1-\sqrt d|x_i|)_+`$ gives $`U\ge d^{-d/2}`$.

For a continuous-problem Schwartz trial of positive integral, set

```math
g_0(x)=\sum_{j\equiv x\bmod m} f(j/R).
```

It satisfies the sign constraint. Its unnormalized group transform at $`y`$ equals $`R^d\sum_{k\in\mathbb Z^d}\widehat f(R(k+y/m))\ge0`$ by Poisson summation. At $`y=0`$ this is at least $`R^d\int f>0`$. Thus $`g_0(0)>0`$ by inversion and $`g_0(0)\le1`$ by the sign of the other summands. Dividing by $`g_0(0)`$ gives a positive definite group function of central value one, bounded in absolute value by one. It satisfies (1), as the rounding error of each Fourier constraint is at most $`\tau/2`$. This proves $`U\le B`$. This direction is [Li, Theorem 3.2](https://arxiv.org/abs/2206.09876), in the reciprocal normalization and with the rational relaxation included.

## 3. A uniform lift from the rational LP

Take an optimizer $`g`$ in (1). Its true unnormalized group transform is real by evenness and is everywhere at least $`-\tau`$. Thus

```math
p=\frac{g+\tau\mathbf 1_{\{0\}}}{1+\tau}
```

has nonnegative group transform, $`p(0)=1`$, $`|p|\le1`$, the required sign at and beyond radius $`R`$, and

```math
R^{-d}\sum_{x\in A}p(x)\ge B/(1+\tau).
\tag{7}
```

View it as a periodic function on $`\mathbb Z^d`$.

### 3.1. Remove the periodic copies

Use the unit vector $`u\in\ell^2(\mathbb Z)`$ given by

```math
u(k)=\sqrt{\frac{2}{n+1}}\sin\!\left(\frac{\pi k}{n+1}\right)\quad(1\le k\le n),
 \qquad u(k)=0\quad\text{otherwise}.
```

Let $`w(a)=\sum_k u(k)u(k-a)`$ and $`W(j)=\prod_{i=1}^d w(j_i)`$. Then $`0\le w\le1`$, $`w(0)=1`$, and $`w(a)=0`$ for $`|a|\ge n`$. Also

```math
1-w(a)\le a^2(1-w(1))
 =a^2(1-\cos(\pi/(n+1)))\le \frac{5a^2}{(n+1)^2}.
```

The first inequality follows by telescoping translates and squaring the norm, since twice the loss is squared translation distance. The equality follows by taking the inner product of the sine recurrence $`u(k-1)+u(k+1)=2\cos(\pi/(n+1))u(k)`$ with $`u`$ on its support. Consequently

```math
0\le 1-W(j)\le5|j|^2/(n+1)^2 .
\tag{8}
```


Set $`A_j=W(j)p(j)`$ for lattice multi-indices $`j`$. Its trigonometric polynomial $`\sum_j A_j\exp(-2\pi i j\cdot \theta)`$ is nonnegative on the **entire** frequency torus. The polynomial for $`W`$ is a squared modulus, and multiplying by periodic $`p`$ in space makes a nonnegative combination of frequency translates by group Fourier inversion. Moreover $`A_0=1`$. The window is supported on $`|j_i|\le n-1`$, so it uses at most one representative per residue, always a shortest one. For even $`m`$ it omits a boundary layer of residues with a coordinate congruent to $`m/2`$. All such omitted values are nonpositive since $`m/2\ge R`$.

It follows that $`A_j\le0`$ whenever $`|j|\ge R`$. In the sum, discarding or attenuating negative terms can only help. The potentially lost positive terms have $`|j|<R`$ and size at most one before windowing. There are at most $`(2R+1)^d`$ of them. Equations (7)–(8) imply

```math
R^{-d}\sum_{j\in\mathbb Z^d}A_j \ge B/(1+\tau)-E.
\tag{9}
```


### 3.2. Interpolate and smooth

Use $`\Phi(x)=\prod_i(1-|x_i|)_+`$ and set

```math
F(x)=\sum_j A_j\Phi(Rx-j).
```

This function is real, continuous, compactly supported, even, and $`F(0)=1`$. Its transform is

```math
R^{-d}\widehat\Phi(\xi/R)\sum_j A_j e^{-2\pi i j\cdot\xi/R}\ge0
```

since the tent is an autocorrelation. Its integral is exactly the left side of (9). And $`F(x)\le0`$ for $`|x|\ge1+\sqrt d/R`$. Indeed any strictly positive contribution requires both $`|j|<R`$ and $`|Rx-j|<\sqrt d`$. This explains why an interpolation kernel with nonnegative values as well as nonnegative transform is useful.

When the lower bound in (9) is positive, apply (6) with $`s=1+\sqrt d/R`$. When it is nonpositive the corresponding part of (2) is automatic. This proves (2), and hence the exact series and tail assertion.

## 4. Scope and checks

1. With exact cosines take $`\tau=0`$ in the proof. The finite integral optimum exceeds or equals the continuous one and differs by at most $`O_d(R^{-1}+(R/m)^2)`$. Thus it is enough that $`R\to\infty`$ and $`m/R\to\infty`$. There is no assumption that arbitrary choices with bounded $`m/R`$ will work. The proof applies to optimal discrete solutions, including ones unrelated to sampling any fixed Euclidean auxiliary function.
2. One may use the exact sum on the left of (9) to improve an enclosure for a particular finite solution. A simpler alternative is the triangular window $`w(a)=(1-|a|/n)_+`$, the correlation of a normalized length-$`n`$ box. Its actual mass after windowing is used in the sample code as an additional bound, while the uniform rate above uses the sine window.
3. For a fixed dimension every series term is an independently specified rational number. A complexity bound for practical record computations, determination of extremizing zero sets, and sharpness for actual sphere packing are separate questions. No such assertions are needed for (4).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
