# Strict ordering of every finite-spin Wigner spectrum with an asymptotically sharp ratio bound

Both signs and adjacent magnitudes for all integer and half-integer spins in the all-positive multipole convention. This proves the two assertions in Eq. (12) of Denis, Davis, Mann and Martin.

Put $`N=2j`$ and $`a_k=(-1)^k\Delta_{j,j-k}`$. For every $`N\ge1`$, all $`a_k>0`$ and $`a_{k+1}/a_k<(2N+1)/(2N+3)`$ for $`0\le k<N`$. For fixed $`k`$, $`a_k=2-(2k+1)/N+o(N^{-1})`$. The proof converts the Clebsch–Gordan sum into a binomial sum of positive weights and proves a contraction of consecutive weights by odd central differences.

## Statement and strategy

Set $`N=2j`$, $`k=j-m`$ and $`A=N+1`$. The input is


```math
\Delta_{j,j-k}=\sum_{\ell=0}^{N}\frac{2\ell+1}{N+1}
\langle j,j-k;\ell,0\mid j,j-k\rangle .
```


We will show that $`a_k=(-1)^k\Delta_{j,j-k}`$ is a binomial sum of weights $`w_s`$ satisfying


```math
w_0=1,\qquad 0<2w_{s+1}<\left(1-\frac{1}{2A}\right)w_s
 \qquad(0\le s<N).
\tag{1}
```


This stronger estimate on the weights will imply the claim. Rotational covariance makes the spectrum independent of direction.

## 1. Coupling two spins

Use the total magnetic number zero subspace for two spins $`j`$. Label the basis vector with magnetic numbers $`(j-k,k-j)`$ by $`e_k`$. The matrix $`M`$ of the total angular momentum squared in units of $`\hbar^2`$ has


```math
b_k=k(N+1-k),\qquad
 M_{kk}=b_k+b_{k+1},\quad M_{k,k-1}=M_{k-1,k}=b_k.
```


Here $`b_0=b_{N+1}=0`$. This follows by expanding the square and applying the two cross terms $`J_{1+}J_{2-}`$ and $`J_{1-}J_{2+}`$. Its orthonormal eigenvectors and eigenvalues are


```math
u_\ell(k)=\langle j,j-k;j,k-j\mid\ell,0\rangle,
 \qquad x_\ell=\ell(\ell+1),\quad 0\le\ell\le N .
```


With Condon–Shortley phases, interchanging the last two columns of the $`3j`$ symbol gives


```math
u_\ell(k)=(-1)^k\sqrt{\frac{2\ell+1}{N+1}}\,
 \langle j,j-k;\ell,0\mid j,j-k\rangle .
```


Indeed the two phases multiply to $`(-1)^{j-\ell+m+2j+\ell}=(-1)^k`$. The factorial sum at $`k=0`$ contains just its zero-index term, giving


```math
u_\ell(0)=\sqrt{\frac{2\ell+1}{N+1}}\frac1{F_\ell},
 \qquad F_\ell=\sqrt{\frac{(N-\ell)!(N+\ell+1)!}{N!(N+1)!}}.
```


See DLMF §§34.1–34.3 for the phase, factorial formula and permutations. Thus, for any $`f`$ taking the values $`f(x_\ell)=F_\ell`$, the entire signed vector is


```math
a=f(M)e_0.
\tag{2}
```


In particular the sign in (2) is fixed at both endpoints of the magnetic ladder.

## 2. The binomial expansion

Write $`N^{\underline s}=N!/(N-s)!`$, $`p_s(x)=\prod_{i=0}^{s-1}(x-x_i)`$ and $`v_s(k)=\binom{s}{k}`$ with out-of-range binomials zero. Directly,


```math
(M-x_s I)v_s=(s+1)(N-s)v_{s+1}.
```


For example the left side at $`k`$ is
$`b_k\binom{s+1}{k}+b_{k+1}\binom{s+1}{k+1}-s(s+1)\binom{s}{k}`$ by Pascal's rule, which reduces to the right side also at the boundaries. Since $`v_0=e_0`$, Newton interpolation in (2) yields


```math
a_k=\sum_{s=k}^N\binom{s}{k}w_s,\qquad
 w_s=s!N^{\underline s} f[x_0,\ldots,x_s],
\tag{3}
```


where brackets denote divided differences.

Introduce an even function on $`|t|<A+1/2`$,


```math
F(t)=\prod_{r=A}^\infty
 \left(\frac{(r+1/2)^2-1/4}{(r+1/2)^2-t^2}\right)^{1/2}.
```


Each factor is positive on the real interval, and the product converges locally uniformly on the open complex disk with square roots chosen positive at zero. Indeed the deviations from one on compact subsets are $`O(r^{-2})`$. All even Taylor coefficients are positive by the binomial series and $`F(0)>0`$. We have $`F(1/2)=1`$ and telescoping gives


```math
\frac{F(t+1)}{F(t)}
 =\sqrt{\frac{A+1/2+t}{A-1/2-t}}
 \qquad (|t|<A-1/2).
\tag{4}
```


Consequently $`F(\ell+1/2)=F_\ell`$.

Let $`\delta h(t)=h(t+1/2)-h(t-1/2)`$ and $`m_{2s}=\delta^{2s}F(1/2)`$. Then


```math
f[x_0,\ldots,x_s]=\frac{m_{2s}}{(2s)!}.
\tag{5}
```


To check this, the coefficient of $`F_\ell`$ on the left is the reciprocal of $`\prod_{i\ne\ell,\,0\le i\le s}(x_\ell-x_i)`$, namely
$`(-1)^{s-\ell}(2\ell+1)/((s-\ell)!(s+\ell+1)!)`$.
On the right, pair the samples at $`\pm(\ell+1/2)`$ using evenness. The coefficient is
$`(-1)^{s-\ell}[\binom{2s}{s-\ell}-\binom{2s}{s-\ell-1}]/(2s)!`$, the same number.

The operator $`\delta`$ takes monomials to polynomials with nonnegative coefficients, switching parity. This follows by subtracting the two binomial expansions. Thus $`m_{2s}>0`$ by the $`t^{2s}`$ term alone. All sampled arguments have absolute value at most $`N+1/2`$.

## 3. The strict contraction

Fix $`s<N`$, put $`q=2s+1`$, and let $`Ch(t)=(h(t+1/2)+h(t-1/2))/2`$. We have the product rule


```math
\delta^q(t h)=t\,\delta^q h+q C\delta^{q-1}h .
```


It follows by induction from the one-step rule and commutation of shifts. Consider the odd function


```math
H(t)=\frac{(A-1/2+t)F(t-1)-(A-1/2-t)F(t+1)}{2}.
```


Since $`[F(t+1)+F(t-1)]/2=F(t)+\delta^2 F(t)/2`$, we have
$`H=t(F+\delta^2 F/2)-(A-1/2)C\delta F`$. Applying the rule at zero and using evenness gives the exact identity


```math
\delta^q H(0)
 = q\,m_{2s}+\left(\frac q2-A+\frac12\right)m_{2s+2}
 = (2s+1)m_{2s}-(N-s)m_{2s+2}.
\tag{6}
```


The sign is seen by substituting (4),


```math
H(t)=\frac{F(t)}2
 \left(\sqrt{A^2-(t-1/2)^2}-\sqrt{A^2-(t+1/2)^2}\right).
```


For $`|t|<A-1/2`$, expand $`\sqrt{A^2-z^2}=A-\sum_{r\ge1}d_r z^{2r}`$, with $`d_r>0`$ and $`d_1=1/(2A)`$. The $`r=1`$ contribution to $`H`$ is $`tF(t)/(2A)`$. Each $`r\ge2`$ contributes


```math
\frac{d_r}2 F(t)\left[(t+1/2)^{2r}-(t-1/2)^{2r}\right],
```


with positive coefficients at every odd power, since the bracket already has a strictly positive linear term. Thus $`H-tF/(2A)`$ has strictly positive odd coefficients. All points used for $`\delta^q`$ at zero satisfy $`|t|\le s+1/2\le N-1/2<A-1/2`$. Termwise application is legitimate, and the $`t^q`$ term guarantees strictness. Hence


```math
(2s+1)m_{2s}-(N-s)m_{2s+2}
 >\frac{1}{2A}\delta^q(tF)(0)
 =\frac{2s+1}{2A}m_{2s}.
```


By (3) and (5), $`2w_{s+1}/w_s=(N-s)m_{2s+2}/((2s+1)m_{2s})`$. This proves (1).

## 4. Returning to the physical eigenvalues

All $`a_k`$ are strictly positive, including $`a_N=w_N`$. Set $`w_{N+1}=0`$. By Pascal's identity, for $`0\le k<N`$,


```math
\begin{aligned}
 a_k-a_{k+1}
 &=\sum_{s=k}^{N}\binom{s+1}{k+1}(w_s-2w_{s+1})\\
 &>\frac{1}{2A}\sum_{s=k}^{N}\binom{s+1}{k+1}w_s
 =\frac{a_k+a_{k+1}}{2A}.
\end{aligned}
```


Therefore


```math
0<\frac{a_{k+1}}{a_k}<\frac{2N+1}{2N+3}<1 .
```


This proves both parts at all finite spins. In particular the maximum and minimum kernel eigenvalues occur uniquely at $`m=j`$ and $`m=j-1`$, respectively. The choice $`N=1`$ gives $`\Delta_{1/2,\pm1/2}=(1\pm\sqrt{3})/2`$, a direct phase check.

## 5. Sharpness at fixed distance from the pole

Here $`N\to\infty`$ at fixed $`k`$. Choose the analytic interpolant


```math
f_N(x)=\prod_{r=N+1}^{\infty}(1-x/[r(r+1)])^{-1/2},
 \qquad g_N(y)=f_N(Ny).
```


This is just the previous product with $`x=t^2-1/4`$. On every fixed disk in $`y`$, for sufficiently large $`N`$,


```math
g_N(y)=e^{y/2}
 \left[1+\frac{-y/2+y^2/12}{N}+O(N^{-2})\right].
```


Indeed $`\sum_{r>N}1/[r(r+1)]=1/(N+1)`$, the sum of squared denominators inverted is $`1/(3N^3)+O(N^{-4})`$ by integral comparison, and the cubic and higher terms of the logarithm are bounded in total by a constant times $`N^3\sum_{r>N}r^{-6}`$.

For fixed $`s`$ take the divided difference of $`g_N`$ at $`y_i=x_i/N`$, $`0\le i\le s`$. Write $`[y^s]g`$ for a Taylor coefficient. This divided difference is


```math
[y^s]g_N + \frac{s(s+1)(s+2)}{3N}[y^{s+1}]g_N + O_s(N^{-2}).
```


Indeed its contour integral on the unit circle has integrand $`g_N(z)/\prod_{i=0}^s(z-y_i)`$ with measure $`dz/(2\pi i)`$, by residues. Expanding the denominator reciprocals gives the displayed terms because $`\sum_i x_i=s(s+1)(s+2)/3`$.

Multiply by $`s!N^{\underline s}/N^s`$ as in (3). Relative to $`2^{-s}`$ the coefficient of $`1/N`$ is


```math
-\frac{s(s-1)}2-s+\frac{s(s-1)}3+\frac{s(s+2)}6=-\frac s2 .
```


Thus $`2^s w_s=1-s/(2N)+O_s(N^{-2})`$. For summation, extend $`w_s=0`$ for $`s>N`$. For $`s\le N`$, the Taylor series of $`f_N`$ coefficientwise dominates that of $`\exp(x/[2(N+1)])`$ by the logarithm expansion. Divided differences of monomials at the nonnegative nodes are nonnegative (also by the same contour formula on a sufficiently large circle). Keeping the degree $`s`$ term gives


```math
1\ge 2^s w_s\ge \frac{N^{\underline s}}{(N+1)^s}.
```


The upper bound uses (1). Bounding one minus a product by the sum of its factor deficits gives $`0\le N(1-2^s w_s)\le s(s+1)/2`$, also true for $`s>N`$. Hence dominated convergence in (3) yields


```math
\lim_{N\to\infty}N(2-a_k)
 =\sum_{s=k}^{\infty}\binom{s}{k}2^{-s}\frac{s}{2}
 =2k+1 ,
```


using $`\sum_{s\ge k}\binom{s}{k}z^s=z^k/(1-z)^{k+1}`$ and its derivative at $`1/2`$. In particular $`a_{k+1}/a_k=1-1/N+o(N^{-1})`$, matching the leading deficit in the finite-spin upper bound. This expansion has no uniformity claim when $`k`$ grows with $`N`$.

## 6. Independent finite checks

The factorial formula for the Clebsch–Gordan coefficient, divided by its value at $`k=0`$, is


```math
Q_{k\ell}=\binom{N}{\ell}^{-1}
 \sum_i(-1)^i\binom{\ell}{i}\binom{k}{i}\binom{N-k}{\ell-i}.
```


In [check.py](check.py) the direct signed sum uses coefficient
$`(-1)^k(2\ell+1)Q_{k\ell}/((N+1)F_\ell^2)`$ multiplying $`F_\ell`$. The other calculation expands the shifts in (5) and then (3). All coefficients agree as rational numbers, before evaluating any radicals. For the strict inequalities the script encloses each radical by integer square roots with outward rounding, then propagates the two endpoints according to the sign of each coefficient. It also checks that one and $`N+1`$ are enclosed by the corresponding trace and squared-trace sums (the latter is $`\operatorname{Tr}(\Delta^2)`$).

Run the standard-library script with Python 3.10 or later and compare with [output.txt](output.txt). The checked twice-spins are 1 through 32, 40, 48, 64, and 96. The argument for arbitrary $`N`$ is in Sections 1–4.

## Context and sources

Denis, Davis, Mann and Martin give the kernel in Eq. (8) and the ordering as a numerically supported assumption in Eq. (12) of arXiv:2304.09006. Amiet and Weigert study contraction to the particle kernel. Here the bound holds at every finite spin, including the last adjacent pair. The additional first-order expansion explains why the ratio bound is sharp to leading order at fixed distance from the pole. I found no earlier Commons submission for this question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14342) · [arXiv 2304.09006](https://arxiv.org/abs/2304.09006) · [arXiv quant-ph/0004060](https://arxiv.org/abs/quant-ph/0004060) · [Source 3](https://dlmf.nist.gov/34.1) · [Source 4](https://dlmf.nist.gov/34.2) · [Source 5](https://dlmf.nist.gov/34.3)
