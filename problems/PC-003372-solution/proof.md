# A different large-spin saddle in the twice-subtracted block

Here is an obstruction to the requested uniform replacement. It occurs in boundary dimension two on a ray where **both** weights, their difference and the external dimension are of the same order. It is separate from a failure to divide out a zero, and from any Landau subtraction.

## 1. A test which cancels the exchange normalization

Set $`m=1`$, $`\Delta_\phi=R=N`$, for positive integers $`N`$. Take

```math
h=2N+\tfrac12,\qquad \bar h=6N+\tfrac12,\qquad
\Delta=8N+1,\quad \ell=4N,\quad \mu=8+1/N.
```

Write $`B_N`$ for the exact block of the question, $`S_N`$ for the proposed leading term. Evaluate at $`s=7/4`$ and $`9/10\le u\le1`$, always with $`t=4-s-u`$. These are interior points. For $`u_1=1,\ u_0=9/10`$, I obtain

```math
\begin{aligned}
 \lim_{N\to\infty}\frac1N\log
 \left|\frac{B_N(s,u_1)}{B_N(s,u_0)}\right|
 &=2\log\frac{4-u_0}{4-u_1},\\
 \lim_{N\to\infty}\frac1N\log
 \left|\frac{S_N(s,u_1)}{S_N(s,u_0)}\right|
 &=4\left[\operatorname{arcosh}(1+u/30)\right]_{u_0}^{u_1}.
\end{aligned} \tag{1}
```

The first rate is strictly larger. Its integrand $`2/(4-u)`$ exceeds $`4/\sqrt{u(60+u)}`$ throughout the interval. Even at fixed $`u=1`$ the limiting ratios under $`s\leftrightarrow t`$ differ,

```math
\lim_N\frac{B_N(7/4,1)}{B_N(5/4,1)}=\frac{707}{697},
\qquad
\lim_N\frac{S_N(7/4,1)}{S_N(5/4,1)}=\frac{251}{249}.
\tag{2}
```


The saddle sides of (1) and (2) follow immediately from the formula in the problem. The normalized angular polynomial at $`d=2`$ is the Chebyshev polynomial $`T_\ell`$ (the cosine on the circle), so at this argument it equals
$`\cosh(\ell\operatorname{arcosh}(1+2u/(\mu^2-4)))`$ for even $`\ell`$. All rational denominators stay separated from zero. The exchange coefficient $`\Xi`$ cancels at identical weights. Equivalently cross-multiply the two predictions before comparing. Any common meromorphic normalization is allowed, taking the ratio by continuation at removable singularities. A genuine zero or pole of the entire leading answer against a finite nonzero block would itself preclude relative approximation. Here $`\Delta-\ell-2\Delta_\phi=2N+1`$ stays one unit away from the double-twist zeros and the double discontinuity is maximal.

## 2. Evaluate the exponential weight inside the exact kernel

Use $`U,V`$ for the conformal cross-ratios and reserve $`u`$ for the Mandelstam variable. In [van Rees and Zhao, (3), (7), (10)–(14)](https://arxiv.org/pdf/2210.15683),

```math
\sqrt U=\frac{4-s}{4-u},\qquad
\sqrt V=\frac{4-t}{4-u},\qquad A=\sqrt U+\sqrt V=\frac{4+u}{4-u}.
```

These follow by substituting $`z=4\rho/(1+\rho)^2`$ and its barred version. In particular $`(4-s)(s+u)=(4-s)(4-t)`$. To get $`B_N`$, the position-space dispersion integral is multiplied by

```math
\frac{U^N}{G_c(4-s)(s+u)}
=w_c^{-1}\left(\frac4{4-u}\right)^{2N}
 \sqrt{\frac{4-u}{(4-s)(4-t)}} . \tag{3}
```

Here $`w_c`$ is kinematics-independent with only power dependence on $`N`$.

Use the $`dU'dV'`$ kernel of [Caron-Huot, Mazáč, Rastelli and Simmons-Duffin, (2.7), (2.13), (4.23)–(4.25), (4.78)](https://arxiv.org/html/2008.04931). Its bulk is on $`\sqrt{V'}-\sqrt{U'}>A`$, with a delta term on equality. In this region write $`w=-a`$, $`\bar w=-b`$ with $`0<a<b`$, so

```math
U'=ab,\qquad V'=(1+a)(1+b),\qquad dU'dV'=(b-a)\,da\,db .
```

Put $`a=\sinh^2 y_1,\ b=\sinh^2 y_2`$. The support condition is $`\cosh(y_2-y_1)\ge A>1`$. In the bulk the kernel is

```math
-\frac{3}{64\pi}\frac{V+V'-U-U'}{(UV)^{1/4}(U'V')^{5/4}}
 x^{5/2}{}_2F_1(3/2,5/2;2;1-x), \tag{4}
```

where

```math
x=\frac{16\sqrt{UVU'V'}}
 {[(\sqrt{U'}+\sqrt{V'})^2-A^2]
 [(\sqrt{V'}-\sqrt{U'})^2-(\sqrt U-\sqrt V)^2]}.
```

On the boundary the delta in $`\sqrt{V'}-\sqrt{U'}-A`$ has coefficient
$`-(UV)^{1/4}/[4\pi(U'V')^{3/4}(\sqrt U+\sqrt{U'})]`$.
The bulk has $`0<x<1`$ (equality $`x=1`$ on the boundary), by factoring the denominator minus the numerator as the same denominator with the external sum and difference exchanged. Both pieces have the same negative sign since $`V'-U'\ge A^2>|U-V|`$.

The global block in $`d=2`$ is the symmetrized product of $`g_h(z)=z^h{}_2F_1(h,h;2h;z)`$ and its barred partner with weight $`\bar h`$ [Dolan and Osborn, (3.53)](https://arxiv.org/pdf/1108.6194). The factor $`U'^{-N}`$ goes inside the double discontinuity. At the negative arguments the opposite-side phases cancel since $`\ell`$ is even, and the discontinuity multiplies the positive product by $`2\sin^2(\pi(h-N))=2`$. The quadratic transformation gives, with $`r=\tanh^2(y/2)`$ and $`a=4r/(1-r)^2`$,

```math
|g_H(-a)|=(4r)^H\,D_H(r),\qquad
 D_H(r)={}_2F_1(1/2,H;H+1/2;r^2).
```

One can verify the transformation by substitution into the hypergeometric equation and matching the analytic solution after removing the leading power at zero. The coefficient ratio $`(H)_k/(H+1/2)_k`$ lies in $`(0,1]`$ and tends to one at fixed $`k`$. Hence $`1\le D_H(r)\le(1-r^2)^{-1/2}`$ with convergence to the upper bound uniformly on interior compact sets.

For $`H=pN+1/2`$ this yields the **exact** weight

```math
a^{-N}|g_H(-a)|=f_p(r)^N(4r)^{1/2}D_H(r),\qquad
 f_p(r)=(4r)^{p-1}(1-r)^2.
```

The maximum of $`f_p`$ is unique, nondegenerate and attained at $`r=(p-1)/(p+1)`$, equivalently $`\cosh y=p`$. The product with $`p=2`$ at $`a`$ and $`p=6`$ at $`b`$ therefore has its free maximum

```math
M=f_2(1/3)f_6(5/7)
 \quad\text{at}\quad a=3,\quad b=35,\quad (U',V')=(105,144).
```

It lies strictly in the bulk since
$`\cosh(y_2-y_1)=12-\sqrt{105}>5/3\ge A`$.
This strict inequality is essential. The exchanged assignment has its free maximum outside the ordered domain. The boundary term cannot reach $`M`$ either. Indeed in the compact radial square each product vanishes on the outer edges and the indicated free maximum is unique.

## 3. Justifying the interior contribution

For each fixed evaluation point the absolute bulk kernel is bounded by a constant times $`V'(U'V')^{-5/4}`$. Euler transformation replaces the last factor of (4) by $`x^{1/2}{}_2F_1(1/2,-1/2;2;1-x)`$, bounded up to both endpoints by the convergent hypergeometric series. In $`da\,db`$ measure an upper bound is thus

```math
C(a+b)(ab)^{-5/4}[(1+a)(1+b)]^{-1/4}.
```

The remaining one-variable prefactor $`(4r)^{1/2}D_H(r)`$ is $`O(\sqrt a)`$ near zero and $`O(a^{1/4})`$ at infinity, uniformly in $`H`$. Retaining two powers of each $`f_p`$ suffices for integrability since $`f_p=O(1/a)`$ at infinity. For the delta term integrate first in $`V'`$. Its absolute weight is at most $`C(U')^{-3/4}(V')^{-1/4}dU'`$, with $`\sqrt{V'}=\sqrt{U'}+A`$. Near zero the prefactors stay bounded, and at infinity $`a,b`$ are both comparable to $`\sqrt{U'}`$ by their sum and product. The same two powers suffice. Consequently all the regions separated from the free maximum contribute $`O((M-\epsilon)^{N-2})`$ for some $`\epsilon>0`$ depending on the neighborhood.

Inside a small fixed neighborhood ordinary two-variable Laplace asymptotics apply. Explicitly, expand the log of the product to second order and rescale displacements by $`\sqrt N`$. The Hessian is negative definite and the rescaled integrands are bounded by a constant times a Gaussian there. The prefactors converge locally uniformly. Thus the contribution is $`M^N/N`$ times a nonzero constant times the bulk kernel at $`(105,144)`$, with relative $`o(1)`$ error. The constant, including the Jacobian, is independent of the evaluation point. In particular the block is nonzero at every test point. Formula (3) now gives the exact side of (1). For (2), $`U`$ and $`V`$ exchange. The $`x`$ and $`UV`$ in (4) stay fixed, $`V'-U'=39`$, and $`V-U=5/18`$ at $`s=7/4`$. The ratio is $`(39+5/18)/(39-5/18)`$.

## 4. Implication for an operator sum

Let $`\delta>0`$ be the difference of the two rates in (1). The relative ratios $`|B_N/S_N|`$ at the two points differ by a factor $`\exp(N\delta+o(N))`$. At least one of the fixed points therefore has an infinite subsequence with either this ratio or its reciprocal at least $`\exp(N\delta/3)`$. In particular an estimate $`|B-S|\le o(1)(|B|+|S|)`$ uniform in the stated weights fails. This is also an absolute error obstruction in the displayed block normalization. Both exact values grow exponentially since $`M>1`$ and (3) has a growing exponential.

At that fixed point, assign the offending term a nonnegative test coefficient $`1/(|B_N|+|S_N|)`$. The absolute mass of the two sums together is one, yet the error tends to one in modulus. Arbitrarily small absolutely summable tails may be added, for example coefficients $`\epsilon_N 2^{-j}/(1+|B_{N,j}|+|S_{N,j}|)`$ at any additional regular labels, with $`\epsilon_N\to0`$. Thus even domination in this natural absolute sum norm at a point cannot justify the replacement. Taking $`s=t=(4-u)/2`$ at each $`u`$ also gives (1), since that changes only order-one factors in the ratio. Adding the crossed term then just doubles both answers.

These test weights illustrate the failure of a uniform block estimate. I do not assert they are OPE coefficients of an actual crossing-symmetric CFT, or that the summed flat-space dispersion relation must fail. A proof for a particular family could instead suppress this range of spins using additional OPE information and treat the rest by a different uniform asymptotic. The gap and the absence of Landau divergences do not remove the block obstruction posed in the question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
