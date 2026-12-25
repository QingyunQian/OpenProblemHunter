# Generic divergence of the canonical resonant correction for triangular billiard caustics

The convergence question for an analytic deformation. A single rational rotation number suffices to disprove the assertion in general.

At rotation $`1/3`$, a residual set of analytic quadratic-in-parameter deformations has canonical correction series of radius zero even at normal angle zero. Their first obstruction is at order two. The principal derivatives of the correction have generating function $`-(e^{3z/2}-1)/(e^{3z/2}+2)`$.

## A family with a fixed first obstruction

Write $`\omega=2\pi/3`$, $`s=\sin(\omega/2)`$ and $`c=\cos(\omega/2)`$. Fix any strip width $`\sigma>0`$. Take the real Banach space $`X`$ of periodic functions $`u`$ with norm $`\sum_n |\widehat u(n)|e^{\sigma|n|}`$ finite, subject to $`\widehat u(3j)=0`$ for every integer $`j`$. Consider

```math
h(\psi)=1+\epsilon\sin(2\psi)+\epsilon^2(\sin(3\psi)+u(\psi)).
```

Every member defines a real-analytic deformation. For small real parameter the support function and its curvature radius $`h+h''`$ are positive by the Fourier bound. Smallness can be chosen uniformly on bounded subsets of $`X`$.

For clarity write $`S f(t)=f(t+\omega)`$ and $`P=(1+S+S^2)/3`$. In the question's normalization the linearized residual at the circle for changes $`g`$ of support and $`v`$ of ray angle is

```math
s(1+S)g'+c(1-S)g+\tfrac s2(S-1)^2v .
```

The last operator is invertible on $`\ker P`$. The projected support term is $`2s(Pg)'`$. Its constant coefficient is automatically compatible at each step: the cyclic action below is periodic and its derivative is the sum of residuals times the angle derivatives. When lower residuals vanish, integration of its next derivative coefficient forces mean zero. Thus one solves for the mean-zero resonant correction by a primitive and for the angle by the inverse on $`\ker P`$. The half-difference correction then has no resonant modes either.

At first order there is no obstruction. The second-order terms from the first harmonic of the deformation have frequencies $`0,\pm4`$ only, so the resonant term at frequency three comes just from $`\sin(3\psi)`$. In particular every family in $`X`$ meets the stated hypothesis with $`m=1`$. On frequency two set $`z=e^{2i\omega}`$. The first-order response of the *impact normal* $`\psi`$ to that support coefficient has multiplier

```math
-\frac{(1+z)[2i(1+z)+(c/s)(1-z)]}{(z-1)^2}=i.
```

Consequently $`\psi(t)=t+\epsilon\cos(2t)+O(\epsilon^2)`$. At $`u=0`$ the base corrected support, ray correction, normal correction and incidence correction at order $`j`$ have frequencies bounded by $`2j`$ in modulus. Indeed this bound is preserved by differentiation, shifts, products with summed orders, formal composition and the two linear inversions. For general $`u`$, each scalar $`P_j(u)=\eta_j(0)`$ is a continuous real polynomial of degree at most $`j`$. To see continuity, for any fixed finite number of steps use intermediate strips of decreasing widths between $`\sigma`$ and $`\sigma/2`$. A derivative of any fixed order is bounded between those strips, and multiplication and the inverses just described are bounded on each. Polynomial dependence follows by induction in the parameter order.

## Why the moving ray drops out

For a corrected support $`H`$ write $`\phi_j=\phi(t+j\omega)`$, with the lifted closing angle $`\phi_3=\phi_0+2\pi`$, and use corresponding midpoint normals $`\psi_j`$ and half-differences $`\theta_j`$. The action

```math
\mathcal L(t)=\sum_{j=0}^2 H(\psi_j)\sin\theta_j
```

has derivative with respect to $`\phi_{j+1}`$ equal to one half of the residual at $`t+j\omega`$ (cyclic indices). This follows by differentiating both adjacent summands. Hence the corrected formal action is constant in $`t`$. Differentiating with respect to the input $`u`$ at $`u=0`$ causes every term with a variation of a ray to vanish by stationarity. Complexify this real derivative by linearity and use the input $`e^{iNt}`$, $`N\equiv1\bmod3`$. After removing the common $`\epsilon^2`$ the identity is

```math
\sum_{j=0}^2\sin\theta_j\left(e^{iN\psi_j}
 +\sum_{r\ge0}\epsilon^r v_r(\psi_j)\right)
 =\text{a formal constant in }t ,
 \qquad v_r=D\eta_{r+2}(0)[e^{iN\cdot}].
```

Here the angles are the corrected base angles. At order $`r`$ the new term on the left is $`3s v_r(t)`$, since $`v_r`$ is resonant. All other terms are known. The mean-zero convention determines the constant.

## A pole in the principal coefficients

For each $`r`$ and $`N>2r`$ in that progression, $`v_r(t)=e^{iNt}B_r(t,N)`$, where $`B_r`$ has frequencies between $`-2r`$ and $`2r`$ and is polynomial in $`N`$ of degree at most $`r`$. To prove this, solve the variation identity in order. Shift factors $`e^{iNj\omega}`$ are fixed, differentiation on $`e^{iNt}B`$ costs at most one degree per derivative, and the Taylor shift of order $`b`$ uses at most $`b`$ such derivatives. The base bandwidth bound gives the claimed frequency interval relative to $`N`$. There is no zero frequency, so no unknown mean survives. The same reasoning works for every earlier order in the induction.

Let $`a_j(t)=\cos(2(t+j\omega))`$ and let $`b_r(t)`$ be the coefficient of $`(iN)^r`$ in $`B_r`$. In the highest degree, the sine weights can only contribute their constant $`s`$. Only the first-order impact shift can accompany each derivative, and all derivatives must hit the fast exponential. For the unknown correction use its exact periodicity $`v_l(\psi_j)=v_l(t+\psi_j-t-j\omega)`$ before expanding. Therefore

```math
\left(\sum_j e^{a_j(t)z}\right)\sum_{r\ge0} b_r(t)z^r
 =-\sum_j e^{ij\omega} e^{a_j(t)z}.
```

At $`t=0`$ the three velocities are $`1,-1/2,-1/2`$. The quotient is

```math
\sum_r b_r(0) z^r=-\frac{e^{3z/2}-1}{e^{3z/2}+2}.
```

It has a genuine pole at $`2(\log2+i\pi)/3`$. In particular these principal coefficients cannot be bounded by an exponential divided by $`r!`$.

## From linear response to actual divergent inputs

For integer $`M\ge1`$ the sets $`F_M=\{u: |P_j(u)|\le M^j\text{ for all }j\ge2\}`$ are closed. Suppose one contains a ball centered at $`u_*`$ of radius $`\delta>0`$. For any $`\|v\|\le1`$ the polynomial $`P_j(u_*+t(v-u_*))`$ is bounded by $`M^j`$ on an interval $`[0,\lambda]`$, where $`\lambda=\min(1,\delta/(2+2\|u_*\|))`$. Interpolation at the $`j+1`$ equally spaced nodes bounds its value at one by

```math
M^j(j/\lambda)^j\sum_{a=0}^j\frac1{a!(j-a)!}\le(2eM/\lambda)^j .
```

This bounds $`P_j`$ on the unit ball. On the segment $`tv`$ interpolate again on $`[0,1]`$ and differentiate at zero. The derivative of each Lagrange numerator has at most $`j`$ terms of size at most one, giving a bound $`C^j`$ for $`|DP_j(0)[v]|`$ with $`C`$ independent of $`j,v`$. Applying this to the real and imaginary parts of $`e^{iNt}`$ gives $`|v_r(0)|\le2C^{r+2}e^{\sigma N}`$.

Now take the smallest $`N_0>2r`$ congruent to one modulo three and the $`r+1`$ frequencies $`N_0+3a`$, $`0\le a\le r`$. They are all at most $`5r+3`$. The order-$`r`$ forward difference of the polynomial $`v_r(0)`$ is $`3^r r! i^r b_r(0)`$. The exponential bound at those frequencies implies $`|b_r(0)|\le C_1^{r+1}/r!`$, contradicting the pole.

Thus every $`F_M`$ is nowhere dense. Every input with positive scalar convergence radius lies in their union. By completeness the complement is dense and residual. For any such real input the series already diverges at normal angle zero for every nonzero sufficiently small parameter, which rules out the proposed common neighborhood.

## Finite regression

The code verifies the first-order response, compares the quotient recurrence with the unsimplified three-velocity equation, and checks extraction of the leading coefficient from the prescribed high-frequency progression in rational arithmetic. The analytic contradiction supplies divergence.

## Context and sources

Section 6.2 of arXiv:2503.07488 asks about the convergence of the corrections obtained from the finite-order construction. The density result of Kaloshin and Zhang concerns nearby tables. Here the nonresonant part is prescribed at every order. I use the stationary perimeter variation to isolate a divergent response.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12473) · [arXiv 2503.07488](https://arxiv.org/abs/2503.07488) · [arXiv 1706.07968](https://arxiv.org/abs/1706.07968)
