# A uniform hard-sphere spectral gap strictly beyond the Fourier threshold in three dimensions

Low-activity end of the uniqueness and pressure analyticity question. This improves the benchmark by a small factor and does not reach the target 100.

Both conclusions hold for $`\lambda\le (1+10^{-8})\lambda_{\rm spec}`$ with the exact spectral threshold of Göbel et al. The mechanism is a coercivity estimate at a zero of the Fourier multiplier using the change in the insertion gradient when an exclusion ball is created.

## An uncertainty estimate

Scale the diameter to one. Write $`K`$ for convolution by the unit-ball indicator and $`C=4\pi/3`$. Its Fourier multiplier is $`C b(r)`$ with

```math
b(r)=3(\sin r-r\cos r)/r^3,\qquad b(0)=1.
```

Put $`a=-1/\min b`$, $`s=a/C=\lambda_{\rm spec}`$ and $`T=I+sK`$. We use $`a<14`$ by testing $`2\pi`$ and $`\pi<22/7`$. Thus $`0\le T\le15 I`$.

We claim that for $`g`$ supported in any unit ball

```math
\langle g,Tg\rangle\ \ge\ 10^{-2}\|g\|^2 . \tag{1}
```

First the set of radii where $`u=1+ab<1/40`$ is contained in an interval of length $`3/5`$. Indeed it lies in $`(4,7)`$: the numerator of $`b`$ increases up to $`\pi`$, then decreases to a still positive value at 4, and for $`r\ge7`$ use $`3\sqrt{1+r^2}/r^3`$. On $`(4,7)`$ the negative part of $`b`$ occupies a single interval since the numerator has derivative $`r\sin r`$ and is negative at 7. There $`b''+4b'/r=-b`$ gives a strictly increasing $`r^4 b'`$. Thus the sublevel interval surrounds one minimizer $`r_0`$. Inside it $`(r^4 u')'\ge (39/40) r^4`$. To its left $`u(r_0-h)\ge(39/80)h^2`$. To its right for $`0\le h\le3/10`$ inside the interval,

```math
u(r_0+h)\ge (39/80)(4/4.3)^4 h^2 .
```

Both bounds at $`3/10`$ exceed $`1/40`$. For the elementary signs at 4 and 7, one can also use $`4-\pi<1`$, $`\cos(4-\pi)>1/2`$ and $`7-2\pi<1`$, $`\cos(7-2\pi)>1/2`$.

Translate the ball to the origin, normalize $`g`$ to unit norm and take the unitary Fourier transform in angular-frequency convention. The Hilbert-valued function $`F(r)=r\widehat g(r\,\cdot)`$ in $`L^2(S^2)`$ has half-line squared norm one and $`\int\|F'\|^2\le1`$. Indeed integration by parts cancels the nondifferentiated term leaving the radial gradient energy, bounded by $`\int|x|^2|g(x)|^2 dx`$ by Plancherel. Smooth approximation suffices. Since $`F(0)=0`$, integrate the derivative of its squared norm from both ends and apply Cauchy–Schwarz to obtain $`\sup_r\|F(r)\|^2\le1`$. Thus at least $`2/5`$ of the mass is outside the bad interval, proving (1).

## Finite-volume form

Let $`L=(1+10^{-8})s`$ and take an arbitrary bounded measurable box or region with measurable activity in $`[0,L]`$, extended by zero. For a configuration $`\omega`$ write $`L h(x)`$ for the activity at $`x`$ times the indicator of being free to insert. For a bounded real observable $`G`$ let $`D_x G`$ be its forward difference, $`f(x)=h(x)D_xG`$ and

```math
d=\mathbb E\int h(D_xG)^2,\quad
 e=d-\mathbb E\|f\|^2,\quad q=\mathbb E\langle f,Tf\rangle,\quad
 H=L\mathbb E\iint_{|x-y|\ge1} h(x)h(y)(D_yD_xG)^2\,dx\,dy .
```

All are nonnegative. Only admissible insertions are needed. Write $`\mathcal L`$ for the reversible birth and death generator with unit per-particle death rate and insertion rate $`Lh`$. The Dirichlet form is $`Ld`$ and

```math
\mathbb E(\mathcal L G)^2/L= d+L\mathbb E\langle f,Kf\rangle+H
 \ge e+q+H-10^{-8}d. \tag{2}
```

For the identity, expand the square of births minus removals. Convert sums over removed particles into integrations by the Gibbs insertion identity (direct cancellation of factorials). Equal removal indices give $`Ld`$. On jointly allowed pairs the other terms combine to the squared second difference: with $`a_x=D_xG`$, $`a_y=D_yG`$, $`b=D_yD_xG`$, the products are $`a_xa_y+(a_x+b)(a_y+b)-a_x(a_y+b)-a_y(a_x+b)`$. On incompatible pairs only the birth product remains. For the inequality use $`sK\ge-I`$.

## The birth comparison

Let $`B_y`$ denote multiplication by the unit-ball indicator centered at $`y`$. Put $`U=L\mathbb E\int h(y)\|B_y f\|^2dy`$. The elementary inequality

```math
|\langle f,Kf\rangle|\le \int (K h)(x)\, f(x)^2/h(x)\,dx
```

follows by weighted arithmetic-geometric means on each pair with zero conventions. Since $`Kh\le C`$ and $`LC<15`$,

```math
U\ge (L/s)(d-e-q)-LCe . \tag{3}
```

This prevents near-minimizers from living exclusively in tiny available regions.

For an allowed birth at $`y`$, use superscript $`+y`$ for the new configuration. Exactly

```math
f^{+y}=f-B_y f+R_y,\qquad R_y(x)=1_{|x-y|\ge1} h(x)D_yD_xG .
```

From (1), $`\|B_y T B_y f\|\ge\|B_y f\|/100`$. Substitute the last identity in the inner $`B_y f`$ and use the triangle inequality in the joint norm with measure $`Lh(y)dy\,d\mu(\omega)`$ and spatial $`L^2`$. This gives

```math
\sqrt U/100\le \sqrt{15\,LC\,q}+\sqrt{15\cdot27\,q}+15\sqrt H . \tag{4}
```

Indeed $`\mathbb E\|Tf\|^2\le15q`$. For the first term integrate over possible centers. For the second, insertion converts the integral to $`\mathbb E\sum_{y\in\omega}\|B_y Tf\|^2`$. A point belongs to at most 27 such balls by packing disjoint radius-half balls in a radius-3/2 ball. For the last term use $`h^2\le h`$ and the norm of $`T`$.

If $`d>0`$ and $`e+q+H\le 2\cdot10^{-8}d`$, (3) gives $`U>9d/10`$ whereas (4) gives $`\sqrt U/100\le 51\sqrt{2\cdot10^{-8}d}`$. Squaring gives a contradiction. Thus (2) gives $`\|\mathcal LG\|^2\ge10^{-8}\langle G,-\mathcal LG\rangle`$.

## Conclusion

The finite-volume total jump rate is bounded by packing and bounded volume. The generator is a bounded self-adjoint operator, and the zero eigenspace is constant by successive removals and the insertion identity. Density and the spectral theorem give the uniform Poincaré inequality. The case $`d=0`$ adds no restriction. Apply Göbel et al., arXiv:2606.28009, Theorem 3.1 (uniform gap to single-site strong spatial mixing), Theorem 4.1 (uniqueness) and Theorem 5.1(3) (analytic pressure). The hard core has finite range and is repulsive, and the estimate was uniform over all activity profiles up to the endpoint, as required. Rescaling the diameter rescales both activities in the comparison equally.

## Context and sources

We use the spectral-gap framework of Göbel, Jenssen, Michelen, Pappik, Perkins and Schiller and their implications from a uniform gap. The new estimate retains the two-insertion term and compares local Fourier residuals before and after a birth. No earlier Commons submission was located.

[Proposal #5049](https://github.com/OpenRSI-Foundation/physics-commons/issues/5049) · [arXiv 2606.28009](https://arxiv.org/abs/2606.28009)
