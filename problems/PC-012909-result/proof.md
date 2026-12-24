# The first smoothed nodal-length correction on disks and circular sectors

A family beyond rectangles. Unit disk and arbitrary fixed Dirichlet circular sectors of unit radius, in the separated real basis and smooth square-root windows. No universality statement for arbitrary separable metrics.

For the disk the normalized mean is $`F+(F-1-8/(3\pi))/k+o(1/k)`$ with $`F`$ the explicit bulk integral below. A sector of angle $`\beta`$ adds $`2(F-1-1/\pi)/(\beta k)`$ to this expression. Both coefficients are strictly negative. The proof controls the grazing modes separately.

## Modes and actions

Take a nonzero nonnegative smooth compactly supported window $`W((x-k)/H)`$ with $`H=c\sqrt k`$ for fixed $`c>0`$, denoted by $`w(x)`$. On the disk put $`m=0,1,\ldots`$ with multiplicities $`1,2,2,\ldots`$. On the sector put $`m=j\pi/\beta`$, $`j\ge1`$, once, $`0<\beta<2\pi`$. The wavenumbers are $`x=j_{m,n}`$, the positive Bessel zeros. Counting radial lines and interior circular arcs gives the exact statistic

```math
\sigma=\frac{2m}{\pi x}+\frac{2}{x^2}\sum_{i<n}j_{m,i}-\frac{b}{x},
```

where $`b=0`$ on the disk and $`2/\beta`$ on a sector (two end rays belong to the boundary).

Let $`S_m(x)=(\sqrt{x^2-m^2}-m\arccos(m/x))/\pi`$ above $`m`$, zero below. Then $`S'_m=\sqrt{1-(m/x)^2}/\pi`$ above $`m`$. For $`N_m(x)`$ the number of zeros through $`x`$, the phase theorem cited above gives

```math
N_m(x)=\lfloor S_m(x)+1/4-e_m(x)\rfloor,\qquad
0\le e_m(x)\le\min(S_m(x)+1/4,(3x^2+2m^2)/(24\pi(x^2-m^2)^{3/2})).
```

Indeed the Bessel phase starts at $`-\pi/2`$ and takes value $`(n-1/2)\pi`$ at zero number $`n`$. In particular $`N_m-S_m=O(1)`$ uniformly by splitting at $`S_m=1`$, and at a zero $`n=S_m+1/4-e_m`$.

## The correction for a single radial sum

Write $`t=m/x`$. Integrate the counting function to obtain $`\sum_{i<n}j_{m,i}=(n-1)x-\int_m^x N_m`$. Uniformly for $`x`$ in the window and $`m\le(1-\epsilon)x`$ for fixed $`\epsilon>0`$,

```math
\sigma=f(t)+\frac{-1-t/2-b}{x}+o_\epsilon(1/x),\qquad
f(t)=\frac{2}{\pi}\left(t+\int_t^1\sqrt{r^2-t^2}\,dr\right).
```

To see this, the integral of $`N_m-S_m+1/4`$ is $`o(x)`$. Discard the first $`\delta x`$ of integration at cost $`O(\delta x)`$. On the rest $`S'_m`$ is bounded below for fixed $`\delta`$, the zero-mean sawtooth $`1/2-\{S_m+1/4\}`$ integrates to $`O_\delta(1)`$ by a bounded primitive and monotonicity of $`1/S'_m`$, and phase errors move the floor only within $`O_\delta(1/x)`$ of integers, costing $`O_\delta(1)`$ in total. Send $`\delta`$ to zero. The smooth radial integral uses $`\int_m^x rS'_m(r)\,dr`$. The endpoint $`(n-1)x`$ contributes $`-3x/4`$, and integrating the mean shift adds $`(x-m)/4`$ before the factor $`2/x^2`$.

For grazing modes $`|\sigma-f|\le C/x`$ still follows from the uniform counting bound. Their fraction for $`m>(1-\epsilon)x`$ is $`O(\epsilon+H/k+1/H)`$ by at most $`O(H+1)`$ zeros per order and the leading total below. Thus after averaging the displayed expansion costs $`o(1/k)`$ even without a uniform second term at glancing.

## A weighted two-term window estimate

For $`g=1,f`$ or an affine function define $`\bar g=(4/\pi)\int_0^1 g(t)\sqrt{1-t^2}\,dt`$. I claim

```math
\sum_{m,n}w(x)g(m/x)=A\int w(x)[x\bar g-g(1)-b g(0)]\,dx+o(H),
```

including multiplicity, where $`A=1/2`$ on the disk and $`\beta/(4\pi)`$ on a sector.

First replace $`N_m`$ in the Stieltjes integral by $`S_m-\tfrac14{\bf1}_{x\ge m}`$. Here are error details since an $`O(1)`$ count remainder per order alone would be too large. Integrate the remainder against minus the derivative of $`w(x)g(m/x)`$ on $`x\ge m`$, using the right endpoint value of $`g`$ for extension just below $`m`$. The jump at $`m`$ in the replacement is included. The derivative is $`O(H^{-1})`$ since $`g'`$ is bounded. With $`R=k^{9/20}`$ the piece $`0\le x-m\le 2R`$ costs $`O(R)`$ summed over orders by counting them at each $`x`$.

Partition the rest smoothly into dyadic bands $`x-m\asymp r\ge R`$ up to $`O(k)`$, using cutoffs with derivatives $`O_j(r^{-j})`$. On each, $`S'_m\asymp\sqrt{r/k}`$, with reciprocal derivatives bounded by $`O_j(\sqrt{k/r}\,r^{-j})`$. The phase shift is $`O(\sqrt k/r^{3/2})`$. For each $`m`$ the interval length is $`O(\min(H,r))`$, hence the displaced-floor set has length at most

```math
C(\sqrt k/r^{3/2})(\min(H,r)+\sqrt{k/r})
```

by counting crossed periods and using the minimum derivative. Here $`\sqrt{k/r}=o(\min(H,r))`$ uniformly. There are $`O(H+r)`$ orders. Multiplying by $`O(1/H)`$ gives $`O(\sqrt{k/r})`$ per band and $`o(H)`$ after summation.

For the unshifted mean-zero sawtooth integrate by parts $`N`$ times with successive zero-mean periodic primitives, each bounded. With $`l=\min(H,r)`$ the differentiated window times cutoff has derivatives of order $`j`$ bounded by $`C_j l^{-1-j}`$. Indeed near $`t=1`$ the nonanalytic integral in $`f`$ has order $`(1-t)^{3/2}`$ with the corresponding differentiated bounds. Near zero its logarithmic term is proportional to $`t^2\log t`$ and $`x`$ differentiation acts via $`t\partial_t`$. Each integration introduces $`1/S'_m`$ and one derivative. The summed cost on this band is at most

```math
C_N(H+r)(\sqrt{k/r}/l)^N.
```

The ratio is $`O(k^{-7/40})`$ or smaller, so $`N=5`$ suffices. This proves the replacement to $`o(H)`$.

Finally sum $`g(m/x)S'_m(x)`$ by the trapezoid rule. For the function $`g(t)\sqrt{1-t^2}`$ the sum error after half endpoint corrections is $`O(x^{-1/2})`$. Bound the last mesh interval and its neighbor by the square root, and the rest by mesh size times the integral of the absolute second derivative, which grows as $`O(\sqrt x)`$ (the logarithm at zero is integrable). The lower endpoint correction cancels for disk multiplicities and gives $`-g(0)/(2\pi)`$ in the sector. The step in the replacement contributes $`-g(1)\sum_m w(m)/4`$, giving $`-Ag(1)\int w+O(1)`$. This proves the estimate.

## Ratio

Let $`F=\bar f`$. Applying the estimate to numerator and denominator and using $`x/k\to1`$ uniformly for the separate single-mode correction gives the coefficient

```math
F-f(1)-1-\frac{2}{3\pi}+b(F-f(0)-1).
```

Here $`\bar t=4/(3\pi)`$, $`f(1)=2/\pi`$, $`f(0)=1/\pi`$. Both corrections lower the mean since $`f(t)\le(2t+1-t^2)/\pi\le2/\pi`$. This yields the stated formulas.

## Context and sources

The rectangular benchmark comes from 1212.4666, with general nodal context in 1709.03650. I use the explicit Bessel phase brackets of Filonov et al., 2402.06956, Theorem 1.4, for a two-term average of the zero sum. I found no earlier submission for this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12909) · [arXiv 1212.4666](https://arxiv.org/abs/1212.4666) · [arXiv 2402.06956](https://arxiv.org/abs/2402.06956) · [arXiv 1709.03650](https://arxiv.org/abs/1709.03650)
