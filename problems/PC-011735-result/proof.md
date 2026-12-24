# The exact energy-resolved mean participation ratio of iid dark states by tagged-emitter averaging

The disorder and eigenstate averaged inverse participation ratio in a bulk energy window. The result includes the box distribution throughout its open band, with a simultaneous shrinking-window limit there, and a sequential limit for general densities at almost every occupied energy.

Write $`h(e)=\operatorname{pv}\int \rho(w)/(e-w)\,dw`$, $`\alpha=(e/g^2-h(e))/\rho(e)`$ and $`B(u)=\sqrt\pi e^{-u^2}+\pi u\,\mathrm{erf}(u)`$. The answer is $`1-\int_{\mathbb R} e^{-2u^2}B(u)/(B(u)^2+\alpha^2u^2)\,du`$. At the center of a centered box it is about 0.39868128 for every fixed nonzero coupling. The integral is strictly increasing in the absolute detuning parameter and approaches one at infinity.

## 1. Meaning of the limit

Let $`I`$ be a bounded interval of positive bare mass $`b=\int_I\rho`$. Average the full IPR (including the photon) over the interlacing roots in $`I`$, giving value zero to an empty window, and take disorder expectation. I show that its limit is

```math
b^{-1}\int_I \rho(x) P(\alpha(x))\,dx,\qquad
 P(a)=1-\int_{\mathbb R} \frac{e^{-2u^2}B(u)}{B(u)^2+a^2u^2}\,du .
```

The symmetric principal value defining $`h`$ exists almost everywhere by the classical almost-everywhere principal value theorem for the Hilbert transform of an integrable function. Equivalently the proof uses only Lebesgue points with this principal value. Shrinking the interval after the limit gives the stated result by differentiation of integrals. For a bounded density locally continuously differentiable near an interior point of positive density, the same answer holds directly for intervals shrinking to it with $`Nb\to\infty`$.

By interlacing, the root count differs from the bare count by at most two. The latter is binomial. Replacing the random divisor by $`Nb`$ costs at most $`\sqrt{Nb}/(Nb)+2/(Nb)`$ in mean, since the IPR is at most one. Adding both exterior roots costs at most $`2/(Nb)`$ and dropping the photon contribution costs at most $`1/(Nb)`$ by completeness. It therefore suffices to compute the expected sum of the fourth powers on emitter one, divided by $`b`$, using exchangeability.

## 2. Integrating through each gap exactly

Put $`\beta=g^2/N`$ and keep all energies but the first fixed. With $`x`$ a trial energy, define

```math
F=x-\beta\sum_{j=2}^N (x-w_j)^{-1},\qquad
 w(x)=x-\beta/F,\qquad
 v(x)=\frac{F^2}{F^2+\beta+\beta^2\sum_{j=2}^N(x-w_j)^{-2}} .
```

The secular equation at a root gives $`w_1=w(x)`$. Also $`w'(x)=1/v(x)`$, and $`v(x)`$ is the squared amplitude on emitter one, either by normalization or Hellmann–Feynman. The apparent poles of $`F`$ are removable in $`1/F`$. Between successive zeros of $`F`$, including the exterior intervals, $`w`$ increases from minus to plus infinity. This follows from $`F'>0`$ and its simple poles. Coincidences at isolated endpoints have measure zero.

The change of variables in the root sum thus gives the exact tagged fourth-power measure

```math
T_N(\rho)(x)\,dx=\mathbb E_{2:N}[\rho(w(x))v(x)]\,dx .
```

One power cancels against the Jacobian. With the other $`N-1`$ energies still drawn from $`\rho`$, replacing the tag density by any integrable $`f`$ defines a linear contraction $`T_N`$ on $`L^1`$. Indeed the integral for $`|f|`$ is at most its norm since the sum of squared spectral weights is at most one.

## 3. Joint limiting law at a deterministic energy

At a Lebesgue point $`x`$ write $`r=\rho(x)>0`$. Define

```math
z_j=\frac1{Nr(x-w_j)},\quad
 X_N=\sum_{j=2}^N z_j-h(x)/r,\quad Y_N=\sum_{j=2}^N z_j^2 .
```

Their joint Fourier–Laplace transform converges, for $`t\in\mathbb R,s\ge0`$, to

```math
\Phi(t,s)=\exp\!\int_{\mathbb R}
 (e^{itz-sz^2}-1-it z\,{\bf1}_{|z|\le1})\,\frac{dz}{z^2}.
```

Here are details for singular and irregular densities. Multiply the one-site expectation of the compensated expression by $`N`$ and set $`y=Nr(x-w)`$, so the kernel is that expression at $`z=1/y`$ times $`\rho(x-y/(Nr))/r`$. The expression is bounded by $`C\min(1,|y|^{-2})`$. On compact intervals use the Lebesgue point property. For the tails, the centered averages of $`\rho`$ at this point are bounded at all radii, so dyadic annuli beyond $`R`$ cost $`O(1/R)`$ uniformly. The omitted linear part times $`N`$ is $`it/r`$ times the truncated principal value outside radius $`1/(Nr)`$. Taking the $`(N-1)`$st power and centering proves the formula. The same argument works with imaginary $`s`$ and gives a continuous joint characteristic function at zero by dominated convergence. Hence there is joint weak convergence to $`(X,Y)`$.

At $`s=0`$ the transform is $`e^{-\pi|t|}`$, so $`X`$ has a continuous law. At $`t=0`$ it is $`e^{-2\sqrt{\pi s}}`$, so $`Y>0`$ almost surely. For $`s>0`$ one obtains

```math
\Phi(t,s)=\exp\{-2\sqrt{\pi s}\,e^{-t^2/(4s)}-\pi t\,\mathrm{erf}(t/(2\sqrt s))\}
```

by integrating the Gaussian transform twice in $`t`$ using evenness and the value at zero (itself by integration by parts).

Now $`F=g^2r(\alpha-X_N)`$, so $`w(x)\to x`$ in probability and

```math
v(x)\ \Longrightarrow\ \frac{(\alpha-X)^2}{(\alpha-X)^2+Y}.
```

For continuous compactly supported tag density $`f`$ this proves pointwise convergence of $`T_N f`$ to $`f(x)`$ times the expectation of this ratio wherever $`r>0`$ and the above conditions hold.

For clarity about unoccupied sets, the contribution from $`r=0`$ can also be controlled without any principal value there. The measures $`T_N\rho\,dx`$ are dominated by the mean tagged spectral measure using the first power of the weight. That probability measure converges weakly to $`\rho\,dx`$ since its second moment about $`w_1`$, conditional on the sample, is exactly $`\beta`$. To handle a possibly dense zero set, an even simpler argument is to approximate $`\rho`$ in $`L^1`$ by continuous compactly supported $`f`$. The contraction bounds the integrated replacement error by $`\|\rho-f\|_1`$, while $`|T_N f|\le\|f\|_\infty`$. At Lebesgue points with $`r=0`$, using $`z=1/[N(x-w)]`$ instead gives convergence of the uncompensated first sum to $`h(x)`$ in probability, and hence $`w(x)\to x`$ if $`x\ne g^2 h(x)`$.

One can bypass the last exceptional set entirely. For every bounded interval and every continuous nonnegative $`f`$, the first-power tagged spectral measures with tag density $`f`$ converge weakly to $`f\,dx`$ by the same second-moment bound. They have densities $`\mathbb E f(w(x))\le\|f\|_\infty`$ by the Jacobian identity. Thus convergence of their integrals extends to every fixed measurable subset of the interval by approximation of its indicator in $`L^1(dx)`$. On the zero set the integral of $`T_N f`$ is therefore at most $`\int_{\rho=0} f`$ in the limit, at most $`\|f-\rho\|_1`$. On the occupied set use bounded convergence. Sending the approximation error to zero proves the interval statement.

For the simultaneous limit, the joint-law proof applies along every sequence $`x_N\to e`$ at a locally smooth bulk point. Tail estimates are uniform there, and the truncated Hilbert transform converges to $`h(e)`$ by local subtraction of the constant term and dominated convergence away from the point. Boundedness and local continuity of the density now give $`T_N\rho(x_N)\to \rho(e)P(\alpha(e))`$, sufficient for any such windows.

## 4. Evaluating the expectation

Represent the complementary ratio $`Y/((a-X)^2+Y)`$ by integrating $`Y e^{-sY-s(a-X)^2}`$ over $`s>0`$. Fourier inversion of the Gaussian inserts
$`e^{-t^2/(4s)+ita}/(2\sqrt{\pi s})`$ and the remaining expectation is $`-\partial_s\Phi(-t,s)=\sqrt{\pi/s}\,e^{-t^2/(4s)}\Phi(t,s)`$. Interchanging expectation and integrals is legitimate because integrating the absolute Gaussian Fourier kernel in $`t`$ gives one and $`\int_0^\infty\mathbb E[Y e^{-sY}]ds=1`$. Substitute $`s=z^2`$, $`t=2zu`$. The result is

```math
1-P(a)=2\int_{\mathbb R} e^{-2u^2}\int_0^\infty e^{-2z B(u)}\cos(2zua)\,dz\,du.
```

This gives the stated integral. Its monotonicity and limit follow immediately. In fact $`|a|(1-P(a))\to\pi`$ by rescaling $`u`$ by $`1/|a|`$, using $`B\ge\sqrt\pi`$ and boundedness of $`B(u)e^{-2u^2}`$ for domination. For a centered box of width $`W`$,

```math
\alpha(e)=We/g^2-\log((W/2+e)/(W/2-e)).
```

Thus the small-coupling limit is one away from the center, but exactly at the center the limiting IPR remains $`P(0)`$.

## Numerical check

The script compares two quadrature resolutions. Separately it solves finite interlacing equations by bisection, normalizes each exact-form eigenvector including its photon, and prints the sample average beside the prediction averaged at the sampled energies. It uses eight draws at each coupling and retains only gaps inside the displayed bulk interval. The small sample and finite size allow visible deviations.

## Context and sources

Dubail et al. derive a locally regular-spacing expression and report a discrepancy for independent levels. I integrate out one diagonal entry before taking the limit. This retains the joint fluctuations of both the self-energy and its slope and eliminates any need to condition a Poisson process on a specified secular root. I found no earlier Commons submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11735) · [arXiv 2105.08444](https://arxiv.org/abs/2105.08444)
