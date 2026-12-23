# A three-shape spectator EFT test and a subtracted conformal quartic bubble

## Revised result

Two derivative orders and a clock logarithm give a three-dimensional tree image. In the constant-quartic one-loop sector the coefficient of the nonlocal shape is constrained quadratically. This is forward EFT membership. It leaves the intrinsic boundary bootstrap open.

### Explicit finite image

Take $`X=a\phi`$ with a freely conformal scalar, amputate $`1/(2k_i)`$ and write $`K=\sum_i k_i`$, $`D=\sum_i k_i^2`$. Restrict the symmetric quartic vertex polynomial to

```math
\lambda+\ell\log(-\mu\eta)+c\,\eta^2 D ,
```

realized by $`X^4`$ with and without a preferred clock and the symmetrized $`X^3(-\nabla^2 X)`$ with indicated time factor. Normalize by the fourth functional derivative. The free late-time line is $`e^{-k|t|}`$ after rotation. Adding the conjugate branches cancels the imaginary part of the clock logarithm. Since $`\eta^2=-t^2`$ and $`\int_0^\infty e^{-Kt}\log(\mu t)dt=(\log(\mu/K)-\gamma_E)/K`$, the ordered basis is

```math
-2/K,\quad -2(\log(\mu/K)-\gamma_E)/K,\quad 4D/K^3 .
```

The first two separate on rescaling at fixed shape. At fixed $`K`$ the third separates by changing the length ratios inside the strict polygon inequalities. For example compare lengths $`(1,1,1,1)`$ and $`(1,1,1/2,3/2)`$ and double the first. This gives an invertible evaluation matrix. To test a candidate in the stated analytic class solve at those three points, then require the difference to vanish identically on an open connected domain. For candidate polynomials in $`D/K^2,\log K`$ after multiplication by $`K`$, equate coefficients on an open rectangle since these variables vary independently. Arbitrary analytic input would need an identity oracle. No arbitrary discrete sampling implies equality.

### Regulator and counterterm count in the loop example

Set $`\ell=c=0`$ **before** computing loops. Work only to order $`\lambda^2`$ in the connected four-point function, with the free two-point normalization fixed. Wick-order the constant quartic in the free vacuum: with $`C_\Lambda=\langle X^2\rangle_\Lambda`$ the replacement $`X^4-6C_\Lambda X^2+3C_\Lambda^2`$ includes the induced mass subtraction and a vacuum constant, despite the original quartic interaction. These fix the tadpole and disconnected vacuum normalization. Two vertices contributing four external fields then require exactly two lines between vertices. External self-energy corrections starting at order $`\lambda^2`$ would enter a connected quartic only at the next order. Use the glued equal-time contour for separated elementary field insertions. There is no external composite operator or time derivative. At a finite spectral cutoff $`C=q+q'<\Lambda`$ integration is ordinary and the two half lines give the single full-line integral below. Its large-$`C`$ kernel is $`4/(KC)+O(C^{-2})`$ uniformly on compact positive external-energy sets. Subtraction below leaves an integrable tail and requires exactly one independent quartic normalization. There is no additional endpoint divergence in this restricted calculation: opposite-side contributions already decay as $`C^{-2}`$. Conformal time translation of the endpoint does not change a constant rescaled interaction. The finite tree logarithm is integrable at zero. We do not remove the endpoint regulator for arbitrary clock-dependent quadratic terms such as $`\eta^{-2}\log^r(-\mu\eta)`$.

Write one-loop data as $`b`$ times the **sum** of the three unit-coupling finite channel shapes below plus $`d`$ times $`-2/K`$. These are independent by the scale logarithm. With tree coefficient $`a`$, membership requires and suffices that $`b=a^2`$ and real $`d`$ arbitrary. For instance $`(2,4,-1)`$ passes and $`(2,3,-1)`$ fails. In an explicitly given finite basis this needs only real polynomial equality. The bubble and its running are established, see [eqs. (66),(87),(97)](https://arxiv.org/abs/2312.13803) and [the evolution framework](https://arxiv.org/abs/2009.07874). The result here is the restricted image test and its verification. This fixed sector assumes no general counterterm closure for momentum interactions, composite endpoints or clock insertions in loops. It does not impose special conformal or adiabatic Ward identities, include spinning or massive exchanges and dynamical gravity, or claim an all-loop boundary classification.

## Restricted loop calculation

For a check take $`V=\lambda X^4/4!`$ in the time-independent rescaled theory, with the tadpole mass tuned away. Suppress $`\hbar`$ and amputate the factors $`1/(2k_i)`$. The tree answer is $`-2\lambda/K`$. For the bubble in the $`12|34`$ channel set $`A=k_1+k_2`$, $`B=k_3+k_4`$, $`K=A+B`$, $`P=|\mathbf k_1+\mathbf k_2|`$. Gluing the two half lines gives the full Euclidean kernel $`e^{-q|t-t'|}/(2q)`$ by Gaussian composition. Writing $`q'=|\mathbf q+\mathbf P|`$ and $`C=q+q'`$, split the two times according to equal or opposite signs. Their integral is

```math
 \int_{\mathbb R^2}dt\,dt'\,e^{-A|t|-B|t'|-C|t-t'|}
 =\frac{2}{K}\left(\frac1{A+C}+\frac1{B+C}\right)
  +\frac{2}{(A+C)(B+C)} .
```

In $`d^3q/[(2\pi)^3\,4qq']`$ change angle to $`q'`$ and integrate $`q`$ from $`(C-P)/2`$ to $`(C+P)/2`$. This leaves $`dC/(16\pi^2)`$ for $`C\ge P`$. Subtract $`(4/K)\int_0^\Lambda dC/(C+\mu)`$ inside the spectral result with the same upper cutoff. Its lower endpoint is zero so it is a local quartic shift. With symmetry factor $`1/2`$ the finite channel is

```math
 \frac{\lambda^2}{32\pi^2}
 \left[
 \frac2K\log\frac{\mu^2}{(A+P)(B+P)}
 +\frac{2}{B-A}\log\frac{B+P}{A+P}\right].
```

Add the two permutations and the independent finite local shift $`-2\delta\lambda/K`$. There are actual logarithmic thresholds, a total-energy pole and a removable divided difference at $`A=B`$ for generic $`A+P`$, where the second term tends to $`2/(A+P)`$. The three explicit scale derivatives cancel the scale derivative of the tree result for $`\mu\,d\lambda/d\mu=3\lambda^2/(16\pi^2)`$ in this scheme. [Independent quadrature](check.py) checks both time and spectral integrals including coincident sums.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
