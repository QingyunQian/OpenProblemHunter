# Parity-resolved overlaps in a block-diagonal two-sheet quench model

Partial application of spherical dynamics to two sheets. Even and odd sectors share only the saturation norm. The model has no local intersheet frustration and does not establish whether the frustrated layered system is glassy.

The standard edge aging law $`(2\sqrt r/(1+r))^\eta`$ and eventual locking at fixed size are prior results. Here a signed sheet-swap overlap separates the two parity contributions and diagnoses cancellation. A fixed gap changes the selection time from a size power to a logarithm. Different one-sheet eigenbases do not create intersheet frustration in this block-diagonal model.

## Projection and observable

Consider two mirror sheets. Expand the density deviations from their smooth envelopes in orthonormal real standing-wave profiles. An even cavity mode sees a sum of the two overlaps and an odd one sees a difference. Eliminating a linear, rapidly relaxing mode with attractive real susceptibility adds a negative square of this combination to the quadratic energy. Thus the two parity kernels can be diagonalized separately, even with different in-plane eigenbases. Mixed signs of intersheet alignment enter through the difference of the kernels. For example, in the even channel favor $`(1,0)`$ in a two-profile block and in the odd channel favor $`(1,1)/\sqrt2`$. Their projectors do not commute on one sheet.

Let $`x_\ell`$ collect the normalized parity amplitudes. Take the dissipative near-threshold equation

```math
\dot x_\ell=[a-E_\ell-b\|x\|^2/M]x_\ell,\quad E_\ell\ge0,\quad a,b>0.
```

Here $`M`$ counts profiles including parity. This retains a common saturation from global depletion. It follows from gradient flow with a positive quartic depending on total density contrast. The lowest cost is zero. Profiles can be chosen oscillatory with zero mean, preserving number. Take equal small seeds with independent signs. Normalizing a measured density pattern by its contrast removes the common nonlinear factor exactly since $`x_\ell(t)=x_\ell(0)e^{-tE_\ell}F(t)`$ for the same positive $`F`$.

Denote $`K_\pm(u)=\sum_{\ell\in\pm} e^{-uE_\ell}`$ and $`K=K_++K_-`$. The cosine overlap, summed over both sheets, and the overlap with the sheets exchanged are

```math
C(t,s)=\frac{K(t+s)}{\sqrt{K(2t)K(2s)}},\qquad
C_{\rm swap}(t,s)=\frac{K_+(t+s)-K_-(t+s)}{\sqrt{K(2t)K(2s)}}.
```

The latter follows because exchange acts by the parity sign. A near-zero swapped signal can coexist with strong memory. Equal spectral weights in the two bands give an exact example. Unequal random seeds simply weight every summand by initial power. Independent powers with bounded relative variance concentrate whenever the effective mode number $`K(u)^2/K(2u)`$ diverges, by direct variance estimation.

## Aging test and noncommuting limits

If the limiting integrated density per mode is $`A E^\eta(1+o(1))`$ at the lower edge with $`\eta>0`$, integrating by parts and rescaling gives $`K(u)/M\sim A\Gamma(1+\eta)u^{-\eta}`$ in the thermodynamic limit followed by large $`u`$. The claimed aging law follows. At fixed lag $`C`$ tends to one, whereas at any fixed ratio greater than one it stays below one. At $`t\gg s`$ the decay is a power. For unequal parity exponents the smaller wins in both formulas. For equal ones, $`C_{\rm swap}/C`$ approaches the relative edge-weight difference. An isolated quadratic minimum in a two-dimensional mode plane gives $`\eta=1`$, and a smooth line of minima with quadratic normal dispersion gives $`1/2`$ by counting tubular volume.

Take the explicit sequence $`E_j=(j/M)^{1/\eta}`$ starting at $`j=0`$. The integral estimate has absolute error at most one in the sum by monotonicity. Thus aging holds jointly for $`1\ll s\ll M^{1/\eta}`$ at fixed ratio. At $`s=c M^{1/\eta}`$ the crossover is the same ratio of sums with $`K(v M^{1/\eta})`$ replaced by $`\sum_{j\ge0}e^{-v j^{1/\eta}}`$ by dominated convergence. At larger times only the leading pattern survives. By contrast, raise all $`j>0`$ costs by a constant gap $`g`$. The competing norm squared is now asymptotic to $`e^{-2gs}M\Gamma(1+\eta)(2s)^{-\eta}`$ near locking. Unit competition occurs at

```math
2gs=\log M-\eta\log\log M+O(1).
```

A transient loss of overlap can be deeper in the gapped case, even though it locks far sooner. A fixed-time size extrapolation alone misses this distinction.

## What to measure

Reconstruct both sums from the two images, vary area and waiting time together, and test collapse at several ratios before and through locking. Separately estimate the linear growth rates from the early quench. The check uses $`\eta=3/2`$ as a noninteger edge example. At $`M=16384`$ and $`s=48,t=144`$, it gives approximately 0.801 without a gap and 0.619 with gap 0.01. Both return close to one at sufficiently long finite-size holds.

For distinct costs the energy has just two stable ordered minima (opposite signs of the leading mode). Every stationary pattern on a higher mode has a downhill direction toward the leading one. Thus even persistent thermodynamic aging in this example does not require a complex metastable landscape. Disagreement with the spectral test motivates including local nonlinear competition and noise before identifying glassy freezing.

## Which parity information is identifiable

A noncommuting pair of kernels on a single sheet becomes two separate diagonal blocks on the even and odd spaces. The two minimizing profiles can each attain their own minimum quadratic cost at prescribed block norms. Only the global norm is shared. There are no local constraints creating frustrated inter-sheet choices, grain boundaries or discommensurations of the type discussed in [Sec. XII of arXiv:1007.0922](https://arxiv.org/abs/1007.0922).

For $`C>0`$ the positively weighted fraction of the even overlap at the summed time is $`w_+=(1+C_{\rm swap}/C)/2`$. If both measured overlaps have absolute errors at most $`e<C`$, then $`|\widehat w_+-w_+|\le e/(C-e)`$ by subtraction and $`|C_{\rm swap}|\le C`$. In particular, vanishing swapped overlap with large total overlap diagnoses comparable weights, while when both are small the same inference is unstable. This layer-resolved statement does not require a glass interpretation.

## Context and sources

[Fyodorov, Perret and Schehr, Eqs. (43)–(47)](https://arxiv.org/abs/1507.08520) give the spectral two-time overlap, the crossover at size to the two-thirds power for $`\eta=3/2`$ and ultimate approach to unity. [Bray, Eq. (85) at zero separation](https://arxiv.org/abs/cond-mat/9501089) gives the same aging law at $`\eta=d/2`$ and [Cugliandolo and Dean, Eq. (III.25)](https://arxiv.org/abs/cond-mat/9502075) at $`\eta=3/2`$. These formulas are rederived as background.

The geometry is motivated by arXiv:1007.0922 and cavity frustration by arXiv:1108.1400. The spherical-model overlap law is known. The application here tracks swapped sheets, finite-size outliers and parity cancellation. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4485) · [arXiv 1007.0922](https://arxiv.org/abs/1007.0922) · [arXiv 1108.1400](https://arxiv.org/abs/1108.1400) · [arXiv cond-mat/9502075](https://arxiv.org/abs/cond-mat/9502075)
