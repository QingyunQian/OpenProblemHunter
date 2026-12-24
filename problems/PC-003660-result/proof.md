# A three-mode tiger qubit violates the constellation exponent for a single number operator

Disprove the proposed squared-matrix-element decay for unbalanced constraints, with an exact exponential rate.

For $`H=(4,4,-1)`$ at zero syndrome I obtain $`d_Z=4`$ but the squared transition for $`a_1^\dagger a_1`$ has rate $`10/128^{1/5}<4`$ in $`\alpha^2`$. The numerator collapses to one Fock shell.

## An infinite-support logical qubit

More generally take integer $`m\ge1`$, $`H=(m,m,-1)`$, $`\Delta=0`$, and the two rows of $`G`$ equal to $`(2,0,2m)`$ and $`(0,1,m)`$. Then $`HG^\top=0`$ and $`H\mathbf1=2m-1`$. The allowed occupations are $`(a,b,m(a+b))`$. Modulo the jump lattice there are two classes indexed by parity of $`a`$. Use stabilizer eigenvalues $`\alpha^{2+2m}`$ and $`\alpha^{1+m}`$, respectively, with $`\alpha>0`$.

Indeed the unnormalized projected vectors at amplitudes $`(\pm\alpha,\alpha,\alpha)`$ have coefficients

```math
\frac{(\pm1)^a\alpha^{(m+1)(a+b)}}{\sqrt{a!b![m(a+b)]!}}.
```

They are independent, normalizable, and satisfy both jump equations. Conversely division of any solution's coefficients by the positive ones makes them constant under forward steps of two in $`a`$ and one in $`b`$. Hence these two states span the entire code, with no extra dark sectors.

Modulo a constraint rotation the relative phases are $`(\pi+mt,mt,-t)`$. The first two squared chord lengths add to four for every $`t`$, the last has minimum zero at $`t=0`$. There is only one pair of distinct labels, so $`d_Z=4`$.

## Exact cancellation

Write $`u=\alpha^2`$. Both squared normalizations, omitting the common coherent prefactor, equal

```math
Z=\sum_{j\ge0}\frac{(2u^{m+1})^j}{j!(mj)!}.
```

The signed overlap numerator is one by binomial cancellation. More importantly the number operator inserts $`a`$ in the signed sum. The derivative of $`(1+x)^j`$ times $`x`$ at $`-1`$ vanishes except at $`j=1`$, where it equals $`-1`$. Thus for the normalized projections

```math
|\langle +|a_1^\dagger a_1|-\rangle|^2=\frac{u^{2(m+1)}}{(m!)^2 Z^2}.
```

This does not rely on using the identity as the error. Even orthogonalizing the second state against the first subtracts $`Z^{-1}\langle +|n_1|+\rangle`$ from an already negative amplitude before rescaling, so it cannot restore the proposed upper bound.

## Rate without oscillatory asymptotics

Set $`c=(2/m^m)^{1/(m+1)}`$. For independent Poisson variables $`J,K`$ with means $`cu,mcu`$ the probability that $`K=mJ`$ equals $`e^{-(m+1)cu} Z`$ by direct substitution. It is at most one and at least a constant times $`1/u`$ for large $`u`$, by keeping just $`J=\lfloor cu\rfloor`$, $`K=m\lfloor cu\rfloor`$ and using Stirling at bounded distance from both means. Consequently

```math
\lim_{u\to\infty}-u^{-1}\log|\langle +|n_1|-\rangle|^2=2(m+1)c.
```

For $`m=4`$ the strict comparison follows from $`2\cdot 5^5<2^5 4^4`$. No fixed polynomial can absorb the exponential deficit. Physically, imposing the unbalanced occupation ratio makes the conditioning exponentially rare, which is exactly the normalization effect lost by a comparison of ambient phase constellations alone.

## Context and sources

This uses the projected coherent states and distance of 2411.09668. The construction pairs opposite logical signs on two modes with equal constraint coefficients, and tilts the remaining positive normalization sum. It tests specifically the extension to nonzero row sum on the problem card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3660) · [arXiv 2411.09668](https://arxiv.org/abs/2411.09668)
