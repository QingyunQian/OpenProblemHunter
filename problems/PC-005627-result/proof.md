# Sharp exponential locality and a full detector dual for infinite-order planons

Exhaustion-independent pairing of finite excitations with infinite transverse strings, with a converse for subexponential strings and a detector quotient for gapped finite-range Chern–Simons matrices.

Exponential decay in circle distance is necessary and sufficient if every string of subexponential integer multiplicity is admitted. For a gapped Laurent K matrix these strings modulo K strings give all characters of the finite-support fusion group. In fact each detector class has a bounded representative. The phase tail admits an explicit geometric error estimate.

## 1. The threshold

Write $`\|z\|_{\mathbb T}`$ for distance from an integer for a phase in $`\mathbb T=\mathbb R/\mathbb Z`$. For any finite set of seeds $`e_a`$ allow strings of integers $`n_{a,j}`$ such that for every $`\epsilon>0`$ some $`C_\epsilon`$ bounds their absolute values by $`C_\epsilon e^{\epsilon |j|}`$. Use the net of all finite subsets of the index set. For fixed $`x`$ define

```math
B(x,n)=\sum_{a,j} n_{a,j}\,b(x,t^j e_a)\quad\bmod 1.
```

Suppose for each pair $`x,e_a`$ the phase norm is bounded by $`C e^{-\kappa |j|}`$ for some positive $`\kappa`$. Use the minimum exponent and maximum constant on the finite alphabet. Lifting each phase by its shortest representative gives an absolutely summable series. Omitting any subset beyond distance $`R`$ costs at most

```math
\frac{2\,\#\{a\}\, C C_\epsilon e^{-(\kappa-\epsilon)(R+1)}}{1-e^{-(\kappa-\epsilon)}}\qquad (0<\epsilon<\kappa).
```

There is no choice of lift in the limit of the finite circle sums. Additivity in both variables and translation covariance follow by passage to the limit. Changing seeds by finite Laurent combinations preserves admissibility. A finite Laurent relation multiplied by any admissible sequence gives zero pairing, by finite reindexing of absolutely summable phase series. Thus one may quotient by these translated relations or by the full detector kernel.

Conversely, convergence for every such string forces the individual phases to go to zero by using the all-ones string. If no positive exponential rate works, choose increasing absolute distances $`|j_k|\ge k`$ with phase distances $`\delta_k>e^{-|j_k|/k}`$. At those indices take the nearest integer to $`1/(2\delta_k)`$ and elsewhere zero. This is subexponential, but the resulting individual terms approach distance $`1/2`$ from zero. This contradicts convergence. For just bounded strings the sharp condition is instead absolute summability of phase distances. If that sum diverges after the individual terms tend to zero, choose signs giving positive shortest lifts. Arbitrarily late finite blocks have sum between $`1/4`$ and $`1/3`$, violating the Cauchy criterion.

## 2. Gapped infinite-component theories

Let $`K`$ be a finite Laurent matrix over the integers with $`K(t^{-1})^T=K(t)`$ and determinant nonzero on the unit circle. Let $`F`$ be the finite-support integer sequences with the appropriate finite number of components per layer, and $`D`$ the subexponential ones. The finite fusion group in the sense of finite configurations is $`S=F/KF`$, which can be infinite. Use the conventional mutual statistics $`x^T K^{-1} y\bmod 1`$ for finite representatives.

There is an annulus about the unit circle free of determinant zeros. Cauchy integration on two circles in the annulus gives an exponentially decreasing Laurent kernel $`G`$ for $`K^{-1}`$. Convolution with $`G`$ preserves real subexponential sequences by the bound in Section 1 applied with any sufficiently small exponent. Since $`K`$ has finite range, $`KG=GK=I`$ there. Define

```math
D/KD \longrightarrow \operatorname{Hom}(S,\mathbb T),
 \qquad [n]\longmapsto([x]\mapsto x^T Gn\bmod1).
```

Changing $`x`$ by $`Kf`$ adds $`f^Tn`$, and changing $`n`$ by $`Km`$ adds $`x^Tm`$, both integral. A zero character means $`Gn`$ is componentwise integral by testing coordinate vectors. It is subexponential, proving injectivity. For surjectivity lift the values of any character on the coordinate generators to a real sequence $`u`$ in $`[-1/2,1/2]`$. Its vanishing on the relations means $`Ku`$ is integer valued by the transpose symmetry. This bounded string represents the character since $`GKu=u`$. Moreover two bounded representatives of one character differ by $`K`$ of a bounded integer sequence, by the same inverse argument. This proves the group isomorphism without invoking a completion that would identify every string with a limit of arbitrary moving relations.

## 3. An irrational example and the role of growth

For the tridiagonal $`K=3+t+t^{-1}`$ let $`z=(-3+\sqrt5)/2`$. The kernel is

```math
G_j=z^{|j|}/\sqrt5.
```

Indeed $`z^2+3z+1=0`$ and $`3+2z=\sqrt5`$. Thus the phase between single layers at separation $`j`$ agrees with Eq. (8) of Ma et al. This is irrational for each fixed separation (its algebraic conjugate is different), with exact exponential rate $`-\log|z|`$. For the all-ones detector the value on layer zero is $`1/5`$ by summing the geometric series. A one-sided string with multiplicities growing like $`|z|^{-j}`$ need not work, since even the terms can fail to vanish. This also illustrates why unrestricted formal Laurent series do not by themselves define detectors.

## Context and sources

Remark 4.42 of Wickenden et al. motivates the locality condition. Ma et al. give the irrational inverse matrix in their Eq. (8). I recover that kernel and extend the pairing to arbitrary exhaustions and the full character group. I found no earlier Commons submission on this question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5627) · [arXiv 2506.21773](https://arxiv.org/abs/2506.21773) · [arXiv 2610.40596](https://arxiv.org/abs/2610.40596) · [arXiv 2010.08917](https://arxiv.org/abs/2010.08917)
