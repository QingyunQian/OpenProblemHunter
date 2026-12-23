# A noncentral saddle in quantum exclusion and its sharp lattice correction

Partial answer to [PC-90307](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943), proposed by Qingyun Qian. [Zhang and Cui, #3076](https://github.com/OpenRSI-Foundation/physics-commons/issues/3076) obtained equality at the global determinant ceiling under flag coverage. We use their coherent measurement and geometric-mean comparison ([proof](https://github.com/DelicateNorman/pc-90307/blob/804a54c8777f67c40b4f73128acec5220d66581d/submission/proof.md), §§2, 5 and 7). We obtain an exact exponent **strictly below** that ceiling, a sharp polynomial correction and a strict gap from the regularized measured rate, including for irreducible tuples.

## Statement

With $`0<a,b<1`$, $`0<r<3/5`$, the four unit tetrahedral vertices $`v_i`$ and Pauli vector $\sigma$, take five qutrit states

$$
 \rho_i=a(I+r v_i\cdot\sigma)/2\oplus (1-a)\quad(1\le i\le4),\qquad
 \rho_5=b I_2/2\oplus (1-b).
$$

Define

$$
 w=\sqrt{1-r^2},\quad A=aw,\quad B=1-a,\quad C=b,\quad D=1-b,\qquad
 Z=\min_{0\le s\le1}(A^s C^{1-s}+B^s D^{1-s}).
$$

Assume $`A<C,\ B>D`$ and that the unique minimizer $s$ is interior. Write

$$
 t=A^s C^{1-s}/Z,\quad t\log(C/A)=(1-t)\log(B/D),\quad h=(C/2)^t D^{1-t}.
$$

One may append any finite number of qutrit states of least eigenvalue strictly above $h$, retaining distinct inputs. With $m$ total labels and uniform prior,

$$
 m\varepsilon_n = n^{-2}Z^n(\Phi(nt)+o(1)),\qquad 0<\inf\Phi\le\sup\Phi<\infty.
$$

In particular the exponent is $-\log Z$, with a single scalar optimization. Comparing costs gives the same exponent for every fixed positive prior.

Take $a=1/4,\ b=3/4,\ r=7/25$. Then $w=24/25$, $`t=\log(3)/\log(75/8)<1/2`$ and inversion of the tilt gives $s=0.50718174\ldots$ (the derivatives at zero and one have opposite signs). Thus $`h<\sqrt{(3/8)(1/4)}<8/25`$. Append

$$
\rho_6=I_3/3+(|1\rangle\langle3|+|3\rangle\langle1|)/75.
$$

Its least eigenvalue is $8/25$. Commuting with all differences among the first four states forces a scalar on the qubit and zero off-block entries. Commuting also with the sixth forces the last scalar to agree. This irreducible example gives exponent $0.15402674\ldots$ while the global ceiling $`-\log(3\min_i(\det\rho_i)^{1/3})`$ is about $0.410791$ (the first four minimize the determinant). Thus the flag coverage theorem cannot give equality here.

## Sector reduction

For the first five labels use summed costs before dividing by the number of labels. Measurement of qubit versus scalar on each copy preserves the states. Let $l$ count qubit positions. On these the two-row Schur decomposition with row difference $k=l,l-2,\ldots\ge0$ gives spin dimension $k+1$ and multiplicity

$$
f_{lk}=\binom{l}{(l-k)/2}\frac{2(k+1)}{l+k+2}.
$$

Indeed the representation is the degree-$`k`$ symmetric power times determinant to power $`(l-k)/2`$, with multiplicity the difference of consecutive binomial coefficients. Define $`T_i=(I+r v_i\cdot\sigma)/w`$ and let $`e_k(u,v)`$ denote the minimum summed error for four spin operators $`u\,\mathrm{Sym}^k(T_i)`$ and one $v I$. It is homogeneous of degree one. Since $`\det T_i=1`$, the contribution from $l,k$ equals

$$
 \binom nl f_{lk}2^{-l} e_k(A^lB^{n-l},C^lD^{n-l}).
$$

Summing is exact since the operators are block diagonal and any compressed POVM is feasible on its block.

For $`q=(1-r/3)/w<1`$,

$$
 0<e_k(u,v)\le(k+1)\min(u q^k,v)\qquad (u,v>0).
$$

One choice always names label five. The other uses the coherent POVM $`(k+1)|z^{\otimes k}\rangle\langle z^{\otimes k}|\,d\mu(z)`$ for Haar qubit $z$, normalized by irreducibility and trace. Every Bloch direction has dot product at most $-1/3$ with some tetrahedral vertex by the centered inscribed ball. Name that label. Strict positivity follows by the least eigenvalues.

## Localization

Write $`j=l-nt,\ \alpha=AD/(BC)<1`$. The ratio of the two arguments is $\alpha^j$ by the equation for $t$. Factoring out their weighted geometric mean gives, after division by $Z^n$, the exact sum

$$
 \sum_l {\rm Bin}_{n,t}(l)\sum_{k\equiv l\ (2),\,0\le k\le l}
 2^{-l} f_{lk}\ e_k(\alpha^{(1-s)j},\alpha^{-sj}),
$$

where $`\mathrm{Bin}_{n,t}`$ is the binomial mass function. Take the geometric mean of the two cost bounds with weight on the first of $s+\epsilon$ for $j\ge0$ and $s-\epsilon$ otherwise, where $`0<\epsilon<\min(s,1-s)`$. The resulting spin bound is at most

$$
 (k+1)q^{(s-\epsilon)k}\alpha^{\epsilon |j|}.
$$

Stirling's formula gives $`2^{-l}f_{lk}\le K(k+1)(l+1)^{-3/2}`$ and $`\mathrm{Bin}_{n,t}(l)\le K(n+1)^{-1/2}`$. Even after multiplication by $n^2$ the terms with $l\ge nt/2$ have a summable envelope in $k$ and $l-\lfloor nt\rfloor$. The other terms are exponentially small in aggregate by the $j$ bound.

For bounded $j,k$, uniformly on the moving lattice, Stirling's formula gives

$$
 n^2\mathrm{Bin}_{n,t}(l)2^{-l} f_{lk}
 =\frac{2(k+1)}{\pi t^2\sqrt{1-t}}+o(1)
$$

for matching parity. Hence

$$
 \Phi(x)=\frac2{\pi t^2\sqrt{1-t}}
 \sum_{l\in\mathbb Z}\ \sum_{k\ge0,\ k\equiv l\ (2)}
 (k+1)e_k(\alpha^{(1-s)(l-x)},\alpha^{-s(l-x)}).
$$

Uniform truncation proves the asserted asymptotic. This function has period two by reindexing. It is bounded above by the summable estimate and bounded below by choosing the nearest even $l$ and $k=0$. Only the prefactor uses spin programs of increasing size.

Additional labels preserve the upper estimate by assigning them zero effects. For the lower estimate replace each added tensor power by its least eigenvalue times identity **before** compressing any POVM. This decreases the operators globally and eliminates off-block coherences. Keep only $`|l-nt|\le J`$ for fixed $J$. On those subspaces the fifth tensor power has scalar value $`(C/2)^lD^{n-l}=O_J(h^n)`$, hence eventually lies below every replacement. Any new outcome can therefore be reassigned to label five on retained blocks without increasing cost. Drop the other nonnegative terms and let $J$ increase by uniform tail control. This proves the same coefficient for the enlarged ensemble.

## Strict measured gap

For weights $`p_i`$ let $`F=\operatorname{tr}\exp\sum_i p_i\log\rho_i`$. By [#3076, Eq. (11) and rigidity (13)](https://github.com/DelicateNorman/pc-90307/blob/804a54c8777f67c40b4f73128acec5220d66581d/submission/proof.md) the regularized measured Chernoff rate is at most minus the log of the minimum over $p$ of the maximum of $F$ and all pair-merged versions. A merge replaces equal portions of two weights by twice that portion on their matrix geometric mean, using the smaller weight as portion.

Take $`\tau=(t/2)I_2\oplus(1-t)`$. For each of the first five labels $`\operatorname{tr}\tau\log\rho_i=\log h`$, whereas any appended label gives a strict increase. The Gibbs variational inequality gives

$$
 \log F\ge S(\tau)+\sum_i p_i\operatorname{tr}\tau\log\rho_i\ge S(\tau)+\log h=\log Z .
$$

Equality forces zero weight on appended labels and the weighted logarithm to equal $`\log\tau+(\log Z)I`$. Vanishing of its qubit traceless part forces the four tetrahedral weights equal. The qubit scalar then fixes their sum to $s$ by $`A<C`$. At these weights merge labels one and two. The tested trace against $\tau$ stays fixed since in each block the determinant of the geometric mean is the scalar geometric mean of the determinants. The log operator changes by merge rigidity because the two states do not commute. Its tested trace did not change, so the change cannot be scalar. The Gibbs inequality is now strict. Compactness and continuity give a uniform gap above $Z$ for the maximum. This proves the measured-rate separation.

## Checks and scope

Run **python3 -IB check.py**. The script verifies exact dimension sums and computes finite spin bounds up to 1,024 copies. Its lower estimate uses only the smallest spin in each type and the scalar bound on the appended state. Its upper estimate uses the coherent measurement or the fifth label. These loose finite checks do not estimate the limiting coefficient. The proof is analytic. Arbitrary full-rank tuples, including the high-radius tetrahedral benchmark, remain open here.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
