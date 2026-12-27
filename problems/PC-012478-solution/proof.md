# A mixing smooth horseshoe without an ergodic measure of maximal dimension

**Theorem.** There is a $`C^\infty`$ diffeomorphism of a compact five-manifold with a mixing, locally maximal, uniformly hyperbolic set $`J`$ such that

```math
\dim_H J=\sup_{\nu\ \mathrm{invariant}}\dim_H\nu
 =\sup_{\nu\ \mathrm{ergodic}}\dim_H\nu=2,
 \qquad \dim_H\nu<2\quad\text{for each ergodic }\nu .
```

Here $`\dim_H\nu`$ is the infimum of dimensions of full-measure Borel sets. Thus the answer is negative. The distinct contraction rates occur in the stable bundle. The example lies outside the average-conformal hypothesis in the positive theorem of Chen, Luo and Zhao.

We keep two independent streams of binary digits. Both futures and one past are recorded in ordinary base-four Cantor coordinates. The other past is recorded twice, once at a very fast contraction and once at the base-four rate with a smooth variable amplitude. On the uniform symbolic measure the amplitude vanishes most of the time. On each of a sequence of high-entropy subsystems the amplitude contains a tunable constant. Varying that constant gives the needed dimension lower estimate on that subsystem.

## 1. A smooth amplitude

Write $`\lambda=1/4`$, $`r=\lambda^8`$, and

```math
Z(b)=(1-\lambda)\sum_{i\ge0}\lambda^i b_i
```

for the future coordinate of a binary sequence. Its range is a Cantor set $`K`$ in $`[0,1]`$. Two futures first differing at index $`i`$ differ in coordinate by at least $`(1-2\lambda)\lambda^i`$. Let $`\sigma`$ be the left shift.

For each integer $`j\ge2`$ set $`M_j=j(j+5)`$. Let $`U_j`$ be the event that among indices $`0,\ldots,M_j-1`$ **some** residue class modulo $`j`$ consists entirely of zeros. Under fair independent digits,

```math
\mathbb P(U)\le\sum_{j\ge2} j\,2^{-j-5}<1/8,\qquad U=\bigcup_{j\ge2}U_j .
```

On the other hand, let $`K_j`$ in the two-sided shift consist of sequences which vanish on one whole residue class modulo $`j`$, with all phases allowed. Every shift of such a sequence has future in $`U_j`$.

Realize the indicator of $`U_j`$ on $`K`$ by a smooth function $`0\le h_j\le1`$ on the real line, locally constant near each point of $`K`$. Indeed length-$`M_j`$ cylinders lie in intervals of length $`\lambda^{M_j}`$ separated by at least twice that length. Put smooth plateaus on the selected intervals, extending less than half that length beyond either end. This gives $`\|h_j^{(p)}\|_\infty\le C_p\lambda^{-p M_j}`$ for every derivative order $`p`$.

Take $`\epsilon_j=2^{-M_j^2}`$ and parameters $`1\le u_j\le2`$. Put

```math
\psi(z)=\sum_{j\ge2}\epsilon_j u_j h_j(z).
```

The series converges smoothly, $`0\le\psi<1/4`$, and every positive-order derivative vanishes on $`K`$. In particular $`\psi(Z(b))=0`$ for futures outside $`U`$. On all shifts of $`K_j`$ the summand indexed by $`j`$ is precisely $`\epsilon_j u_j`$. The other summands remain present. We choose a single sequence of parameters in Section 4.

## 2. Smooth realization

For each $`s=r,\lambda`$ use a two-strip horseshoe on a sphere with affine formulas on neighborhoods of the two rectangles

```math
[(1-\lambda)i,(1-\lambda)i+\lambda]\times[0,1],
 \quad i=0,1.
```

In a planar chart the formulas on these rectangles are

```math
(z,y)\longmapsto
 \left(\frac{z-(1-\lambda)i}{\lambda},\;s y+(1-s)i\right).
```

The images are disjoint, with positive orientation on both branches. Here are details ensuring that no global extension assumption is required. Slightly enlarge the rectangles so the sources remain disjoint and the prescribed images remain disjoint. Shrink the sources about their centers by a common very small factor, transport the small rectangles by translations to the two target centers along disjoint-in-time collision-free motions, adjust their small shapes by the positive diagonal linear parts, and expand homothetically inside the enlarged targets. Center motions exist by moving first to two auxiliary positions, then to the targets, always avoiding the stationary center. Choose the shrinkage after fixing the finitely many paths. At each stage the moving affine velocities on the disjoint rectangles extend to smooth compactly supported time-dependent vector fields by cutoffs equal to one on slightly smaller rectangles. Their flows give the prescribed affine maps on neighborhoods of the original rectangles. Extend by the identity near infinity.

The maximal set trapped in both time directions in the two slightly enlarged open source rectangles is coded by the full binary shift. Indeed boundedness determines the future and past sums in the displayed affine recurrences, and all the coded points lie in the original rectangles. Use the product of the $`s=r`$ and $`s=\lambda`$ maps with streams $`a,b`$, respectively.

Add one circle coordinate $`X`$ of period 8. Use a smooth orientation-preserving circle diffeomorphism equal to $`X\mapsto\lambda X`$ on $`[-1,1]`$, followed by translation by $`a_0\psi(z_b)`$ on each base rectangle. Such a circle map is obtained by prescribing a positive periodic derivative equal to $`\lambda`$ on that interval with integral 8 per period, and fixing zero. The translation amount extends to a smooth function on the base product by cutoffs on the disjoint chart rectangles. The skew product is a smooth diffeomorphism on $`S^2\times S^2\times S^1`$.

Restrict the trapping neighborhood further by $`|X|<1`$. No wrapping occurs there. For $`Y_s(a)=(1-s)\sum_{l\ge1}s^{l-1}a_{-l}`$, the two-sided trapped set has coordinates

```math
\begin{aligned}
 & Z(a),\quad Y_r(a),\quad Z(b),\quad Y_\lambda(b),\\
 & X=\sum_{l\ge1}\lambda^{l-1}a_{-l}\psi(Z(\sigma^{-l}b)).
 \end{aligned} \tag{1}
```

Indeed the last recurrence has a unique bounded backward history over each coded orbit, and the sum has magnitude less than one. This describes $`J`$ and proves local maximality. The base coordinates give an injective coding, continuous with continuous inverse by compactness. The dynamics is conjugate to the mixing full shift on four symbols. On $`J`$ the derivative of the translation in the base variables vanishes by construction. The rates in the chart are exactly $`4, r, 4, \lambda, \lambda`$, giving the uniform splitting. We may use coordinate distances throughout, which are bi-Lipschitz comparable to Riemannian distance on this compact chart region.

## 3. Universal upper bound and strictness for each ergodic law

Fix both streams on $`[-k,k-1]`$. The image of that cylinder has diameter at most $`C\lambda^k`$. For (1), the tail $`l>k`$ costs $`O(\lambda^k)`$ and at $`1\le l\le k`$ the $`Z`$-arguments differ by at most $`\lambda^{k+l}`$. Use a Lipschitz constant for $`\psi`$ and sum the weighted differences. All other coordinates satisfy the estimate immediately. Thus $`4^{2k}`$ sets of this diameter cover $`J`$, proving $`\dim_H J\le2`$.

Consider an ergodic law on the four-symbol shift other than the fair Bernoulli law. Some fixed word of length $`m`$ has probability different from $`4^{-m}`$. By the ergodic theorem, on a full set its frequency in $`[-k,k-1]`$, counting only occurrences wholly inside, differs from $`4^{-m}`$ by a fixed positive amount for all sufficiently large $`k`$. There are at most $`C 4^{2k}e^{-ck}`$ such blocks for some $`c>0`$. Indeed under uniform counting split the starting positions by residue modulo $`m`$. Within each class the tests are independent, and at least one class must have a fixed deviation. Apply the binomial tail estimate and take the finite union. For each fixed threshold on “sufficiently large”, covering at arbitrarily large $`k`$ gives dimension strictly below 2 with the same gap. The countable union proves the strict upper bound for the law.

For the fair law, almost surely at most $`k/4`$ of the futures $`\sigma^{-l}b`$ for $`1\le l\le k`$ lie in $`U`$ for all large $`k`$, by the ergodic theorem. A separate covering argument is needed because the condition on a future can look arbitrarily far beyond the cylinder.

Fix the $`2k`$ digits of $`b`$ and complete them by zeros outside the block to get $`\widehat b`$. With $`L`$ a Lipschitz constant of $`\psi`$, retain the positions $`1\le l\le k`$ for which

```math
\psi(Z(\sigma^{-l}\widehat b))>L\lambda^{k+l}.
```

These positions are determined solely by the block. At each such position the actual amplitude is positive for **every** continuation. Thus a block admitting even one typical continuation satisfying the frequency bound has at most $`k/4`$ retained positions. At any other position the actual amplitude is at most $`2L\lambda^{k+l}`$ for every continuation.

Within this block, specify the next $`k`$ digits of $`a`$ starting at zero, the first $`\lceil k/8\rceil`$ past digits for $`Y_r`$, and the past $`a`$ digits at retained positions. The diameter remains $`O(\lambda^k)`$. The discarded terms in (1) have total magnitude $`O(\lambda^k)`$, and the retained terms have fixed digits with the same Lipschitz estimate as before. The number of sets is at most

```math
2^{2k+k+\lceil k/8\rceil+k/4}.
```

This exponent divided by $`2k`$ has limit strictly below 2. Using the same countable union over starting thresholds proves strictness also for the uniform law.

## 4. Approaching two in one fixed smooth system

For each $`j\ge2`$, let $`\nu_j`$ be the symbolic law given by independent fair $`a`$, independent uniform phase modulo $`j`$, and $`b`$ zero on that residue class with all remaining digits independent fair. It is invariant and ergodic. Conditional on the phase the $`j`$-th power of the shift is a Bernoulli block shift, and one shift cycles the phases. Write $`\mu_{j,u}`$ for its image under (1) using parameters $`u`$.

Give the parameters independent uniform laws on $`[1,2]`$. For two independent samples from $`\nu_j`$ let $`P,P'`$ denote their images with the **same** parameters. In maximum coordinate distance we claim

```math
\mathbb P\{\|P-P'\|_\infty\le \lambda^k\}
 \le C_j\,2^{-k(4-2/j)}. \tag{2}
```

The probability here includes the parameter average.

First the two samples must agree in $`a`$ at indices $`0,\ldots,k-1`$ and in $`b`$ at $`-k,\ldots,k-1`$, by the gap of the base-four coordinates. These requirements have probability at most

```math
2^{-k}\, 2^{-2k(1-1/j)+1}.
```

For the second factor one may fix the first sample and the phase of the second, which has at least $`2k(1-1/j)-1`$ independent free digits in the block. The past $`a`$ streams are still independent fair.

If those past streams first differ at index $`-l`$, the difference of their $`X`$ coordinates is affine in $`u_j`$ with slope of magnitude

```math
\epsilon_j\left|\sum_{i\ge1}\lambda^{i-1}(a_{-i}-a'_{-i})\right|
 \ge \epsilon_j\lambda^{l-1}
 \left(1-\frac{\lambda}{1-\lambda}\right).
```

This uses the identically active $`j`$-th cutoff on both entire orbits. The offset may depend arbitrarily on the two samples and the other parameters. For $`l\le k`$, integration in $`u_j`$ bounds the chance of an $`X`$ difference at most $`\lambda^k`$ by $`C_j\lambda^{k-l}`$. The first difference has probability $`2^{-l}`$ and agreement for $`k`$ digits has probability $`2^{-k}`$. The additional factor is therefore at most

```math
2^{-k}+C_j\sum_{l=1}^k 2^{-l}\lambda^{k-l}
 \le C'_j 2^{-k}.
```

This proves (2).

For $`0<s<2-1/j`$, summing (2) against $`\lambda^{-s(k+1)}`$ over $`k\ge0`$ gives finite expected $`s`$-energy of $`\mu_{j,u}`$, by decomposing into distance shells. The diagonal has probability zero. Finite energy gives Hausdorff dimension at least $`s`$ for any full-measure set. Indeed on a positive-mass subset the pointwise potential is bounded, yielding a ball mass bound by a constant times radius to power $`s`$ there, which suffices by coverings.

Choose one parameter sequence in the probability-one intersection for every $`j`$ and every rational $`s`$ in the indicated ranges. In this single system,

```math
\dim_H\mu_{j,u}\ge 2-1/j .
```

Together with Section 3 this proves the theorem. In fact the nonergodic mixture of these measures with any strictly positive probability weights has dimension 2, since each full-measure set for the mixture has full measure for every component. No assertion interchanging ergodic decomposition and Hausdorff dimension is needed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
