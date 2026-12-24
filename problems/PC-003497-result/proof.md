# The central charge counts reliably inferable uniform labels in one critical ground state

A single-copy uniform-label inference game with arbitrary collective readout on an interval and a hidden label generated on its complement (partial result).

At fixed agreement and uniformity tolerances with sum below one, the maximum label alphabet is $`(\ell/a)^{c/3+o(1)}`$, so the number of reliably inferable shared label bits $`k=\log_2 M`$ grows as $`(c/3)\log_2(\ell/a)`$ (and collapses to $`O(1)`$ when readout is restricted to a fixed register). Note the scope: $`k=\log_2 M`$ counts inferable label bits growing logarithmically with $`\ell/a`$, and does **not** identify an independently defined fixed latent-parameter count $`k`$ in the sense of Eq. (3) of Ngampruetikorn, Nemenman, and Schwab ([arXiv:2309.13898](https://arxiv.org/abs/2309.13898)), where $`I\approx (k/2)\log_2 N`$.

## Inference task

A source supplies one pure chain ground state. A referee measures the complement of the interval to generate an unseen label J in an alphabet of size M. An observer gets the interval only and guesses J. Optimize both measurement designs in advance, with no communication or additional shared randomness. Allow private randomization. Require probability of error at most $`\delta`$ and total variation from the uniform label law at most $`\epsilon`$, where both are fixed positive and $`\epsilon+\delta<1`$. Count the maximum number of reliably inferable shared **label bits** by requiring $`M=2^k`$ and maximizing $`k`$. Importantly, this $`k=\log_2 M`$ is a growing bit count ($`(c/3)\log_2(\ell/a)`$) rather than a fixed finite number of continuous latent parameters $`k`$ entering Eq. (3) of [arXiv:2309.13898](https://arxiv.org/abs/2309.13898) ($`I(\mathbf{x}^A;\mathbf{x}^B) = \frac{k}{2}\log_2\frac{N_A N_B}{N} + O(N^0) \approx \frac{k}{2}\log_2 N`$). Finding an independently defined fixed latent-parameter count for a critical quantum ground state in that sense remains open. These are operational criteria with no entropy in the definition. Take the thermodynamic pure-state limit first, or use a purification of the interval marginal with full access to its purifying system.

## Spectral input

Let $`L=\ell/a`$, $`b=c/3`$ and sample an eigenvalue $`p_j`$ of the interval density matrix with probability $`p_j`$. Write $`Y=-\log p_j`$. Use the conformal interval law at fixed orders q in a neighborhood of one,

```math
\log\operatorname{tr}\rho^q=\frac{c}{6}(q^{-1}-q)\log L+o(\log L).
```

This applies for example to the critical XX chain with $`c=1`$. For fixed $`d>0`$,

```math
\Pr[Y>(b+d)\log L]\le L^{-t(b+d)}\operatorname{tr}\rho^{1-t},\qquad
\Pr[Y<(b-d)\log L]\le L^{t(b-d)}\operatorname{tr}\rho^{1+t}.
```

For sufficiently small fixed $`t>0`$ both powers have strictly negative coefficients since the linear term is $`-td`$ and the correction is $`O(t^2)`$. Thus the band between these thresholds carries mass $`1-o(1)`$. No interchange of differentiation with the scaling limit is needed.

## Achievability

Measure the Schmidt labels on the two sides. Their values agree exactly. Partition the typical labels into M bins by placing each next atom into a least-loaded bin. The largest and smallest typical loads differ by at most $`L^{-b+d}`$. Assign the exceptional atoms by any common rule. Total variation from uniform is bounded by $`M L^{-b+d}/2`$ plus the exceptional mass. Thus all powers of two below $`L^{b-2d}`$ are achievable for large L. This procedure gives many nearly independent fair bits in the joint total-variation sense.

## Converse

Let P project onto the band. It has rank at most $`L^{b+d}`$. Normalizing the projected pure state changes its trace distance by the square root of the discarded mass. Hence the error and uniformity costs change by $`o(1)`$ for **any** two POVMs. On the projected state let $`p_j'`$ be the new label probabilities, $`\rho_j`$ the conditional interval states and $`E_j`$ the guess POVM. Since $`\rho_j\le P`$,

```math
\sum_j p_j'\operatorname{tr}(E_j\rho_j)\le\epsilon+o(1)+M^{-1}\sum_j\operatorname{tr}(E_jP)\le\epsilon+o(1)+L^{b+d}/M.
```

The first inequality replaces the prior by uniform against scores in $`[0,1]`$. Agreement at least $`1-\delta-o(1)`$ therefore rules out exponent greater than $`b+d`$. Letting d tend to zero finishes the count.

For comparison, granting the observer access to only a fixed r spins of local dimension q replaces the last rank by at most $`q^r`$ without any projection. The inferred-bit count is then at most $`r\log_2 q-\log_2(1-\epsilon-\delta)`$. The logarithmic coefficient thus depends on what data the learning experiment makes accessible.

## Context and sources

The statistical-inference perspective on criticality comes from Ngampruetikorn, Nemenman, and Schwab ([arXiv:2309.13898](https://arxiv.org/abs/2309.13898), Eq. (3)); as noted above, our game counts growing inferable label bits $`k=\log_2 M \sim (c/3)\log_2(\ell/a)`$ rather than a fixed latent parameter count $`k`$. We take the interval Rényi scaling of the critical chain as input ([arXiv:0806.3059](https://arxiv.org/abs/0806.3059) and the XX-chain analysis [arXiv:quant-ph/0304108](https://arxiv.org/abs/quant-ph/0304108)).

Two closely related single-copy CFT spectral results must be credited and compared:

1. **Orús, Latorre, Eisert, and Cramer** ([arXiv:quant-ph/0509023](https://arxiv.org/abs/quant-ph/0509023)) prove that **exact** (zero-error) single-copy entanglement distillation from a critical ground-state interval yields $`E_1(\rho_L) = (c/6)\log L - (c/6)(\pi^2/\log L) + O(1/L)`$, governed by the unsmoothed min-entropy $`S_\infty = H_{\min} = \tfrac{1}{2} S = (c/6)\log L`$ (half the asymptotic von Neumann rate).
2. **Czech, Hayden, Lashkari, and Swingle** ([arXiv:1410.1540](https://arxiv.org/abs/1410.1540), Sec. 4, Eqs. (38)–(41)) already show from the same CFT interval Rényi law (via the Calabrese–Lefevre spectrum, presented in the large-$`c`$ limit) that the **smooth** min- and max-entropies both equal $`S(I)=(c/3)\log(\ell/a)`$ at leading order, with $`O(\sqrt{2\log(1/\epsilon')/S(I)})`$ relative corrections.

The reason our threshold coefficient is $`c/3`$ rather than $`c/6`$ is precisely the **fixed nonzero error and uniformity tolerance** ($`\epsilon,\delta > 0, \epsilon+\delta < 1`$): allowing a small nonzero failure probability truncates away the rare spectral tails and replaces the rigid largest-eigenvalue bottleneck $`H_{\min}=(c/6)\log L`$ of exact distillation by the typical smooth-entropy band of scale $`(c/3)\log(\ell/a)`$. Beyond those two prior papers, our contribution here is formulating the operational single-copy uniform-label inference game at arbitrary fixed $`c>0`$ directly from two-sided Rényi asymptotics near $`q=1`$, proving achievability via greedy Schmidt binning, establishing the matching **converse for arbitrary collective POVMs** on both sides (without restricting to LOCC distillation or large-$`c`$ state merging), and contrasting the logarithmic growth with the $`O(1)`$ ceiling under fixed-register readout.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3497) · [arXiv 2309.13898](https://arxiv.org/abs/2309.13898) · [arXiv 1410.1540](https://arxiv.org/abs/1410.1540) · [arXiv quant-ph/0509023](https://arxiv.org/abs/quant-ph/0509023) · [arXiv 0806.3059](https://arxiv.org/abs/0806.3059) · [arXiv quant-ph/0304108](https://arxiv.org/abs/quant-ph/0304108)
