# No countably additive Yablo chain and the exact region of approximate tail inferences

Any causally consistent theory with the fixed compatible chain in the question and ordinary probability-one inference on its countably additive extension. I also characterize exactly which approximate implication statistics are possible.

Either the first conditional success can be arbitrarily small at arbitrarily late active indices, or the second conditional success tends to zero. The exact obstruction does not even require a common coupling of the different tail tests if their individual marginals and pair exclusions agree.

## Extension and obstruction

A fixed compatible chain gives a law on each finite prefix. Ignoring the last bit gives the previous law by the stated consistency. On the binary product space the cylinder probabilities therefore define a unique countably additive probability by the extension theorem. Equivalently the cylinder algebra consists of clopen compact sets, so a countable disjoint cover of a cylinder by cylinders reduces to a finite subcover, giving the premeasure property before extension. Interpret countable logical operations by measurable set operations. Certainty of $`A\Rightarrow B`$ means $`\Pr(A\setminus B)=0`$, imposing nothing on a null antecedent.

Let $`X_i`$ be the bits and $`T_i=\bigcup_{j>i}\{X_j=1\}`$. The first rule implies that the one events are pairwise disjoint up to null sets. Write $`p_i=\Pr(X_i=1)`$. Then $`\sum_i p_i\le1`$. The second rule requires $`1-p_i\le\Pr(T_i)\le\sum_{j>i}p_j`$. This is impossible as $`i`$ tends to infinity. This proof needs only a joint model for each finite prefix enforcing pair exclusions, and countably subadditive tail tests having the same one-site marginals. In particular the original single compatible chain cannot be part of a paradox with these rules.

## Exact stability region

Write $`l_i`$ for the probability that the last one occurs at $`i`$ and $`r`$ for the probability of infinitely many ones. The two unconditional error masses, in order, are

```math
e_i=p_i-l_i,\qquad d_i=1-r-\sum_{j\ge i}l_j .
```

Indeed the second violation is no ones from $`i`$ onward. Conditional error rates are obtained by dividing by $`p_i`$ and $`1-p_i`$ when nonzero.

Here is an exact characterization. Given $`0\le p_i\le1`$, choose nonnegative $`r,l_i`$ satisfying

```math
r+\sum l_i\le1,\quad 0\le e_i=p_i-l_i\le r+\sum_{j>i}l_j,\quad
 r>0\ \Rightarrow\ \sum_i e_i=\infty .
```

These conditions are necessary by partitioning according to the last one and counting ones on the infinite sector. They are sufficient. On a nonatomic interval of total length one reserve disjoint pieces $`L_j`$ of lengths $`l_j`$, an interval $`I`$ of length $`r`$, and leave the rest all zero. Put a one at $`j`$ on $`L_j`$. For each $`i`$ put additional ones on a subset of $`I`$ of length $`\min(e_i,r)`$ and use a subset of $`\bigcup_{j>i} L_j`$ for the remainder, which fits by the inequality. There is no competition for these subsets because several earlier indices may be one. If $`r>0`$, allocate the pieces inside $`I`$ as successive arcs on a circle of circumference $`r`$ with those lengths. Their sum diverges, so every point except possibly an endpoint null set is covered infinitely often. This realizes exactly the prescribed last-one decomposition. The finite restrictions are an ordinary causal classical process, for example by drawing the common interval coordinate before the first output.

If the first conditional success $`l_i/p_i`$ is bounded below by any fixed positive constant eventually wherever defined, then $`\sum p_i<\infty`$, $`r=0`$, and the second conditional success tends to zero. This includes finitely many active indices. Conversely even arbitrarily small uniform **unconditional** errors cannot imply a contradiction. Take independent bits of probability $`\eta/(i+1)`$ with $`0<\eta<1`$. Almost surely infinitely many are one, so $`d_i=0`$ and $`e_i\le\eta/2`$. The distinction is essential for any approximate version.

## Context and sources

I use the compatibility-based reasoning in the multi-agent paradox paper. The strengthening here is a necessary and sufficient law for both sorts of errors using just one-site probabilities and a last-one distribution. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2578) · [arXiv 2502.03874](https://arxiv.org/abs/2502.03874)
