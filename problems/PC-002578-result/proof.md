# Approximate Yablo tails on a projectively compatible chain

A conditional obstruction and sharp error region under an operational compatibility assumption. I do not derive that assumption from causal extension after discarding the context labels.

The two certainty rules contradict a projective family of joint tests. The sharp approximate result below uses last-one probabilities. For the exact obstruction it even suffices to transfer pair exclusions into finite tests and one-site probabilities into separate normal tail tests.

## Extension and obstruction

Under the operational assumptions specified below, a fixed compatible chain gives a law on each finite prefix. Ignoring the last bit gives the previous law by the stated consistency. On the binary product space the cylinder probabilities therefore define a unique countably additive probability by the extension theorem. Equivalently the cylinder algebra consists of clopen compact sets, so a countable disjoint cover of a cylinder by cylinders reduces to a finite subcover, giving the premeasure property before extension. Interpret countable logical operations by measurable set operations. Certainty of $`A\Rightarrow B`$ means $`\Pr(A\setminus B)=0`$, imposing nothing on a null antecedent.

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

## Operational meaning and a weaker sufficient transfer condition

Fix a preparation and keep the complete measurement versus laboratory-transformation description until the tests are specified. Require for every prefix a single admissible joint measurement with bit postprocessings. Deleting the last bit must be operationally equivalent to the preceding joint test (equal outcome probabilities for each allowed input, with the retained laboratory operations fixed). Require that the certainty statements used on those bits hold in these joint tests or are transported by such operational equivalences. This last requirement is additional to causal consistency of the sequence of protocols.

For an operational countable test take the directed family of those instruments' **outcome effects**, with coarse grainings just described. Admit increasing unions of finite events with probabilities given by monotone limits. This is an explicit normality rule on probabilities. It makes no assertion that a laboratory can read the infinite outcome at finite time. In particular, for each $`i`$ and each $`\delta>0`$ the second implication requires some finite $`N`$ for which

```math
\Pr_{M_N}(a_i=0,\ a_{i+1}=\ldots=a_N=0)<\delta.
```

This is equivalent to zero limiting violation by decreasing continuity. The first implication requires zero probability for every finite violation, equivalent by increasing continuity to zero probability for their union. Under these rules the extension at the beginning implements precisely the operational limits.

In fact suppose only that, for every $`N`$, there is a test of the first $`N`$ bits realizing the common marginals $`p_j`$ with all its pair exclusions. This gives $`\sum_{j\le N}p_j\le1`$ without consistency of higher moments across $`N`$. Separately for each $`i`$ allow a different succession of trials of bits $`i`$ through $`N`$ with the same single-site marginals and vanishing all-zero probability in the limit. The union bound gives $`1-p_i\le\sum_{j>i}p_j`$, again impossible. Thus cross-context transfer of the higher tail correlations is unnecessary for this weaker sufficient criterion.

Why retain a transfer premise at all? Abstractly, for each root $`i`$ choose a fair bit and make every later bit in its context the complement. Each rooted law is projectively consistent and satisfies both rules for its root. All one-site marginals agree. For $`i<j<k`$, bits $`j,k`$ agree in the first context but disagree in the second. These contextual tables illustrate the missing logic, without claiming a paradox in a particular physical protocol. Section 5.1 of arXiv:2502.03874 leaves a related context issue after Theorem 2. Simply deleting description labels does not prove the operational equivalences above.

## Context and sources

In response to the [review of #6599](https://github.com/OpenRSI-Foundation/physics-commons/issues/6599), I restrict the theorem to specified compatible tests and spell out the extension rule. I use the compatibility-based reasoning in the multi-agent paradox paper. The strengthening here is a necessary and sufficient law for both sorts of errors using just one-site probabilities and a last-one distribution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2578) · [arXiv 2502.03874](https://arxiv.org/abs/2502.03874)
