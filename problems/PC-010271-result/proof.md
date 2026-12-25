# A Schmidt-gap upper bound, a product local part and strict reversal of entropy ordering in every dimension above two

The weak monotonicity question for entanglement entropy is settled negatively. I also bound the entire local fraction and determine it for every state with degenerate largest Schmidt weight.

For projective measurements the local fraction is at most $`\lambda_0-\lambda_1`$. It is at least $`(\sqrt{\lambda_0}-\sum_{i>0}\sqrt{\lambda_i})_+^2`$, even for finite POVMs. Two explicit full-rank qutrit states reverse the proposed ordering by entropy. This persists at full rank in every higher dimension.

## The subprobability formulation

Let $`s_i=\sqrt{\lambda_i}`$ in decreasing order, $`D=\operatorname{diag}(s_i)`$. A proposed local part of mass $`p`$ is a local subprobability measure dominated entrywise by the Born table for every pair of settings. Normalizing the difference gives a nonsignalling residual for $`p<1`$. Local randomness can be absorbed into shared deterministic tables. All joint event arguments below involve only finite or countably many settings at once, and never assume noncontextual responses to repeated rays.

## Concentration of the Schmidt measurement

On the two Schmidt settings the indices agree almost surely. I claim all local mass there is on indices with $`s_i=s_0`$. Give Alice one fixed full-support orthonormal basis, for instance Fourier. If her answer is $`v`$, then on any prescribed Bob basis containing

```math
w=D\bar v/\|D\bar v\|
```

Bob is forced to give $`w`$. Indeed all other paired outcomes have exactly zero probability. Iterate by switching parties and completing the forced ray into a basis each time. Thus on that same event Bob must also give the ray proportional to $`D^r\bar v`$ in its prescribed context for every odd $`r`$. The settings for all possible starting answers are fixed in advance.

Pair this last Bob setting with Alice's Schmidt measurement. The local mass of the event that the starting answer was $`v`$ and the Schmidt index was $`i`$ is at most

```math
\lambda_i\,\frac{s_i^{2r}|v_i|^2}{\sum_j s_j^{2r}|v_j|^2}.
```

This uses domination for the new pair of settings, not conditioning the quantum state on a counterfactual history. For a Fourier basis and $`s_i<s_0`$ the bound is at most $`\lambda_i(s_i/s_0)^{2r}`$. Sum over the finitely many starting answers and let $`r`$ increase. This proves the claim, with a finite-depth error bound.

## Restriction to two coordinates

For a unique maximum and $`s_1>0`$, use all two-dimensional projective measurements on coordinates zero and one completed with the other Schmidt rays. Pairing with the opposite Schmidt setting shows the local model always answers within that block. Its unnormalized Born table there is precisely $`\lambda_0+\lambda_1`$ times the two-qubit table. The projective two-qubit theorem therefore gives

```math
p\le(\lambda_0+\lambda_1)
\frac{\lambda_0-\lambda_1}{\lambda_0+\lambda_1}=\lambda_0-\lambda_1 .
```

When the top weight is repeated, take any two maximizing indices. Restrict the hidden measure to Schmidt answers in that pair. For every measurement on that pair completed as above, the opposite Schmidt answer again excludes outside outcomes on this restricted measure. The normalized quantum restriction is a maximally entangled qubit pair and has zero local fraction. Thus each pair has zero mass. Finitely many pairs cover all maximizing indices. This proves the same bound for arbitrary multiplicity. The product case is immediate.

## An explicit lower model

For a rank-one POVM effect written $`xx^\dagger`$ including its weight in the vector, set

```math
f(x)=\left(s_0|x_0|^2-\sum_{i>0}s_i|x_i|^2\right)_+,\qquad h=s_0-\sum_{i>0}s_i .
```

If $`h>0`$, completeness gives $`\sum_x f(x)\ge h`$ in every measurement. Respond independently at the two wings with probabilities proportional to $`f`$. For any pair $`x,y`$ with positive scores write $`A=s_0|x_0|^2`$, $`B=\sum_{i>0}s_i|x_i|^2`$ and $`C,D'`$ analogously for $`y`$. By the triangle inequality and Cauchy–Schwarz,

```math
\left|\sum_i s_i x_i y_i\right|^2
\ge(\sqrt{AC}-\sqrt{BD'})^2
\ge(A-B)(C-D')=f(x)f(y).
```

The second difference is $`(\sqrt{AD'}-\sqrt{BC})^2`$. For zero scores the final inequality is automatic. Hence mass $`h^2`$ times the product response is dominated everywhere. Fix a rank-one refinement of each higher-rank effect and sum over its parts for general finite POVMs. In particular this single model works simultaneously over all the measurements.

## Strict entropy reversal

Take the squared Schmidt lists

```math
a=(99,99,2)/200,\qquad b=(5,1,1)/7 .
```

The first has local content zero. The second has local content at least $`(\sqrt5-2)^2/7>0`$. Yet the second has greater entanglement entropy. For example exponentiating $`1400`$ times the entropies reduces the comparison to

```math
(200/99)^{1386}100^{14}<7^{1400}/5^{1000},
```

checked by integer arithmetic in the accompanying program. Thus the more entangled state by this monotone has strictly smaller nonlocality. At any fixed $`d>3`$, multiply both lists by $`1-\delta`$ and append $`d-3`$ equal entries of total weight $`\delta`$. The entropy gap is multiplied by $`1-\delta`$. For sufficiently small positive $`\delta`$ the first maximum remains degenerate and the second score sum remains strictly positive by continuity. Both states have full Schmidt rank.

## Context and sources

I use the two-qubit theorem of Portmann, Branciard and Gisin. The new reduction sends the entire putative local part into the leading two-coordinate block, with no local postselection loss. The lower construction normalizes all positive signed scores, in contrast to the single selected outcome estimate in Renner et al. Scarani studied the motivating qutrit family.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10271) · [arXiv 1204.2982](https://arxiv.org/abs/1204.2982) · [arXiv 2604.26605](https://arxiv.org/abs/2604.26605) · [arXiv 0712.2307](https://arxiv.org/abs/0712.2307)
