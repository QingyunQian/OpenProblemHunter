# Online Pauli pivots raise the adaptive rotation lower coefficient to 100/251

Worst-angle expected T cost for the single-qubit definition, with an extension to any fixed pure branchwise returned bank.

The lower limit is at least $`100/(251e_B)`$, where $`e_B`$ is Titov's multiplier-field degree. In particular the catalyst-free bound increases from $`25/63`$ to $`100/251`$. The new estimate is a weighted collision inequality for adaptive stabilizer readout, without a sum over possible exceptional site sets.

## A collision estimate for adaptive Pauli readout

Query independent, mutually commuting Pauli observables on $`t`$ qubits along each branch, choosing each query from the answers to date. Leaves $`s`$ after $`t`$ queries are rank-one stabilizer outcomes. Some branches may be absent. Take any product of magic states $`(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt2`$ or their $`Z`$ images, allowing either choice separately on each site. Write $`p_s`$ for the outcome probability. Put $`F=(2+\sqrt2)/4`$, $`g=1-F`$ and $`Z=F^2+g^2=3/4`$.

There are pivot counts $`j_s`$ independent of the input such that

```math
p_s\le 2^{-j_s} F^{t-2j_s},\qquad \sum_s g^{2j_s} p_s^2\le Z^t.\tag{1}
```

The first estimate is the single-leaf argument of #4380. The second uses the evolution of the measurement prefix.

Use binary Pauli spaces with signs tracked separately via the commuting operators. For the space $`G`$ of queries so far, maintain a set $`J`$ of sites with projection of $`G`$ onto the full Pauli space there surjective. The kernel $`K`$ of this projection uses at most one Pauli axis per site. Start empty. Multiply the next query by previous ones to obtain $`Q`$ trivial on $`J`$, keeping track of the sign. This exchanges the new answer bijectively with the eigenvalue of $`Q`$.

* If $`Q`$ is locally compatible with $`K`$, leave $`J`$ unchanged. The new kernel is $`K+\langle Q\rangle`$.
* Otherwise choose a conflicting site $`i`$ deterministically before receiving the answer. Add it to $`J`$. The projection remains surjective, since $`K`$ and $`Q`$ already supply the two labels there without touching old pivots. The new kernel consists of the old checks in $`K`$ trivial at $`i`$, since no product involving $`Q`$ can be trivial there. Its signs are inherited, independent of the answer.

Give each site an independent sign for **each** axis, distributed by squaring and renormalizing the two Born probabilities for that axis. Each sign has probability at least $`g^2/Z`$. Let $`M`$ be the probability that the signs satisfy all the signed constraints in the current $`K`$, evaluated as ordinary parities in the compatible local basis. Changes of axis where the kernel has lost all labels are allowed. In the first case the child masses sum to at most $`M`$. In the second each child keeps the same codimension-one subspace of $`K`$. Conditional on its constraints, imposing the lost parity has probability at least $`g^2/Z`$, since the bit at $`i`$ is independent and unused. Therefore the sum of child masses is at most $`2ZM/g^2`$. Iteration gives

```math
\sum_s (g^2/(2Z))^{j_s} M_s\le1.
```


At a leaf write $`j=|J|`$. On the remaining sites the $`t-2j`$ compatible checks specify $`2^j`$ words $`C`$ in a local product basis. By tracing the signed stabilizer expansion over $`J`$, the reduced state on the other sites is $`2^{-j}`$ times the diagonal projector on $`C`$. Hence $`p_s\le2^{-j}\sum_{x\in C}P(x)`$ for the original product Born law $`P`$. Solving for $`t-2j`$ dependent bits proves the first bound of (1). Cauchy gives

```math
p_s^2\le 2^{-j}\sum_{x\in C}P(x)^2\le 2^{-j} Z^{t-j}M_s,
```

as each one-site normalizer is at most $`Z`$. This proves (1).

## Charging histories on two inputs

Set $`a=49/200`$, $`\alpha=153/5000`$. The checks below prove

```math
2^{-\alpha} F^{1-2\alpha}<2^{-a},\qquad 2^a Z g^{-2\alpha}<1.
```

As $`2F^2>1`$, leaves above $`u=2^{-at}`$ have $`j_s<\alpha t`$ for positive $`t`$. By (1), their total probability and **also** $`u`$ times their number are bounded by $`(2^a Z g^{-2\alpha})^t`$. We use the count with $`u`$, not with the largest possible probability.

Here are details of the application of [#4380, sections 3–5](https://github.com/DTitovAI/physics-commons-research/blob/799558b282cb4d7dfd726451b7bfd5d174358d2c/pc-90500-branch-count/proof.md). Fix a cost $`t`$ and external randomness. Use its stabilizer row reduction, with $`R=2^b`$ the bank dimension, including $`R=1`$. On input $`|+\rangle`$ with a final Hadamard, a refined terminal history $`h`$ has bit matrices $`\sqrt{Rw_h} M_{h,j}`$ acting on the bank. Here $`w_h`$ accounts for stripped fair outcomes. After symbolic magic injection and final readout of both bank indices and the bit, nonzero squared entries of the normalized matrices are leaf probabilities. The conjugate field map fixing $`i`$ and reversing $`\sqrt2`$ gives leaf probabilities with the $`Z`$-flipped magic inputs. The weighted sum over these row labels with weights $`w_h`$ is an average over pruned trees of the type above. This is the fixed-fair-tape reduction of that proof, valid separately at each cost even for unbounded stopping times.

Declare a history exceptional when any squared entry on either input exceeds $`u`$. Its physical probability is at most $`Rw_h`$ times the sum of its physical squared entries. Physical entries above $`u`$ contribute exponentially little in total by the mass bound. The remaining entries on exceptional histories contribute at most $`2R^3 u`$ times the weighted count of exceptional histories, exponentially small by the two count bounds. Thus outside histories of aggregate probability $`O_B((2^a Z g^{-2\alpha})^t)`$, both squared operator norms in both field images are at most $`R^2u`$.

For clarity, let $`W`$ be the span of bank amplitudes over $`K=\mathbb Q(e^{i\pi/4})`$, and $`e=e_B`$ the degree over $`K`$ of the field of scalars preserving $`W`$. Exact branchwise return makes the bit amplitudes eigenvalues $`\lambda_j`$ of $`M_{h,j}`$ in that field, after the common normalization and phase choice of #4380. Its section 4 norm argument gives, for nonzero $`\lambda_1`$ and common squared norm bound $`\beta`$,

```math
1\le 2^{3te} |\lambda_1|^2 \beta^{2e-1}.
```

Indeed scaled pair products of entries by $`(\sqrt2)^{3t}`$ are algebraic integers, so the squared relative norm of $`\lambda_1`$ scaled by $`(\sqrt2)^{3te}`$ is integral in the real quadratic field. In its absolute norm all other squared factors or paired conjugate factors are bounded by $`\beta`$. Thus the bit-one population is zero or at least $`2^{-1} R^{-4e}2^{-e(3-2a)t}`$ off the exceptional set. Everywhere the version with $`a=0`$ holds.

Put $`L=\log_2(1/\epsilon)`$ and choose $`\theta=2\arcsin(\sqrt\epsilon L)`$. Up to cost $`\lfloor (L-4\log_2 L)/(e(3-2a))\rfloor`$ the population must be zero or at least $`4\epsilon L^2`$ for all sufficiently large $`L`$, except with probability $`o(1)`$: use the universal version through $`\sqrt L`$ and sum the exponential tail thereafter. Either case has infidelity at least $`\epsilon L^2`$ by comparing the arcsines of population square roots even after optimal phase alignment. Full diamond error at most $`\epsilon`$ bounds the mean infidelity by $`\epsilon/2`$. Therefore the chance of stopping by this cutoff tends uniformly to zero, including after mixing classical seeds. The expected cost on this input proves the claimed lower limit since $`1/(3-2a)=100/251`$.

## Context and sources

This improves [Denis Titov, #4380](https://github.com/OpenRSI-Foundation/physics-commons/issues/4380). I use his [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/799558b282cb4d7dfd726451b7bfd5d174358d2c/pc-90500-branch-count/proof.md), especially the reductions in sections 3–5 and the single-leaf bound of section 2. The small-angle test goes back to Motlagh and Azad. The new ingredients are a changing-kernel potential, a conditional deletion bound and charging exceptional rows by a two-case estimate.

[Proposal #3705](https://github.com/OpenRSI-Foundation/physics-commons/issues/3705) · [arXiv 2612.13839v1](https://arxiv.org/abs/2612.13839v1)
