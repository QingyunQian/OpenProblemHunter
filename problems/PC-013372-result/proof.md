# Conical no-signalling gives an acyclic order for both sigma and p separation

Both separation rules in the affects framework with free, hard interventions. The conclusion concerns certification by effects, without a fixed bound on the sizes of the observed alphabets.

A conical embedding forces the hard-intervention tables to be causal in a common total order. This proves the obstruction for both rules at graph-soundness level. I additionally construct a finite acyclic classical realization preserving all affects in the finite-alphabet case with support inheritance, which applies to uniquely solvable structural models and to normalized cut models with observed measure-and-copy nodes.

## 1. From conical geometry to an order

Use the disjoint sets and the hard-intervention meaning of affects in Definition A.1 of 2606.20476. A singleton source is irredundant. Write $`F(U)`$ for the intersection of the inclusive futures of a nonempty set of observed locations. For each remaining set $`U`$ of size at least two choose a member $`i`$ in a minimal subset generating $`F(U)`$. This generator is unique as a set by conicality and distinct locations. Hence

```math
F(U\setminus\{i\})\not\subseteq F(\{i\}).
```

Indeed otherwise the two intersections would be equal and a minimal generating subset omitting $`i`$ would exist. A singleton has the required last position without a test.

For any disjoint target $`Y`$ and background $`Z`$ among the other members, an effect of $`i`$ on $`Y`$ given hard settings of $`Z`$ would imply $`F(Y\cup Z)\subseteq F(\{i\})`$. This contradicts the displayed relation by inclusion. Put $`i`$ last and iterate on the remaining set, without conditioning on any outcome of a removed site. We obtain an order $`1,\ldots,n`$ in which intervention at $`i`$ leaves the joint earlier outcomes invariant for every background confined to earlier sites. To remove later background interventions as well, first drop the latest such intervention, applying its own invariance to the entire earlier part and then marginalizing. Repeat in decreasing order. This works separately on both sides of each comparison.

Thus for **every** intervention set, the distribution on each prefix depends only on settings within the prefix. No inference of a directed path inside a strongly connected component has been used. No outcome-conditioned effects have been discarded either. Reproducing the joint tables suffices to reproduce those comparisons wherever defined.

## 2. Graph-soundness interpretation

On an acyclic graph sigma separation reduces to d-separation because each strongly connected component is a singleton. In p-separation the uncut DAG itself is an allowed expansion. A d-connecting path also persists across any cuts by replacing a cut edge with a path through its fresh resource and conditioned success collider, preserving endpoint marks. If activation of an old collider relied on a descendant reached through a cut, the first success node on that descendant path is itself conditioned. Hence the acyclic separation test is unchanged.

For clarity, a witness at the observed-independence level is the complete forward DAG with a common hidden parent. In each permanent-cut regime the prefix chain rule gives the factorization with the cut variables as independent roots. With idle-or-force switches one can factor using extra direct edges from each switch to every later uncut variable. Those extra edges are unnecessary for observed separation. In the ancestral moral graph ancestors are unchanged, since each such path already goes through the switch's child. New adjacencies bypass through the common hidden parent, adjacent to the switch through its uncut child and to any earlier parent of a later uncut node through that node. No observed conditioning removes this hidden vertex. See [the order test](https://github.com/OpenRSI-Foundation/physics-commons/issues/7248) for details. The original tables therefore pass both acyclic graph tests on their own alphabets.

## 3. Stronger statement for concrete intervention mechanisms

Graph soundness alone does not give structural response functions. Here is a separate sufficient theorem. Let all alphabets be finite and the table satisfy the prefix property. Assume also **support inheritance**. A full outcome of positive probability stays possible upon additionally forcing any of its realized values. This implies the corresponding statement for any positive prefix by choosing a positive completion.

This assumption holds for two usual intervention semantics.

* For a structural model uniquely solvable almost surely in every hard regime, the same exogenous input still solves the equations when more entries are fixed to their realized values. Uniqueness gives the assertion, with only finitely many null sets to remove.
* In the finite cut construction of Ferradini, Gitton and Vilasini use observed vertices that measure and send classical copies of their label. A hard replacement discards their input and sends the forced label. Use a common acyclic teleportation expansion, retaining redundant cuts and discarded input wires if necessary. For a specified full outcome, replacing a measured branch of effect $`E_x`$ by the forced branch adds the completely positive map with effect $`I-E_x`$ and the same output copies. The unnormalized probability of that outcome and all successes cannot decrease, by positivity of the rest of this acyclic experiment. Dividing by a positive success probability preserves support. This argument compares conditional laws at fixed free settings. An externally sampled setting subsequently biased by success is not a free setting.

### Finite realization with exact collision correction

Enlarge each alphabet by an independent uniform label in $`[K]`$. The target table is the old table on the original coordinates, times independent uniform labels on the natural sites. Forced sites have the specified pair. This enlargement preserves every present and absent affects comparison, since conditioning on the extra independent labels changes no original conditional law.

Use a common exogenous parent supplying independent secret labels $`T_i`$ and independent random seeds $`R_i`$. A natural site sends its secret label and draws its original value from a kernel to be specified. Every site sees all preceding outputs and the shared randomness. It replays earlier natural mechanisms in order, marking a site as forced exactly when its actual pair differs from what the natural mechanism would have sent, given the actual preceding outputs. At site $`i`$ the kernel depends only on the recognized set $`H`$ of earlier forced sites and the earlier original values $`x`$. Thus the replay is a deterministic recursive computation. The graph carries no direct intervention flags. A natural output cannot be marked forced.

Fix a prefix up to but excluding $`i`$, a true set $`D`$ of forced sites in it, and their values as part of $`x`$. Let $`a_H`$ be the probability of this original prefix and recognized set $`H\subseteq D`$. These weights are determined by already constructed earlier kernels. They do not depend on the forced labels. Natural labels stay independent uniform conditional on the value and recognition history. Indeed at natural sites the replay matches identically, and at forced sites the independent unused secret matches the specified label with probability $`1/K`$, independent of the value seed. By induction $`\sum_H a_H=P_D(x)`$, writing the forced coordinates in the prefix for convenience. Also $`\sum_{H\subsetneq D}a_H\le n/K`$ by the union bound on accidental secret matches.

Construct the kernels at $`i`$ in increasing order of $`|D|`$. Take $`K`$ so large that $`n/K`$ is smaller than the smallest **positive** probability of any original prefix under any setting, including the one-step extensions. For a positive prefix set

```math
q_i(y\mid x,D)=
\frac{P_D(x,y)-\sum_{H\subsetneq D}a_H q_i(y\mid x,H)}{a_D}.
```

The denominator is positive, and summing over $`y`$ gives one. Positive target cells have positive residual by the choice of $`K`$.

For a zero target cell, any positive contribution from a proper $`H`$ would exhibit runs giving $`(x,y)`$ in which all forced sites in $`D\setminus H`$ happen to equal their replayed natural outputs. Undo just those interventions. On exactly those exogenous inputs the observed prefix and recognition pattern remain unchanged by induction in time. This gives a positive $`(x,y)`$ under the smaller true set $`H`$, whose one-step law has already been constructed. Support inheritance then contradicts the zero under $`D`$. Thus the residual is zero. On unreachable prefixes use any kernel. This proves the induction for natural next sites. Forced next sites send the specified pair automatically. Finite independent seeds suffice by partitioning the unit interval at the finitely many cumulative probabilities needed at each site.

The resulting acyclic classical model preserves the entire pattern exactly, even for tables with zeros. It is a special case of both the acyclic structural and classical cut models. Together with the geometry argument this rules out operational certification of a loop in either setting under the given conventions.

## Context and sources

The conical setting is from 2606.20476. My [related answer on PC-13371](https://github.com/OpenRSI-Foundation/physics-commons/issues/7248) establishes the order test for observed graph soundness. The new ingredients here are elimination using the common future, and a separate realization theorem for actual mechanisms with finite extra labels, including zero-probability cells.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13372) · [arXiv 2606.20476](https://arxiv.org/abs/2606.20476) · [arXiv 2109.12128](https://arxiv.org/abs/2109.12128) · [arXiv 2211.03593](https://arxiv.org/abs/2211.03593) · [arXiv 1611.06221](https://arxiv.org/abs/1611.06221) · [arXiv 2502.04168](https://arxiv.org/abs/2502.04168)
