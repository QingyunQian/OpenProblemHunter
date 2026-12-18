# Predictions with typed records in operational theories

## Setting semantics

Yes, for any causal operational probabilistic theory with the indicated instruments. The construction needs probabilities of closed tests and classical control. It needs neither a state vector nor local tomography. I use finite protocols, including finite adaptive trees. A conditional statement concerns the specified protocol, including what is actively read. An unrestricted rule for dropping its description labels is impossible even for binary boxes.

For each memory specify the following data on every allowed incoming system, including ancillary extensions.

* A deterministic update $U$ admitting a decoding on its image (or simulations of the original tests on that image), with a readable test of the stored value.
* A recorded instrument $M_a$ with deterministic sum. It can be the update followed by an actual read instrument. Its outcome statistics at that time match the memory test on $U$. Its subsequent action is part of the input. Specifying just the outcome effects would underdetermine predictions.

A setting chooses one of these descriptions. On the information-preserving branch **do not** attach a hidden value for an unperformed test. Mark actual copies, their transmissions and erasures. If a label is kept as a classical outcome, later coherent erasure of that same external copy is excluded. A different description can omit the copy. This is exactly why the setting is required.

For each complete setting policy $x$, compose the tests for each leaf $h$, including ordinary recorded randomizers, to obtain a scalar $w_x(h)$. Nonnegativity and unit total follow by pruning the tree from its leaves using deterministic effects. An inaccessible classical outcome can be summed out, but an unread coherent memory is passed forward by its actual transformation. Missing conditional branches can be padded by an explicit absence symbol. The distinction between an absent register and a register with an unknown value must be kept.

For each reasoning event $i$ specify a view map $v_i(x,h)$ consisting only of the accessible transcript, known protocol information and received messages at that event. Later data are unavailable unless the question is explicitly retrodictive. Compare equal view strings only on their common vocabulary. Include the policy in the view if announced. For a typed event $E$ and view $v$, the agent's forecast at fixed policy is
$$
 p_{ix}(E|v)=
 \frac{\sum_{h:v_i=v} w_x(h)1_E(x,h)}
 {\sum_{h:v_i=v} w_x(h)}.
$$
Use a further restriction of both sums for stated evidence. The event must have a truth value throughout that comparison and the denominator must be positive. Do not infer certainty from an undefined conditional.

Here are precise composition rules.

1. With an actual prior on policies chosen before the run, weight both sums by the prior and sum before division. An adaptive random choice is compiled as a test in the tree. Without such a prior give the table indexed by compatible policies. For arbitrary prior ignorance the exact range of a scalar answer is the interval between the least and greatest defined entries. Indeed every posterior mixture is attainable by dividing desired mixture weights by the corresponding positive view masses and renormalizing.
2. A numeric assertion with a suppressed policy is unambiguous exactly when the entries agree. A certainty inference is valid exactly when its counterevent has zero mass on every compatible positive cell. A claim of knowledge by another agent can be evaluated recursively as a predicate on that agent's view, starting with leaf predicates and using the same rules. This is a rule for finite nesting. Empty cells and missing vocabulary are ineligible for the inference.
3. To use a received message, restrict to the leaves actually sending it, including the announced policy tag. A trusted certainty about the same event propagates when in each compatible policy the receiving cell lies almost surely in the union of sender cells where it is certain. This follows by a finite union of null sets. A numeric forecast generally changes with extra information. It can be averaged by the tower rule when the receiving partition is coarser, otherwise recompute on the intersections. A report about another description stays a report about that table unless the transfer test below passes.

These rules are sound by induction on nesting. In particular no common positive cell supports both a certainty and its negation. They are complete for finite view-based probability queries in the sense that the weighted truth table gives the exact value or exact possible range. A certainty rejected for a positive counterevent already has a witnessing allowed policy. One need not assume an agent knows the view of another.

## When can a tag be dropped even with side information?

For two policies on a common finite transcript $Z$, let $s_x(z)$ be the mass including the stated evidence, and $a_x(z)$ the submass including also the forecast event. A common stochastic filter passing with chances $t_z$ can be implemented by the holder of $Z$. The event prediction agrees after **every** such filter iff
$$
 a_x(z)s_y(u)+a_x(u)s_y(z)=a_y(z)s_x(u)+a_y(u)s_x(z)
 \quad\text{for all }z,u .
$$
Indeed the cross-multiplied quadratic is zero automatically when either filtered evidence mass vanishes. Its coefficients give exactly the displayed test. Singletons and unions of two atoms already suffice, even for disjoint evidence supports. For example conditional responses $(0,1)$ at both policies pass the singleton test, but evidence masses $(1/3,2/3)$ and $(2/3,1/3)$ fail on the pair. For a restricted observer take atoms of the accessible partition. Thus equality at one coarsening cannot license unrestricted transfer.

## Common records

Identify only labels stipulated to have the same meaning. For each context $x$ let $p_x$ be its law on those labels $C_x$. Set $\Omega$ to the product of all identified alphabets. The following single program distinguishes three issues:
$$
 G=\max_{q\ge0}\sum_{\omega\in\Omega}q_\omega,\qquad
 \sum_{\omega:\omega|_{C_x}=c}q_\omega\le p_x(c)\quad(\text{all }x,c).
$$
A supported assignment exists iff $G>0$ because a possible assignment can carry its least local probability. To test extension of a particular event restrict $q$ to assignments realizing it. A single law reproduces all tables iff $G=1$, since then all constraints saturate. These statements also apply to disturbed overlaps. A positive assignment alone does not justify transferring probabilities. This is the global subdistribution method of the [contextual fraction](https://arxiv.org/abs/1705.07918).

## An explicit nonsignalling memory with a left inverse

Use maximal nonsignalling binary boxes with positive normalization-preserving maps allowed when they preserve the cone on all spectator extensions. A gbit has answer laws $p_0,p_1$. Encode it into a system and a memory with inputs $s,t$ and answers $a,b$. Use the following four distributions:
$$
 00:\ \delta_{ab}p_0(a),\quad 01:\ p_0(a)/2,\quad
 10:\ p_0(b)/2,\quad 11:\ p_1(a\oplus b)/2 .
$$
All expressions are linear even on subnormalized inputs. Each single output has law $p_0$ at input zero and is fair at one. The same formulas apply to each spectator substate. Summing over both outputs gives its original weight, summing over either output gives a marginal independent of the omitted input, and all spectator nonsignalling equalities are preserved by linearity. Thus this is an allowed update. Either half reads the stored bit at zero. Decode test zero by reading the first half and test one by the parity at $11$. This local wiring is a left inverse even with spectators. There is no claim of an invertible gate on the entire enlarged space. A recorded test reads memory zero and re-prepares the encoding with $p_0$ concentrated on the result and $p_1$ fair. This is a valid measure-and-prepare instrument retaining the bit.

Use one such lab on each wing of **any** binary two-input nonsignalling box. On a recorded wing report the stored bit, on a preserving wing ask the outside observer for the decoded parity. The four context tables reproduce the original box exactly, including its correlations with the opposite wing. Thus extension of the identified four labels is precisely the ordinary local-model problem for the source box. This gives a reduction in both directions since a deterministic assignment is a local strategy and private coins may be sampled in advance.

For an isotropic PR source of visibility $v\in[0,1]$, each input pair $x,y$ has fair marginals and loses $a\oplus b=xy$ with probability $(1-v)/2$. Every assignment loses at least once by XOR. Consequently $G\le\min(1,2(1-v))$. At $v=1/2$ mix uniformly the eight assignments losing exactly once. Each loss position occurs twice, with opposite common flips, giving exactly that law. Mix with fair noise below this visibility and use the decomposition between half visibility and PR above it. Hence the bound is attained. For $1/2<v<1$ every local cell extends at support level but no global law exists. At one even a single assignment is impossible. The four certain parity statements at one cannot be conjoined in any single view. This impossibility coexists with the normalized agent predictions derived above.

The sources on box-world paradoxes and logical contextuality listed in the README precede this construction. The extra claims are the view-sensitive transfer rule including stochastic side filters, and a concrete spectator-safe encoding realizing the entire two-input table problem.
