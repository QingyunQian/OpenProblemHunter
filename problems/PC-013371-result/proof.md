# Binary alphabets cannot add loop certificates under observed d-separation soundness

The complete present and absent affects pattern, with the graph–distribution linking rule in the question, including hard-intervention and augmented switch graphs.

No such pattern exists under the stated soundness criterion. An order is compatible with an acyclic graph exactly when every singleton intervention leaves the joint earlier marginal unchanged in every fixed intervention context. The absence tests transfer this order from any unrestricted witness to the binary table while preserving that entire table.

## Which model is tested

Use the observed d-separation criterion of Vilasini and Colbeck, Definition IV.1, with the switch convention of Section IV and the intervention equalities there. Equivalently see Grothus, Definitions 2.13–2.16. Only observed independence constraints are tested when the graph contains latent systems. Interventions are free, have the selected output with certainty, and can be set at fixed values or independently randomized. Include all switch contexts and the graphs after hard cuts. No additional instrumental inequalities on latent mechanisms are part of this test.

Let $`P_J`$ denote the response table when the variables in $`J`$ are fixed, with the fixed values understood throughout. The table includes observational, mixed and fully fixed regimes. Call an order $`1,\ldots,n`$ admissible if for every $`i`$ and $`J`$ not containing it,

```math
P_{J\cup\{i\}}(X_{[i-1]\setminus J})=P_J(X_{[i-1]\setminus J})
```

for every choice of the fixed values. Empty target tests are vacuous. This is exactly absence of the single-source affects relation with that joint target, background $`J`$ and no outcome conditioning. It compares intervention to leaving the source idle, not just different forced values to each other.

## Necessity and the prefix property

In any acyclic witness take a topological order restricted to observed vertices. In the graph with background interventions cut, the fresh switch at $`i`$ is a root whose descendants cannot be earlier variables. It is d-separated from their joint set together with the independently forced background roots, since a collider-free path from a root must be directed away from it. Conditioning on the values of the background roots therefore preserves independence. The switch equalities give admissibility. This uses no alphabet constraint.

Conversely fix any table passing these tests. The joint law on each prefix with any settings there is independent of all later settings. Indeed remove the later interventions one by one using the displayed tests and marginalize to the prefix. In particular this holds for arbitrary mixtures of the later choices independent of earlier data. Thus the table factors by the chain rule with a kernel at each unforced vertex conditioned only on earlier outcomes and the switches through that vertex. On a zero-mass prefix choose a version independent of later switches. Every resulting joint law is unchanged, including its zeros.

## Sufficiency on all the augmented graphs

Use a complete forward DAG on the observed variables with a single common hidden parent $`H`$. For any set of permanent cuts remove all arrows entering those vertices, including the arrows from $`H`$. The cut vertices are independent free roots. At any selection of uncut sites add independent intervention switches $`I_i\to X_i`$ with the idle and forced labels. Give the observed nodes and switches their actual mixture of the supplied tables. These distributions automatically satisfy the switch, copying and marginalization rules for an intervention.

For the independence check **temporarily** add arrows $`I_i\to X_j`$ to every later uncut vertex. The prefix factorization just proved is a DAG factorization on this enlarged graph, taking $`H`$ constant for that calculation. Hence the distribution satisfies every d-separation there. We must prove that the extra arrows remove no observed d-separations of the original graph. This is essential because the intervention switch in the tested graph is allowed to point only to its own variable.

For any observed separation query, including its conditioning set, take the ancestral graph and moralize it. Ancestors are unchanged by the added edges because $`I_i\to X_i\to X_j`$ already exists whenever an edge was added. For every newly added adjacency or new co-parent edge in this moral graph, one endpoint is some $`I_i`$ and the other is a later uncut $`X_j`$, another parent of $`X_j`$, or a second switch. In the original moral graph:

* $`I_i`$ is adjacent to $`H`$ via their common child $`X_i`$, an ancestor of $`X_j`$.
* The uncut $`X_j`$ is adjacent to $`H`$ directly. Each ordinary parent of $`X_j`$ other than $`H`$, including any permanently forced one, is adjacent to $`H`$ through $`X_j`$.
* Every other relevant switch is adjacent to $`H`$ through its own uncut child, also in the ancestral graph.

Thus every extra edge can be replaced by an old path through $`H`$, or was already present. Deleting the observed conditioning set never removes $`H`$. By the ancestral moral graph criterion the two graphs have identical observed separations. This argument also covers no switches and arbitrary permanent interventions. Consequently the original graph passes all required soundness checks with exactly the given table.

## Transfer and limits

Given the hypothesized unrestricted acyclic model, choose its admissible order. Its necessary absences are part of the complete pattern and hold in the given binary model. Apply sufficiency to the latter table on its own alphabets. The same binary laws, including the conditional distributions at every positive-probability conditioning event, now satisfy an acyclic graph. No conditional affects, absent relations or joint tests have been lost. Thus restricting the cardinalities cannot force a cycle under this criterion.

The distinction between soundness and latent-variable realizability is substantive. For instance consider an ordered binary pair with uniform first output and probability 0.9 that the second copies it when both are idle. Force the first to either value and let the second equal that value with probability 0.1. Forcing the second does not affect the first. The order passes the graph criterion, yet a fixed-equation acyclic classical mechanism would have to keep the observational mass 0.45 of the event $`(0,0)`$ within the probability of seeing the second output zero when forcing the first to zero. That probability is only 0.1. This is why the proof uses the stated independence definition rather than a claim about all possible mechanism restrictions.

## Context and sources

Grothus, Lemma 3.12, treats present relations by combining mechanisms, with a caveat about small alphabets and absent relations. I use the weaker, observed d-separation definition of Vilasini and Colbeck, including the switches of Eqs. (4a)–(4d), and prove completeness for full interventional tables under that definition. The binary question is raised in the discussion of 2606.20476.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13371) · [arXiv 2109.12128](https://arxiv.org/abs/2109.12128) · [arXiv 2211.03593](https://arxiv.org/abs/2211.03593) · [arXiv 2606.20476](https://arxiv.org/abs/2606.20476)
