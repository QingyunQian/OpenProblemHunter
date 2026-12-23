# Node counting versus continuation in a finite observer forest

## Revised result

The test distinguishes uniform node counting from propagation of initial mass in a finite model. The tilted law is illustrative. It does not settle a cosmological measure, choose a foliation, or extend to unregulated infinite populations.

### Symmetries and relation to prior work

Take individual nodes, each with positive parent mass, and restrict comparisons to their children. For every positive function $f$, weights $\mu_i f(b_i)$ add under subdivision with an unchanged mark and are equivariant under joint permutation of centers and their data. The exponential family below is a one-parameter example. On fixed centers reversing two binary mark values sends $\eta$ to $-\eta$, since a common factor cancels. For equal base weights and marks $(0,1,2)$ at $\eta=1$, swapping the last two values takes the ratio of log odds against node zero from $1/2$ to $2$. No parameter for the original marks gives the latter.

[Barlow, §1 and Cor. 2.7](https://arxiv.org/abs/2411.13257v3) already distinguishes runs and awakenings and identifies the constant-multiplicity obstruction. [Dàvila, pp. 82–84](https://doi.org/10.1387/theoria.27140) discusses multiplicity sensitivity and the Sleeping Beauty split. The asymmetric-fission version here specifies how parent mass passes to descendants. This lets one test a given later observation channel, including ones that erase the distinction. For instance, with two tags and conditional reveal laws $K_R,K_B$, the total variation distance at the second readout is $|k-1|\,\mathrm{TV}(K_R,K_B)/(2(k+1))$ by subtracting the two mixtures. This separates the multiplicity effect from experimental resolution, consistent with [Azhar, §VI](https://arxiv.org/abs/1601.05938) on empirical overlap. [Azhar, Guth and Namjoo, §V and appendices A–B](https://arxiv.org/abs/2602.02667) address observer-instant accuracy and axioms. We impose a finite succession rule as extra input. Neither their accuracy arguments nor regulation in eternal inflation, the choice of reference class, or Boltzmann brains are resolved by this example.

Uniformity is uniquely correct for one specified sampling question. Prediction for a continuing subject requires a centered sampling or succession rule. The distinction already occurs in a finite deterministic universe with **one** world, so regulating the number of worlds cannot remove it.

## A two-stage test

At a first synchronized readout there are two subjects with identical complete subjective records. Behind sealed doors one has a red tag and one a blue tag. At a second synchronized readout the red subject has one successor and the blue subject has $k>1$ physically separate, subjectively identical successors. The tag is copied faithfully. The protocol is known to everyone, no tag information becomes subjectively available until a final reveal, and nobody is removed. Successor means an actual continuation by the specified copying device. All instances at a given readout have the same time label and know the protocol. No comparison of short and long conscious moments is involved.

Consider two rules for predicting the final tag.

1. Apply equal counting to the instances at the time a forecast is made. The blue probability is $1/2$ initially and $k/(k+1)$ at the second readout.
2. Start with equal mass on initial instances and, at branching, divide each parent's mass equally among its successors. The blue probability is $1/2$ at both times.

Both rules respect relabeling of the complete physical diagram and permutation of identical siblings. Both use exactly the same physical counts. There is a sharp test separating them. Require one probability law on paths of personal continuation, supported on actual links, and ordinary conditioning on accumulated subjective information. The initial tag and final tag are the same random variable on every permitted path. All paths pass the second readout with the same new subjective information. By the tower property its probability cannot change. **No choice of normalized transition kernel** from the two parents can implement rule 1 at both readouts. Even decidedly nonuniform choices among the blue children leave the contradiction intact.

A defender of equal counting may reject the path premise, asking afresh about a random current instant at every readout. That gives a coherent pair of separate surveys. It does not give the conditional probabilities of the same reveal on one continuing path. Alternatively one may weight the initial blue subject by $k$ already, giving equal counting at the second readout and abandoning it at the first. This identifies precisely the extra decision needed. The proof uses no assumption about how a duplicated person ought to value a monetary payoff.

## Characterization

On a finite forest of possible continuations fix a prior $\pi$ on initial centers and a row-stochastic kernel on the children of each nonterminal node (include a cemetery state for termination). Multiply along paths and condition on the observed subjective records. This gives all dynamically coherent centered laws: given such a law take its initial marginal and conditional child probabilities, splitting nodes by history if necessary. The chain rule recovers the original law up to null histories. Symmetry under automorphisms of the fully marked tree forces equal probabilities only within the corresponding stabilizer orbits; orbit masses remain free. On a homogeneous sibling set that symmetry does fix the split.

More explicitly, suppose children inherit the same future binary tag event as the parent, identical siblings have equal mass and all readouts are uninformative. Uniform marginals over individual nodes at *both* levels (restrict the forest to positive-mass parents and their children) are possible exactly when all positive-mass parents have the same number of children, for a tree with one parent per child. Each parent must have mass its number of children divided by the total child count. Conversely constant multiplicity and equal splitting suffice. In particular uniformity cannot be justified simultaneously by enumeration at every time, persistence and subjective indistinguishability alone.

The ambiguity persists without duplication. With a physically specified but unobserved environmental mark $b_i$, let $\mu_i$ be the regulated third-person instance weights. At an initial readout the family

$$
 \pi_i(\eta)=\frac{\mu_i e^{\eta b_i}}{\sum_j\mu_j e^{\eta b_j}}
$$

is equivariant under joint permutations of centers with their marks, is additive under partitioning the measure into pieces with the same mark, and extends by the path rule. For binary mark and equal counts it predicts reveal probability $e^\eta/(1+e^\eta)$. All subjects use the same formula without knowing their own mark. Requiring invariance under exchanging the centers **while holding the physical marks fixed** imposes the stronger indifference postulate and sets $\eta=0$. Ordinary coordinate invariance does not do this. On regulated infinite populations the same examples work whenever both mark frequencies have nonzero limits, by replication of the finite protocol.

## Repetitions and empirical content

Pooling all matching instants over repeated universes and counting each once, as in [Azhar, Guth and Namjoo](https://arxiv.org/abs/2602.02667), estimates precisely the distribution for the counting rule. Pooling equal-mass initial subjects and following one continuation estimates the other rule. In the example replication leaves the discrepancy unchanged at every replication number. An actual external uniform draw would fix the law by experimental design. The subject's qualitative record before the reveal contains no such draw. Treating pooled calibration over current instants as mandatory is the substantive additional premise.

For a specified next-observation kernel $K_{iy}$ the predictive law is $\sum_i\pi_i K_{iy}$. Two rules are observationally indistinguishable for that experiment exactly when their difference annihilates $K$. Otherwise their likelihood ratio on the observed outcome updates the joint hypotheses. For example a blue reveal at the second readout has likelihood ratio $2k/(k+1)$ for counting versus continuation. Repeated trials require the joint path law; multiplying marginal likelihoods would be wrong for repeated observations of one persistent tag. This gives the scope of [the joint-hypothesis position](https://arxiv.org/abs/0906.0042): no unique rule follows from the physical ensemble and Bayesian coherence alone, and empirical comparisons can identify only predictively distinct choices.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
