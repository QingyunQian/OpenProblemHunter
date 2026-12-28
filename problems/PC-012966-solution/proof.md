# Conditional rank curves from hand-selected groups and fitted usage shares on Brown

[The review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9086#issuecomment-8105451526) gives training shares 0.990 for nine modals and 0.672 for three third-singular forms. It reports the additive-half comparison and raw sorted train/test slopes 0.969/0.968, reversed on exchanging the splits. The training histogram is already closer than the inventory mixture. The slope here describes the fitted mixture.

The idea is to draw a grammatical use before drawing a word. A finite inventory of alternatives for a particular use has its own budget of probability. Thus *is* competes with the other members of a tiny inventory for one budget, and *makes* with hundreds of ordinary verbs for another. This predicts a curvature change even when both draws use very smooth choice laws. I give a three-way corpus experiment, including a category where my model loses to one Zipf–Mandelbrot (ZM) law.

## The distribution

Condition on a dictionary ordered by familiarity, estimated once from independent rank texts. Draw a class $`c`$ with probability $`\pi_c`$, a slot $`j`$ with probability $`m_{cj}`$ and a rank $`r`$ within that slot. For a closed list of $`M`$ ordinary alternatives assign

```math
q_j(r)=\exp[-a_j(r-1)]/Z_j,\quad 1\le r\le M.
```

This is the maximum-entropy law given mean list position. With a geometric stopping probability it is also sequential search conditioned on success by position $`M`$. Use equal probabilities in the residual spelling inventories of determiners and modals, for which a meaningful internal ordering would be hard to learn.

For a productive or longer lexical list let $`t=\log r`$, $`T=\log M`$ and $`z=t^2/(2T)`$. Use

```math
q_j(r)=\exp[-a_j(t-z)-b_j z]/Z_j.
```

A singleton always has probability one. Here addressing one of $`r`$ alternatives has a cost in log units. Allow its marginal cost to change linearly from $`a_j`$ at the head to $`b_j`$ at the end, giving the displayed integrated cost. Equivalently maximize entropy subject to upper bounds on the mean of the two nonnegative statistics $`t-z,z`$. Lagrange multipliers give the displayed exponential family, and concavity of entropy gives the maximum. A single power is the special case $`a_j=b_j`$. For both laws $`Z_j`$ normalizes the finite sum. This is a model of token marginals and can generate iid draws. It makes no claim about sentence order.

Collapse spelling identities **before** ranking the mixture. With $`r_{cj}(w)`$ the within-slot rank of word $`w`$,

```math
p_c(w)=\sum_{j:w\in j}m_{cj}q_j(r_{cj}(w)),\qquad
 p(w)=\sum_c\pi_c p_c(w).
```

For example preposition and conjunction uses of the same spelling both contribute to IN. To obtain population rank probabilities sort these vectors. For an independent split-rank comparison read them in dictionary order instead.

Why can effective ZM parameters vary? For disjoint inventories the number of words at least as probable as $`x`$ is exactly

```math
R_c(x)=\sum_j\sum_{r=1}^{M_j}{\bf1}\{m_{cj}q_j(r)\ge x\}.
```

Each geometric contribution for $`a_j>0`$ is the integer part of $`1+\log(m_{cj}/(xZ_j))/a_j`$ clipped to $`[0,M_j]`$. Productive lists use the inverse of the displayed quadratic cost. Each component switches on at its own head and saturates at its own end. In a gap the inverse curve drops abruptly. When a slot of mass $`m`$ is split among three forms its typical head scale can be orders of magnitude larger than for a dispersed slot. A ZM projection must trade off these different scales. Its adjacent ratio is constrained to $`[(r+\beta)/(r+1+\beta)]^\alpha`$, increasing with rank. A drop that sharpens when a slot runs out evades that constraint. Even an equal-probability residual list can appear internally uneven from sampling. The formulas with sums over spelling identities also cover overlapping lists.

## Corpus experiment

I use the original tagged Brown files distributed by NLTK. The six names below are functional counterparts of the review's Penn classes. This is a separate test with the Brown tags. Lowercase tokens, keep ASCII alphabetic spellings and omit tag suffixes starting with a hyphen.

| class | Brown tags | slots |
|---|---|---|
|DT|AT, DT, DTI, DTS, DTX|*the*, indefinite pair *a/an*, four demonstratives, *no/every/some/any/each/another*, *either/neither*, residual|
|IN|IN, CS|*in/on/at/by/with/of/to/for/from*, subordinators, remaining prepositions|
|MD|MD|nine core modals, *dare/need/ought*, residual|
|NN|NN|single lexical list|
|VBN|VBN, BEN, HVN|ordinary participles, BE/HAVE forms|
|VBZ|VBZ, BEZ, DOZ, HVZ|ordinary third singular, BE/DO/HAVE forms|
|REST|everything else|one background list|

Use closed laws for regular determiner and modal groups, the nine core prepositions and BE/DO/HAVE groups. Tag membership does not guarantee syntactic auxiliary use on every occurrence. All remaining non-residual lists use the log cost. REST also uses that cost. The slot choices are linguistic hypotheses informed by the published examples and corpus inspection. They are not a blind preregistration.

Take the 500 files in filename order, cycling through A, B, A, C. There are 490861, 245278 and 245577 retained tokens by text split before dictionary restriction. A fixes slot membership, available spellings and all rank orders by counts, breaking ties by an ordering of hashes of spellings. Condition subsequent prediction and scoring on the observed spelling-class-slot triples in A. This retains 233804 B and 233777 C tokens. Estimate $`\pi`$ from B counts and slot masses by B counts plus half a count per slot within each class. Fit within-slot parameters on B by convex negative log likelihood in $`[0,60]`$ per coefficient. Score on C without fitting to its frequencies. The role-swap check trades B and C, keeping A fixed.

For comparison train a single finite ZM in each class in the fixed A order by maximum likelihood on B. For each shift $`\beta`$ solve for $`\alpha`$ by matching the mean of $`\log(r+\beta)`$ or using the constrained endpoint. Profile over $`\beta`$ numerically on $`[-.95,100]`$ using a grid in $`\log(1+\beta)`$ and local refinement. Bound $`\alpha`$ by $`[0,500]`$. Project the model onto the same family by replacing B frequencies with predicted probabilities in the fit. This estimates effective parameters by a common procedure. Values on a bound, especially the modal nearly exponential fit, should be interpreted as shape diagnostics.

## Predictions and residuals

The pairs below are $`(\alpha,\beta)`$ for B and for the predictive law. TV is half the absolute probability discrepancy summed over A rank bins $`[1,1],[2,3],[4,7],\ldots`$ against C. Gain is improvement over ZM in held-out log score, $`\sum_w f_C(w)\log_2(p_c(w)/p_{\rm ZM}(w))`$, in bits per retained class token. This last score uses individual words without binning.

|class|C coverage|$`\pi_c`$|B pair|model pair|TV, ZM|TV, model|gain|
|---|---:|---:|---|---|---:|---:|---:|
|DT|1.000|.1228|2.64, .61|2.65, .63|.024|.007|.0416|
|IN|1.000|.1552|2.65, 5.73|2.82, 6.85|.086|.096|−.0098|
|MD|1.000|.0134|32.12, 100|32.11, 100|.118|.037|.1156|
|NN|.925|.1636|1.28, 100|1.11, 43.82|.078|.067|.0116|
|VBN|.933|.0318|.89, .52|.91, .75|.136|.063|.0538|
|VBZ|.950|.0213|1.10, −.80|1.06, −.84|.085|.052|.0395|
|REST|.936|.4919|1.09, 2.56|1.09, 2.41|.060|.051|.0089|

* The first three VBZ forms carry .667 predicted versus .665 observed. Removing the special verb slot and reranking leaves only .084 predicted versus .100 observed in the lexical first three. The second rank alone carries .108 in the model, .129 in C and .073 in the single curve. A dominant special inventory drives the negative fitted shift. The BE/HAVE slot in VBN is only .091, giving much less curvature.
* DT has overlapping article and demonstrative probabilities at the head. Then several ordinary determiner choices remain, followed by the small disjunctive and residual inventories. At ranks 4–13 the model, data and ZM masses are .1303, .1374 and .1136. At 14–15 they are .00103, .00075 and .00342. Beyond 15 they are .000052, .000250 and .00772. This is a large change of regime even with nearly identical projected parameters.
* The nine regular MD choices take .9901 predicted versus .9900 observed and .9322 under ZM. The model gives its exchangeable residual spellings about $`1.45\times10^{-5}`$ each. Most are absent in C. The low mass is supported, while equality of the individual underlying frequencies is weakly identifiable at this sample size.
* A broad ordinary NN inventory yields a flatter head. Its shift is poorly reproduced. IN loses to ZM on both scores. In particular a geometric profile over the nine prepositions predicts .203 at the top against .256 observed. Reversing B and C preserves all seven signs of the gain.

## Pooling

The predicted mix over 28839 retained spellings has no global rank fit in its generation. For a descriptive exponent take minus the least-squares slope of log probability against log rank, with equal weight per rank from 10 through 1000.

|curve|exponent|mass at 1–10|1–100|1–1000|
|---|---:|---:|---:|---:|
|model in A order|1.005|.267|.507|.742|
|test in A order|1.046|.260|.511|.731|
|sorted model|1.006|.270|.508|.743|
|sorted test|.968|.261|.512|.744|
|all test spellings sorted, even unseen|.967|.248|.487|.709|
|model without merging slot identities|1.012|.257|.497|.729|
|six named classes alone, normalized and sorted|.998|.444|.648|.836|
|REST alone, normalized and sorted|1.033|.220|.482|.757|

In A ranks 1–10, DT and IN supply 39% and 30% of predicted mass. In ranks 101–1000 they supply 0.9% and 4.4%, while NN supplies 32%. This transition can hide sharp category residuals. The two last rows also show that pooling everything is unnecessary for a slope near one. The model improves pooled binned TV from .0539 for a directly fitted global ZM to .0443 and gains .00587 bits per token. Reversing B and C gives .0549 to .0377 and .00587 bits. These are modest descriptive improvements. In the reversed experiment a zero test frequency prevents an unmodified frozen-order log slope, marked `nan`.

The generative mechanism predicts conditional curves given lexical inventories and learned usage budgets. It does not explain the historical origins of those budgets, extend the unseen tail, establish a causal grammar, or claim that one English tagging convention transfers unchanged to another language. The pooled comparison explicitly tracks the excluded 4.8% of test tokens.

[The extractor](extract.py) reconstructs [count features](features.txt) from the pinned-digest Brown zip using `python3 -IB extract.py`. The features encode shared word identifiers, class, slot and three counts per row with no text order. [The checker](check.py) runs both fits and predictions from those features.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
