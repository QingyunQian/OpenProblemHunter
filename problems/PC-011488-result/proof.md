# A finite-memory affinity can overcount visible dissipation

Use even state labels, natural logs and entropy in units of Boltzmann's constant. Assume stationary records with positive finite change intensities, recurrent retained sets in the component being sampled, well-defined reverse probabilities and finite quantities below. Trivial constant records have estimate zero. Discard waiting times in the likelihood but keep the physical clock in the rate.

## A comparison test from the first record

Let $`X` be the two-sided sequence at **changes** of the first label, under its event-stationary (Palm) law, and $`r` the changes per time. For a retained alphabet $`S`, mark index zero if $`X_0\in S` and the preceding visit to $`S` had a different label. From a mark, take the next visit to a different member of $`S`, repeatedly. Write $`G_S(w)` for the probability under the original Palm law of a mark at zero followed, including that mark, by the word $`w`. This can be computed entirely from the first sequence by summing cylinder probabilities over the gaps. Each gap after letter $`a` allows arbitrarily many letters outside $`S` or equal to $`a`, before the first prescribed different member of $`S`. The backward test is the same first-hit test for a preceding different label, with the nearest earlier member required to differ. In particular for the full alphabet all indices are marks.

Put $`h_S=\sum_a G_S(a)`, $`P^S_j(w)=G_S(w)/h_S` for length $`j` and $`D^S_j=D(P^S_j\Vert(P^S_j)^R)` where $`R` reverses words. Counting marks proves that the new intensity is $`r h_S` and that these are exactly its Palm words. The same mark construction on raw visits shows that nested last-visit filters compose, also for disjoint multi-state regions. The initial prefix before the first visit is immaterial.

Define

```math
B_S=\sum_{|w|=k+1}G_S(w)\log
\frac{G_S(w)G_S((w_{2:k+1})^R)}
{G_S(w^R)G_S(w_{1:k})}.
```

This is a test in first-record statistics, generally requiring unbounded gap lengths even for fixed $`k`. The log is precisely the forward conditional log probability minus its counterpart for the reversed word. Stationarity gives $`B_S=h_S(D^S_{k+1}-D^S_k)`. The order-$`k` affinity rate is $`rB_S`. Thus the sign of $`B_{M_2}-B_{M_1}` decides all three cases. Equivalently a gain in information per change must exceed the reciprocal thinning factor for the rate to rise, with the difference test also covering zero values.

## What makes this a lower bound?

For a general stationary microscopic dynamics let $`\sigma` be its physical path relative-entropy rate against time reversal, as supplied by local detailed balance with the correct reversed experiment. Suppose the label sequence has relative entropy rate per event $`d=\lim_j D_j/j`. Write $`r_S=r h_S`, suppress the superscript and let $`L=\sigma-r_S d`. The necessary and sufficient condition is

```math
r_S[(D_{k+1}-D_k)-d]\le L.
```

Here $`L` has a path interpretation whenever the observation on a finite time window commutes with reversal up to negligible endpoints and its projected relative entropy per time converges to $`r_S d`. It is the asymptotic conditional path KL per time by the chain rule. These hypotheses apply to the list of successive distinct, time-even regions visited (reverse that list, without attaching last-visit dwelling times), subject to the stated rate limit. They should be checked for other detector models. In particular true order at most $`k` makes the increment equal to $`d` by the Markov factorization. This suffices under data processing and gives exactness when $`L=0`. A fixed low-order observed marginal alone does not specify hidden dissipation. An independent unobserved driven ring can increase it arbitrarily.

Here is a **finite-block** version requiring no infinite-word limit for a finite irreducible Markov jump network with bidirectional edges. Trace the microscopic chain on the union of retained states by erasing time outside it, keeping distinct microstates within each label. Its generator is the Schur complement on eliminating the omitted states, from summing first-return paths. Use stationary weights $`\pi` restricted **without renormalization**, so all fluxes are per original time. Write $`f_{ij}=\pi_i q^{\rm tr}_{ij}` for off-diagonal trace flows and $`\sigma_T=\sum f_{ij}\log(f_{ij}/f_{ji})`. Then $`\sigma_T\le\sigma`. Indeed group stationary microscopic excursions between successive retained visits by endpoints, including single jumps and returns to the same site. Their flux ratio against reversal telescopes to the product of stationary edge flow ratios, since internal branching denominators cancel. Summing their log ratios weighted by excursion flux counts every microscopic jump once. Log-sum gives the inequality, with equality exactly for constant ratio within each endpoint class (one on returns).

Split $`\sigma_T=C+I` according as an edge changes the label or stays inside. Both are nonnegative. For $`n\ge1` start at a typical label-changing trace edge and keep the entire microscopic jump word through and including the $`n`th such edge, omitting holding times. Reverse this stopped word, including its two boundary edges. Let $`c_n` be the conditional KL between these laws given the $`n+1` labels, averaged under the forward label law. Then

```math
D_{n+1}=\frac{nC+(n-1)I}{r_S}-c_n.
```

Indeed a microscopic word has probability equal to the initial crossing flux divided by $`r_S`, times transition branching fractions at all intermediate sites. Reversal cancels the same intermediate exit rates, leaving the product of edge flux ratios. Palm stationarity counts $`n` crossings and $`n-1` complete inter-crossing intervals, each interval contributing mean $`I/r_S` in internal log ratios by stationary reward counting. Apply the KL chain rule. Parallel microscopic channels can be retained as edge marks before projecting them away.

Thus order one always bounds from below, with deficit $`\sigma-\sigma_T+I+r_S c_1`. For every $`k\ge2` the exact deficit is

```math
\sigma-\sigma_T+r_S(c_k-c_{k-1}).
```

Nonnegative means a bound and zero means consistency. For a change of retained set the smaller deficit gives the larger estimate. In particular even if tracing is lossless, the **difference** of two nonnegative conditional losses can have either sign.

## A strict hierarchical example

In cyclic order label nine microscopic sites


```math
A,\ G,\ B,\ C,\ D,\ B,\ A,\ E,\ F.
```


Write $`p+q=1`, $`p>q>0`. Ordinary clockwise and reverse rates are $`p,q`. On the two edges through $`G` use rates from its predecessor and successor into $`G` of $`2p,2q`, respectively, and both rates out equal to one. This is locally balanced with log rate ratios as medium entropy increments. Uniform stationary weights follow by the same net current $`(p-q)/9` on every edge. The sole fundamental cycle has affinity $`8\log(p/q)`, so $`\sigma=8(p-q)\log(p/q)/9`.

Initially observe all labels. Every undirected edge has a unique label pair. One transition identifies its microscopic edge, so word KL grows by exactly $`\sigma` per unit time at every order (all edges are crossings and all $`c_n=0`).

Now remove $`G`. The trace has ordinary rates $`p,q` even on the joined edge, since departure to $`G` succeeds with probability $`1/2`. The new alphabet reads `ABCDBAEF` around eight sites. Its change rate is $`8/9`. Write $`a=(p-q)\log(p/q)`. Exactly two edges share the unordered pair $`AB` with opposite orientation. Their aggregated fluxes balance, giving $`D_2=3a/4`. But **every** triple has the full forward/reverse likelihood ratio. Backtracks are palindromes with ratio one, and the eight clockwise triples

`ABC BCD CDB DBA BAE AEF EFA FAB`

are distinct and disjoint from their reverses. Hence $`D_3=2a` and the second-order estimate is

```math
(8/9)(2a-3a/4)=5\sigma/4.
```

In fact every adjacent triple determines the sum of the two signed steps. Summing these local sums gives twice the total displacement up to two endpoint steps, so the microscopic log ratio is determined by a long observed word up to a bounded error. Log-sum then loses at most that bounded error. The full sequence retains the microscopic rate. No dissipative cycle is hidden even by this stronger rate criterion. In this example the low-order estimate fails precisely because pair information lost at one order is recovered at the next.

For comparison, from the eight-site record retain only $`C,D,E,F`. The estimate becomes exact for every order. The gaps are simple arcs with fixed endpoint affinity since backtracks cancel, and the retained microstates are unique. This raises order one and lowers order two. Going straight from nine sites to these four leaves every order unchanged. Retaining just two labels instead gives zero by alternation. These comparisons separate the validity of a finite-order approximation from the visibility of cycles and from the composition of last-visit filters.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
