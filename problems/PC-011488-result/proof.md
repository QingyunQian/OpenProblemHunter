# A finite-memory affinity can overcount visible dissipation

Use even state labels, natural logs and entropy in units of Boltzmann's constant. Assume stationary records with positive finite change intensities, recurrent retained sets in the component being sampled, well-defined reverse probabilities and finite quantities below. Trivial constant records have estimate zero. Discard waiting times in the likelihood but keep the physical clock in the rate.

Schwarz, Kolomeisky and Godec [arXiv:2410.11819](https://arxiv.org/abs/2410.11819), abstract and Appendix A, already showed that an insufficient-order estimate can overestimate the entropy production of a lumped system, specifically at order two. The additional example below starts with an exact estimate **at the same order**, deletes one recorded milestone, and gives a closed-form ratio $`5/4`$ even though the full sequence remains lossless. The probability tests in the first section are reformulations using complete first-record statistics. They do not give a universal decision from a few marginals or a classification of arbitrary detectors.

## A comparison test from the first record

Let $`X`$ be the two-sided sequence at **changes** of the first label, under its event-stationary (Palm) law, and $`r`$ the changes per time. For a retained alphabet $`S`$, mark index zero if $`X_0\in S`$ and the preceding visit to $`S`$ had a different label. From a mark, take the next visit to a different member of $`S`$, repeatedly. Write $`G_S(w)`$ for the probability under the original Palm law of a mark at zero followed, including that mark, by the word $`w`$. This can be computed entirely from the first sequence by summing cylinder probabilities over the gaps. Each gap after letter $`a`$ allows arbitrarily many letters outside $`S`$ or equal to $`a`$, before the first prescribed different member of $`S`$. The backward test is the same first-hit test for a preceding different label, with the nearest earlier member required to differ. In particular for the full alphabet all indices are marks.

Put $`h_S=\sum_a G_S(a)`$, $`P^S_j(w)=G_S(w)/h_S`$ for length $`j`$ and $`D^S_j=D(P^S_j\Vert(P^S_j)^R)`$ where $`R`$ reverses words. Counting marks proves that the new intensity is $`r h_S`$ and that these are exactly its Palm words. The same mark construction on raw visits shows that nested last-visit filters compose, also for disjoint multi-state regions. The initial prefix before the first visit is immaterial.

Define


```math
B_S=\sum_{|w|=k+1}G_S(w)\log
\frac{G_S(w)G_S((w_{2:k+1})^R)}
{G_S(w^R)G_S(w_{1:k})}.
```


This is a test in first-record statistics, generally requiring unbounded gap lengths even for fixed $`k`$. The log is precisely the forward conditional log probability minus its counterpart for the reversed word. Stationarity gives $`B_S=h_S(D^S_{k+1}-D^S_k)`$. The order-$`k`$ affinity rate is $`rB_S`$. Thus the sign of $`B_{M_2}-B_{M_1}`$ decides all three cases. Equivalently a gain in information per change must exceed the reciprocal thinning factor for the rate to rise, with the difference test also covering zero values.

## What makes this a lower bound?

For a general stationary microscopic dynamics let $`\sigma`$ be its physical path relative-entropy rate against time reversal, as supplied by local detailed balance with the correct reversed experiment. Suppose the label sequence has relative entropy rate per event $`d=\lim_j D_j/j`$. Write $`r_S=r h_S`$, suppress the superscript and let $`L=\sigma-r_S d`$. The necessary and sufficient condition is


```math
r_S[(D_{k+1}-D_k)-d]\le L.
```


Here $`L`$ has a path interpretation whenever the observation on a finite time window commutes with reversal up to negligible endpoints and its projected relative entropy per time converges to $`r_S d`$. It is the asymptotic conditional path KL per time by the chain rule. These hypotheses apply to the list of successive distinct, time-even regions visited (reverse that list, without attaching last-visit dwelling times), subject to the stated rate limit. They should be checked for other detector models. In particular true order at most $`k`$ makes the increment equal to $`d`$ by the Markov factorization. This suffices under data processing and gives exactness when $`L=0`$. A fixed low-order observed marginal alone does not specify hidden dissipation. An independent unobserved driven ring can increase it arbitrarily.

Here is a **finite-block** version requiring no infinite-word limit for a finite irreducible Markov jump network with bidirectional edges. Trace the microscopic chain on the union of retained states by erasing time outside it, keeping distinct microstates within each label. Its generator is the Schur complement on eliminating the omitted states, from summing first-return paths. Use stationary weights $`\pi`$ restricted **without renormalization**, so all fluxes are per original time. Write $`f_{ij}=\pi_i q^{\rm tr}_{ij}`$ for off-diagonal trace flows and $`\sigma_T=\sum f_{ij}\log(f_{ij}/f_{ji})`$. Then $`\sigma_T\le\sigma`$. Indeed group stationary microscopic excursions between successive retained visits by endpoints, including single jumps and returns to the same site. Their flux ratio against reversal telescopes to the product of stationary edge flow ratios, since internal branching denominators cancel. Summing their log ratios weighted by excursion flux counts every microscopic jump once. Log-sum gives the inequality, with equality exactly for constant ratio within each endpoint class (one on returns).

Split $`\sigma_T=C+I`$ according as an edge changes the label or stays inside. Both are nonnegative. For $`n\ge1`$ start at a typical label-changing trace edge and keep the entire microscopic jump word through and including the $`n`$th such edge, omitting holding times. Reverse this stopped word, including its two boundary edges. Let $`c_n`$ be the conditional KL between these laws given the $`n+1`$ labels, averaged under the forward label law. Then


```math
D_{n+1}=\frac{nC+(n-1)I}{r_S}-c_n.
```


Indeed a microscopic word has probability equal to the initial crossing flux divided by $`r_S`$, times transition branching fractions at all intermediate sites. Reversal cancels the same intermediate exit rates, leaving the product of edge flux ratios. Palm stationarity counts $`n`$ crossings and $`n-1`$ complete inter-crossing intervals, each interval contributing mean $`I/r_S`$ in internal log ratios by stationary reward counting. Apply the KL chain rule. Parallel microscopic channels can be retained as edge marks before projecting them away.

Thus order one always bounds from below, with deficit $`\sigma-\sigma_T+I+r_S c_1`$. For every $`k\ge2`$ the exact deficit is


```math
\sigma-\sigma_T+r_S(c_k-c_{k-1}).
```


Nonnegative means a bound and zero means consistency. For a change of retained set the smaller deficit gives the larger estimate. In particular even if tracing is lossless, the **difference** of two nonnegative conditional losses can have either sign.

## Details of the stopped-word calculation

Let $`q`$ be the original generator and $`e_i=-q_{ii}`$. The intensity of a specific excursion $`(i_0,\ldots,i_m)`$ from retained to retained with omitted interior is

```math
\pi_{i_0}q_{i_0 i_1}\prod_{j=1}^{m-1}q_{i_j i_{j+1}}/e_{i_j}.
```

Every original jump occurs in just one excursion in a stationary bi-infinite realization. The product of the forward and reverse branching denominators cancels in the ratio. Summing intensities for distinct endpoints gives exactly $`f_{i_0 i_m}`$, including all loops through omitted states. Excursions returning to their own starting site are one class per site with the same total intensity in reverse. All excursions have finite expected length by finiteness and irreducibility. Thus grouping excursions is a direct application of log-sum on finite-mass measures. The equality case holds when within each class the ratios coincide, including on the returning classes.

Now write $`Q=q^{\rm tr}`$ and $`e'_i=-Q_{ii}`$. Let $`\Gamma_n`$ consist of the finite oriented paths $`\gamma=(i_0,\ldots,i_m)`$ whose first and last edges cross labels and which have exactly $`n`$ crossings. For $`n=1`$ this is one edge. With $`\ell`$ denoting the region map, put $`r_S=\sum_{\ell(i)\ne\ell(j)} f_{ij}`$. On $`\Gamma_n`$ define

```math
P_n(\gamma)=\frac{f_{i_0 i_1}}{r_S}
   \prod_{j=1}^{m-1}\frac{Q_{i_j i_{j+1}}}{e'_{i_j}},
 \qquad P_n^-(\gamma)=P_n(\gamma^R).
```

The first law is normalized since it selects a stationary crossing by intensity and stops when crossing $`n`$ occurs, almost surely. Reversal is a bijection of this same countable set. The compressed label word $`Y`$ commutes with reversal, because consecutive equal labels are collapsed without attaching durations. Its first letter here is the pre-crossing letter. Event stationarity makes its marginal the same Palm word law as starting with the preceding recorded mark. Direct cancellation gives

```math
A(\gamma)=\log(P_n(\gamma)/P_n^-(\gamma))
 =\sum_{j=0}^{m-1}\log(f_{i_j i_{j+1}}/f_{i_{j+1} i_j}).
```

Indeed the intermediate exit rates agree on both paths, and stationary weights telescope. The mean contribution from each crossing is $`C/r_S`$. To count an internal edge $`ij`$, allocate every occurrence to the last crossing strictly before it. Each receives exactly one allocation. Equivalently count over a long stationary time interval, divide by the crossing count, and use the ergodic theorem. The two boundary intervals have negligible mean contribution because all hitting times here have exponential tails. Hence each complete gap contains $`f_{ij}/r_S`$ such occurrences on average, and there are precisely $`n-1`$ gaps. Thus $`\mathbb E A=(nC+(n-1)I)/r_S`$.

For a label word $`y`$ put $`p_y=P_n(Y=y)`$ and $`q_y=P_n^-(Y=y)=p_{y^R}`$. On its fibre write $`P_n=p_y P_{n|y}`$ and $`P_n^-=q_y P_{n|y}^-`$. Splitting the logarithm and summing gives

```math
\mathbb E A
 =D_{n+1}+\sum_y p_y D(P_{n|y}\Vert P_{n|y}^-)
 =D_{n+1}+c_n.
```

At $`n=1`$ this gives $`r_S D_2=C-r_S c_1`$ since $`D_1=0`$. At $`k\ge2`$ subtraction gives

```math
r_S(D_{k+1}-D_k)=C+I-r_S(c_k-c_{k-1}).
```

Subtracting from the microscopic rate gives the two deficits stated above. Neither uses a convergence assumption on finite-memory increments.

## A graph test for loss of the full sequence rate

There is also a structural test, independent of the word-probability comparison. It applies to the finite bidirectional trace chain just used, provided at least one edge crosses a label. Set $`a_{ij}=\log(f_{ij}/f_{ji})`$. Make a finite graph on pairs $`(i,i')`$ having the same label. Include the following reversible edges with antisymmetric weights.

* Move one coordinate along any internal edge. The weight is $`a_{ij}`$ for a move of the first coordinate and $`-a_{i'j'}`$ for the second.
* Move both along crossing edges to the same new label. The weight is $`a_{ij}-a_{i'j'}`$.

Two paths reading the same reduced label word can be synchronized this way, interleaving the internal moves in each gap. The accumulated weight is their affinity difference.

**Sufficient for no loss.** If the weights sum to zero on every graph cycle, integrate them along a spanning tree in each component to obtain a bounded potential. The affinity difference between any two lifts of a word is bounded by the largest potential range $`K`$. The projected log ratio lies between the minimum and maximum of the lifted log ratios by taking the ratio of sums. Hence $`0\le c_n\le K`$ for every $`n`$, and $`r_SD_{n+1}/n\longrightarrow\sigma_T`$. With lossless tracing the full sequence retains $`\sigma`$. For the finite-order estimator an additional sufficient condition is that the observed sequence is Markov of order at most $`k`$, since the block increments then stabilize at the rate.

**Sufficient for strict loss.** Suppose a nonzero-weight cycle lies in a component meeting the diagonal. Go from a diagonal vertex to that cycle, traverse it, and return by the inverse access path. This gives two microscopic paths with identical endpoints and identical reduced label word but different affinities. Pad both identically at each end so the first and last edges are fixed crossing edges separated by some $`d\ge1`$ gaps. Such padding exists by connectivity and bidirectionality. Conditioning on these boundary edges and on the label word, both lifts have positive probability, and the two conditional laws disagree because their likelihood ratios differ.

In detail, in a block of $`n`$ crossings reveal the microscopic oriented edges at positions $`1,1+d,1+2d,\ldots`$ within the block and also the last edge. Given all these edges and all observed labels, the interiors of the resulting bridges are independent under each law. This follows by factoring the displayed product for $`P_n`$ or $`P_n^-`$ at the specified edges. The stopping and label conditions restrict each bridge separately. For the reversed law the bridge factors are read backwards, with the same fixed boundary data reversed. Boundary factors cancel in conditional probabilities. Each complete $`d`$-gap bridge therefore contributes the same positive **mean** conditional KL $`\delta`$ by Palm stationarity and the padded example of positive probability. The chain rule first revealing the specified edges gives

```math
c_n\ge\lfloor (n-1)/d\rfloor\delta .
```

Thus $`\limsup_n r_S D_{n+1}/n<\sigma_T`$. If every component meets the diagonal these two tests are exhaustive. I make no converse claim for a discrepant cycle confined to a disconnected off-diagonal component.

This distinction matters in the example below. A guarantee for full sequence information need not hold for an increment at a fixed order.

## A strict hierarchical example

In cyclic order label nine microscopic sites



```math
A,\ G,\ B,\ C,\ D,\ B,\ A,\ E,\ F.
```



Write $`p+q=1`$, $`p>q>0`$. Ordinary clockwise and reverse rates are $`p,q`$. On the two edges through $`G`$ use rates from its predecessor and successor into $`G`$ of $`2p,2q`$, respectively, and both rates out equal to one. This is locally balanced with log rate ratios as medium entropy increments. Uniform stationary weights follow by the same net current $`(p-q)/9`$ on every edge. The sole fundamental cycle has affinity $`8\log(p/q)`$, so $`\sigma=8(p-q)\log(p/q)/9`$.

Initially observe all labels. Every undirected edge has a unique label pair. One transition identifies its microscopic edge, so word KL grows by exactly $`\sigma`$ per unit time at every order (all edges are crossings and all $`c_n=0`$).

Now remove $`G`$. The trace has ordinary rates $`p,q`$ even on the joined edge, since departure to $`G`$ succeeds with probability $`1/2`$. The new alphabet reads `ABCDBAEF` around eight sites. Its change rate is $`8/9`$. Write $`a=(p-q)\log(p/q)`$. Exactly two edges share the unordered pair $`AB`$ with opposite orientation. Their aggregated fluxes balance, giving $`D_2=3a/4`$. But **every** triple has the full forward/reverse likelihood ratio. Backtracks are palindromes with ratio one, and the eight clockwise triples

`ABC BCD CDB DBA BAE AEF EFA FAB`

are distinct and disjoint from their reverses. Hence $`D_3=2a`$ and the second-order estimate is


```math
(8/9)(2a-3a/4)=5\sigma/4.
```


In fact every adjacent triple determines the sum of the two signed steps. Summing these local sums gives twice the total displacement up to two endpoint steps, so the microscopic log ratio is determined by a long observed word up to a bounded error. Log-sum then loses at most that bounded error. The full sequence retains the microscopic rate. No dissipative cycle is hidden even by this stronger rate criterion. In this example the low-order estimate fails precisely because pair information lost at one order is recovered at the next.

For comparison, from the eight-site record retain only $`C,D,E,F`$. The estimate becomes exact for every order. The gaps are simple arcs with fixed endpoint affinity since backtracks cancel, and the retained microstates are unique. This raises order one and lowers order two. Going straight from nine sites to these four leaves every order unchanged. Retaining just two labels instead gives zero by alternation. These comparisons separate the validity of a finite-order approximation from the visibility of cycles and from the composition of last-visit filters.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
