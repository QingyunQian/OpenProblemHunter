# The time and alternation tradeoff on the same leaf assignment

Fix **any** admissible height function $`h`$. Use the projection distribution of [the main proof](proof.md) independently across lengths, with independent fair root bits. Give nonaddresses value zero as in the question. Throughout, times include the cost of writing queries. Logs are base two.

**Theorem.** With probability one, for every alternating oracle machine deciding the resulting language, there is a sequence with $`h(n)\to\infty`$ on which

```math
\boxed{\quad (d(n)+1)\log(n+T(n))\ \ge\ 2^{-16} h(n)\log n .\quad}
 \tag{1}
```

Here $`T`$ is the maximum running time on a path on $`1^n`$, and $`d`$ is the maximum switch count on a path on the same input. These two maxima may be attained on different paths. No time clock has to be given to the construction.

Conversely, for $`1\le q\le h`$, there is a decision algorithm with time $`n^{O(q)}`$ and at most $`2(\lceil h/q\rceil-1)`$ switches. It works on **every** legal assignment, including the same ones that give (1). The choice of $`q`$ can be made uniformly from $`1^n`$ in polynomial time. Small heights and the empty tree of height zero may be handled directly.

Thus for polynomial time the switch count is linear in the height along a subsequence. More generally, grouping levels gives a matching tradeoff up to absolute factors in the product in (1), including deterministic evaluation when $`q=h`$.

## 1. Uniformity in the switch and time budgets

Set $`\epsilon=2^{-16}`$. At length $`n`$, for every nonnegative integer $`s`$ with $`s+1\le\epsilon h`$, put

```math
v=\frac{\epsilon h}{s+1},\qquad t_s=\lfloor n^v\rfloor,\qquad
 b=\left\lceil6\log_n(n+t_s)\right\rceil,\qquad W=n^b,\qquad B=8b+20 .
```

We consider large $`n`$ with at least one such index. We have $`v\ge1`$, $`b\le13v`$, $`B\le124v`$, $`\log W=O(\log^2 n)`$ and $`B=O(\log n)`$ uniformly. In particular, if $`D\le s+8`$ then $`B(D-1)<h`$.

For later use consider any alternating layered AND/OR formula of depth $`2\le D\le s+8`$, bottom width at most $`W`$ and size at most $`2^W`$. With other lengths fixed, it agrees on both coupled root evaluations except with probability $`o(1/\log n)`$, uniformly in the formula and $`s`$. Here and below a coupled pair uses the same projections and differs in its top bit. We detail how to use the main proof with this larger width. Write $`m`$ for a secret length and $`\nu`$ for the smallest secret length of a batch.

* In Section 1 there, the number of joint secret choices per group of first terms contributes at most $`(2W^2)^l`$ for $`l`$ marked blocks. Its logarithm per block is $`O(\log^2 n)=o(m)`$ as $`m\ge\sqrt n`$. The other losses per block are at most $`1+m/15+O(\log n)`$ in base-two logarithms. Since $`0.34+1/15<1/2`$, the bound $`2^{-ml/2}`$ remains valid.
* The additive-width iteration of Section 2 still leaves fewer than $`t`$ coordinates with $`J=\lfloor t/4\rfloor`$ allowed light blocks per layer. For large $`n`$, $`16/\sqrt n\le n^{-1/3}`$. Our choice of the longer batch length $`8b+20`$ gives

```math
2W^2(16/\sqrt n)^{B}\le 2 n^{2b-(8b+20)/3}=o(1),\qquad
 J/(1-16/\sqrt n)\le t/2 .
```

Consequently the deletion argument gives $`B2^{-\nu t/8}`$ for every $`t\ge1`$.
* In the path encoding of Section 3 the logarithmic loss per queried coordinate is at most $`\nu/15+O(\log^2 n)`$. The factors from summing over path lengths and deletion layers can also be absorbed, since $`\log W+\log B=O(\log^2 n)=o(\nu)`$. The probability of failing to switch to decision depth below $`W`$ is still at most $`2^{-\nu W/40}`$.
* Switching $`D-2`$ times incurs total failure probability at most

```math
D\,2^{O(W\log n)-\sqrt n\,W/40}.
```

The absolute implied constant suffices since each replacement uses at most $`2^W`$ terms of width at most $`W`$. The remaining depth-two formula distinguishes the coupled roots with additional probability at most $`2B2^{-\sqrt n/8}`$ by the final first-term argument of Section 4. Both errors are $`o(1/\log n)`$.

The full-path encoding is unchanged. In particular the exponentially many candidate term indices still cost no record bits.

## 2. Detecting a clock that actually fits

Fix one alternating machine, with no prescribed clock or switch function. At each $`s`$ consider two Boolean functions of the oracle.

* $`F_s`$ is the answer after truncating at time $`t_s`$ or on an attempted $`(s+1)`$st switch, using rejection at a truncation.
* $`E_s`$ detects the existence of **any** path that would be truncated. All branches of a universal state as well as all branches of an existential state are tested for this purpose.

For fixed outside answers, $`F_s`$ is represented by a formula of the preceding size and depth. Use one string of choices for each same-type phase and an initial dummy phase if needed. Given the strings, unroll adaptive oracle answers into a decision tree of depth at most $`t_s`$, with width at most $`t_s`$ in either normal form. The quantifiers expand to alternating gates, giving depth at most $`s+8`$ after padding or merging and log size $`O((s+3)(t_s+1))\le W`$. Constants may depend on the fixed machine. For $`E_s`$ a single existential string can describe the entire path. Use the DNF of each resulting deterministic tree and combine by OR. This gives depth two within the same bounds. The two functions are finite even for a machine which fails to halt on some oracles.

Define a predictor by returning $`F_s`$ at the **least** index for which $`E_s=0`$, or zero if no such index exists. On the coupled evaluations, with probability $`1-o(1)`$ all $`F_s,E_s`$ agree simultaneously by the preceding estimates and a union bound over $`O(\log n)`$ indices. Therefore the predictor agrees with a fair root with probability at most $`1/2+o(1)`$, uniformly in the fixed outside blocks. This avoids treating the actual time and switch count as independent of the tree.

If the machine is a decider and the predictor is wrong, no tested budget fits, since the answer under any fitting budget is the genuine machine answer. If $`d+1>\epsilon h`$ then (1) already holds. Otherwise take $`s=d`$. Failure to fit means $`T>t_d`$ and hence $`T>n^{\epsilon h/(d+1)}`$, which gives (1).

## 3. Infinitely many hard lengths

For this fixed machine, select a deterministic subsequence of increasing heights, with all predictor success bounds at most $`3/4`$. Choose each next length outside the finite collection of tree lengths addressable in any previous predictor's truncations. This is possible even for nonmonotone unbounded $`h`$. Each predictor and its correctness depend on finitely many blocks. Condition on all blocks except the current one. Earlier success events are then fixed, and the conditional probability of success here is at most $`3/4`$. The probability of success throughout any $`k`$ consecutive chosen tests is at most $`(3/4)^k`$. Taking a union over starting indices gives infinitely many failures almost surely. Countability of machine descriptions gives the assertion simultaneously. Validity of the tree distribution holds at every length.

## 4. Grouped evaluation

At an internal node the code children at the standard basis indices give every bit of the selected data address. Reading these values followed by the data child at that address computes the node deterministically. Unfold for $`q`$ levels. This is a deterministic computation making at most $`(n+1)^q`$ adaptive boundary requests, each addressed in polynomial time in $`n`$. On the last group, answer those requests directly at the leaves.

For each preceding group, process a claim that its root has a specified bit, starting with bit one at the overall root. Existentially guess the answers in order, maintaining the list of requested addresses and guessed bits, and check that the deterministic calculation gives the specified bit. Universally challenge one entry in the list. Continue with the named boundary node and its guessed value as the next claim. Unused challenge indices can accept. The truthful transcript proves every true claim, and a transcript reporting a wrong result must contain a false boundary answer even for adaptive queries, by considering the first divergence. Induction proves soundness. The last group is deterministic and all earlier groups cost at most two switches apiece. Copying or scanning transcripts costs only $`n^{O(q)}`$ time along any path.

All ingredients specific to the code-tree distribution and the original quantum algorithm are as in [Mantri](https://arxiv.org/abs/2610.37635) and the [main paper](proof.md). The clock selector, uniform growing-width estimates and tradeoff use only the legal assignments of the question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
