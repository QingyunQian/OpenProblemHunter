# A sharp tradeoff for a classically verifiable language

Here is a quantitative version of PC-6563. It uses a second choice of parameters for the game in [the main proof](proof.md). We give the changes in detail since the widths, query clocks and hint costs all grow.

**Theorem.** There is a Boolean oracle and a total unary language satisfying both the quantum decision and classical verification requirements such that every alternating oracle decider of the language has infinitely many unary inputs $`1^n`$ with

```math
(d(n)+1)\log(n+T(n))\ \ge\ 2^{-16} n\log n .
 \tag{1}
```

Here $`T`$ and $`d`$ are the maximum running time and maximum number of switches on paths for this input. They may be attained on different paths. No clock is given in advance. In particular every polynomial-time decider requires linearly many switches infinitely often.

For the **same** language and oracle, grouping $`q`$ levels gives time $`n^{O(q)}`$ with at most $`2\lceil n/q\rceil-2`$ switches, for every polynomial-time computable choice $`1\le q=q(n)\le n`$. Thus (1) is sharp up to constant factors in the product, all the way to a single existential phase. Logs are base two.

## 1. Widened game

Use the same height $`n`$, ordinary-row law and special-row rule as in Section 1 of the main proof, now with

```math
R=2^{n^2},\qquad J=2^n,\qquad p=1/(100n).
```

The number of vertices is $`2^{O(n^3)}`$. In addition to the two good-board conditions there, require that **every ordinary row has a zero among the first $`n^4`$ columns**. For large $`n`$ these columns exist. The extra failure probability is at most $`2^{O(n^3)}p^{n^4}=o(1)`$. The other two failure bounds remain negligible since they are exponentially small in $`pJ`$ and $`R`$ per row or board. The new condition concerns a separate alternating algorithm. The classical verifier still chooses from the entire row after the prover moves. Soundness on a zero remains at most $`2np=1/50`$.

Store the root and all the special indices in the same Forrelation format as Sections 4–5 of the main proof. There are $`2^{O(n^3)}`$ hint bits. The sign array length $`N=2^{n^4}`$, clipping scale $`\sigma=1/(20n^2)`$ and $`n^{14}`$ pairs per hint bit are unchanged. Addresses remain polynomial length. A special row name now has $`n^2`$ bits, a column has $`n`$ bits, and a path is a list of such pairs. Keep the same disjoint tags and prefix convention. The two separate bounds for encoding and reading in Section 4 still give simultaneous fixed-encoding margins with probability $`1-o(1)`$, and conditional reading error $`\exp(-\Omega(n^6))`$ per bit at these margins. The union bound for honest play needs only $`n^3`$ reads. Thus on valid blocks all three algorithms are uniform polynomial time, with the same error guarantees after taking the cutoff large enough. Validity means all three board conditions and all the hint margins.

## 2. A matching upper bound

For the alternating decider restrict the column choices to the first $`n^4`$ entries. The game still computes the root exactly with deterministic OR over rows and AND over the restricted columns. At a one the special row has all ones. At a zero the special row has all zeros and every ordinary row has a zero in the restricted set. Induction proves the assertion.

Group up to $`q`$ moves. Existentially write a strategy table for this group giving a row for every preceding column history within the group, starting at the current vertex. Such a table costs at most $`n^2\sum_{j<q}(n^4)^j`$ bits. Universally choose the column history through this group and go to the indicated boundary vertex. Repeat. In the last group, after guessing the table, deterministically check every column history and query the named leaf, requiring all answers to be one. Invalid universal indices can accept. This costs $`n^{O(q)}`$ along any path, including ordinary table access, and only the nonfinal groups require a universal phase. Quantification of the table before the column history implements exactly the strategies of the restricted game. Nonunary and inactive inputs are handled deterministically.

## 3. Testing all possible clocks at an input

Let $`\epsilon=2^{-16}`$. Fix any alternating machine, including machines with no a priori resource bounds. For each nonnegative integer $`s`$ with $`s+1\le\epsilon n`$ use the following parameters.

```math
v=\epsilon n/(s+1),\qquad t_s=\lfloor n^v\rfloor,\qquad
 W=(n+t_s)^6,\qquad L=\lfloor\sqrt n\rfloor,\qquad
 B=\lceil\log_L W\rceil .
```

In particular $`v\ge1`$, $`\log W=O(n\log n)`$, and $`B\le37v`$ for large $`n`$ since $`\log L\ge(\log n)/3`$. Thus $`(s+8)B+1\le n`$ for large $`n`$.

Define $`F_s`$ to be the answer on truncation at time $`t_s`$ or on attempting switch $`s+1`$, using rejection at truncations. Define $`E_s`$ to be one if **any** path, with all types of transitions allowed, would be truncated. All oracle bits outside the current length are fixed arbitrarily. By the phase simulation of Section 5 of the main proof, $`F_s`$ is a layered alternating AND/OR formula of depth at most $`s+8`$ and size at most $`2^W`$ with bottom width at most $`W`$. Indeed expanding one string of choices per phase followed by the decision tree for fixed strings costs log size $`O((s+3)(t_s+1))`$. The deterministic tree permits either normal form, including for adaptive queries. Use an initial dummy phase if needed. For $`E_s`$ simply guess an entire path existentially and combine the corresponding deterministic DNFs, giving depth two. Pad to depth at least two as needed.

Let $`A`$ output $`F_s`$ for the first $`s`$ with $`E_s=0`$, or zero if there is none. This is a fixed circuit in the block bits. It has depth $`O(n)`$, since the selector needs only a conjunction per proposed first index and a final OR. Negations go to the inputs by duality. Its size $`S`$ satisfies

```math
\log\log(S+4)=O(n\log n).
```

This bound suffices for handling the hints. To handle the game we will apply the switching estimate **separately** at each $`s`$, so large time allowances and large depths are never charged together there.

## 4. The estimates at growing depth

### Repeated copies

For the game-only step condition on any choice of identical fixed hint bits for both root values. Use the editing and decoding proof of Section 2 of the main paper with the new parameters. We have $`L^B\ge W`$, so the touched-leaf allocation and decoder apply without any change. In particular $`u`$ edits still require at most $`u`$ immediate-child column indices and at most $`u`$ advancing positions in total. On the supply event the mass bound and record count are now respectively

```math
(8p^{-L}/R)^u(1-p)^{-u}=2^{-n^2u+o(n^2)u},
 \qquad
 2^{O(u(1+\log W+\log B+\log J))}=2^{o(n^2)u}.
```

The first estimate uses $`L\log(1/p)=O(\sqrt n\log n)`$. For the second, $`\log J=n`$ and $`\log W=O(n\log n)`$. These estimates hold uniformly over the budgets. Summing over $`u\ge W`$ gives probability at most $`2^{-n^2 W/2}`$ of a switch failure with adequate supplies.

Apply this to $`F_s`$ and $`E_s`$. Each depth reduction uses a fresh batch of $`B`$ layers. At the last depth-two formula retain the decision tree, then use one further board level as in Section 3 there. The layer budget holds by Section 3 above. The size including all intermediate formulas is at most $`2^{O(nW)}`$ since each step costs a factor $`2^{O(W)}`$ and there are $`O(n)`$ steps. The failure probability with adequate supplies is therefore bounded by

```math
2^{O(nW)-n^2W/2}+4W/R
```

per function. In the last step the path on all-zero incoming bits has fewer than $`W`$ lookups. Given those completed boards, the special index is uniform on the all-zero rows of each board. If the supply holds there are at least $`R/4`$ such rows, giving the second term. One can bound the event of a hit and adequate supply by conditioning only on these completed boards. No conditioning on the new first-column requirement is used. Adding the global supply failure once and taking a union bound over $`O(n)`$ budgets, all compared functions agree with probability $`1-o(1)`$.

### Hiding the hints from the selector

The estimate needed for the one-pair hybrid in Section 4 of the main paper is uniform for every restriction of the selector. We give the parameter check. Include the $`2N`$ input names in the size bound. Unrolling a depth $`O(n)`$ circuit and padding to alternating levels gives a formula whose size $`S'`$ has $`\log\log(S'+4)=O(n\log n)`$, since unrolling multiplies log size by at most $`O(n)`$ plus the padding cost. Take $`w=\lceil c_0\log(S'+2)\rceil`$. In the product restriction proof there, the first step kills the wide bottom gates and the later steps use survival $`c_1/w`$ for each depth reduction. The failure bound $`(2N)^{-4}`$ still holds. Indeed there are at most $`O(n)S'`$ original gate targets, with individual probabilities bounded by $`(3/4)^w`$ or $`(C_0c_1)^w`$. The constants can be chosen uniformly since $`S'\ge 2N`$.

Consequently the survival $`\theta`$ satisfies $`\log(1/\theta)=O(n\log w)=O(n^2\log n)`$. The level-two Fourier absolute sum is bounded by

```math
M_2\le\theta^{-2}(w^2+1)=2^{O(n^2\log n)} .
```

The mixed derivative estimate and Gaussian interpolation then bound the effect of replacing all the hints by independent uniform signs by

```math
2^{O(n^3)} n^{14}\,\frac{4\sigma^2 M_2}{\sqrt N}=o(1).
```

This uses the same hybrid conditionally on the boards and root. Each step fixes all other pairs and varies just the one being replaced. The Fourier estimate allows arbitrary fixed side bits. All uses of the product switching lemma and of the Forrelation idea are detailed and referenced in the main proof.

## 5. A single oracle

Before conditioning on validity, choose a fair root, random boards independent of the root and then the prescribed hint encodings. In the experiment with uniform hints use the same hints and boards for the two roots. By game agreement the success probability of $`A`$ is at most $`1/2+o(1)`$. By the hybrid it is at most $`1/2+o(1)`$ in the genuine experiment. This bound is uniform in outside bits. Since validity fails with probability $`o(1)`$, conditioning each block on validity preserves the bound $`1/2+o(1)`$ by division by the validity probability.

Take independent blocks from these conditioned distributions at all sufficiently large lengths. For each fixed machine choose a sequence of lengths with success bounds at most $`3/4`$, each beyond the maximum address length in any earlier test. This is possible as each selector uses only finitely many oracle bits and each block is addressed with prefix $`1^n0`$. The earlier success events are fixed when conditioning on every block except the current one. Hence all $`k`$ successive tests succeed with probability at most $`(3/4)^k`$. Taking a countable union over starting indices and machines, almost surely every machine's selector fails infinitely often.

If a machine decides the language, on each such failure no tested budget can fit every path. Otherwise the selected truncation is exact. If $`d+1>\epsilon n`$ then (1) holds trivially. Otherwise $`s=d`$ is among the indices, so $`T>t_d`$ and $`T>n^{\epsilon n/(d+1)}`$. This proves (1) and completes the construction. The argument rules out easy computations whose actual budgets might depend on the oracle answers.

## 6. Scope and related tradeoff

The original parameters in [proof.md](proof.md) already settle the question. This supplement uses the wider boards to cover the full range of time budgets. Replacing the game length parameter by $`n^k`$ for any fixed positive integer $`k`$ gives the corresponding polynomial-height version. Indeed use the same construction at the lengths $`m=n^k`$, name blocks by $`1^n0`$, and apply the finite selector estimates with $`m`$ in place of $`n`$. Addresses and the honest algorithms are still polynomial in $`n`$. The tradeoff is then $`(d+1)\log(m+T)\ge 2^{-16}m\log m`$ infinitely often, and the upper bound groups the $`m`$ levels as before.

The [time tradeoff for the recursive code tree](https://github.com/QingyunQian/OpenProblemHunter/blob/0eebb040104a72406efadd7b5c8bc60f475779ff/problems/PC-006564-solution/tradeoff.md) uses the same clock selection principle. The lower bounds can coexist with a shared oracle if desired. Form a tagged disjoint union of an independent game oracle and a code-tree oracle sampled as in that paper. In the game proof fix the entire code-tree part as outside bits, and conversely fix the entire game part in the code-tree proof. The selector success bounds hold uniformly for those choices. For each task, conditioning on all blocks except the current block still fixes all earlier tests on its chosen subsequence. Intersect the two probability-one conclusions. The two upper algorithms read their own tags. When imposing the precise leaf-only format of PC-6564, take the code-tree part alone, with zero on other strings. Its original lower bound holds by the same probability-one construction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
