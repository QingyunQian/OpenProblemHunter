# A width-preserving switch gives the matching alternation lower bound

**Theorem.** Yes, for every height function in PC-6564. One valid leaf oracle suffices for all polynomial-time alternating machines. For every such machine deciding the language there is a constant $`c>0`$, allowed to depend on its polynomial clock, and a sequence $`n_j`$ with $`h(n_j)\to\infty`$, on which the maximum number of switches on $`1^{n_j}`$ is at least $`c h(n_j)`$.

The recursion, random projection and first-satisfied-term rank argument are from A. Mantri, [Classical Verification of Quantum Computation Beyond the Polynomial Hierarchy](https://arxiv.org/abs/2610.37635), Sections 4 and 6. The main change here is Section 3. A whole path in a canonical decision tree is captured by the first satisfied term of **one** ordered auxiliary DNF. This yields an exact switch of width $`W`$ back to width $`W`$ after a constant number of levels depending on the initial size exponent. It allows the depth to grow linearly in the available height.

## 1. Projections and a one-layer estimate

Use base-two logarithms. Number the projection layers from the bottom, starting at $`i=0`$, with secret lengths

```math
m_i=8\left\lfloor n/(8\cdot16^i)\right\rfloor,\qquad 0\le i<h.
```

In each node independently draw the secret $`s`$ uniformly, fill its code by the inner products with $`s`$ modulo two, and fill its data table with independent fair bits except that position $`s`$ carries the node variable. This projects the child coordinates to constants and one occurrence of the node variable. Composites again have just one free coordinate per top node, all in disjoint blocks. Use the same projection choices with root zero and root one to get two valid instances.

Let $`K_i`$ be the number of nodes with secret length indexed by layer $`i`$. Uniformly for the stated heights and sufficiently large $`n`$,

```math
m_i\ge\sqrt n,\qquad
 \log K_i=\sum_{j=i+1}^{h-1}(m_j+1)\le m_i/15+O(\log n). \tag{1}
```

Indeed $`16^h\le\sqrt n`$ and the sum of the higher lengths is bounded by the geometric series with first term $`n/16^{i+1}`$. The additive loss from the floor in $`m_i`$ is bounded.

A DNF is an ordered list of conjunctions. Discard contradictory terms, duplicate literals within a term and true constant literals, respecting the order of the remaining terms. At one layer write $`m=m_i`$ and $`b=\lfloor m/16\rfloor`$. A block is light for a term if the term uses the free data position of the block and has at most $`b`$ code literals there.

For an ordered DNF of any fixed polynomial width bound $`V`$ and **any fixed assignment of the node variables**, the probability that a first satisfied term exists and has at least $`l`$ light blocks is at most

```math
2^{-ml/2} \qquad (l\ge1). \tag{2}
```

We recall the rank proof to track uniformity. Fix the $`l`$ blocks and the choices in the other blocks. Generate independent complete random data tables in these blocks and condition on getting the prescribed bits at the secret positions. This costs a factor $`2^l`$ for an upper bound. Before conditioning, fix the complete data tables. Group the successful secret tuples by the index of the first satisfied term. Each group contains at most $`V^l`$ tuples since each secret must be among the term's data addresses in its block.

Take one representative per group. Over $`\mathbb F_2`$ form for each represented term the product of indicators of all its code literals in the $`l`$ blocks. A literal of value $`\beta`$ at $`x`$ has indicator $`1+\beta+s\cdot x`$. Each product has degree at most $`b`$ in each separate secret. The evaluation matrix on representatives is triangular with ones on the diagonal. Indeed, if an earlier term's code tests pass on a later representative, its other literals hold as well since the tables and all other blocks were fixed. This contradicts the first satisfied index. The number of groups is thus at most

```math
\left(\sum_{k=0}^b {m\choose k}\right)^l\le 2^{0.34ml}.
```

Dividing by $`2^{ml}`$, restoring the conditioning factor and summing over at most $`K_i^l`$ choices of blocks gives (2) by (1). There is no term count in the estimate.

## 2. The first surviving term over several levels

Fix an integer $`a\ge1`$, $`W=n^a`$ and $`B=4a+10`$. Consider any $`B`$ consecutive available projections, the highest of which has secret length $`\nu`$. For an ordered input DNF of width at most $`2W^2`$ and any fixed assignment $`z`$ at the top of the batch, the probability that the first term satisfied on the resulting input contains **at least $`t`$ of the composite free coordinates** is at most

```math
B\,2^{-\nu t/8},\qquad t\ge1. \tag{3}
```


To prove this, at each layer delete terms with more than $`J=\lfloor t/4\rfloor`$ light blocks, then project, retaining the order. A satisfiable remaining term of former width $`V`$ has new width at most

```math
V/(b+1)+J\le 16 V/\sqrt n+J.
```

Every surviving coordinate outside the light blocks cost more than $`b`$ code literals in a distinct block. Thus after $`B`$ layers the bound is at most

```math
2W^2(16/\sqrt n)^B+\frac{J}{1-16/\sqrt n}<t
```

for large $`n`$. Width also never increases under projection. The actual first satisfied term stays first at the induced assignments until deleted. Projecting only fixed coordinates away cannot remove any of the $`t`$ distinct composite free positions. Thus the event requires deletion of a current first satisfied term. At a given layer condition on all earlier and later layers. The current ordered formula is fixed by the earlier layers and its node assignment is fixed by the later ones and $`z`$. Apply (2) with $`l=J+1`$ and sum over layers. This proves (3), including $`t=1`$.

## 3. Encoding an entire decision path

Consider a fixed width-$`W`$ DNF $`F`$ on the bottom coordinates of a batch of $`B`$ layers. We claim that except with probability at most

```math
2^{-\nu W/40} \tag{4}
```

the projected function has a decision tree of depth less than $`W`$, correct on **all** free assignments.

Use the following canonical tree after projection. Start with just the constants fixed. Select the first original term not falsified by the current partial assignment. If none exists return zero, and if the selected term has no unset literal return one. Otherwise query **all** its still unset coordinates in their term order, finishing the group even if an early answer kills the term. Repeat. Each new coordinate queried is the unique free leaf of a different block at the top of the batch.

If a path has length at least $`W`$, stop at the group boundary first reaching $`W`$. The total number $`t`$ of queried coordinates satisfies $`W\le t\le2W`$. Denote the selected raw terms by their indices $`i_1,\ldots,i_g`$. Record only

* the group sizes, summing to $`t`$,
* the positions within each raw term of its newly queried literals,
* one bit per such position indicating whether the path answer disagrees with that literal.

There are at most $`(4W)^t`$ such records for a fixed $`t`$. In particular **the term indices are not part of the record**.

From each record alone and the original ordered $`F`$ construct an ordered auxiliary DNF $`A`$. For every candidate tuple of $`g`$ term indices with the indicated positions available, in lexicographic order, include the following conjunction. Take the first candidate term as is. For each subsequent term, evaluate it with the raw coordinates indicated by disagreeing positions in earlier candidate terms flipped, cumulatively modulo two. Equivalently negate each affected literal in that factor. Conjoin these $`g`$ factors. This is a single term of width at most $`gW\le 2W^2`$, before any simplification. The construction uses no projection information.

Choose $`z`$ at the top of the batch to make each newly queried literal true at its first use, and set the other variables to zero. This is consistent because free variables have unique occurrences at the bottom coordinate level. It has support at most $`t`$. On the resulting raw input the path tuple is the first satisfied term of $`A`$, for the following reasons.

1. At factor $`j`$ of the actual tuple the prescribed flips have restored all earlier path answers. All originally constant coordinates still have their projected values. The selected term's remaining unset literals are exactly the new group, satisfied by $`z`$. Hence the factor holds.
2. For a lexicographically earlier tuple, at the first differing index its earlier factors name exactly the same coordinates to flip. Its term at that index was already falsified by the constants or earlier path answers. Thus that factor is false.

The satisfied conjunction contains all $`t`$ queried free coordinates. Simplification can merge repeated literals, but cannot delete the last occurrence of any of these distinct coordinates. The selection of the first term is essential because the number of candidate tuples need not be small.

We may now use (3) by a union bound over fixed records and assignments. The number of possible $`z`$ is at most $`(K_{\rm top}+1)^t`$, using the number of nodes in the highest layer of this batch. We obtain the upper bound

```math
\sum_{t=W}^{2W}(4W)^t(K_{\rm top}+1)^t B\,2^{-\nu t/8}
 \ \le\ 2^{-\nu W/40}.
```

Indeed (1) costs only $`\nu/15+O(\log n)`$ per query, and $`1/8-1/15>1/40`$. This proves (4). Complementing handles CNFs. A depth below $`W`$ decision tree is exactly representable in either normal form with width at most $`W`$ and at most $`2^W`$ terms or clauses.

## 4. Depth reduction at a fixed width

Suppose a layered alternating AND/OR formula on a tree of height $`h`$ has depth $`D\ge2`$, bottom fan-in at most $`W`$, size at most $`2^W`$, and

```math
B(D-1)\le h.
```

Use $`D-2`$ consecutive batches from the bottom. At each stage apply (4) to each bottom two-level subformula, changing its normal form so that its new top gate merges into its parent. A constant or shorter path can be padded by unary gates. Use deterministic choices of the replacements on success. The depth goes down by one and bottom width stays at most $`W`$. Counting gates and wires, the size grows at most by a factor $`2^{O(W)}`$ at a stage, hence remains at most $`2^{O(W\log n)}`$. These bounds hold also for formulas obtained adaptively from all earlier batches.

Given all earlier choices each new batch has its original distribution. The probability of any switching failure is at most

```math
D\, 2^{O(W\log n)}2^{-\sqrt n\, W/40}=o(1).
```

All successful replacements are exact on the entire remaining cube. At depth two take the remaining DNF or the complement of the remaining CNF. Use one more batch of $`B`$ levels. Condition on any higher projections, which determine two assignments to its top nodes. If the DNF distinguishes those assignments, the first satisfied term on the accepting one contains at least one free coordinate, since otherwise it is true on both. Bound (3) for $`t=1`$ and the two fixed assignments gives probability at most $`2B\,2^{-\sqrt n/8}`$. Independence here only uses disjoint projection layers.

Thus the formula gives the same value on a coupled valid zero and one input with positive probability. No such formula computes the answer on all valid inputs.

## 5. From clocks to one oracle

For a polynomially clocked alternating oracle machine with time bound $`p(n)`$, truncate a path when it would make its $`(k+1)`$st switch, assigning a fixed answer there. Hold all other oracle lengths fixed. The resulting decision on $`1^n`$ has an alternating layered formula of depth at most $`k+C`$ and size at most $`2^{n^a}`$ with bottom width at most $`n^a`$ for some integer $`a`$ depending on the clock and machine, uniformly for $`0\le k\le\log n`$. Here $`C`$ is a fixed constant. To see this, quantify one polynomial-length choice string for each of the at most $`k+1`$ phases of identical type, leaving unused choices ignored. The deterministic simulation with these strings fixed is a depth-$`p(n)`$ decision tree on the oracle bits and has either normal form of width at most $`p(n)`$ and at most $`2^{p(n)}`$ clauses or terms. Expanding the quantifiers gives log size $`O((k+2)\operatorname{poly}(n))`$. One may use a fixed initial type with a dummy phase, pad the bottom, and increase $`a`$ once. This translation handles adaptive oracle queries. The number of switches is measured on computation paths, with deterministic stretches ignored.

Choose the corresponding $`B=4a+10`$ and take $`k=\lfloor h(n)/(2B)\rfloor`$. At sufficiently large heights the depth budget in Section 4 holds. For any fixed other answers the truncated machine therefore fails on some valid choice of this tree.

Enumerate polynomially clocked machines with repetitions, giving each infinitely many stages. At a stage choose a fresh sufficiently large input length, with height larger than the stage number and large enough for the preceding estimates. This is possible even if the height function is not monotone. Fix valid default trees for every other still unset length that can be addressed in the clock bound. In the usual oracle encoding tree lengths have distinct addresses and only finitely many can be addressed at bounded cost. If using an encoding with variable-length addresses, fix the entire tree of each such length and pick subsequent fresh lengths outside this finite set. Nonaddresses return zero. Choose the current tree to defeat the truncated machine and fix it permanently. Complete any leftover trees validly.

Any machine deciding the language on this oracle must on each of its selected lengths make more than $`k`$ switches on some computation path, since otherwise its truncation has the same answer. This gives the asserted subsequence with constant $`1/(2B)`$. In the full-height case the bound is logarithmic. The upper bound in the question and the uniform exact quantum evaluation are unchanged because only valid instances were assigned.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
