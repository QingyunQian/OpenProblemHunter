# PC-90488 · Regrouping correlated two-pair blocks for Bell distillation

**Record improvement at one input.** At $p=(9,1,1,1)/12$ we obtain

$$
 D_{\rm LOCC}(\rho_p)\ge 0.09500961329185
$$

ebits per original pair, with vanishing error and no supplied entanglement. The protocol's asymptotic net yield lies in $[0.09500961329185,0.09500961329186]$. The right endpoint bounds only this protocol. [Barber and Pirandola, Table II](https://arxiv.org/pdf/2611.33317v2) report 0.0880237 for their lookahead comparison at this input. The improvement exceeds 7.9 percent. The optimum and the two rank-specific separation questions in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3645) remain open.

## Protocol at a glance

Use the parity operations of [Barber and Pirandola, Sections III–V](https://arxiv.org/pdf/2608.13644v2). The change that matters here is to **retain a correlated two-pair output** and process two independent copies of that entire output jointly. Regrouping only single pairs would miss this step. The finite policy is **trees.txt**. The replay is **python3 verify.py** with Python 3.10 or newer, without optimization, using only the standard library. The file **check.txt** gives the output.

Start with blocks of four input pairs. The first bilateral measurement has label 85. On outcome zero, measure 42. Its zero branch gives the two-pair block A with unconditional probability $43/108$. Its other branch is discarded. On first outcome one, measure 5 and then 4 or 1 according to the result. All four paths lead after relabeling to the same single pair B, with total probability $65/162$. The following rates already include all subsequent parity costs and regrouping factors.

| Block | Conditional law in integer weights | Net ebits per incoming block, rounded down |
|---|---|---|
| A | $(1641,41,41,9,41,41,41,9,41,41,41,9,9,9,9,41)/2064$ | 0.75189770542567 |
| B | $(41,9,1,1)/52$ | 0.20105888327952 |
| C, used inside B | $(841,41,41,9)/932$ | 0.47677754256119 |

The rate is $[(43/108)R_A+(65/162)R_B]/4$. In A, the first new parity has label 63 and uses both two-pair blocks. In particular it cannot be implemented by processing each A block independently with its own decision tree.

## Policy semantics

On $n$ pairs index errors by $0\le x<4^n$ on the Bob halves of standard Bell pairs. Consecutive low-to-high bits are the two Pauli coordinates, and $[x,y]$ is the sum modulo two of cross products within each pair. Define the parity associated to $v$ by $[x,v]$. Children in **trees.txt** are in order zero, one. Each tree starts with four pairs.

- A positive label $v$ denotes a bilateral Pauli measurement (BPM). It leaves $n-1$ pairs. Its cost is already charged by the reduced count.
- A negative label $-v$ denotes an appended-ebit measurement (AEM). Condition the weights on the parity with no change in labels. Charge binary entropy of the outcome in ebits per current block.
- A dot means take the better of discarding and completing the block by hashing, for yield $\max(0,n-H(x))$ with base-two Shannon entropy of the current conditional law.
- A letter pools independent copies of that conditional law. For A, combine two two-pair blocks in their given order with no changes of coordinates. For B or C, sort the four Bell probabilities in descending order before combining four single pairs. Every permutation of one pair's labels is affine symplectic and available by local Clifford and Pauli transformations. On pooling $r$ blocks, take the product law and divide the next tree's yield by $r$. Each pooling can be done separately within its incoming branch.

For the BPM, let $k$ be the lowest set bit of $v$ and $w$ the unit vector in the partner bit of $k$. For each standard basis vector $e_j$ outside that pair, use $e_j+[e_j,v]w$ in increasing bit order. Append $v,w$ in that order. This is a symplectic basis because $[v,w]=1$ and the retained vectors are orthogonal to both. Apply its inverse coordinate transformation bilaterally (Clifford on Bob and conjugate on Alice) and measure the parity bit of the last pair locally, choosing the appropriate Pauli axis. The last pair is consumed. Aggregate the weights by parity and retained coordinates. The replay tests the symplectic identities and the full permutation of all labels for each map used. In particular this aggregation does not assume independent errors within the retained pairs.

## Entanglement accounting

An ideal ebit suffices to read one linear parity of Bell errors without disturbing the Bell labels. For example rotate the local Pauli axes to reduce each involved label bit to a bit flip, accumulate these flips by bilateral CNOTs into the clean pair, measure that pair and undo the rotations. The target has zero phase error, so no phase error propagates back. Across independent blocks at a given node take random binary linear combinations of the desired parity string. Recover the string by typical-set decoding using its entropy plus arbitrarily small slack per block. The collision probability against each alternative typical string is $2^{-b}$ for $b$ random checks. The same reasoning recovers full labels at hashing leaves, at cost their joint entropy. This justifies all AEM costs without an assumption that individual parity values are known for free.

One can analyze the finite tree first with an ideal working supply. Conditional on the correct outcome record the original independent draws restrict to the stated branch laws in the ideal routing process. Couple the decoder to that process until its first failure. Typical counts at each of finitely many nodes, rounding incomplete groups and vanishing decoding error therefore give the stated net rate. Use fixed output quotas just below the typical yields and abort on shortage. There is a finite constant upper bound on gross working ebits per input pair since the whole policy is finite.

To start without assistance, reserve a small fixed fraction of inputs. One two-pair BPM with label 15 on raw copies succeeds on parity zero with probability $13/18$, leaving B after relabeling. Its entropy is below 0.93. These pairs have positive unassisted hashing rate. Equivalently, for a typical set of size at most $2^{m(H+\delta)}$ on $m$ such pairs, choose a uniform random symplectic transformation and read one label bit on each of $\lceil m(H+2\delta)\rceil$ sacrificed pairs. Every nonzero label difference becomes uniform nonzero, so its probability of evading those bits is at most two to the negative number of checks. A union bound gives vanishing error and correcting the survivors gives the seed.

Split the other inputs into a sufficiently large **fixed** number of equal batches so the seed covers the first batch's gross cost. Net production is positive, so replenish the seed from each batch before moving to the next. For fixed batch count the error tends to zero by trace-distance contractivity and a finite hybrid argument. Then let the reserved fraction and rate slack tend to zero. This proves the unassisted lower bound in the asymptotic rate sense.

## Numerical certificate

All distributions use integer weights. For a node of weights $a_i$ and total $m$, its unnormalized entropy charge is $m\log_2 m-\sum_i a_i\log_2 a_i$. For a positive integer $x=2^e y$, $1\le y<2$, bound $\ln y$ by the first 30 terms of the odd series for $2\operatorname{atanh} t$ with $t=(y-1)/(y+1)$, adding at most $2t^{61}/(61(1-t^2))$ for the upper endpoint. Bound $\ln 2$ similarly. **verify.py** encloses the weighted logarithms by exact rational arithmetic and outward integer rounding, subtracts upper costs for lower yields and conversely, and checks every reused input law. The discovery code uses floating point only to choose policies. The four explicit trees suffice to reproduce the bound.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
