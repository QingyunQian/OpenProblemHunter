# An exact minimum distance for the 648-qubit Tanner code

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Result.** The code specified in [PC-90089](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90089) has $d_Z=28$ and $d_X\ge28$. In particular the requested physical distance is **28**. We use the known Z support and give a computer-assisted lower bound in both sectors. The individual value of $d_X$ above this cutoff is immaterial to the claim.

## 1. Data and the upper bound

We use the frozen [X check matrix](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_648_14_23to28_Hx.txt) and [Z check matrix](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_648_14_23to28_Hz.txt) of DistQLDPC, with the original column ordering. The [catalog](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/README.md) and [GH-225 experiments](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md) give the previous interval $23\le d\le28$. The proof below does not use their lower bound.

The [weight-28 Z support](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_648_14_23to28.Z.w28.txt) is credited to the DistQLDPC GH-146 search. In zero-based numbering it is

```text
1 3 20 38 73 109 110 111 141 146 159 163 164 189
213 255 289 308 351 369 387 415 433 507 577 595 615 621
```

Denote its indicator by $v$. Direct binary row operations give
$$
H_XH_Z^{\mathsf T}=0,\qquad
\operatorname{rank} H_X=\operatorname{rank} H_Z=317,\qquad
H_X v^{\mathsf T}=0,\qquad
\operatorname{rank}\binom{H_Z}{v}=318.
$$
This proves $d_Z\le28$. The offline reconstruction in [reconstruct.py](reconstruct.py) uses two lists of vertex permutations and the local binary factors recovered from the pinned inputs. The two reconstructed matrix files must match the frozen SHA-256 values in [instance.py](instance.py) before any search. The optional online comparison also checks the upstream witness, including the digest of its comments.

## 2. A test for nontriviality

For a sector choose $(H,S)=(H_Z,H_X)$ for X and $(H_X,H_Z)$ for Z. All spaces below are binary. Extend a row basis of $H$ to a basis of $\ker S$ by adding 14 tests, the rows of $T$. Indeed $648-317-317=14$. The second implementation [audit.py](audit.py) reads back both graphs, reconstructs $H$ entry by entry and checks
$$S[H\,;\,T]^{\mathsf T}=0,\qquad \operatorname{rank}[H\,;\,T]=331,$$
where the brackets denote vertical stacking. It uses least-index pivots independently of the original highest-index elimination. Thus the common kernel of $H$ and $T$ is $(\ker S)^\perp=\operatorname{row}(S)$. A zero-syndrome vector represents a nontrivial logical precisely when the 14-bit XOR of its test columns is nonzero. We call that XOR its tag. This tests the full quotient without choosing a logical coset to search.

## 3. Reducing the supports

Index the 324 check rows by $(a,i,u)$, meaning row $162a+18i+u$, with $a\in\{0,1\}$, $0\le i<9$ and $0\le u<18$. On each side $a$ every column is incident to exactly one $u$ with a nonzero nine-bit local column. Each qubit therefore gives one edge of a bipartite multigraph, with a nine-bit label at each endpoint. The code checks that each vertex is incident to 36 edges and that the 36 labels there are distinct and nonzero. Parallel edges retain their physical identities.

The XOR at each vertex must vanish. An occupied vertex has degree at least three, because one nonzero label, or two distinct labels, cannot XOR to zero. A support of weight at most 27 has at most nine occupied vertices on each side. Let $s$ be the larger of these two counts.

* If $s\le4$, pad both sides to four vertices and eliminate all allowed edges directly. A single orientation suffices.
* If $5\le s\le9$, make the larger side the source and pad only the target to size $s$. Enumerate **both** choices of source side for every such $s$. At $s=9$ all occupied source degrees are three, but the target can have fewer than nine occupied vertices.

No orbit or translation reduction is used. For each target set we allow just the edges incident to that set. Among the $s$ occupied sources choose the three of largest degree as free sources. Their local words will be handled by elimination. At $s=9$ break the complete tie by taking the first three occupied source labels. Their last zero-based label is at most 11, since six higher labels are needed. For all other sizes above four all triples of free sources are tried.

Order the remaining occupied sources by **label** and split this list into two consecutive groups. A local word means a nonempty subset of allowed edges at that source with XOR zero on the source end. The group caps apply to physical weight.

| $s$ | Free count | Local cap outside | First group count / cap | Second group count / cap | Systems per orientation |
|---:|---:|---:|---:|---:|---:|
| 4 | 4 | — | — | — | 9,363,600 |
| 5 | 3 | 6 | 1 / 6 | 1 / 6 | 6,991,488 |
| 6 | 3 | 5 | 1 / 5 | 2 / 9 | 15,148,224 |
| 7 | 3 | 4 | 2 / 8 | 2 / 8 | 25,968,384 |
| 8 | 3 | 3 | 2 / 6 | 3 / 9 | 35,706,528 |
| 9 | 3 | 3 | 3 / 9 | 3 / 9 | 10,696,400 |

For decreasing degrees $d_1\ge\cdots\ge d_s\ge3$ the inequality $4d_4+3(s-4)\le27$ gives the individual caps in order. At $s=6$ a pair of outside degrees summing to ten would require $d_4=d_5=5$, and hence total weight at least $25+3=28$. This proves the only pair cap smaller than twice its individual cap. Every other group cap follows by addition.

For the last row we delete all labels through the last free label from the outside candidates. Otherwise we delete only the free labels. In the remaining ordered list, suppose $a,b$ sources are to be used and $u$ labels omitted. The first group must be among the first $a+u$ candidates and the second must skip the first $a$. These are precisely the position filters in the verifier. The independent [coverage check](coverage.py) tests both orientations against every pair of occupied counts from 1 to 9, tests all nondecreasing degree patterns of total weight at most 27, and checks all possible compressed label positions. Counts are $\binom{18}{s}$ times $\binom{18}{4}$ at size four, $\binom{18}{3}$ at sizes five through eight, and $\binom{12}{3}$ at size nine.

## 4. Exact completion for a fixed target set and free set

Here is the calculation performed by [verify.cpp](verify.cpp).

1. At each free source, eliminate its nine local equations, carrying the physical edge indicator, target syndrome and tag under each XOR. A dependent column gives a kernel word with its own new edge. These words are independent by the last inserted edge and span by rank-nullity. Different free sources have disjoint edge sets.
2. Eliminate the target syndromes of that basis, again carrying indicators and tags. Each new pivot supplies one possible correction. Each dependence supplies a homogeneous completion. By the same triangular argument these dependencies form a basis of **all** homogeneous completions. The target has at most $9s\le81$ bits and the four physical masks need at most 36 bits each.
3. For each other source enumerate the allowed edge subsets up to the local cap in strictly increasing index order. Retain every nonempty one with zero source syndrome. Project its target syndrome against the fixed pivots in descending order, retaining the correction mask and updated tag. This map is linear because each elimination is linear. A pair of group sums can be completed exactly when its projected target residues agree.
4. The first group is stored in a hash table. The second is queried against it, checking the **full** projected syndrome and requiring every first-group label to precede every second-group label. For nonempty masks this is equivalent to the first mask being smaller than the lowest set bit of the second. A bucket may be skipped if all stored tags equal the incoming tag and every homogeneous generator has zero tag. In that case every completion is a stabilizer. The mixed-tag sentinel is $2^{14}$, outside the possible tag range. Hash collisions cannot discard a valid pair.
5. For every compatible pair whose affine family can have nonzero tag, start with the carried correction and traverse the full span of homogeneous completions in binary reflected Gray order. Starting at zero, step $i\ge1$ toggles basis vector $\nu_2(i)$. Visit all $2^h$ assignments for nullity $h$. A nonzero-tag assignment costs the outside group weights plus the popcounts of its completed free masks. The outside sources are distinct and disjoint from the free ones. The padded size-four case uses zero outside cost and starts directly with the homogeneous span.

Any putative nontrivial word of weight at most 27 has an orientation, target and free set as above. Its outside groups occur in the lists and pass the equality test. Subtracting the carried correction from its free part gives one of the enumerated homogeneous completions. The tag test then retains it at its **original** physical weight. It follows that a zero hit count proves the lower bound.

## 5. Results

| Sector | Systems | Affine families with a possible nonzero tag | Assignments visited in those families | Nontrivial weight at most 27 | Weight-28 occurrences |
|---|---:|---:|---:|---:|---:|
| X | 198,385,648 | 16,524 | 16,806 | 0 | 0 |
| Z | 198,385,648 | 56,963 | 64,782 | 0 | 26 |

See the complete [X run](X.log) and [Z run](Z.log). These are counts with branch multiplicity. The last column is a diagnostic only. In particular the caps need not cover all supports of weight 28. The zero there for X cannot establish $d_X>28$. For either sector the independently computed count of systems equals the sum over all eleven rows with orientations. Their maximum observed homogeneous nullity was six.

The two exclusions and the original Z support give $28\le\min(d_X,d_Z)\le28$. This settles the fixed instance under ideal syndrome measurement.
