# Small supports in PC-90101, case 7

## Claim

In both sectors, no nontrivial logical of weight at most 36 occupies at most eight vertices on either side of the corresponding check graph. A vertex is occupied if at least one selected edge meets it. This part of the calculation imposes no limit on the opposite side. It leaves the regime with at least nine occupied vertices on **each** side to complementary searches.

## Reproduction

From this subdirectory use the parent package's generated `../dat` and `../left.dat`. The latter exchanges both endpoints and their 12-bit labels, preserving each qubit index and its tag. The driver checks both SHA-256 digests and every swap. It needs Python 3.10 or newer and GNU g++ with C++20 and OpenMP. No third-party Python libraries are used.

```sh
python3 -IS small.py --quick
OMP_NUM_THREADS=2 python3 -IS small.py --save raw
python3 -IS small.py --replay raw
```

The first command independently checks the schedules and free kernels. Only the second performs the exhaustive searches. The third optionally checks previously saved records. For separate runs use `--sector RX`, `RZ`, `LX` or `LZ`. The initial letter names the source side and the final letter names the logical type. Run all four to reproduce this claim.

## Graph, tests and the free kernel

For X logicals take $(H,S)=(H_Z,H_X)$ and for Z logicals interchange them. The parent construction checks that the eight test rows $T$ extend the rows of $H$ to span $\ker S$. Hence on $Hw^T=0$, nontriviality is equivalent to $Tw^T\ne0$. The last entry on each edge is its column of $T$ packed into eight bits. All syndrome and tag operations are over the binary field.

The chosen side partitions the 864 physical coordinates into 18 disjoint 48-edge source blocks. At each source the selected 12-bit labels sum to zero. They are distinct and nonzero, so every occupied source costs at least three qubits. Weight is the sum of source degrees. The other side gives 216 target equations. The localized search enumerates all source words of degrees three to seven by increasing edge indices, continuing after a zero sum. Their respective counts are 32, 108, 672, 3,808 and 17,472, also checked with an independent syndrome dynamic program in [small.py](small.py).

Choose four sources $F$ whose words will be recovered by linear elimination. Adding six modulo 18 to every group index on both sides and to the group coordinate of every qubit leaves both sets of labels invariant. The driver tests this on all edges. Thus this simultaneous order-three permutation preserves both check spaces and logical nontriviality. Individual tags need not be preserved. No four-set is fixed by this action. The search uses the smallest integer mask in each of the $\binom{18}{4}/3=1020$ orbits. The coverage audit rotates the designated pairs and singleton choices back to all 3,060 masks.

[small.cpp](small.cpp) eliminates each free source's twelve equations first. A dependent column yields a local kernel vector containing the new position and only earlier positions. These triangular dependencies form a basis by rank-nullity. Eliminating the 216 target equations on these bases produces a basis of the free kernel $K_F$ and a linear projection onto residual syndromes. Physical masks and logical tags are carried through every operation. Every free kernel has zero tag. The driver verifies this again by low-pivot elimination of the full 432-bit columns with the tag appended. In particular, no logical can occupy at most four sources, since any smaller set can be padded to four.

For an exterior tuple of source words, a nonzero XOR of projected target syndromes means no completion exists. At residual zero the calculated free masks give one completion, and all others are obtained by adding $K_F$. They share the same tag. Only nonzero tags proceed to the affine search.

## Cover up to eight occupied sources

For $5\le s\le8$ take four largest degrees free, with ties chosen by the finite schedule below. If $d_1\ge\cdots\ge d_s$ and the total is at most 36, then $j d_j+3(s-j)\le36$. The exterior degrees $d_5,\ldots,d_s$ are bounded as follows.

| $s$ | Componentwise caps | Method |
|---|---|---|
| 5 | 7 | Check each exterior word directly |
| 6 | 6, 6 | Match singleton words on distinct blocks |
| 7 | 6, 5, 5 | Match a queried pair to a singleton through degree six |
| 8 | 5, 5, 4, 4 | Match disjoint pairs, with the special restrictions below |

The componentwise caps need not be attainable together. [cover.cpp](cover.cpp) generates a deterministic list of choices. The greedy algorithm only reduces its size. Correctness follows from exhaustive checks of the actual list by the driver.

**Seven sources.** If $d_6\le4$, query the pair of two smaller exterior degrees through four and match the remaining singleton. Otherwise there are at least six degrees at least five, so $d_5=d_6=5$. When $d_7=3$ or $4$, at most $6-d_7$ of the six heavy vertices have degree above five. Mark those vertices and, if needed, pad the marked set to $6-d_7$ using tied vertices of degree five. The audit checks every six-set and every such marked subset. Some scheduled four-set contains all marks and designates one of the two exterior fives for the pair with $d_7$. The other five is tested as a singleton. When $d_7=5$, at most one of seven vertices exceeds five. For every seven-set, all seven possible marked vertices belong to at least one compatible free four-set having a scheduled pair in its complement. This covers the remaining triple of fives.

**Eight sources.** If $d_5\le4$, the first two exterior labels in the program's order are inserted before querying the last two. Every increasing four-tuple is covered. If $d_5=5$, then $d_8=3$ because $5\cdot5+3\cdot4>36$. For $d_6\le4$ at most two of the five heavy vertices exceed five. For each five-set the schedule designates at least three possible exterior heavy vertices, so one is tied at five. Its degree-five word is queried with a degree-three partner, and both remaining words occur among inserted pairs through degree four. For $d_6=5$ the profile is exactly six fives and two threes. For every six-set the audit finds a compatible four-set and two distinct exterior heavy vertices, one designated for insertion and the other for query. Each can be paired with either three. In all cases the program checks that the matched labels are distinct before combining the words.

## Filters and affine completion

The 64-bit fingerprint is linear in the residual syndrome. Equal residuals give equal keys. Chained tables retain all collisions, and the complete residual and tag are checked before traversing a family. Each pair stores two 16-bit indices, with every index strictly below $14\cdot4620=64680$. A nonzero fingerprint suffices to reject a single exterior word of degree seven when $s=5$.

At $s=8$ a first pass screens candidate queries before the full match. A stored key sets four bits in a bucket and its identical query always finds them. Three more arrays index different parts of the key. Each bucket accumulates the bitwise OR of the eight-bit stored tags and separately the OR of their complements. A query requires at least one differing tag bit in each bucket. If a stored pair has the same key and a different tag, that pair alone guarantees all three tests. A true logical must have differing pair tags since the free kernel has zero tag. Every query that passes is stored for the exact second pass, which regenerates every inserted pair. Extra matches can increase work without hiding any required match.

Let $b$ be the maximum exterior degree of a matched tuple. A completion in the covering schedule has each free weight at least $b$. At a node of the binary kernel traversal let $m_i$ be the current mask in free block $i$, and $u_i$ the bitwise OR of all still unchosen kernel directions in that block. No further choice can clear a one outside $u_i$. The current exterior cost plus
$$
\sum_{i=1}^4 \max\{b,\,\operatorname{wt}(m_i\land\neg u_i)\}
$$
therefore lower-bounds the weight of every completion needed here. If this bound exceeds 36, the node is pruned. Otherwise both values of the next kernel coefficient are visited, or the actual weight is checked at a leaf. The test can retain additional tuples without invalidating the exclusion. The traversal need not visit lighter free blocks that violate the ordering rule because the coverage argument chooses the four heaviest blocks.

## Output

[totals.txt](totals.txt) contains, per orientation and sector, the number of systems, aggregate table entries, probes, nonzero-tag affine families, kernel tree nodes, hits through 36, queries retained by the first pass at size eight and SHA-256 of the complete transcript sorted by system index. The raw transcript records the sector, index, source mask and free nullity, followed by the six counters for each size four through eight, then sentinel 37 when no qualifying logical exists. Reused tables and repeated matches contribute to the counters. No multiplicity is interpreted as a number of distinct logical operators.

The check driver verifies every insertion and probe count, each free nullity, internal node-count constraints, zero hits, the sentinel, the aggregate totals and the digest. The initial runs are documented in [the activity record](trace/events.md).

## Optional positive controls

Run `python3 -BS control.py` from this directory. [control.py](control.py) constructs four separate **artificial** right X cases by flipping one tag bit outside the free blocks in temporary data. In each case a sum of two stabilizer rows occupying the chosen number of blocks now has nonzero tag and zero syndrome. The script requires at least one hit in the designated search for each size from five through eight and directly checks the solver's best returned support against the altered columns. This best support may come from a different search size. The controls exercise the positive path, including physical reconstruction. They make no statement about the distance of the unmodified code.
