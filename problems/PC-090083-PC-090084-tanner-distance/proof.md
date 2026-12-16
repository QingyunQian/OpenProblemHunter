# The distances of two finite quantum Tanner codes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

The inputs are the frozen Tier 5 matrices in [PC-90083](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90083) and [PC-90084](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90084). The metric is binary physical support size under ideal syndrome measurement. The two problems ask for the overall distance, which is **29 for both codes**. The exclusion in each sector is performed separately.

## 1. Exact inputs and upper bounds

All matrices and all row operations are over $\mathbb F_2$. For an X logical put $H=H_Z$ and $S=H_X$. For a Z logical interchange them. In each sector the desired minimum is
$$
\min\{ |v| : Hv^T=0,\ v\notin\operatorname{row} S\}.
$$
The overall distance is the smaller of these two minima.

| Code | $H_X$ | $H_Z$ | Rank of each | Logical qubits |
|---|---|---|---:|---:|
| PC-90083 | [432 X](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_432_8_25to29_Hx.txt) | [432 Z](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_432_8_25to29_Hz.txt) | 212 | 8 |
| PC-90084 | [468 X](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_468_4_25to29_Hx.txt) | [468 Z](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_468_4_25to29_Hz.txt) | 232 | 4 |

The [DistQLDPC matrix catalog](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/README.md) and [lower-bound experiments](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md) report $25\le d\le29$ for each instance. The proof below independently checks all lower weights starting at zero. The two weight-29 upper bounds are due to the DistQLDPC team. The other two supports were obtained in this work by recording the physical edges in compatible branches. Columns are numbered from zero in file order.

| $n$ | Sector | Weight | $\mathrm{rank}\,S$ | $\mathrm{rank}\,[S;v]$ | Support |
|---:|:---:|---:|---:|---:|---|
| 432 | X | 29 | 212 | 213 | [DistQLDPC GH-146](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_432_8_25to29.X.w29.txt) |
| 432 | Z | 30 | 212 | 213 | [Z432.txt](Z432.txt) |
| 468 | X | 31 | 232 | 233 | [X468.txt](X468.txt) |
| 468 | Z | 29 | 232 | 233 | [DistQLDPC GH-146](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_468_4_25to29.Z.w29.txt) |

Here $[S;v]$ appends $v$ as a final row. In every case the syndrome is zero and the rank increases by one. [reconstruct.py](reconstruct.py) generates the matrices from two six-entry shift lists per code and small local binary factors. For physical index $(6i+j)m+L(t)$ the vertex is $L(t+a_i+b_j)$ with addition modulo $m$. The lists $a,b$ are assigned separately to each side, with some lists identically zero. The local vector is the binary tensor product of the two three-bit vectors at $i,j$. Here $L$ is the cyclic labeling in the script. This determines the unpermuted text matrices byte for byte. [instance.py](instance.py) checks their four SHA-256 digests before building the search data. Online comparison additionally checks the digests of both original witness files and compares the supports. [audit.py](audit.py) reads the raw rows independently, using a different elimination order. It verifies all four support tests, $H_X H_Z^T=0$, both ranks and the row-by-row encoding of the search input. The logical dimension is $k=n-\operatorname{rank}H_X-\operatorname{rank}H_Z$.

## 2. A graph read directly from the checks

Write $m=n/36$, equal to 12 or 13. There are $18m$ rows. For each side $\ell=0,1$ and vertex $i\in\{0,\ldots,m-1\}$, group together the rows
$$
(9\ell+t)m+i,\qquad 0\le t<9.
$$
For each matrix separately, every column has a nonzero nine-bit vector at exactly one vertex of each side. It is therefore a distinct edge with one local vector at each end. Two edges sharing endpoints remain different physical qubits. The checks at a vertex say that the XOR of the local vectors of its selected edges is zero. All 36 vectors at each vertex are nonzero and pairwise distinct. These properties are checked for every column and vertex, with no assumption about the original construction.

One or two incident edges cannot sum to zero. Thus each occupied vertex has degree at least three. Each side has degree sum equal to the physical weight. To exclude weights through $B$, the larger of the two occupied vertex counts satisfies $s\le\lfloor B/3\rfloor$.

### Simultaneous permutations

For each of the 36 consecutive column blocks, each side and each matrix, the vertex of column $jm+i$ is a permutation $p(i)$ of the within-block labels. The corresponding nine-bit vector is constant across that block. The generator seeks permutations $\pi$ commuting with all those maps. For each possible $\pi(0)$ it propagates $\pi(p(i))=p(\pi(i))$ and checks the resulting bijection. The $m$ resulting maps form a group, as checked by composition.

The physical permutation $jm+i\mapsto jm+\pi(i)$ acts on each matrix by the simultaneous row permutations $(9\ell+t)m+i\mapsto (9\ell+t)m+\pi(i)$. The audit checks this identity on the original rows. It follows that weight, zero syndrome and membership in the other row space are preserved. The individual logical test values need not be invariant.

For a set of target vertices retain only the smallest bit mask in its orbit. A simultaneous image of the whole support has this target mask. Free sources and their order are selected **after** this change of labels. Orbit counts from [coverage.py](coverage.py) follow.

| $m$ | $s=4$ | 5 | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 43 | 66 | 80 | 66 | 43 | 19 | – |
| 13 | 55 | 99 | 132 | 132 | 99 | 55 | 22 |

## 3. Covering every possible light word

Let $B$ be the inclusive weight limit in a sector. We use $B=28$ for 432 X and 468 Z, $B=29$ for 432 Z and $B=30$ for 468 X. The first two limits and the exclusion through 28 in the other sectors already answer the two questions on $d$.

When $s\le4$, pad both vertex sets to size four, keep all edges between the padded sets and solve the full linear problem. Otherwise take a side having $s$ occupied vertices as source and pad the opposite side to $s$ targets. Both orientations are searched. Target padding costs no weight and permits zero-degree target vertices. The symmetry reduction of Section 2 applies to the padded sets.

We allow three **free** sources, meaning that their local words will be solved for without a weight restriction. On each of the $s-3$ other occupied sources choose a nonempty local zero-syndrome word. The latter words are divided into two groups. In the following table a cell $(w,c_1,c_2)$ bounds every individual outside weight by $w$ and the two group totals by $c_1,c_2$. The table describes a cover. Several branches may contain the same vector.

| $s$ | Group sizes | $B=28$ | $B=29$ | $B=30$ |
|---:|:---:|:---:|:---:|:---:|
| 5 | 1, 1 | (6,6,6) | (6,6,6) | (6,6,6) |
| 6 | 1, 2 | (5,5,10) | (5,5,10) | (6,6,10) |
| 7 | 2, 2 | (4,8,8) | (5,8,8) | (5,9,9) |
| 8 | 2, 3 | (4,7,9) | (4,8,9) | (4,8,10) |
| 9 | 3, 3 | (3,9,9) | (3,9,9) | (3,9,9) |
| 10 | 3, 4 | – | – | (3,9,12) |

### Proof of the caps

Sort the occupied degrees $d_1\le\cdots\le d_s$. Except at size ten, choose the three largest degrees free, with the larger labels chosen free in a tie. Each degree is at least three and the sum is at most $B$. In particular
$$
3(i-1)+(s-i+1)d_i\le B.
$$

* At size five this gives $d_2\le6$.
* At size six, $d_3\le5$ for $B\le29$. For $B=30$, $d_3=6$ is possible only if $d_1=d_2=3$, so even then any outside pair costs at most ten.
* At size seven, $d_4\le4$ through 28. At limit 29, $d_4=5$ forces the first three degrees to be three. At limit 30, $d_4\le5$ and $d_3\le4$. Any division into pairs obeys the stated caps.
* At size eight, $d_5\le4$. Sort the five outside words with fours before threes, breaking ties by increasing label. Use the first two as group one. If the outside list contains $h$ fours with $h>0$, the three free degrees are all at least four, giving total weight at least $24+3+h$. Thus $h\le1,2,3$ at the successive limits. The only way group two can contain a four is at limit 30, with exactly two threes and six fours overall. In that case every outside four has smaller label than every free four by the tie rule. This proves the additional label test on a four in group two. There is no such test on group one.
* At size nine the excess over 27 is at most three. At most three degrees exceed three, so all six outside words are triples.
* At size ten all ten degrees are three. Choose the first three occupied labels as the free set $F$. Then $\max F\le m-8$ since seven used labels must follow it. The remaining groups contain three and four triples.

### Ordering and position restrictions

At size eight, the numerical bit representing an outside vertex $i$ has index $i$ for degree four and $i+m$ for degree three. This implements the order just described. At the other sizes the index is simply $i$. If the two order masks are $A,D$, the test
$$
A < \operatorname{lowbit}(D)
$$
means all first-group indices precede the second group. Disjointness of the physical source labels is tested separately. The two groups can always be chosen to satisfy this ordering by taking the required prefix and suffix.

Except at size eight, form the candidate list of labels by deleting the free labels. At size ten also delete the prefix up to and including $\max F$. If the group sizes are $a,b$ and the list has $a+b+u$ entries, group one lies in the first $a+u$ positions and group two starts after position $a$. This follows by counting the $u$ unused positions. Size eight does not use these windows. For either group of size $a$ and total cap $c$, each member must have weight at most $c-3(a-1)$. These are all the restrictions imposed before matching.

The script [coverage.py](coverage.py) checks sorted degree sequences, group caps, positions and target orbits. Each target representative is paired with $\binom m4$ free sets at size four, $\binom m3$ at sizes five to nine, and $\binom{m-7}{3}$ at size ten. The last number counts triples in the prefix of allowed labels. No estimate of the typical support is used.

## 4. Exact search within one branch

### Testing for a nontrivial logical

Let $T$ be the extra $k$ rows that [instance.py](instance.py) constructs by extending a basis of $\operatorname{row} H$ to one of $(\operatorname{row} S)^\perp$. The independent audit verifies that every row of $H$ and $T$ annihilates $S$ and that the stacked rank is $n-\operatorname{rank} S$. These two facts suffice regardless of how the extra rows were obtained. Hence
$$
v\in\ker H,\ Tv^T=0
\quad\Longleftrightarrow\quad
v\in\operatorname{row} S.
$$
For each edge we store its column of $T$ as a $k$-bit integer called the tag. XOR of tags computes $Tv^T$. This tests all logical classes simultaneously.

### Two eliminations on the free sources

Fix the sector, orientation, target set and free set. Delete edges outside the target set. First eliminate the nine-bit local columns at each free source. Each time a column reduces to zero, the recorded combination of edges is a kernel word. These words are independent because each has a new nonpivot edge. They span by rank-nullity. The free sources have disjoint edge sets, so the union is a basis of all free words satisfying the source equations.

Each such basis word carries its target syndrome, physical mask on each free source, and tag. Now eliminate these words using the target syndrome as the pivot key. The dependencies give a basis $N$ for the free words satisfying both sides. The pivot words are kept as a fixed triangular table. Applying that table from high to low bit to a target syndrome $y$ produces a remainder $R(y)$ and a free combination $F(y)$ such that
$$
R(y)=y+\operatorname{syn}_{\mathrm{target}} F(y).
$$
The operation is linear, since each step adds a fixed vector multiplied by a single bit of the current state. Its kernel on syndromes is exactly the span of the pivot syndromes. The stored masks and tags follow every addition.

### Matching the two groups

At each outside source the verifier recursively enumerates all subsets of allowed edges through the individual cap. It retains every nonempty locally zero-syndrome subset. The enumeration continues after encountering a zero sum. For an outside word with target syndrome $y$, store its remainder, the free mask $F(y)$ and its tag adjusted by the tag of $F(y)$. These quantities add by XOR over a group.

Consider disjoint groups with target syndromes $y_1,y_2$. A free completion exists exactly when $R(y_1)=R(y_2)$, by linearity. The stored masks then give a particular solution $v_0$ together with the outside words. Every completion is uniquely
$$
v_0+\sum_{w\in N}\epsilon_w w,\qquad \epsilon_w\in\mathbb F_2.
$$
At size four there are no outside words and the particular solution is zero.

The first group is indexed by a hash of its remainder. All entries in a bucket are retained. The second group is matched using the full remainder, source disjointness and the ordering in Section 3. Collisions do not eliminate any candidate. There is one shortcut for a whole bucket. If every homogeneous tag is zero and all bucket entries have the same adjusted tag as the query, every compatible completion has tag zero. A mixed bucket carries the sentinel 256, outside the range of either four-bit or eight-bit tags. No full-bucket shortcut is taken for that sentinel.

### All completions and physical weights

The same zero-tag test applies to individual affine families. When the particular tag and every homogeneous tag vanish, the entire family is in the stabilizer row space. Otherwise the verifier tests all $2^{|N|}$ assignments in binary reflected Gray order. Starting with the empty sum, the step to index $i>0$ toggles the dependency numbered by the least significant set bit of $i$. This enumerates every coefficient vector once within that family. The physical weight is the outside cost plus the population counts of the free masks because the occupied source edge sets are disjoint. Only words of nonzero tag contribute to the logical counters.

At most $10\cdot9=90$ syndrome bits are needed, stored in an unsigned 128-bit integer. A 64-bit mask suffices for the 36 edges at each free vertex. There are at most four free vertices. Ordering masks use at most 26 bits. The code checks vertex and tag ranges, distinct local columns, group actions, nullity and counter capacity. Workers use separate lists and elimination tables. Integer sums and maxima are combined after each worker finishes.

It follows that any nontrivial logical of weight at most $B$ would occur in an enumerated family with nonzero tag and would increment the corresponding exclusion counter.

## 5. Results

The [complete verification output](verification_output.txt) gives the following counts. A system fixes the sector, orientation, target representative and free set. An active match is a compatible outside selection for which at least one completion has nonzero tag. Assignments include every completion in those active families. Branches overlap. The last column counts occurrences of nonzero-tag words one step **above** the proved exclusion range and is a positive control only.

| $n$ | Sector | $B$ | Systems | Active matches | Assignments | Logical hits through $B$ | Hits at $B+1$ |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| 432 | X | 28 | 141,845 | 64,001,577 | 158,600,844 | 0 | 651 |
| 432 | Z | 29 | 141,845 | 86,691,906 | 180,166,120 | 0 | 145 |
| 468 | X | 30 | 335,929 | 27,223,591 | 2,568,144,776 | 0 | 348 |
| 468 | Z | 28 | 335,049 | 18,572,144 | 1,757,004,683 | 0 | 5 |

For each sector the search excludes all weights through $B$. The independently verified support from Section 1 attains $B+1$. Therefore
$$
\begin{aligned}
\text{PC-90083}\colon\quad &(d_X,d_Z,d)=(29,30,29),\\
\text{PC-90084}\colon\quad &(d_X,d_Z,d)=(31,29,29).
\end{aligned}
$$
This determines the distances for the two fixed codes. No claim is made about the number of distinct minimum words, other lifts or a noisy syndrome model.

[Reproduction instructions](README.md) · [Work log](log.md)
