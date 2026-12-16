# Excluding Z logicals through weight 30 with at most eight occupied vertices on one side

This is the smaller-support part of the PC-90107 proof. It handles **either** side of the $H_X$ edge graph as sources, with no restriction on the number of occupied targets. The other program covers the case of at least nine occupied vertices on both sides. Arithmetic is binary except for cardinalities, ordinary physical weights and unsigned hash calculations.

## 1. Local words and a symmetry

The input `gen8.txt` supplies the two endpoint labels, two 12-bit column syndromes and four-bit logical test for each qubit in the second sector. Choosing the right endpoints as sources interchanges the endpoints and their syndromes. A selected edge costs one unit. The 20 source blocks partition the physical support. A nonempty source block is called occupied. Its selected labels must XOR to zero. Its degree is the number of selected edges.

Each source has 56 columns. The program enumerates all increasing-index subsets through degree six, including continuations of sets whose XOR already vanishes. It checks the local multiplicities at **every** source.

| Degree | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Zero-syndrome subsets | 0 | 0 | 56 | 154 | 1,176 | 9,408 |

Write $G$ for the list of 20 group elements in the ordering of `instance.py`, indexed from zero. The qubit permutation
$$
(i,j,g)\longmapsto(i\mathbin{\mathrm{xor}}3,j,G[7]g)
$$
induces left and right vertex permutations given by left multiplication by $G[7]$ and $G[6]$ respectively. The schedule audit checks the endpoint permutation directly on the columns and tests equality of both binary check row spaces under this qubit permutation. This preserves weight and logical membership. The four individual tag bits may change, but their simultaneous vanishing cannot. The action has order four.

## 2. Choosing four unrestricted source blocks

Take four highest-degree sources as the free set, adding zero-degree sources when fewer than four are occupied. Among all rotations of the word and all valid choices in tied degrees, use the **largest integer mask** for the free set, with bit $i$ for vertex $i$. In particular the free mask is maximal in its rotation orbit. There are 1,225 such masks per orientation. Indeed the numbers of four-subsets fixed by the identity, the generator, its square and its cube are 4,845, 5, 45 and 5. The executable checks the maximum representative of each orbit.

Let $f_0<f_1<f_2<f_3$ be the four free labels. Let $b_0<\cdots<b_{15}$ be the remaining labels. Write $u_j=f_j-j$, the number of exterior labels strictly smaller than $f_j$. If at least $t$ free vertices tie the largest exterior degree, any exterior vertex of that degree must be smaller than **all** those tied free vertices, since swapping in a larger label would increase the mask. Thus every tied exterior index $i$ satisfies $i<u_{4-t}$. This argument requires the maximum over both ties and rotations.

## 3. Cover of the exterior degree patterns

List the positive degrees as $d_1\ge \dots\ge d_s$. For $s\le 4$ the exterior is empty. Otherwise its positive degrees are $d_5,\ldots,d_s$. They are at least three and satisfy
$$
4d_5+\sum_{j=5}^s d_j\le30.
$$
At most $30-4d_5-\sum_{j=5}^s d_j$ free degrees can exceed $d_5$. The following table lists every exterior pattern up to size eight. Digits denote degrees. A listed cutoff applies only to indices of the largest exterior degree. The implementation can omit a restriction when it is cheaper to over-enumerate.

| Occupied sources | Exterior patterns and index cutoffs |
|---|---|
| $s\le4$ | Empty exterior |
| $5$ | 3, 4, 5 unrestricted. 6 below $u_0$ |
| $6$ | 33, 43, 44, 53, 54 unrestricted. 55 below $u_0$ |
| $7$ | 333, 433 unrestricted. 443 below $u_3$. 444 below $u_2$ |
| $8$ | 3333 unrestricted. 4333 below $u_1$. 4433 below $u_0$ |

The schedule audit independently enumerates the sorted degree partitions through total weight 30. The proof and the audit do not require a prior distance lower bound.

Here are the matching rules in `bound30.cpp`.

* For at most four occupied sources use the free kernel alone. For five sources reduce each eligible singleton. For six, insert each eligible local word through weight five after probing against earlier words, require distinct vertex indices and enforce the 55 cutoff.
* For 333 query the first two positions in vertex order against a later singleton. For 433 query both threes against the four. For 443 query the smaller four and the three against a larger four. For 444 query the two smallest against a larger four. These cases enforce the cutoffs above.
* For 3333 split the four vertex indices into two increasing pairs with the first pair earlier. At query start $j$ only pairs ending strictly before $j$ have been inserted. Afterwards all pairs of threes are available. For 4333 query the four together with the earliest three against the remaining pair. For 4433 query both fours against the threes. Enforce distinct vertices in every case.

## 4. Linear elimination and implementation checks

Within each free block, eliminate its 56 columns on the 12 local equations. The 44 nonpivot dependencies form an independent basis, since each uses its own new column and only earlier columns. For each dependency keep the target syndrome, physical mask and four-bit logical tag. Jointly eliminate the 176 images of these dependencies in the 240 target equations. This gives a basis of the free zero-syndrome kernel $K$ and a linear reduction modulo the image on targets.

For an exterior collection of local words, a nonzero residual rules out any completion. For residual zero the reduction gives one completion with the correct combined tag, and the complete family is its affine translate by $K$. If all basis tags in $K$ vanish and that completion has tag zero, the family contains no logical word.

The matching tables use a 64-bit linear fingerprint, computed by XORing fixed values for the set bits of the residual. A valid sum to zero always causes a match. Every table chain retains every entry, and exact residuals are compared before checking the weight. A collision can add work but cannot discard a valid match. The largest singleton index is $16\cdot1386-1<2^{16}$, so packing two into a 32-bit unsigned integer is exact. The largest pair table has $\binom{16}{2}56^2=376{,}320$ entries.

## 5. Exhausting an affine family

Let $L$ be the remaining budget after paying for the exterior. Put $a=0$ for the empty exterior and otherwise $a=d_5$. Every chosen free vertex must have degree at least $a$. For a partially traversed affine family, any currently set bit outside the union of the remaining generator supports is fixed. Sum over the four blocks the larger of $a$ and each block's fixed-one count. This is a lower bound on free weight. The branch is discarded only if this sum exceeds $L$. Using both choices of every remaining basis coefficient exhausts the family. Row reduction, greedy XORs by other generators and permutations of basis elements in `sortbasis` preserve the space and the tags. The final test checks exact weights, the per-block floors and nonzero tag.

For a nonempty exterior and kernel dimension above ten, `complete` further reduces the family. For each free block $i$, project $K$ onto the 56 coordinates of that block. Denote this projection by $K_i$ and the subspace of $K$ vanishing on this block by $K_i^0$. Gaussian elimination retaining all four masks and tags supplies representatives and a basis of $K_i^0$. The program asserts that every such residual basis vector has tag zero. This also follows from the independent check of all three-block kernels in `small.py`.

If the current particular block is $v_i$, the possible physical blocks form $v_i+K_i$. Group local words through degree six by exact reduction modulo $K_i$, retaining all representatives in increasing degree order. The reduction uses seven precomputed byte tables by linearity. Let $l_i$ be the first matching degree at least $a$ or seven if none exists. It is a lower bound on any admissible degree. The block upper bound is
$$
U_i=L-\sum_{j\ne i}l_j.
$$
If some $U_i\le6$, choose one such block and enumerate all its matching words between $a$ and $U_i$. If none exists, some block has weight at most $\lfloor L/4\rfloor\le6$, since the nonempty exterior consumes at least three. Try every choice of this block through that bound. Each such word fixes one coset of $K_i^0$ by lifting the reduced difference. All tags within that coset are identical, so zero-tag cosets can be discarded. Traverse all the remaining cosets by the fixed-bit rule. This does not bound the other degrees by six.

## 6. Replay and transcripts

Run `python3 -BIS small.py` for the independent mask and rank audit, and `sh small.sh 4` for the full search with four workers. The worker count may be any integer from 1 through 32. The files `small-L7.txt` and `small-R7.txt` cover at most seven occupied sources on the left and right respectively. Files ending in 8 cover exactly eight. Each record contains, in order, the zero-based orbit index, integer mask, dimension of $K$, bitwise OR of kernel basis tags, affine families with exact zero residual and possible nonzero tag, those passing the initial fixed-bit test, and recursive search nodes passing the branch bound. These counts include repeated occurrences. The program aborts immediately if any valid counterexample is found. Wall time is removed from the transcripts before byte comparison.

The independent audit repeats elimination from the least significant bit while the main computation uses the most significant bit. It checks all 1,225 masks per file, their order, nullities, attainable nonzero tag flags and inequalities on the counters. It also verifies every three-block kernel directly.
