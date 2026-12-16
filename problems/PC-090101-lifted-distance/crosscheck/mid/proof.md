# Nine occupied vertices on one side

The proof applies to a specified side and sector. Run all four combinations. At an occupied vertex the 48 labels are distinct and nonzero, so a local zero sum has at least three positions. If five of nine degrees were at least five, the weight would be at least $5\cdot5+4\cdot3=37$. We may therefore choose a five-set $F$ of occupied sources that contains all degrees above four. Each remaining occupied vertex uses one of 32 triples or 108 quadruples.

## Choosing five free sources

In [nine.cpp](nine.cpp), each orbit of five-sets under translation by six gets a priority. For the least integer mask in the orbit compute the dimension $k$ of the kernel on the five blocks, and let $b=1$ if any kernel vector has nonzero tag and $0$ otherwise. Use lexicographic order on $(36+64b-k,\mathrm{mask})$, preferring smaller values. The priority improves performance. Any common orbit ordering works.

Among permissible $F$ choose one of least priority and translate the whole configuration to put $F$ in canonical position. At least one $u\in F$ has degree at most four. For each of the four occupied exterior vertices $v$, the replacement $F-u+v$ is also permissible. Its priority cannot be smaller. Define $A_u$ as all exterior vertices passing this comparison. The four desired vertices lie in the same $A_u$. A system is skipped only when all five sets have size below four. [replay.py](replay.py) independently recomputes priorities by direct elimination of the 240 qubit columns with the opposite pivot order. It checks the skipped masks and every reported kernel dimension and tag union on full replay.

## Matching four exterior vertices

For every eligible sorted four-set $i<j<k<l$ mark $(i,j)$ for insertion and $(k,l)$ for query. Immediately before queries starting at $k$ the table contains all marked pairs ending before $k$. Extra combinations formed by these marks are harmless. The program forms all local zero sums through weight four by recursion on increasing bit positions, continuing even after a zero sum.

Local elimination on $F$ followed by elimination of the target equations produces independent null directions and a linear projection of exterior syndromes, carrying physical corrections and tags as in the main proof. Two pairs can be completed precisely when their projected syndromes agree. The linear 64-bit fingerprint only indexes candidates. Each inserted hash sets its own filter bit and is retained in a linked list. Single words with equal fingerprint and tag share a list, expanded in full on a candidate match. Pair indices are below $13\cdot140=1820$ and fit their 16-bit fields. Every surviving combination must pass exact equality on all 216 residual bits.

If all homogeneous tags vanish, a nonzero final tag requires two unequal corrected pair tags. The bucket keeps the bitwise OR of tags and complements in separate bytes. Intersection with the opposite encoding of a query detects every unequal tag. A jump skips a contiguous run of entries with the query tag. If any homogeneous tag is nonzero, both tests are disabled by the all-ones query and sentinel 256. A hash collision therefore cannot remove a needed completion.

## Weight test

For a matched family the particular correction on the five free blocks is modified by every binary choice of null directions. At each node, the ones outside the union of supports of the remaining directions cannot change. Their count plus the four exterior weights is a lower bound. Discard the node if this exceeds 36. Branch on the next direction otherwise, using a reflected Gray traversal for the final four or fewer directions. Check weight and nonzero tag at the leaves.

[Totals](totals.txt) give mode, orbit count, skips, grouped pair insertions and queries, affine families, sum of unpruned family cardinalities, leaf assignments actually tested, hits and SHA-256 of the full record stream. Counts include overlap. R or L indicates the chosen source side. X or Z indicates the logical sector.

Run `python3 -IS replay.py` from this folder. A positive control XORs X stabilizer rows 417, 369 and 405 (zero-based) to obtain a weight-36 stabilizer on nine right vertices. Flipping one diagnostic tag bit at qubit 357 in a temporary input makes that word detectable. The program must report a hit in system 1278. The driver also checks the returned support directly, which may be lighter. The artificial graph is never used in the exclusion.
