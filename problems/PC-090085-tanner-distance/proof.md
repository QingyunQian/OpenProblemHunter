# PC-90085 | A finite proof that the distance is 34

The instance is the frozen DistQLDPC code `TN_504_2_25to34`. The conclusion is

$$
 d_X=34,\qquad d_Z\geq34,\qquad d=34.
$$

The upper bound uses the previously published X witness. The new computation excludes every nontrivial logical word of weight at most 33 in both CSS sectors, including all weights below the previously reported lower bound. The [large-support proof](high.md) forms part of the argument.

## 1. Reconstructing the specified matrices

Use the original zero-based ordering $e=84i+14j+g$ for $0\le i,j<6$, $0\le g<14$. View $g$ as $(\lfloor g/2\rfloor,g\bmod2)$ in $G=\mathbb Z_7\times\mathbb Z_2$. All additions of vertex labels below are in $G$. Put

$$
 A=(0,1,7,4,5,3),\qquad B=(0,4,5,8,12,13).
$$

Each column connects two endpoints in copies of $G$. For $H_X$ they are $(g,g+A_i+B_j)$ and for $H_Z$ they are $(g+B_j,g+A_i)$. At each endpoint form a nine-bit label by taking the binary tensor product $u_i\otimes v_j$, encoded as $\sum_{k=0}^2 (u_i)_k 2^{3k} v_j$.

| Matrix | Side | $u$ | $v$ |
|---|---|---|---|
| $H_X$ | left | 3,5,6,1,2,4 | 1,2,4,3,5,6 |
| $H_X$ | right | 3,4,5,2,6,1 | 1,2,5,4,3,6 |
| $H_Z$ | left | 1,2,4,3,5,6 | 3,5,2,6,1,4 |
| $H_Z$ | right | 1,6,2,5,4,3 | 3,5,6,1,2,4 |

Label bit $k$ on side $s=0,1$ at vertex $p$ goes in matrix row $126s+14k+p$. Unspecified entries are zero. [graph.py](graph.py) checks the hashes of the resulting 252-by-504 binary arrays with space-separated rows terminated by LF. The hashes were also calculated directly from the [pinned originals](README.md#sources).

```text
Hx  b57ef6c3db80c3bed0fca078a6a99a09aaf3cf612763418fd0a885fdd09a4780
Hz  31223a0e5f3b800f996d6ebdcdda79b31dbd9d412a5c50043989fc8be8d8fb15
```

Direct binary elimination gives $\operatorname{rank}H_X=\operatorname{rank}H_Z=251$, and all row pairs across the two matrices are orthogonal. The published DistQLDPC GH-146 X witness $w$ has support

```text
47 70 75 81 120 157 159 161 163 241 245 247 249 266 267 268 285
287 288 294 296 315 316 350 411 412 415 419 482 493 495 496 501 503
```

The audit verifies that $|w|=34$, $H_Z w^T=0$, and adjoining $w$ to $H_X$ raises its rank to 252. This proves $d_X\le34$.

## 2. Exact logical test and graph reduction

In sector X take $(H,S)=(H_Z,H_X)$, and in sector Z take $(H,S)=(H_X,H_Z)$. The logical words we must exclude are in $\ker H$ outside $\operatorname{row}(S)$. The script computes two extra rows $T$ orthogonal to $S$ such that adjoining them to $H$ raises its rank to 253. The common kernel has dimension $504-253=251$ and contains the 251-dimensional row space of $S$. Hence each closed word is nontrivial exactly when its two-bit tag $Tw^T$ is nonzero. Each edge is annotated with its column of $T$, so tags can be carried by XOR throughout elimination.

The syndrome is zero exactly when the selected labels at each endpoint sum to zero. Every vertex sees 36 distinct nonzero nine-bit labels. A nonempty closed vertex has degree at least three. A candidate of weight through 33 therefore has between one and eleven occupied vertices on each side. The sum of degrees on each side equals the physical qubit weight.

A common translation of $g$ permutes physical qubits and induces permutations of the row sets of both matrices. It preserves weight, closure and stabilizer membership. The numeric tag itself may change, but whether it vanishes is invariant. The code checks all fourteen permutations, then uses minimum integer support masks as orbit representatives.

## 3. Coverage of the two sides

Let $l,r$ be the numbers of occupied vertices on the left and right. Use a search size $s=\max(4,l,r)$. In orientation L the left side is the source and in orientation R the right side is the source. Each source local word specifies a subset of its incident edges. Targets are the vertices on the opposite side.

- When $s=4$, pad both supports with unused vertices to four. Orientation L alone suffices. All four source vertices are free, so local zero words are allowed.
- When $5\le s\le8$, use L if $l\ge r$, otherwise R. The source then has exactly $s$ occupied vertices. Pad the target to $s$ except for size eight in orientation R, where it suffices to pad to seven because $l<r=8$. This explains the `p.size-int(flip)` rule in [middle.cpp](middle.cpp).
- When $9\le s\le11$, choose an orientation with $s$ occupied sources and allow every target. Both orientations are computed.

For small sizes we translate the padded target to its representative. The source is moved along with it and every free subset of the appropriate size is tried. There is no second incompatible restriction on the source orbit. The 121 pairs $(l,r)$ are checked explicitly by [check_small.py](check_small.py).

## 4. Small-source degree schedules

For $s=5,6,7,8$ choose the $f$ largest occupied degrees as free, breaking ties in favor of larger vertex indices. Sort the other degrees from largest to smallest and use increasing vertex indices on a tie. Divide this second list into an initial group of $a$ and a final group of $b$ local words. The following table supplies the maximum nonfree degree and the two group costs.

| $s$ | $f$ | Maximum nonfree degree | $a$ | Cost cap A | $b$ | Cost cap B |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 3 | 7 | 1 | 7 | 1 | 6 |
| 6 | 3 | 6 | 1 | 6 | 2 | 10 |
| 7 | 3 | 6 | 2 | 10 | 2 | 8 |
| 8 | 4 | 4 | 2 | 8 | 2 | 8 |

The table follows by enumerating all nonincreasing $s$-tuples of integers at least three and of sum at most 33. At each position, try every integer between three and the smaller of the preceding degree and the remaining budget minus three per later position. This recursion is exhaustive by induction. It visits 769, 498, 246 and 96 profiles respectively, with the three indicated maxima attained in each row. The independent [schedule output](check_small.txt) records these checks.

For a nonfree vertex $i$ of degree $w$, let $q$ count free labels larger than $i$. Every free degree is at least $w$ and the $f-q$ free vertices whose labels are smaller must exceed $w$. A necessary condition for this choice is therefore

$$
 (f+1)w + 3(s-f-1) + (f-q) \le33.
$$

This justifies the tie filter used in both small searches. Each group also needs three units per other member. If the maximum nonfree degree is $u$, the bit at position $i+14(u-w)$ orders nonfree words by decreasing degree and increasing vertex index. Requiring every bit in A to precede every bit in B includes the split just described. The largest position over sizes five to seven is 69, so [early.cpp](early.cpp) uses an unsigned 128-bit mask. The size-eight positions are at most 27, so a 64-bit mask suffices there. The two groups always use disjoint source labels.

## 5. Exact matching and affine completion

Restrict edges to allowed targets. At each free source, binary elimination on the nine local checks produces a basis for the local zero-syndrome subspace, carrying the selected physical bits, the target syndromes and tag through every operation. A dependent input gives a kernel vector with a new input coordinate and contributes exactly once. Since entries at different sources describe disjoint physical edges, the union of these local bases is independent.

Next eliminate their target syndromes, also carrying physical masks and tags. The independent target pivots yield a linear reduction of a target syndrome and one choice of compensating free masks. The dependent images give an independent basis of all homogeneous completions. For every nonfree source the recursive routine `words` lists all local zero-syndrome subsets through the allowed degree by increasing edge index. The XOR reduction is applied to every such local word.

A combination on A and B admits a free completion exactly when their reduced syndromes agree. Chained tables keep every colliding entry and compare the full reduced syndrome. If an entire bucket has the query tag and all homogeneous vectors have tag zero, every matching pair in that bucket is trivial, so it can safely be skipped. All other matching families that could have a nonzero tag are tested on every translate by the homogeneous basis in Gray order. In the all-free case the initial syndrome is zero and the same homogeneous test applies directly.

The physical weight of a tested word is the sum of the selected nonfree local costs and the popcount of the free-source bit masks. There is no overlap between these vertex sets. Allowing empty free sites can repeat cases. Zero hits still excludes every word represented.

## 6. Nine through eleven sources and outcome

[The large-support proof](high.md) gives the remaining degree schedules, the second orbit reduction for size nine, the fingerprint and label filters, exact matching and the weight-34 positive control. [check_high.py](check_high.py) independently checks the support placements and the tag condition for free triples. In particular, the high searches compare exact target syndromes even when they use fingerprints for table lookup.

The transcript counts refer to search systems and tested assignments including overlaps. They are not counts of distinct physical words.

| Sizes | Systems per sector | X assignments | Z assignments | Nonzero-tag hits through 33 |
|---|---:|---:|---:|---:|
| [4–7](early.txt) | 514,241 | 11,523 | 3,742 | 0 |
| [8](middle.txt) | 463,463 | 11,885,864 | 6,596,410 | 0 |
| [9](nine.txt) | 52 | 3,362,813 | 1,122,677 | 0 |
| [10–11](high.txt) | 104 | 685,906 | 237,748 | 0 |

The searches cover every possible support pair through weight 33, hence $d_X,d_Z\ge34$. Combining with the X witness proves $d_X=34$ and $d=34$. This leaves the exact Z minimum above the cutoff undetermined.
