# PC-90086 | Proof of the minimum distance

For the fixed binary matrix pair `TN_540_4_25to34` in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1161), use physical Hamming weight and ideal syndrome measurement. Write

$$
d_X=\min_{v\in\ker H_Z\setminus\operatorname{row}H_X}|v|,\qquad
d_Z=\min_{v\in\ker H_X\setminus\operatorname{row}H_Z}|v|.
$$

**Claim.** The distance $d=\min(d_X,d_Z)$ is 34. We give a direct witness and an exhaustive finite computation through weight 33 in both sectors. The proof relies on the attached search programs and their replay, with the case coverage established below.

## Fixed input and upper bound

[graph.py](graph.py) reconstructs the 270 by 540 binary matrices. Zero-based column $90i+15j+g$ has $0\le i,j<6$ and $0\le g<15$. Regard it as an edge with one endpoint on each side. Each side has 15 vertices, each with nine check bits. Addition below means cyclic addition in the label order `CYCLE`. The two endpoints for $H_X$ are $(g,g+A_i+B_j)$ and those for $H_Z$ are $(g+B_j,g+A_i)$. In each case the edge label at a side is the binary tensor product of the two three-bit vectors indexed by $i,j$ in `LABELS`. Its bit $k$ is placed in row $135s+15k+v$ at vertex $v$ on side $s=0,1$. The script serializes each row using spaces and one LF and checks SHA-256 against the [frozen inputs](README.md#sources-and-attribution).

| Matrix | Rank | SHA-256 |
|---|---:|---|
| $H_X$ | 268 | `ce449f0d9cbfe76ef8331615b95705c92dc792e8ec137adc281cb802bdb31dea` |
| $H_Z$ | 268 | `1754b0322699bcc4162cae1509418ee92cd15c6af4143a1c201a1f1becb79c76` |

Every cross-row dot product vanishes over $\mathbb F_2$. The zero-based X support from the [DistQLDPC GH-146 search](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_540_4_25to34.X.w34.txt) is

```text
3 54 55 80 85 119 125 143 175 222 233 238 248 256 312 324 339
408 413 418 428 433 441 453 454 455 467 474 504 514 515 527 531 534
```

Its indicator $w$ has 34 ones, $H_Zw^T=0$ and appending $w$ raises the binary rank of $H_X$ to 269. This gives $d_X\le34$.

## Logical test and support size

Run both $(H,S)=(H_Z,H_X)$ and $(H_X,H_Z)$ independently. The script augments the rows of $H$ by four rows $T$ orthogonal to every row of $S$, checking the new rank is $272=540-\operatorname{rank}(S)$. The common kernel of $H,T$ contains the row space of $S$ and has the same dimension 268, so the two coincide. Hence a zero-syndrome word $v$ is nontrivial exactly when its four-bit tag $Tv^T$ is nonzero.

At each vertex the 36 incident labels are distinct and nonzero, as checked for both matrices. Zero syndrome means their selected labels add to zero at every vertex. Every occupied vertex therefore has degree at least three. Each side has at most eleven occupied vertices at weight at most 33. For a nonempty support let $s$ be the larger of the two occupied counts. Take the larger side as source, choosing left for a tie, and the opposite side as target. The case $s\le4$ is covered in one orientation.

For either sector all 15 simultaneous translations preserve weight and membership in the kernel and stabilizer row space. Indeed, sending $g$ to $g+t$ translates both endpoints by $t$ and leaves both edge labels unchanged for each of $H_X,H_Z$. [graph.py](graph.py) verifies the simultaneous permutations on every column and checks group closure. A translation can change the four-bit tag while preserving its zero test. Whenever a vertex set is normalized, we may thus choose its minimum binary mask over the 15 translations and move the whole word by the same permutation.

## Completion on unrestricted vertices

For a fixed set $F$ of free sources and the allowed target set, admit every edge from $F$ into those targets. At each free source eliminate the local nine-bit columns. Each dependent column gives a local kernel vector by adding its expression in earlier independent columns. These vectors form a basis, since every dependency introduces its own column and there are as many as the nullity. Combining these bases over disjoint free sources gives all free edge selections satisfying the source equations.

Eliminate their remaining target syndromes, carrying physical bit masks and tags through each XOR. The new dependent columns give a basis $K$ for free selections satisfying both sets of equations by the same argument. For each selection outside $F$ satisfying the local source equations, reducing its target syndrome against the same pivots gives a linear residual, a particular correction on $F$ and the corrected tag. Two outside groups combine to a completable word exactly when the two residuals coincide. Then all completions are the sum of the two corrections plus an arbitrary element of $K$.

If the combined tag and every basis tag in $K$ vanish, the entire family is trivial. Otherwise `Stats::test` visits all $2^{\dim K}$ combinations, toggling the basis vector indexed by the trailing-zero count of each successive positive integer. This is the reflected binary Gray order. For a nonzero tag the cost is the outside word weight plus the population counts in the free masks. Disjoint source sets make this addition exact. A free vertex may end up empty, which only enlarges the search. Outside each free set the recursive routine `words` visits all subsets up to the stated local cap, retaining every nonempty subset with zero local syndrome.

## Sizes through seven

For $s\le4$ pad each occupied set to four, use the left as source and make all four sources free. Normalize the target mask. The search examines $91\binom{15}{4}=124215$ systems per sector with no outside choices.

For $s=5,6,7$ pad the target to $s$ positions for a left source and $s-1$ for a right source, since only the left branch needs to handle ties. After normalizing the target, try every triple of free sources. In particular this includes the three highest degrees with ties broken in favor of larger labels. Sort the remaining occupied sources by decreasing degree, breaking ties in favor of smaller labels. Use the following two consecutive groups.

| $s$ | Maximum outside degree | First group size | First weight cap | Second group size | Second weight cap | Systems L / R |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 7 | 1 | 7 | 1 | 6 | 91455 / 41405 |
| 6 | 6 | 1 | 6 | 2 | 10 | 152425 / 91455 |
| 7 | 6 | 2 | 10 | 2 | 8 | 195195 / 152425 |

[check_small.py](check_small.py) enumerates every nonincreasing degree sequence of length $s$ with entries at least three and sum at most 33. The recursion chooses the next entry up to both its predecessor and the remaining budget after reserving three per later site. The 769, 498 and 246 sequences respectively give the caps above. Within a group of $n$ sites of total cap $c$ each site must have degree at most $c-3(n-1)$. For an outside site $i$ of degree $w$, let $g$ count free labels larger than $i$. All three free degrees are at least $w$, and the $3-g$ smaller labels must strictly exceed $w$. This proves the additional filter

$$4w+3(s-4)+(3-g)\le33.$$

[early.cpp](early.cpp) stores the second group and probes with the first. It checks disjointness and order by encoding site $i$ as bit $i+15(\mathrm{cap}-w)$ in an unsigned 128-bit mask, with `cap` the local maximum in the table. Even the largest possible bit index is only 74. Comparing the first mask with the least set bit of the second ensures that every first position precedes every second position. All candidates in the indexed bucket are retained and checked for full residual equality. A bucket can be skipped when every stored corrected tag equals the query tag and all homogeneous completions have zero tag.

## Sizes eight through eleven

These searches allow every target, with three machine words for the 135-bit syndrome. Full target access gives exactly 48 degree-three words and 180 degree-four words per site, checked by local enumeration. A fixed binary linear map to 64 bits indexes partial sums by the XOR of their fingerprints. Equal residuals necessarily have equal fingerprints. The tables keep colliding entries and check the entire combined residual before counting a completion. Hash collisions therefore leave the answer unchanged.

**Eight sources.** At most four sources have degree at least five, since $5\cdot5+3\cdot3=34$. Include all these sources in a free four-set, padding with occupied sites. Translate the free set to one of 91 representatives. Among the 11 remaining positions choose four occupied sites with any of the 228 words of degree three or four per site. For positions $a<b<c<d$, [eight.cpp](eight.cpp) inserts pairs ending at $j$ for $j=1,\ldots,8$ and immediately probes all pairs starting at $j+1$, keeping the earlier inserts. At $j=c-1$ it therefore joins the required pair $(a,b)$ with $(c,d)$. The cost is $91\cdot36\cdot228^2$ insertions and the same number of probes per orientation and sector.

**Nine sources.** There are six excess units over the minimum degree sum 27. Form $H'$ from sources of degree at least four and pad to three occupied sites if necessary. Its size $h$ lies in $3,\ldots,6$. For $h\ge4$ at most $6-h$ of its sites have degree at least five. Translate $H'$ to a representative and number its sites from one in increasing order. The following choices for the free triple cover all sites of degree at least five in at least one branch.

| $h$ | Representatives | Choices of free triple |
|---:|---:|---|
| 3 | 31 | All three |
| 4 | 91 | Omit one of positions 1, 2 or 3 |
| 5 | 201 | Positions 1,2,3 or 3,4,5 |
| 6 | 335 | Positions 1,2,3 |

For four sites, at most two are exceptional, so one of the first three can be omitted. For five sites the two triples together cover every possible single exception. For six sites there are no exceptions. Translate the chosen triple again to one of its 31 representatives, moving the whole placement with it.

Now $r=h-3$ sites in $H'$ outside the triple are forced to have degree four. The remaining $6-r$ occupied sites outside the triple have degree three. [nine.cpp](nine.cpp) probes with the $r$ forced sites and the first $3-r$ of the latter in increasing order. Three further degree-three sites form the stored half. It inserts degree-three triples by decreasing smallest position, probing when the table contains all triples later than the last selected degree-three query position. If $r=3$ it probes the full table. Overlaps with forced sites are rejected. [check_high.py](check_high.py) enumerates 267330 outside placements under this schedule, including any repeated coverage, and confirms all required placements are reached.

The table is split into 16 parts using four bits of the linear fingerprint on both sides. Each sum belongs to exactly one part. For these free triples, every homogeneous completion has tag zero. This is required by the search and independently checked for all $\binom{15}3=455$ triples in both sectors and both orientations by eliminating the original 270 check bits with four tag bits attached. A dependency reaching the tag bits with nonzero tag would fail the check. Thus equal corrected tags may be skipped. The table stores a four-position fingerprint filter for each tag bit and bit value, and queries the union over the four opposite bit values. A valid entry differs on some tag bit and contributes all its filter positions to that union. The filter cannot suppress a valid entry.

**Ten sources.** At most three sites can exceed degree three. Include them in a free triple, padding with occupied sites, then normalize the triple. Of the remaining 12 positions choose seven degree-three sites. If their fourth position is $j$, indexed from zero, then $3\le j\le8$. [high.cpp](high.cpp) stores every triple before $j$ and probes every choice consisting of $j$ and three later positions. This covers all $\binom{12}7=792$ placements. The two halves use $31\cdot126\cdot48^3$ insertions and $31\cdot126\cdot48^4$ probes, since the sums of $\binom{j}3$ and $\binom{11-j}3$ over this range are both 126.

**Eleven sources.** Every degree is three. Translate the whole eleven-set to one of 91 representatives. Leave its largest three positions free and divide the eight others into two ordered groups of four. Each group admits all $48^4$ local choices. [high.cpp](high.cpp) matches the groups exactly as above.

## Results

The branch counts below are sums over both source orientations where applicable. A system fixes the free set and any prescribed masks. An active match is one completable family with a potentially nonzero tag, and assignments count the complete Gray traversals of those families. These are counts of trials, so a physical support covered more than once can be counted repeatedly.

| Sizes | Sector | Systems | Active matches | Assignments | Nontrivial at weight ≤33 |
|---|---|---:|---:|---:|---:|
| 1–7 | X | 848,575 | 3,401 | 5,614 | 0 |
| 1–7 | Z | 848,575 | 1,238 | 1,950 | 0 |
| 8 | X | 182 | 189,226,637 | 14,484,625,524 | 0 |
| 8 | Z | 182 | 123,209,581 | 8,591,922,960 | 0 |
| 9 | X | 62 | 366,286 | 3,796,951 | 0 |
| 9 | Z | 62 | 119,475 | 792,224 | 0 |
| 10–11 | X | 244 | 106,935 | 755,324 | 0 |
| 10–11 | Z | 244 | 28,222 | 177,931 | 0 |

The recorded outputs are [early](early.txt), [eight](eight.txt), [nine](nine.txt) and [high](high.txt). The `next_weight` column is a diagnostic for weight 34 on the branches visited. It includes five X trials in the right-source size-eight branch. Independently, [positive.cpp](positive.cpp) verifies every one of the $15\cdot512\cdot135$ packed syndrome bit tests and checks the known X witness directly. It derives a free four-set from that witness and repeats the corresponding size-eight enumeration. The [result](positive.txt) contains one nonzero-tag trial at weight 34 and none below.

Every possible logical through weight 33 has a covered assignment. No such assignment occurs. Together with the known weight-34 X witness this proves **$d_X=34$, $d_Z\ge34$ and $d=34$**. No use was made of the prior lower bound.
