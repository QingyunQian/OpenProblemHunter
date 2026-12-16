# PC-90088 | Finite exclusion of weights 1 through 30

For the specified matrices let $(H,S)$ denote $(H_Z,H_X)$ in sector X and $(H_X,H_Z)$ in sector Z. A logical is a binary word $w$ with $Hw^\mathsf{T}=0$ and $w\not\in\operatorname{row}(S)$. We prove that neither sector has a logical of weight at most 30. Together with the known Z witness this gives **$31\le d\le40$**. The proof uses the exhaustive searches in the attached programs. No prior lower bound enters.

## Inputs and logical tests

Index qubits by $102i+17j+g$ with $0\le i,j<6$ and $0\le g<17$. Each qubit is an edge with one vertex on each of two sides of size 17. Use addition modulo 17 with
$$
A=(0,8,7,5,2,1),\qquad B=(0,1,3,4,7,9).
$$
The endpoints are $(g,g+A_i+B_j)$ for $H_X$ and $(g+B_j,g+A_i)$ for $H_Z$. On each side the label of the edge is a nine-bit tensor product of two three-bit vectors from `LABELS` in [graph.py](graph.py). Its bit $k$ goes in row $153s+17k+v$ at vertex $v$ on side $s=0,1$. The reconstructed matrices, serialized as space-separated binary entries with LF after each row, match the frozen sources by SHA-256.

| Matrix | Dimensions | Rank | SHA-256 |
|---|---|---|---|
| X | 306 × 612 | 305 | `25fa7fd848b5962155b7341ed968ed568c97c694c5aca024979a710fc6f58831` |
| Z | 306 × 612 | 305 | `862edde5942a2d6e79cd33cb7a26c4371e18b539b46be39ef6517e053b3b6c6d` |

The script checks all cross-row dot products and constructs two extra binary tests $T$ orthogonal to all rows of $S$, raising the rank of $H$ to 307. Thus the augmented kernel contains $\operatorname{row}(S)$ and has its dimension 305, proving equality. A syndrome-free word is logical exactly when its two-bit tag $Tw^\mathsf{T}$ is nonzero.

The published [GH-146 witness](README.md#sources) has this zero-based support.

```text
74 112 160 167 178 185 220 231 234 246 251 254 273 279 285 288 296 299 316 320
337 363 381 382 389 397 398 435 450 466 472 477 482 503 518 574 575 579 588 593
```

Its X syndrome vanishes and adjoining it to the Z rows raises their rank to 306, proving $d_Z\le40$.

## Exact projection

At each vertex the 36 incident labels are distinct and nonzero. A zero-syndrome word must XOR to zero at every vertex, so every occupied vertex has degree at least three. Take the left vertices as sources and all right vertices as targets. A nonempty support through weight 30 occupies $1\le s\le10$ sources. This single orientation suffices. For $s=8,9,10$ the programs also repeat the test in the reverse orientation. All 17 simultaneous cyclic translations of the site indices and $g$ permute the rows in **both** matrices, preserving weight and logical nontriviality. They need not fix the numerical value of the tag. We can translate a chosen set of free sources to an orbit representative.

On the free sources eliminate the local nine-bit equations by ordinary binary elimination, keeping physical masks with the independent columns. Each dependent column contributes one kernel vector with a unique new dependent position. These vectors form a basis for the local solutions. Insert their target syndromes into a second elimination, retaining the masks and tags through every XOR. Independent target pivots define a fixed linear reduction. Dependencies give a basis of the free solutions $K$ with zero target syndrome.

Outside the free set, the recursion `words` enumerates increasing edge subsets up to the local weight cap and retains the nonempty zero sums. Reduce their target syndromes by the same pivots, recording the associated correction on the free masks and on the tag. Their combined residual is zero exactly when a completion exists. In this case the particular correction plus all elements of $K$ gives every completion once for this outside choice. `Stats::test` skips only a nonzero residual or a zero corrected tag when every vector of $K$ has zero tag. Otherwise it traverses all $2^{\dim K}$ assignments in binary reflected Gray order, tracking the tag and summing the outside weight with the free-mask population counts. Free positions may be empty, which only enlarges the search.

For matching, the code uses a deterministic 64-bit linear fingerprint of the 153 target bits after reduction. Equal residuals have equal fingerprints. A bucket's bit mask includes the high six-bit index of every stored hash in that bucket, so a true match cannot fail the mask test. All collisions are retained. For each candidate the full three-word XOR is tested, including bits spanning machine-word boundaries.

## Coverage

[check.py](check.py) audits the degree caps, orbit counts, tuple schedules and the three-mask cover independently. Labeled positions outside each free set are renumbered consecutively starting at zero.

**One to seven sources.** [small.cpp](small.cpp) uses all 140 orbit representatives of four free positions. Up to four occupied sources can be padded to four and tested with zero outside word. Otherwise free the four highest degrees. The fifth degree $w_5$ satisfies
$$
5w_5+3(s-5)\le30.
$$
Thus for $s=5,6,7$ every outside degree is at most $6,5,4$, respectively. At each position the counts of nonempty local words through these caps are 4668, 948 and 228. For five sources test all outside singletons. For six, match all singletons against the preceding ones and reject identical sites. For seven, match every pair on distinct sites against every singleton on a third site. This covers all outside choices, with possible repetition. The summary labels this combined stage by its maximum size 7.

**Eight sources.** At most three degrees can reach five since four such degrees cost at least $20+12>30$. Free four positions including all these high positions. For each of 140 representatives there remain 13 positions, of which four use local words of degree three or four. Write them in order $a<b<c<d$. In [eight.cpp](eight.cpp), at step $j=c-1$ the table contains every pair ending at or before $j$ and the query loop visits every pair starting at $j+1$. Each of the 715 placements is covered. The insert and query counts each equal $140\cdot55\cdot228^2$ per sector and orientation.

**Nine sources.** There are only three units of excess over the minimum degree sum 27. Put all vertices of degree at least four into a free triple and pad with occupied degree-three vertices. Take its representative among 40 orbits. Every other occupied position uses one of the 48 degree-three words.

**Ten sources.** Every degree equals three. The only free four-sets needed have bitmasks 139, 531 and 39. The program checks all $\binom{17}{10}=19448$ ten-sets, requiring that some translation contain one of these masks. The other six occupied vertices remain unrestricted among the 13 outside positions.

In both last cases [high.cpp](high.cpp) splits the six ordered positions into consecutive triples. Just before probing each triple starting at position $d$, the table contains all triples ending before $d$. It covers all $\binom{14}{6}=3003$ or $\binom{13}{6}=1716$ placements per free set. With $r$ positions outside the free set, each half visits $\binom{r-3}{3}48^3$ candidates. Each stored triple index fits in three ten-bit fields since $14\cdot48<1024$.

## Verification records

| Stage | Sector | Systems | Matches | Assignments | Hits through 30 |
|---|---|---:|---:|---:|---:|
| [small](small.txt) | X | 140 | 9,678 | 29,313 | 0 |
| [small](small.txt) | Z | 140 | 12,359 | 88,911 | 0 |
| [eight](eight.txt) | X | 280 | 374,963 | 1,192,507 | 0 |
| [eight](eight.txt) | Z | 280 | 534,220 | 4,322,186 | 0 |
| [high](high.txt) | X | 86 | 5,372 | 5,897 | 0 |
| [high](high.txt) | Z | 86 | 543 | 15,824 | 0 |

A system fixes a free set. A match is an affine family with potentially nonzero tag. The counts include repeated coverage. No tested assignment with nonzero tag had weight at most 30. The `next_weight` column is diagnostic only. The schedules prove coverage through 30.

[positive.cpp](positive.cpp) checks every one of $17\cdot512\cdot153$ single-label bit extractions. For the known weight-40 Z witness, it freezes the actual outside support in each orientation and for each of the 126 possible four-subsets of the nine occupied sites. It recovers a weight-40 completion in every case. This tests the elimination and weight computation independently of the cutoff-30 schedule.

The [replay commands](README.md#offline-replay) recompute the searches. The transcript audit on its own cannot establish the exclusion.
