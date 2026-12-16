# Independent exclusion by cycles in a bipartite graph

[cycles.cpp](cycles.cpp) gives a second proof of the lower bound. It uses the same checked matrix reconstruction as the first proof. It has no dependency on the first proof's branching rule, pruning bound or counters.

## Projection and exact rejection test

For one check matrix at a time, use the rows of group 0 and group 1 as the two parts of a bipartite graph. Each physical column joins the unique incident vertices in those groups. The program checks simplicity and degree 16. In a kernel support all degrees are even. Removing the edges of a simple cycle from a nonempty even graph leaves an even graph, so the support decomposes into edge-disjoint simple cycles of even length at least four. Cycles may share vertices.

Give each of the 196 check rows a fixed 64-bit value and each edge the XOR of its **four** row values. The XOR $h(S)$ on any support $S$ is a linear function of its full binary syndrome. If two edge sets have equal syndrome, their keys are equal. If they have unequal keys, their syndromes differ. No converse is used. A collision on an eligible comparison would abort the proof. The sorted lists and the chained lookup tables retain every entry.

All simultaneous translations of the 49 sites act on the graph and permute the rows within each group (the fixed-matrices section of [proof.md](proof.md)). This preserves a zero syndrome even though the numerical key can change. All comparisons take place after translating a putative solution as a whole.

## One cycle

Translate any left vertex on a cycle of length $2m\le14$ to 0. Going around in the two directions gives distinct simple paths of length $m\le7$ from 0 to the same opposite point of the cycle. A zero syndrome would give equal keys for the two halves. The recursion enumerates all simple paths starting at left site 0 by keeping a bit set of visited vertices in each part. All keys for lengths one through seven are distinct, even when different lengths are pooled. Equal keys would occupy the same high-bit bucket and be adjacent after sorting.

## More than one cycle

The only possible length multisets are
$$
(4,4),(4,6),(6,6),(4,8),(6,8),(4,10),(4,4,4),(4,4,6).
$$

- The small catalogue contains every 4- and 6-cycle exactly once. Start at the smallest left site on the cycle, keep all later left sites larger, and order the two incident edges at the origin by physical index to select one orientation. The program checks distinct keys throughout that catalogue. This excludes the first three pairs.
- Translate a left site on an 8-cycle to 0. Each simple length-seven path that can be closed by an edge to 0 gives such a cycle, taking one orientation. Its key never equals a key in the small catalogue. This excludes both pairs involving 8.
- For three cycles, translate a left site on the last cycle to 0. Take the XOR of each unordered pair of distinct 4-cycles and look it up among all 4- and 6-cycles through 0. For every match the program tests the edge lists. No three matching cycles are pairwise edge-disjoint.
- For $(4,10)$, the 4-cycle has nonzero syndrome by the single-cycle check. Its odd rows lie in groups 2 and 3. Choose group 2 if it has any odd row, and otherwise group 3. This choice of group is invariant under translation. In a solution some edge of the 10-cycle must meet an odd row of the 4-cycle in that group. Translate the left endpoint of that edge to 0 and make it the first edge of a length-five half $P$. The other half $Q$ is also a simple path of length five from 0. For each such $P$ the program takes every 4-cycle $C$ flagged at the first edge's row in its chosen group. It looks up $h(P)\oplus h(C)$ among all length-five keys, since this must equal $h(Q)$. No match has pairwise disjoint edge sets. Requiring no particular terminal vertex for $Q$ only increases the tested set.

The last two tests ignore matches **only** when physical edge sets overlap. Four, five or six edge indices fit in the packed words at ten bits per index, with the length of each short rooted cycle in the top four bits.

## Replay counts

| Quantity | $H_X$ | $H_Z$ |
|---|---:|---:|
| 4-cycles | 12,691 | 13,230 |
| 6-cycles | 1,915,753 | 1,901,886 |
| 8-cycles through left site 0 | 24,399,372 | 24,265,432 |
| Simple length-seven paths from 0 | 162,450,828 | 161,966,826 |
| Triple-cycle probes | 80,524,395 | 87,509,835 |
| 4 + 10 probes | 787,755,560 | 822,286,080 |
| Disjoint matches in either test | 0 | 0 |

See the [X-check transcript](cycles_Hx.txt) and [Z-check transcript](cycles_Hz.txt). These finite computations exclude every nonempty zero-syndrome support of weight at most 14. Parity excludes 15.
