# Left-source counts one through eight at cutoff 33

Use the two graph sectors and quotient tags of [graph.py](graph.py). A column is incident to one left source and one right target. Each vertex has 36 distinct nonzero nine-bit labels, so an occupied vertex of a zero-syndrome word has degree at least three. The following tests leave the targets unrestricted.

## Coverage

Simultaneous cyclic translation modulo 17 preserves weight, both row spaces and hence logical nontriviality. The four free sources can be translated to the least mask in their orbit. The orbit length is 17, because a nonidentity translation cycles all vertices. Thus $\binom{17}4/17=140$ systems suffice for each search and sector.

For at most four sources, pad with arbitrary unoccupied sources and test with nothing outside. Otherwise free the four largest degrees. For $s$ occupied sources with degrees $d_1\ge\cdots\ge d_s$, every $j$ satisfies
$$
j d_j+3(s-j)\le33.
$$
The resulting exterior caps are as follows.

| $s$ | Exterior degrees at most | Search |
|---|---|---|
| 5 | 6 | Test one local word directly |
| 6 | 5, 5 or 6, 3 | Match two singletons at distinct sites |
| 7 | 5, 4, 4 or 5, 5, 3 | Match a singleton against a pair on two further sites |
| 8 | 4, 4, 4, 4 | Match the first and last pair in site order |

At six sources $d_5=6$ forces $d_6=3$. At seven sources $d_6=5$ forces $d_5=5$ and $d_7=3$. Every other case is covered by exterior caps $(5,5)$ or $(5,4,4)$ respectively.

[small.cpp](small.cpp) keeps all 948 local singletons through degree five in the table after the six-source test. It matches all pairs of words through degree four against this table for the seven-source test. It also probes with each exact degree-six word for a degree-three partner at another source, and with each pair of degrees three and five for a second degree-five partner at a third source. There are 48, 180, 720 and 3,720 words at exact degrees three through six. Each system inserts $13\cdot948$ words and makes $13\cdot4668+\binom{13}2 228^2+13\cdot12\cdot48\cdot720$ queries.

For $s=8$, at most four degrees can reach five, since five such vertices cost at least $5\cdot5+3\cdot3=34$. Number the exterior sites from zero through twelve. For each $a<b<c<d$, step $j=c-1$ of [eight.cpp](eight.cpp) has inserted the pair ending at $b$ and probes the pair starting at $c$. This covers all 715 choices. A system uses $55\cdot228^2$ insertions and equally many queries.

## Completions

On each free source binary column elimination gives a kernel basis of the local equations. Every dependency contains the new column and only earlier columns, so the vectors are independent and span by rank-nullity. Eliminate the 153 target equations on this basis while carrying four physical masks and the logical tag. Their dependencies similarly span the free kernel $K$ with zero target syndrome.

At an exterior source the increasing-subset recursion keeps every local nonempty zero sum through the cap. The small search caches these lists before projection because they do not depend on the free set. Project their target syndromes modulo the free image and retain the correction masks and tag. The matching keys are linear fingerprints, with a filter bit set on every insertion and all collisions retained. A true match cannot be lost. A full residual test decides solvability. When the residual is zero, the resulting correction plus $K$ gives all completions. If its tag is zero and all generators have zero tag, no logical is possible. Otherwise the programs visit all $2^{\dim K}$ assignments in reflected Gray order and test the tag and the exact physical weight.

## Results

| Sources | Sector | Active matches | Assignments | Nonzero-tag hits through 33 |
|---|---|---:|---:|---:|
| 1–7 | X | 39,668 | 108,807 | 0 |
| 1–7 | Z | 50,590 | 446,671 | 0 |
| 8 | X | 345,993 | 1,041,520 | 0 |
| 8 | Z | 431,261 | 4,015,254 | 0 |

Counts include repeated coverage. The next-weight field is diagnostic and does not give an exclusion at weight 34. Run `python3 -IS small.py` for an offline replay with GCC, OpenMP and Python 3.10 or later. The script uses `graph612.txt` if present and otherwise regenerates it with `graph.py`. It verifies the graph digest, degree profiles, schedules, local word counts by syndrome dynamic programming, and each kernel dimension by direct binary elimination. It then recompiles both searches and compares the summaries and per-system records. The `--quick` option skips the C++ runs.
