# Left-source counts one through eight at cutoff 35

Use the two graph sectors and quotient tags of [graph.py](graph.py). A column is incident to one left source and one right target. Each vertex has 36 distinct nonzero nine-bit labels, so an occupied vertex of a zero-syndrome word has degree at least three. The following tests leave the targets unrestricted.

## Coverage

Simultaneous cyclic translation modulo 17 preserves weight, both row spaces and hence logical nontriviality. The four free sources can be translated to the least mask in their orbit. The orbit length is 17, because a nonidentity translation cycles all vertices. Thus $\binom{17}4/17=140$ systems suffice for each search and sector.

For at most four sources, pad with arbitrary unoccupied sources and test with nothing outside. Otherwise free the four largest degrees. For $s$ occupied sources with degrees $d_1\ge\cdots\ge d_s$, every $j$ satisfies
$$
j d_j+3(s-j)\le35.
$$
The resulting exterior caps are as follows.

| $s$ | Exterior degrees at most | Search |
|---|---|---|
| 5 | 7 | Test one local word directly |
| 6 | 5, 5 or 6, 5 | Match two singletons at distinct sites |
| 7 | 5, 5, 5 | Probe with the first two sites in order |
| 8 | 4, 4, 4, 4 or 5, 4, 3, 3 | Use two pair schedules |

At six sources $d_5=6$ forces $d_6\le5$. At seven sources $d_5\le5$, including the all-five profile.

[small.cpp](small.cpp) tests every nonempty local word through degree seven with no other occupied exterior site. There are 48, 180, 720, 3,720 and 15,840 words at exact degrees three through seven. For six occupied sources, insert each word through degree five after matching against previous insertions at other sites. Also probe with each degree-six word against the completed table, requiring a different site. For seven sources with exterior sites $i<j<k$, probe with $(i,j)$ and require that the matching word has a larger site index than $j$. Numbering sites from zero through twelve, the middle index $j$ runs from one to eleven. Each system inserts $13\cdot948$ words and makes $13\cdot4668+66\cdot948^2$ queries.

For $s=8$ there are two cases in [eight.cpp](eight.cpp).

1. If $d_5\le4$, take each $a<b<c<d$ in site order. Step $j=c-1$ has inserted the pair ending at $b$ and probes the pair starting at $c$. This covers all 715 choices using $55\cdot228^2$ insertions and equally many queries.
2. If $d_5\ge5$, the minimum total is $5\cdot5+3\cdot3=34$. At most one more edge can occur. Hence the exterior profile is $(5,3,3,3)$ or $(5,4,3,3)$. Reset the table. Insert each pair of degree-three words at sites $a<b$. Query with a degree-five word at $k$ and a word of degree three or four at $j\ne k$. Reject any overlap of sites between the query and the inserted pair. For degree three at $j$ require $b<j$, making $j$ the last of the three degree-three sites. This covers all $\binom{13}3\cdot10=2860$ placements with a marked quintet and all $\binom{13}2\cdot11\cdot10=8580$ placements with a marked quintet and quartet. The schedule uses $78\cdot48^2$ insertions and $13\cdot12\cdot228\cdot720$ queries. The exterior cost is $11+d(j)$, with $d(j)$ the degree at site $j$.

## Completions

On each free source binary column elimination gives a kernel basis of the local equations. Every dependency contains the new column and only earlier columns, so the vectors are independent and span by rank-nullity. Eliminate the 153 target equations on this basis while carrying four physical masks and the logical tag. Their dependencies similarly span the free kernel $K$ with zero target syndrome.

At an exterior source the increasing-subset recursion keeps every local nonempty zero sum through the cap. Both searches cache these lists before projection because they do not depend on the free set. Project their target syndromes modulo the free image and retain the correction masks and tag. For the larger local lists in the one-to-seven search, the target elimination is evaluated by a lookup table. A target splits into nineteen bytes and a last bit. Their correction masks, residuals and tag changes add by XOR because the elimination map is binary linear. The original exterior tag is included once. The matching keys are linear fingerprints, with a filter bit set on every insertion and all collisions retained. A true match cannot be lost. A full residual test decides solvability. When the residual is zero, the resulting correction plus $K$ gives all completions. If its tag is zero and all generators have zero tag, no logical is possible. Otherwise the programs visit all $2^{\dim K}$ assignments in reflected Gray order and test the tag and the exact physical weight.

## Results

| Sources | Sector | Active matches | Assignments | Nonzero-tag hits through 35 |
|---|---|---:|---:|---:|
| 1–7 | X | 57,306 | 174,416 | 0 |
| 1–7 | Z | 73,841 | 965,158 | 0 |
| 8 | X | 758,393 | 2,187,681 | 0 |
| 8 | Z | 911,704 | 8,649,882 | 0 |

Counts include repeated coverage. The next-weight field is diagnostic and does not give an exclusion at weight 36. Run `python3 -IS small.py` for an offline replay with GCC, OpenMP and Python 3.10 or later. The script uses `graph612.txt` if present and otherwise regenerates it with `graph.py`. It verifies the graph digest, degree profiles, schedules, local word counts by syndrome dynamic programming, and each kernel dimension by direct binary elimination. It then recompiles both searches and compares the summaries and per-system records. The `--quick` option skips the C++ runs.
